## ============================================================
## NHANES application: Conformalized Super Learner (CSL)
## ============================================================

rm(list = ls())

## ------------------------------------------------------------
## Select the task and data setting
## ------------------------------------------------------------

## Available tasks:
## "split_test", "full_test",
## "split_continuous", "full_continuous",
## "split_categorical", "full_categorical",
## "classical_pi", "split_sensitivity", "tree_plots",
## "plot_full_test", "plot_full_continuous"

task <- "split_test"

## FALSE: full data set
## TRUE : exclude serum creatinine > 1.5 mg/dL
remove_outliers <- FALSE

library(gamlss)
library(nnls)
library(mgcv)
library(nnet)
library(randomForest)
library(glmnet)
library(nhanesA)
library(dplyr)
library(tidyr)
library(labelled)
library(ggplot2)
library(rpart)
library(rpart.plot)
library(readxl)

## ------------------------------------------------------------
## Common model fitting and prediction functions
## ------------------------------------------------------------

## Split conformal quantile threshold
conformal_threshold <- function(scores, alpha) {
  m <- length(scores)
  k <- ceiling((m + 1) * (1 - alpha))
  sort(scores, decreasing = FALSE)[k]
}

## Full conformal quantile threshold
conformal_threshold_full <- function(scores, alpha) {
  n <- length(scores)
  k <- ceiling((n + 1) * (1 - alpha))
  sort(scores, decreasing = FALSE)[k]
}

## Base learner 1: linear model
fit_lm <- function(X, y) {
  lm(y ~ ., data = data.frame(X, y = y))
}
pred_lm <- function(fit, newX) {
  as.numeric(predict(fit, newdata = newX))
}

## Base learner 2: GAM
fit_gam <- function(X, y) {
  mgcv::gam(
    y ~ s(x1) + s(x2) + s(x3) + s(x4) +
      s(x5) + s(x6) + s(x7) + s(x8) +
      s(x9) + s(x10) + s(x11) + s(x12) +
      factor(x13) + factor(x14) + factor(x15) +
      factor(x16) + factor(x17) + factor(x18),
    data = data.frame(X, y = y),
    family = gaussian()
  )
}
pred_gam <- function(fit, newX) {
  as.numeric(predict(fit, newdata = newX, type = "response"))
}

## Base learner 3: neural network
fit_nnet <- function(X, y) {
  nnet::nnet(y ~ ., data = data.frame(X, y = y), size = 5,
             linout = TRUE, trace = FALSE)
}
pred_nnet <- function(fit, newX) {
  as.numeric(predict(fit, newdata = newX, type = "raw"))
}

## Base learner 4: random forest
fit_rf <- function(X, y) {
  randomForest::randomForest(x = X, y = y)
}
pred_rf <- function(fit, newX) {
  as.numeric(predict(fit, newdata = newX))
}

## Base learner 5: LASSO
fit_lasso <- function(X, y) {
  Xmm <- model.matrix(~ ., data = X)[, -1]
  glmnet::cv.glmnet(Xmm, y)
}

pred_lasso <- function(fit, newX) {
  Xmm_new <- model.matrix(~ ., data = newX)[, -1]
  as.numeric(predict(fit, newx = Xmm_new, s = "lambda.min"))
}

## Wrapper for fitting the first five base learners
fit_base_manual <- function(k, X, y) {
  if (k == 1) return(fit_lm(X, y))
  if (k == 2) return(fit_gam(X, y))
  if (k == 3) return(fit_nnet(X, y))
  if (k == 4) return(fit_rf(X, y))
  if (k == 5) return(fit_lasso(X, y))
  stop("k must be 1..5 for base learners.")
}

## Wrapper for predicting from the first five base learners
pred_base_manual <- function(k, fit, newX) {
  if (k == 1) return(pred_lm(fit, newX))
  if (k == 2) return(pred_gam(fit, newX))
  if (k == 3) return(pred_nnet(fit, newX))
  if (k == 4) return(pred_rf(fit, newX))
  if (k == 5) return(pred_lasso(fit, newX))
  stop("k must be 1..5 for base learners.")
}

## Insert midpoints between existing grid indices
insert_averages <- function(lst) {
  new_list <- numeric(2 * length(lst) - 1)
  new_list[seq(1, length(new_list), by = 2)] <- lst
  new_list[seq(2, length(new_list) - 1, by = 2)] <- floor((lst[-length(lst)] + lst[-1]) / 2)
  unique(sort(new_list))
}

## Function for finding full CP
find_true_interval <- function(f, grid) {
  evaluated_vals <- list()
  evaluate_f <- function(index) {
    key <- as.character(index)
    if (!key %in% names(evaluated_vals))
      evaluated_vals[[key]] <<- f(grid[index])
    evaluated_vals[[key]]
  }
  n <- length(grid)
  evaluated_vals[["1"]] <- FALSE
  evaluated_vals[[as.character(n)]] <- FALSE
  lst_index <- c(1, n)
  repeat {
    new_lst_index <- insert_averages(lst_index)
    new_points_index <- setdiff(new_lst_index, names(evaluated_vals) |> as.numeric())
    lst_index <- sort(unique(c(lst_index, new_points_index)))
    found <- FALSE
    for (idx in new_points_index) {
      if (evaluate_f(idx)) {
        found_idx <- idx
        left_idx <- max(lst_index[lst_index < idx & !sapply(lst_index[lst_index < idx], evaluate_f)])
        right_idx <- min(lst_index[lst_index > idx & !sapply(lst_index[lst_index > idx], evaluate_f)])
        found <- TRUE; break
      }
    }
    if (found) break
  }
  lo <- left_idx; hi <- found_idx
  while (lo < hi) {
    mid <- floor((lo + hi) / 2)
    if (evaluate_f(mid)) hi <- mid else lo <- mid + 1
  }
  a <- grid[hi]
  
  lo <- found_idx; hi <- right_idx
  while (lo < hi) {
    mid <- ceiling((lo + hi) / 2)
    if (evaluate_f(mid)) lo <- mid else hi <- mid - 1
  }
  b <- grid[lo]
  c(a, b)
}

## Super Learner library
SL.library <- c("SL.lm", "SL.gam", "SL.nnet", "SL.randomForest", "SL.lasso", "SL.gamlss")

# Parameters
alpha = 0.1
V = 10

## ------------------------------------------------------------
## Common data preparation
## ------------------------------------------------------------

## ------------------------------------------------------------
## Data extraction: NHANES 2021-2023
## ------------------------------------------------------------

if (!task %in% c("plot_full_test", "plot_full_continuous")) {

  demo_raw <- nhanes('DEMO_L')     
  bmx_raw  <- nhanes('BMX_L')      
  lab_raw  <- nhanes('BIOPRO_L')   
  tri_raw  <- nhanes('TRIGLY_L')
  kiq_raw  <- nhanes("KIQ_U_L")    
  mcq_raw  <- nhanes("MCQ_L")
  dia_raw  <- nhanes("DIQ_L")
  ghb_raw  <- nhanes("GHB_L")
  bpq_raw  <- nhanes("BPQ_L")
  rx_raw   <- nhanes("RXQ_RX_L")
  bpxo_raw <- nhanes("BPXO_L")
  
  ## Identify participants with kidney conditions
  kiq_flag <- kiq_raw %>%
    transmute(
      SEQN,
      KIQ025_chr = to_character(KIQ025)
    ) %>%
    mutate(
      KIQ025_chr = case_when(
        KIQ025_chr == "Yes" ~ "Yes",
        KIQ025_chr == "No" ~ "No",
        TRUE ~ NA_character_
      )
    )
  
  seqn_kiq_yes <- kiq_flag %>%
    filter(KIQ025_chr == "Yes") %>%
    pull(SEQN)
  
  ## Merge the NHANES modules
  df_full <- demo_raw %>%
    left_join(bmx_raw, by = "SEQN") %>%
    left_join(lab_raw, by = "SEQN") %>%
    left_join(tri_raw, by = "SEQN") %>%
    left_join(mcq_raw, by = "SEQN") %>%
    left_join(dia_raw, by = "SEQN") %>%
    left_join(ghb_raw, by = "SEQN") %>%
    left_join(bpq_raw, by = "SEQN") %>%
    left_join(rx_raw, by = "SEQN") %>%
    left_join(bpxo_raw, by = "SEQN") %>%
    select(
      SEQN, 
      RIAGENDR, RIDAGEYR, RIDRETH3, 
      BMXWT, BMXHT, BMXBMI, RIDEXPRG,
      MCQ160L, DIQ010, LBXGH, BPQ020, RXQ033, 
      BMXWAIST, BPXOSY1, 
      contains("SCR"),  
      contains("SUA"),  
      contains("SAL"),  
      contains("STP"),  
      matches("CH"),
      matches("STR"),
      matches("SCA"),
      matches("SPH"),
      matches("ALP"),
      matches("ALT"),
      matches("AST")
    ) %>%
    filter(!is.na(BMXWT))
  
  ## Remove participants with kidney conditions
  df_full <- df_full %>%
    filter(!(SEQN %in% seqn_kiq_yes))
  
  ## Recode selected categorical variables
  df_full <- df_full %>%
    mutate(
      RIAGENDR_chr = to_character(RIAGENDR),
      RIDEXPRG_chr = to_character(RIDEXPRG),
      MCQ160L_chr  = to_character(MCQ160L),
      DIQ010_chr   = to_character(DIQ010),
      BPQ020_chr   = to_character(BPQ020),
      RXQ033_chr   = to_character(RXQ033),
      RIDRETH3_chr = to_character(RIDRETH3)
    ) %>%
    mutate(
      ## Pregnancy status:
      ## men and non-pregnant/uncertain women are coded as "No"
      RIDEXPRG_chr = case_when(
        RIAGENDR_chr == "Male" ~ "No",
        RIAGENDR_chr == "Female" & is.na(RIDEXPRG_chr) ~ "No",
        RIDEXPRG_chr == "The participant was not pregnant at exam" ~ "No",
        RIDEXPRG_chr == "Yes, positive lab pregnancy test or self-reported pregnant at exam" ~ "Yes",
        RIDEXPRG_chr == "Cannot ascertain if the participant is pregnant at exam" ~ "No",
        TRUE ~ RIDEXPRG_chr
      ),
      
      ## Liver condition
      MCQ160L_chr = case_when(
        MCQ160L_chr == "Yes" ~ "Yes",
        MCQ160L_chr == "No" ~ "No",
        MCQ160L_chr %in% c("Refused", "Don't know") ~ NA_character_,
        TRUE ~ NA_character_
      ),
      
      ## Diabetes status
      DIQ010_chr = case_when(
        DIQ010_chr == "Yes" ~ "Yes",
        DIQ010_chr == "No" ~ "No",
        DIQ010_chr == "Borderline" ~ "Borderline",
        DIQ010_chr %in% c("Refused", "Don't know") ~ NA_character_,
        TRUE ~ NA_character_
      ),
      
      ## High blood pressure
      BPQ020_chr = case_when(
        BPQ020_chr == "Yes" ~ "Yes",
        BPQ020_chr == "No" ~ "No",
        BPQ020_chr %in% c("Refused", "Don't know") ~ NA_character_,
        TRUE ~ NA_character_
      ),
      
      ## Prescription medication use
      RXQ033_chr = case_when(
        RXQ033_chr == "Yes" ~ "Yes",
        RXQ033_chr == "No" ~ "No",
        RXQ033_chr %in% c("Refused", "Don't know") ~ NA_character_,
        TRUE ~ NA_character_
      )
    )
  
  ## Exclude pregnant participants
  df_processed <- df_full %>%
    filter(RIDEXPRG_chr != "Yes")
  
  ## Select final variables
  sl_data <- df_processed %>%
    select(
      LBXSAL, LBXSTP, LBXSCR, LBXSUA, LBXSTR, LBXSCH, LBXSCA, LBXSPH,
      RIAGENDR, RIDAGEYR, BMXBMI,
      MCQ160L_chr, DIQ010_chr, LBXGH, BPQ020_chr, RXQ033_chr,
      BMXWAIST, BPXOSY1, RIDRETH3_chr
    ) %>%
    drop_na()
  
  ## Construct final analysis data set
  ## outcome is modelled on the log scale
  dataset <- data.frame(
    y_raw = sl_data$LBXSCR,
    y   = log(sl_data$LBXSCR),
    x1  = sl_data$LBXSAL,
    x2  = sl_data$LBXSTP,
    x3  = sl_data$LBXSUA,
    x4  = sl_data$LBXSTR,
    x5  = sl_data$LBXSCH,
    x6  = sl_data$LBXSCA,
    x7  = sl_data$LBXSPH,
    x8  = sl_data$RIDAGEYR,
    x9  = sl_data$BMXBMI,
    x10 = sl_data$LBXGH,
    x11 = sl_data$BMXWAIST,
    x12 = sl_data$BPXOSY1,
    x13 = factor(as.integer(sl_data$RIAGENDR), levels = c(1, 2), labels = c("Male", "Female")),
    x14 = factor(sl_data$MCQ160L_chr, levels = c("Yes", "No")),
    x15 = factor(sl_data$DIQ010_chr, levels = c("Yes", "No", "Borderline")),
    x16 = factor(sl_data$BPQ020_chr, levels = c("Yes", "No")),
    x17 = factor(sl_data$RXQ033_chr, levels = c("Yes", "No")),
    x18 = factor(sl_data$RIDRETH3_chr)
  )
  
  ## Optional sensitivity analysis
  if (remove_outliers){
    dataset_clean <- dataset[dataset$y_raw <= 1.5, c("y_raw", "y", paste0("x", 1:18))]
    cat("Original sample size:", nrow(dataset), "\n")
    cat("Cleaned sample size :", nrow(dataset_clean), "\n")
    cat("Number removed      :", sum(dataset$y_raw > 1.5, na.rm = TRUE), "\n")
    dataset <- dataset_clean
  }
  
  ## Predictor names
  all_x_vars <- paste0("x", 1:18)
}

## ============================================================
## 1. Split-CSL: testing set performance
## ============================================================

if (task == "split_test"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  n1 <- floor((n - n3) * 0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               # Training indices
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] # Calibration indices
  idx3 <- split_indices[(n1 + n2 + 1):n]    # Testing indices
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  X_train <- training_set[, all_x_vars, drop = FALSE]
  y_train <- training_set$y
  n_train <- length(y_train)
  
  X_calib <- calibration_set[, all_x_vars, drop = FALSE]
  y_calib <- calibration_set$y
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  ## Objects for storing final results
  L_final <- rep(NA, n_test)
  U_final <- rep(NA, n_test)
  y_pred_plot <- rep(NA_real_, n_test)
  
  ## Record indices where WMV yields multiple disjoint regions
  multi_interval_idx <- integer(0)
  multi_interval_count <- 0
  
  ## ------------------------------------------------------------
  ## Super Learner weight estimation via V-fold CV
  ## ------------------------------------------------------------
  fold_id <- sample(rep(1:V, length.out = n_train))
  folds_list <- lapply(1:V, function(v) which(fold_id == v))
  
  ## Cross-validated predictions for the first five learners
  Z_base <- matrix(NA, nrow = n_train, ncol = 5)
  colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    X_tr <- X_train[idx_tr, , drop = FALSE]
    y_tr <- y_train[idx_tr]
    X_te <- X_train[idx_te, , drop = FALSE]
    
    for (k in 1:5) {
      fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
      Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
    }
  }
  
  ## Cross-validated predictions for GAMLSS
  Z_gamlss <- rep(NA, n_train)
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    data_fold_train <- data.frame(
      X_train[idx_tr, , drop = FALSE],
      y = y_train[idx_tr]
    )
    
    data_fold_test <- X_train[idx_te, , drop = FALSE]
    
    fit_g <- gamlss(
      formula        = y ~ .,
      sigma.formula  = ~ .,
      data           = data_fold_train,
      family         = NO(),
      trace          = TRUE
    )
    
    converged <- fit_g$converged
    if (!converged) warning("GAMLSS did not converge in fold ")
    
    Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
  }
  
  ## Combine all cross-validated predictions
  Z_all <- cbind(Z_base, Z_gamlss)
  
  ## Estimate Super Learner weights by non-negative least squares
  w_hat <- nnls(Z_all, y_train)$x
  w_hat <- w_hat / sum(w_hat)
  
  print(w_hat)
  
  
  ## Active learners: positive weight
  ## Dominant learner: weight greater than 0.5
  active_idx <- which(w_hat > 0)
  dominant_idx <- which(w_hat > 0.5)
  
  ## ------------------------------------------------------------
  ## Split-CSL performance on the testing set
  ## ------------------------------------------------------------
  if (length(dominant_idx) == 1){
    
    ## Case 1: a dominant learner exists
    k <- dominant_idx
    cat("\nDominant learner detected, k =", k, " weight =", w_hat[k], "\n")
    
    if (k %in% 1:5){
      
      ## Base learners 1--5:
      ## use absolute residuals as non-conformity scores
      fit_k <- fit_base_manual(k, X_train, y_train)
      yhat_cal <- pred_base_manual(k, fit_k, X_calib)
      q_k <- conformal_threshold(abs(y_calib - yhat_cal), alpha)
      
      for (i in 1:n_test) {
        newX_i <- X_test[i, , drop = FALSE]
        yhat_i <- pred_base_manual(k, fit_k, newX_i)
        
        y_pred_plot[i] <- yhat_i
        L_final[i] <- yhat_i - q_k
        U_final[i] <- yhat_i + q_k
      }
    } else {
      
      ## GAMLSS learner:
      ## use absolute quantile residuals as non-conformity scores
      data_train_gamlss <- data.frame(X_train, y = y_train)
      
      fit_g <- gamlss(
        formula       = y ~ .,
        sigma.formula = ~ .,
        data          = data_train_gamlss,
        family        = NO(),
        trace         = TRUE
      )
      
      print(paste("GAMLSS converged:", fit_g$converged))
      
      mu_cal <- predict(fit_g, newdata = X_calib, what = "mu", type = "response")
      sg_cal <- predict(fit_g, newdata = X_calib, what = "sigma", type = "response")
      
      F_cal <- pNO(y_calib, mu = mu_cal, sigma = sg_cal)
      qres_cal <- qnorm(F_cal)
      
      q_gamlss <- conformal_threshold(abs(qres_cal), alpha)
      
      p_lower <- pnorm(-q_gamlss)
      p_upper <- pnorm(q_gamlss)
      
      for (i in 1:n_test) {
        newX_i <- X_test[i, , drop = FALSE]
        
        mu_i <- predict(fit_g, newdata = newX_i, what = "mu", type = "response")
        sg_i <- predict(fit_g, newdata = newX_i, what = "sigma", type = "response")
        
        y_pred_plot[i] <- mu_i
        L_final[i] <- qNO(p_lower, mu = mu_i, sigma = sg_i)
        U_final[i] <- qNO(p_upper, mu = mu_i, sigma = sg_i)
      }
    }
  } else{
    
    ## Case 2: no dominant learner
    ## construct learner-specific split conformal intervals and combine by WMV
    cat("\nNo dominant learner. Construct split CP intervals for active learners...\n")
    cat("Active learners:", active_idx, "\n")
    
    intervals_k <- matrix(NA, nrow = 2, ncol = length(SL.library))
    base_intervals <- list()
    
    for (k in active_idx){
      
      if (k %in% 1:5) {
        
        fit_k <- fit_base_manual(k, X_train, y_train)
        yhat_cal <- pred_base_manual(k, fit_k, X_calib)
        q_k <- conformal_threshold(abs(y_calib - yhat_cal), alpha)
        
        base_intervals[[k]] <- list(fit = fit_k, q = q_k)
        
      } else {
        
        data_train_gamlss <- data.frame(X_train, y = y_train)
        
        fit_g <- gamlss(
          formula       = y ~ .,
          sigma.formula = ~ .,
          data          = data_train_gamlss,
          family        = NO(),
          trace         = TRUE
        )
        
        print(paste("GAMLSS converged:", fit_g$converged))
        
        mu_cal <- predict(fit_g, newdata = X_calib, what = "mu", type = "response")
        sg_cal <- predict(fit_g, newdata = X_calib, what = "sigma", type = "response")
        
        F_cal <- pNO(y_calib, mu = mu_cal, sigma = sg_cal)
        qres_cal <- qnorm(F_cal)
        
        q_gamlss <- conformal_threshold(abs(qres_cal), alpha)
        
        base_intervals[[k]] <- list(fit = fit_g, q = q_gamlss)
      }
    }
    
    for (i in 1:n_test){
      
      print(i)
      
      newX_i <- X_test[i, , drop = FALSE]
      pred_i_weighted <- 0
      
      for (k in active_idx){
        
        if (k %in% 1:5) {
          
          fit_k <- base_intervals[[k]]$fit
          q_k <- base_intervals[[k]]$q
          
          pred_i <- pred_base_manual(k, fit_k, newX_i)
          pred_i_weighted <- pred_i_weighted + w_hat[k] * pred_i
          
          intervals_k[1, k] <- pred_i - q_k
          intervals_k[2, k] <- pred_i + q_k
          
        } else{
          
          fit_g <- base_intervals[[k]]$fit
          q_gamlss <- base_intervals[[k]]$q
          
          mu_i <- predict(fit_g, newdata = newX_i, what = "mu", type = "response")
          sg_i <- predict(fit_g, newdata = newX_i, what = "sigma", type = "response")
          
          pred_i_weighted <- pred_i_weighted + w_hat[k] * mu_i
          
          p_lower <- pnorm(-q_gamlss)
          p_upper <- pnorm(q_gamlss)
          
          intervals_k[1, k] <- qNO(p_lower, mu = mu_i, sigma = sg_i)
          intervals_k[2, k] <- qNO(p_upper, mu = mu_i, sigma = sg_i)
        }
      }
      
      y_pred_plot[i] <- pred_i_weighted
      
      ## Combine learner-specific intervals by weighted majority vote
      endpoints <- sort(unique(c(intervals_k[1, active_idx], intervals_k[2, active_idx])))
      
      range_extension <- 0.1 * (max(endpoints) - min(endpoints))
      endpoints <- c(min(endpoints) - range_extension,
                     endpoints,
                     max(endpoints) + range_extension)
      
      test_points <- seq(min(endpoints), max(endpoints), by = 0.0001)
      vote_scores <- numeric(length(test_points))
      
      for (j in seq_along(test_points)) {
        y_grid <- test_points[j]
        in_interval <- numeric(length(SL.library))
        
        for (k in active_idx) {
          if (y_grid >= intervals_k[1, k] && y_grid <= intervals_k[2, k]) {
            in_interval[k] <- w_hat[k]
          }
        }
        vote_scores[j] <- sum(in_interval)
      }
      
      above_threshold <- vote_scores > 0.5
      
      if (any(above_threshold)) {
        
        regions <- rle(above_threshold)
        
        ## Record cases where WMV produces multiple disjoint accepted regions
        n_regions <- sum(regions$values)
        if (n_regions > 1) {
          multi_interval_idx <- c(multi_interval_idx, i)
          multi_interval_count <- multi_interval_count + 1
        }
        
        ## Retain the accepted region
        ## needs further implementation if multiple accepted regions occur
        start_idx <- 1
        best_region <- NULL
        max_width <- -Inf
        
        for (u in seq_along(regions$values)) {
          if (regions$values[u]) {
            region_start <- start_idx
            region_end <- start_idx + regions$lengths[u] - 1
            region_width <- test_points[region_end] - test_points[region_start]
            
            if (region_width > max_width) {
              max_width <- region_width
              best_region <- list(start = region_start, end = region_end)
            }
          }
          start_idx <- start_idx + regions$lengths[u]
        }
        
        L_final[i] <- test_points[best_region$start]
        U_final[i] <- test_points[best_region$end]
        
      } else {
        L_final[i] <- NA
        U_final[i] <- NA
      }
    }
  }
  
  ## ------------------------------------------------------------
  ## Back-transform intervals and predictions to the original scale
  ## ------------------------------------------------------------
  y_pred_plot_raw <- exp(y_pred_plot)
  L_final_raw <- exp(L_final)
  U_final_raw <- exp(U_final)
  
  ## Empirical coverage and mean interval width on the test set
  cover_test <- (y_test_raw >= L_final_raw) & (y_test_raw <= U_final_raw)
  width_test <- U_final_raw - L_final_raw
  
  cat("\n--- APPLICATION (Split CSL / WMV) ---\n")
  cat("Test size:", n_test, "\n")
  cat("Coverage:", round(mean(cover_test, na.rm = TRUE), 3), "\n")
  cat("Mean width:", round(mean(width_test, na.rm = TRUE), 4), "\n")
  
  cat("\nTest points with MORE THAN ONE prediction interval after WMV combination:\n")
  print(multi_interval_idx)
  cat("Total count:", multi_interval_count, "\n")
  
  ## ------------------------------------------------------------
  ## Ordered test-set interval plot
  ## ------------------------------------------------------------
  plot_test_df <- data.frame(
    id     = seq_len(n_test),
    y_true = y_test_raw,
    y_pred = y_pred_plot_raw,
    L      = L_final_raw,
    U      = U_final_raw
  ) %>%
    filter(!is.na(y_true), !is.na(y_pred), !is.na(L), !is.na(U)) %>%
    arrange(y_true) %>%
    mutate(order_id = row_number()) %>%
    mutate(
      width = U - L,
      mid   = (L + U) / 2
    )
  
  print(plot_test_df)
  
  p_all_test <- ggplot(plot_test_df, aes(x = order_id)) +
    geom_linerange(
      aes(ymin = L, ymax = U),
      color = "blue",
      alpha = 0.35,
      linewidth = 0.3
    ) +
    geom_point(
      aes(y = y_pred, shape = "Point prediction", color = "Point prediction"),
      size = 1.4,
      stroke = 0.7
    ) +
    geom_point(
      aes(y = y_true, shape = "True value", color = "True value"),
      size = 1.4,
      alpha = 0.85
    ) +
    scale_shape_manual(
      values = c("Point prediction" = 4, "True value" = 16)
    ) +
    scale_color_manual(
      values = c("Point prediction" = "red", "True value" = "darkturquoise")
    ) +
    labs(
      x = "Ordered Testing Point",
      y = "Serum creatinine (LBXSCR)",
      shape = NULL,
      color = NULL
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom"
    )
  
  print(p_all_test)
}

## ============================================================
## 2. Full-CSL: testing set performance
## ============================================================

if (task == "full_test"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  n1 <- floor((n - n3) *0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               # Training indices
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] # Calibration indices
  idx3 <- split_indices[(n1 + n2 + 1):n]    # Testing indices
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  ## For full conformal, training and calibration are combined
  data_full <- rbind(training_set, calibration_set)
  
  X_train <- data_full[, all_x_vars, drop = FALSE]
  y_train <- data_full$y
  n_train <- length(y_train)
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  ## Objects for storing final results
  L_final <- rep(NA, n_test)
  U_final <- rep(NA, n_test)
  y_pred_plot <- rep(NA_real_, n_test)
  
  ## Record indices where WMV yields multiple disjoint regions
  multi_interval_idx <- integer(0)
  multi_interval_count <- 0
  
  ## ------------------------------------------------------------
  ## Super Learner weight estimation via V-fold CV
  ## ------------------------------------------------------------
  fold_id <- sample(rep(1:V, length.out = n_train))
  folds_list <- lapply(1:V, function(v) which(fold_id == v))
  
  ## Cross-validated predictions for the first five learners
  Z_base <- matrix(NA, nrow = n_train, ncol = 5)
  colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    X_tr <- X_train[idx_tr, , drop = FALSE]
    y_tr <- y_train[idx_tr]
    X_te <- X_train[idx_te, , drop = FALSE]
    
    for (k in 1:5) {
      fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
      Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
    }
  }
  
  ## Cross-validated predictions for GAMLSS
  Z_gamlss <- rep(NA, n_train)
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    data_fold_train <- data.frame(
      X_train[idx_tr, , drop = FALSE],
      y = y_train[idx_tr]
    )
    
    data_fold_test <- X_train[idx_te, , drop = FALSE]
    
    fit_g <- gamlss(
      formula        = y ~ .,
      sigma.formula  = ~ .,
      data           = data_fold_train,
      family         = NO(),
      trace          = FALSE
    )
    
    Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
  }
  
  ## Combine all cross-validated predictions
  Z_all <- cbind(Z_base, Z_gamlss)
  
  ## Estimate Super Learner weights by non-negative least squares
  w_hat <- nnls(Z_all, y_train)$x
  w_hat <- w_hat / sum(w_hat)
  
  print(w_hat)
  
  
  colnames(Z_all) <- c("lm", "gam", "nnet", "rf", "lasso", "gamlss")
  
  ## Correlation matrix of cross-validated predictions
  cor_mat <- cor(Z_all, method = "pearson", use = "complete.obs")
  print(round(cor_mat, 4))
  
  ## Cross-validated RMSE on the original response scale
  y_train_raw <- data_full$y_raw
  
  cv_rmse <- apply(Z_all, 2, function(pred) {
    sqrt(mean((y_train_raw - exp(pred))^2))
  })
  
  print(cv_rmse)
  
  ## ------------------------------------------------------------
  ## Fit all learners on the full training data
  ## ------------------------------------------------------------
  fits_full <- vector("list", 6)
  
  for (k in 1:5) {
    fits_full[[k]] <- fit_base_manual(k, X_train, y_train)
  }
  
  data_train_gamlss <- data.frame(X_train, y = y_train)
  fit_gamlss_full <- gamlss(
    formula       = y ~ .,
    sigma.formula = ~ .,
    data          = data_train_gamlss,
    family        = NO(),
    trace         = TRUE
  )
  fits_full[[6]] <- fit_gamlss_full
  
  ## Test-set predictions from all learners
  pred_mat_test <- matrix(NA, nrow = nrow(X_test), ncol = 6)
  colnames(pred_mat_test) <- c("lm", "gam", "nnet", "rf", "lasso", "gamlss")
  
  for (k in 1:5) {
    pred_mat_test[, k] <- pred_base_manual(k, fits_full[[k]], X_test)
  }
  
  pred_mat_test[, 6] <- predict(fits_full[[6]], newdata = X_test, what = "mu", type = "response")
  
  ## ------------------------------------------------------------
  ## Compare two point predictors:
  ## (i) weighted-average SL predictor
  ## (ii) predictor from the maximum-weight learner
  ## ------------------------------------------------------------
  pred_sl <- as.numeric(pred_mat_test %*% w_hat)
  
  k_max <- which.max(w_hat)
  pred_max <- pred_mat_test[, k_max]
  
  pred_sl_raw  <- exp(pred_sl)
  pred_max_raw <- exp(pred_max)
  
  diff_vec <- pred_sl_raw - pred_max_raw
  
  cat("Mean absolute difference:", mean(abs(diff_vec)), "\n")
  cat("RMSE between predictions:", sqrt(mean(diff_vec^2)), "\n")
  cat("Maximum absolute difference:", max(abs(diff_vec)), "\n")
  cat("Correlation:", cor(pred_sl_raw, pred_max_raw), "\n")
  
  rmse_sl  <- sqrt(mean((y_test_raw - pred_sl_raw)^2))
  rmse_max <- sqrt(mean((y_test_raw - pred_max_raw)^2))
  
  cat("Test RMSE of SL weighted average:", rmse_sl, "\n")
  cat("Test RMSE of max-weight learner:", rmse_max, "\n")
  
  ## Active learners: positive weight
  ## Dominant learner: weight greater than 0.5
  active_idx   <- which(w_hat > 0)
  dominant_idx <- which(w_hat > 0.5)
  
  ## ------------------------------------------------------------
  ## Full-CSL performance on the testing set
  ## ------------------------------------------------------------
  for (i in 1:n_test){
    
    print(i)
    
    newX_i <- X_test[i, , drop = FALSE]
    
    ## Candidate search range on log scale
    range_extension <- 3 * sd(y_train)
    
    ## Case 1: a dominant learner exists
    if (length(dominant_idx) == 1){
      
      k <- dominant_idx
      
      ## Base learners 1--5
      if (k %in% 1:5){
        
        fit0  <- fit_base_manual(k, X_train, y_train)
        pred0 <- pred_base_manual(k, fit0, newX_i)
        y_pred_plot[i] <- pred0
        
        y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
        y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
        y_grid <- seq(y_min, y_max, by = 1e-4)
        
        ## Full conformal acceptance rule for learner k
        f_ind <- function(y_candidate) {
          X_aug <- rbind(X_train, newX_i)
          y_aug <- c(y_train, y_candidate)
          fit_aug  <- fit_base_manual(k, X_aug, y_aug)
          yhat_aug <- pred_base_manual(k, fit_aug, X_aug)
          s_aug <- abs(y_aug - yhat_aug)
          q <- conformal_threshold_full(s_aug[1:n_train], alpha)
          s_new <- s_aug[length(s_aug)]
          (s_new <= q)
        }
        
        intv <- find_true_interval(f = f_ind, grid = y_grid)
        L_final[i] <- intv[1]
        U_final[i] <- intv[2]
        
      } else {
        
        ## GAMLSS learner:
        ## use absolute quantile residuals as non-conformity scores
        fit0 <- gamlss(
          formula       = y ~ .,
          sigma.formula = ~ .,
          data          = data.frame(X_train, y = y_train),
          family        = NO(),
          trace         = FALSE
        )
        pred0 <- as.numeric(predict(fit0, newdata = newX_i, what = "mu", type = "response"))
        y_pred_plot[i] <- pred0
        
        y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
        y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
        y_grid <- seq(y_min, y_max, by = 1e-4)
        
        f_ind <- function(y_candidate) {
          X_aug <- rbind(X_train, newX_i)
          y_aug <- c(y_train, y_candidate)
          fit_aug <- gamlss(
            formula       = y ~ .,
            sigma.formula = ~ .,
            data          = data.frame(X_aug, y = y_aug),
            family        = NO(),
            trace         = FALSE
          )
          mu_hat <- fitted(fit_aug, what = "mu")
          sg_hat <- fitted(fit_aug, what = "sigma")
          F_all <- pNO(y_aug, mu = mu_hat, sigma = sg_hat)
          qres  <- qnorm(F_all)
          s_all <- abs(qres)
          q <- conformal_threshold_full(s_all[1:n_train], alpha)
          s_new <- s_all[length(s_all)]
          (s_new <= q)
        }
        
        intv <- find_true_interval(f = f_ind, grid = y_grid)
        L_final[i] <- intv[1]
        U_final[i] <- intv[2]
      }
    } else{
      
      ## Case 2: no dominant learner
      ## construct learner-specific full conformal intervals and combine by WMV
      pred_i_weighted <- 0
      intervals_k <- vector("list", length(SL.library))
      
      for (k in active_idx){
        
        if (k %in% 1:5){
          
          fit0  <- fit_base_manual(k, X_train, y_train)
          pred0 <- pred_base_manual(k, fit0, newX_i)
          pred_i_weighted <- pred_i_weighted + w_hat[k] * pred0
          
          y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
          y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
          y_grid <- seq(y_min, y_max, by = 1e-4)
          
          f_ind <- function(y_candidate) {
            X_aug <- rbind(X_train, newX_i)
            y_aug <- c(y_train, y_candidate)
            fit_aug  <- fit_base_manual(k, X_aug, y_aug)
            yhat_aug <- pred_base_manual(k, fit_aug, X_aug)
            s_aug <- abs(y_aug - yhat_aug)
            q <- conformal_threshold_full(s_aug[1:n_train], alpha)
            s_new <- s_aug[length(s_aug)]
            (s_new <= q)
          }
          
          intervals_k[[k]] <- find_true_interval(f = f_ind, grid = y_grid)
        } else {
          
          fit0 <- gamlss(
            formula       = y ~ .,
            sigma.formula = ~ .,
            data          = data.frame(X_train, y = y_train),
            family        = NO(),
            trace         = FALSE
          )
          
          pred0 <- as.numeric(predict(fit0, newdata = newX_i, what = "mu", type = "response"))
          pred_i_weighted <- pred_i_weighted + w_hat[k] * pred0
          
          y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
          y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
          y_grid <- seq(y_min, y_max, by = 1e-4)
          
          f_ind <- function(y_candidate) {
            X_aug <- rbind(X_train, newX_i)
            y_aug <- c(y_train, y_candidate)
            fit_aug <- gamlss(
              formula       = y ~ .,
              sigma.formula = ~ .,
              data          = data.frame(X_aug, y = y_aug),
              family        = NO(),
              trace         = FALSE
            )
            mu_hat <- fitted(fit_aug, what = "mu")
            sg_hat <- fitted(fit_aug, what = "sigma")
            F_all <- pNO(y_aug, mu = mu_hat, sigma = sg_hat)
            qres  <- qnorm(F_all)
            s_all <- abs(qres)
            q <- conformal_threshold_full(s_all[1:n_train], alpha)
            s_new <- s_all[length(s_all)]
            (s_new <= q)
          }
          
          intervals_k[[k]] <- find_true_interval(f = f_ind, grid = y_grid)
        }
      }
      
      y_pred_plot[i] <- pred_i_weighted
      
      ## Combine learner-specific intervals by weighted majority vote
      endpoints <- c()
      for (k in active_idx) endpoints <- c(endpoints, intervals_k[[k]])
      endpoints <- sort(unique(endpoints))
      
      range_ext2 <- 0.1 * (max(endpoints) - min(endpoints))
      endpoints <- c(min(endpoints) - range_ext2, endpoints, max(endpoints) + range_ext2)
      
      test_points <- seq(min(endpoints), max(endpoints), by = 0.0001)
      vote_scores <- numeric(length(test_points))
      
      for (k in active_idx) {
        intv <- intervals_k[[k]]
        in_interval <- (test_points >= intv[1] & test_points <= intv[2])
        vote_scores <- vote_scores + in_interval * w_hat[k]
      }
      
      above_threshold <- vote_scores > 0.5
      
      if (any(above_threshold)) {
        
        regions <- rle(above_threshold)
        
        ## Record cases where WMV produces multiple disjoint accepted regions
        n_regions <- sum(regions$values)
        if (n_regions > 1) {
          multi_interval_idx <- c(multi_interval_idx, i)
          multi_interval_count <- multi_interval_count + 1
        }
        
        ## Retain the accepted region
        ## needs further implementation if multiple accepted regions occur
        start_idx <- 1
        best_region <- NULL
        max_width <- -Inf
        
        for (j in seq_along(regions$values)) {
          if (regions$values[j]) {
            region_start <- start_idx
            region_end <- start_idx + regions$lengths[j] - 1
            region_width <- test_points[region_end] - test_points[region_start]
            if (region_width > max_width) {
              max_width <- region_width
              best_region <- list(start = region_start, end = region_end)
            }
          }
          start_idx <- start_idx + regions$lengths[j]
        }
        
        L_final[i] <- test_points[best_region$start]
        U_final[i] <- test_points[best_region$end]
        
      } else {
        L_final[i] <- NA
        U_final[i] <- NA
      }
    }
  }
  
  ## ------------------------------------------------------------
  ## Back-transform intervals and predictions to the original scale
  ## ------------------------------------------------------------
  y_pred_plot_raw <- exp(y_pred_plot)
  L_final_raw <- exp(L_final)
  U_final_raw <- exp(U_final)
  
  ## Empirical coverage and mean interval width on the test set
  cover_test <- (y_test_raw >= L_final_raw) & (y_test_raw <= U_final_raw)
  width_test <- U_final_raw - L_final_raw
  
  cat("\n--- APPLICATION (FULL CP WMV) ---\n")
  cat("Test size:", n_test, "\n")
  cat("Coverage:", round(mean(cover_test, na.rm = TRUE), 3), "\n")
  cat("Mean width:", round(mean(width_test, na.rm = TRUE), 4), "\n")
  
  cat("\nTest points with MORE THAN ONE prediction interval after WMV combination:\n")
  print(multi_interval_idx)
  cat("Total count:", multi_interval_count, "\n")
  
  ## ------------------------------------------------------------
  ## Ordered test-set interval plot
  ## ------------------------------------------------------------
  plot_test_df <- data.frame(
    id     = seq_len(n_test),
    y_true = y_test_raw,
    y_pred = y_pred_plot_raw,
    L      = L_final_raw,
    U      = U_final_raw
  ) %>%
    filter(!is.na(y_true), !is.na(y_pred), !is.na(L), !is.na(U)) %>%
    arrange(y_true) %>%
    mutate(order_id = row_number()) %>%
    mutate(
      width = U - L,
      mid   = (L + U) / 2
    )
  
  print(plot_test_df)
  
  p_all_test <- ggplot(plot_test_df, aes(x = order_id)) +
    geom_linerange(
      aes(ymin = L, ymax = U),
      color = "blue",
      alpha = 0.35,
      linewidth = 0.3
    ) +
    geom_point(
      aes(y = y_pred, shape = "Point prediction", color = "Point prediction"),
      size = 1.4,
      stroke = 0.7
    ) +
    geom_point(
      aes(y = y_true, shape = "True value", color = "True value"),
      size = 1.4,
      alpha = 0.85
    ) +
    scale_shape_manual(
      values = c("Point prediction" = 4, "True value" = 16)
    ) +
    scale_color_manual(
      values = c("Point prediction" = "red", "True value" = "darkturquoise")
    ) +
    labs(
      x = "Ordered Testing Point",
      y = "Serum creatinine (LBXSCR)",
      shape = NULL,
      color = NULL
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "bottom"
    )
  
  print(p_all_test)
}

## ============================================================
## 3. Split-CSL: continuous covariate-specific analysis
## ============================================================

if (task == "split_continuous"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  
  n1 <- floor((n - n3) * 0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               # Training indices
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] # Calibration indices
  idx3 <- split_indices[(n1 + n2 + 1):n]    # Testing indices
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  X_train <- training_set[, all_x_vars, drop = FALSE]
  y_train <- training_set$y
  n_train <- length(y_train)
  
  X_calib <- calibration_set[, all_x_vars, drop = FALSE]
  y_calib <- calibration_set$y
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  L_final <- rep(NA, n_test)
  U_final <- rep(NA, n_test)
  
  multi_interval_idx <- integer(0)
  multi_interval_count <- 0
  
  ## ------------------------------------------------------------
  ## Super Learner weight estimation via V-fold CV
  ## ------------------------------------------------------------
  fold_id <- sample(rep(1:V, length.out = n_train))
  folds_list <- lapply(1:V, function(v) which(fold_id == v))
  
  ## Cross-validated predictions for the first five learners
  Z_base <- matrix(NA, nrow = n_train, ncol = 5)
  colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    X_tr <- X_train[idx_tr, , drop = FALSE]
    y_tr <- y_train[idx_tr]
    X_te <- X_train[idx_te, , drop = FALSE]
    
    for (k in 1:5) {
      fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
      Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
    }
  }
  
  ## Cross-validated predictions for GAMLSS
  Z_gamlss <- rep(NA, n_train)
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    data_fold_train <- data.frame(
      X_train[idx_tr, , drop = FALSE],
      y = y_train[idx_tr]
    )
    
    data_fold_test <- X_train[idx_te, , drop = FALSE]
    
    fit_g <- gamlss(
      formula        = y ~ .,
      sigma.formula  = ~ .,
      data           = data_fold_train,
      family         = NO(),
      trace          = TRUE
    )
    
    converged <- fit_g$converged
    if (!converged) warning("GAMLSS did not converge in fold ", v)
    
    Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
  }
  
  ## Combine all cross-validated predictions
  Z_all <- cbind(Z_base, Z_gamlss)
  
  ## Estimate Super Learner weights by non-negative least squares
  w_hat <- nnls(Z_all, y_train)$x
  w_hat <- w_hat / sum(w_hat)
  
  print(w_hat)
  
  ## Active learners: positive weight
  ## Dominant learner: weight greater than 0.5
  active_idx   <- which(w_hat > 0)
  dominant_idx <- which(w_hat > 0.5)
  
  
  ## ------------------------------------------------------------
  ## Fitted models/algorithms together with threshold for active learners
  ## ------------------------------------------------------------
  base_intervals <- list()
  
  for (k in active_idx) {
    
    if (k %in% 1:5) {
      
      ## Base learners 1--5:
      ## use absolute residuals as non-conformity scores
      fit_k <- fit_base_manual(k, X_train, y_train)
      yhat_cal <- pred_base_manual(k, fit_k, X_calib)
      q_k <- conformal_threshold(abs(y_calib - yhat_cal), alpha)
      
      base_intervals[[k]] <- list(
        fit = fit_k,
        q = q_k
      )
      
    } else {
      
      ## GAMLSS learner:
      ## use absolute quantile residuals as non-conformity scores
      data_train_gamlss <- data.frame(X_train, y = y_train)
      
      fit_g <- gamlss(
        formula       = y ~ .,
        sigma.formula = ~ .,
        data          = data_train_gamlss,
        family        = NO(),
        trace         = TRUE
      )
      
      mu_cal <- predict(fit_g, newdata = X_calib, what = "mu", type = "response")
      sg_cal <- predict(fit_g, newdata = X_calib, what = "sigma", type = "response")
      
      F_cal <- pNO(y_calib, mu = mu_cal, sigma = sg_cal)
      qres_cal <- qnorm(F_cal)
      q_gamlss <- conformal_threshold(abs(qres_cal), alpha)
      
      base_intervals[[k]] <- list(
        fit = fit_g,
        q = q_gamlss
      )
    }
  }
  
  
  ## ------------------------------------------------------------
  ## Continuous covariate-specific Split-CSL curves under representative profiles
  ## ------------------------------------------------------------
  
  ## Short labels used in the facet plot
  short_var_labels <- c(
    x1  = "LBXSAL",
    x2  = "LBXSTP",
    x3  = "LBXSUA",
    x4  = "LBXSTR",
    x5  = "LBXSCH",
    x6  = "LBXSCA",
    x7  = "LBXSPH",
    x8  = "RIDAGEYR",
    x9  = "BMXBMI",
    x10 = "LBXGH",
    x11 = "BMXWAIST",
    x12 = "BPXOSY1"
  )
  
  ## Order of panels in the final plot
  var_order   <- c("x8", "x9", "x11", "x12", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x10")
  label_order <- short_var_labels[var_order]
  
  ## Continuous covariates to be varied
  vars_main <- paste0("x", c(1:12))
  X_all     <- dataset[, paste0("x", 1:12)]
  
  ## ------------------------------------------------------------
  ## Function to compute one split-CSL curve
  ## for one varying covariate
  ## ------------------------------------------------------------
  compute_split_curve <- function(v, x_ref, X_all, base_intervals, active_idx, w_hat,
                                  dominant_idx, n_grid = 30) {
    
    grid_vals <- seq(
      quantile(as.numeric(X_all[[v]]), 0.05, na.rm = TRUE),
      quantile(as.numeric(X_all[[v]]), 0.95, na.rm = TRUE),
      length.out = n_grid
    )
    
    ## Age is rounded to integers
    if (v == "x8") {
      grid_vals <- unique(round(grid_vals))
    }
    
    out <- data.frame(
      value = grid_vals,
      pred  = NA_real_,
      L     = NA_real_,
      U     = NA_real_
    )
    
    for (t in seq_along(grid_vals)) {
      
      newX <- x_ref
      newX[[v]] <- grid_vals[t]
      
      ## -------------------------
      ## Case 1: a dominant learner exists
      ## -------------------------
      if (length(dominant_idx) == 1) {
        
        k_dom <- dominant_idx
        
        if (k_dom %in% 1:5) {
          fit_dom <- base_intervals[[k_dom]]$fit
          q_dom   <- base_intervals[[k_dom]]$q
          
          pred_dom <- pred_base_manual(k_dom, fit_dom, newX)
          
          out$pred[t] <- pred_dom
          out$L[t] <- pred_dom - q_dom
          out$U[t] <- pred_dom + q_dom
          
        } else {
          fit_dom <- base_intervals[[k_dom]]$fit
          q_dom   <- base_intervals[[k_dom]]$q
          
          mu_new <- predict(fit_dom, newdata = newX, what = "mu", type = "response")
          sg_new <- predict(fit_dom, newdata = newX, what = "sigma", type = "response")
          
          p_lower <- pnorm(-q_dom)
          p_upper <- pnorm(q_dom)
          
          out$pred[t] <- mu_new
          out$L[t] <- qNO(p_lower, mu = mu_new, sigma = sg_new)
          out$U[t] <- qNO(p_upper, mu = mu_new, sigma = sg_new)
        }
        
      } else {
        
        ## -------------------------
        ## Case 2: no dominant learner
        ## Combine learner-specific split conformal intervals by WMV
        ## -------------------------
        intervals_k <- matrix(NA_real_, nrow = 2, ncol = length(SL.library))
        pred_weighted <- 0
        
        for (k in active_idx) {
          
          if (k %in% 1:5) {
            fit_k <- base_intervals[[k]]$fit
            q_k   <- base_intervals[[k]]$q
            
            pred_k <- pred_base_manual(k, fit_k, newX)
            pred_weighted <- pred_weighted + w_hat[k] * pred_k
            
            intervals_k[1, k] <- pred_k - q_k
            intervals_k[2, k] <- pred_k + q_k
            
          } else {
            fit_g <- base_intervals[[k]]$fit
            q_g   <- base_intervals[[k]]$q
            
            mu_k <- predict(fit_g, newdata = newX, what = "mu", type = "response")
            sg_k <- predict(fit_g, newdata = newX, what = "sigma", type = "response")
            
            pred_weighted <- pred_weighted + w_hat[k] * mu_k
            
            p_lower <- pnorm(-q_g)
            p_upper <- pnorm(q_g)
            
            intervals_k[1, k] <- qNO(p_lower, mu = mu_k, sigma = sg_k)
            intervals_k[2, k] <- qNO(p_upper, mu = mu_k, sigma = sg_k)
          }
        }
        
        endpoints <- sort(unique(c(intervals_k[1, active_idx], intervals_k[2, active_idx])))
        range_extension <- 0.1 * (max(endpoints) - min(endpoints))
        endpoints <- c(
          min(endpoints) - range_extension,
          endpoints,
          max(endpoints) + range_extension
        )
        
        test_points <- seq(min(endpoints), max(endpoints), by = 0.0001)
        vote_scores <- numeric(length(test_points))
        
        for (j in seq_along(test_points)) {
          y_grid <- test_points[j]
          in_interval <- numeric(length(SL.library))
          
          for (k in active_idx) {
            if (y_grid >= intervals_k[1, k] && y_grid <= intervals_k[2, k]) {
              in_interval[k] <- w_hat[k]
            }
          }
          vote_scores[j] <- sum(in_interval)
        }
        
        above_threshold <- vote_scores > 0.5
        
        out$pred[t] <- pred_weighted
        
        if (any(above_threshold)) {
          regions <- rle(above_threshold)
          
          start_idx <- 1
          best_region <- NULL
          max_width <- -Inf
          
          for (u in seq_along(regions$values)) {
            if (regions$values[u]) {
              region_start <- start_idx
              region_end   <- start_idx + regions$lengths[u] - 1
              region_width <- test_points[region_end] - test_points[region_start]
              
              if (region_width > max_width) {
                max_width <- region_width
                best_region <- list(start = region_start, end = region_end)
              }
            }
            start_idx <- start_idx + regions$lengths[u]
          }
          
          out$L[t] <- test_points[best_region$start]
          out$U[t] <- test_points[best_region$end]
        }
      }
    }
    
    out
  }
  
  ## ------------------------------------------------------------
  ## Representative observed profiles from test set
  ## ------------------------------------------------------------
  ord        <- order(y_test_raw)
  x_ref_low  <- X_test[ord[round(0.10 * length(y_test))], , drop = FALSE]
  x_ref_mid  <- X_test[ord[round(0.50 * length(y_test))], , drop = FALSE]
  x_ref_high <- X_test[ord[round(0.90 * length(y_test))], , drop = FALSE]
  
  obs_profile_list <- list(
    "Low observed profile"    = x_ref_low,
    "Middle observed profile" = x_ref_mid,
    "High observed profile"   = x_ref_high
  )
  
  ## ------------------------------------------------------------
  ## Construct split-CSL curves for all continuous covariates
  ## under the three representative profiles
  ## ------------------------------------------------------------
  obs_profile_plot_df_all <- bind_rows(
    lapply(vars_main, function(v) {
      bind_rows(lapply(names(obs_profile_list), function(pname) {
        compute_split_curve(
          v = v, x_ref = obs_profile_list[[pname]],
          X_all = X_all, base_intervals = base_intervals,
          active_idx = active_idx, w_hat = w_hat,
          dominant_idx = dominant_idx, n_grid = 30
        ) %>%
          mutate(var = v, label = short_var_labels[v], profile = pname)
      }))
    })
  ) %>%
    mutate(
      pred = exp(pred),
      L = exp(L),
      U = exp(U),
      short_label = factor(short_var_labels[var], levels = label_order),
      profile = factor(profile, levels = c(
        "High observed profile",
        "Middle observed profile",
        "Low observed profile"
      )),
      width = U - L
    )
  
  
  print(obs_profile_plot_df_all)
  
  ## ------------------------------------------------------------
  ## Faceted plot of continuous split-CSL curves
  ## ------------------------------------------------------------
  p_obs_profiles_full_facet_all <- ggplot(obs_profile_plot_df_all, aes(x = value)) +
    geom_ribbon(aes(ymin = L, ymax = U, fill = "Prediction interval"), alpha = 0.32) +
    geom_line(aes(y = L, colour = "Lower/upper bound"), linewidth = 0.9) +
    geom_line(aes(y = U, colour = "Lower/upper bound"), linewidth = 0.9) +
    geom_line(aes(y = pred, colour = "Point prediction"), linewidth = 0.9, linetype = "dashed") +
    facet_grid(profile ~ short_label, scales = "free_x") +
    scale_fill_manual(values   = c("Prediction interval" = "#E8A6A1")) +
    scale_colour_manual(values = c("Lower/upper bound" = "blue", "Point prediction" = "red")) +
    labs(x = NULL, y = "Prediction interval for serum creatinine (LBXSCR)", fill = NULL, colour = NULL) +
    theme_gray(base_size = 12) +
    coord_cartesian(ylim = c(0.3, 1.9)) +
    scale_y_continuous(breaks = c(0.5, 1.0, 1.5)) +
    theme(
      strip.text       = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey90", colour = "grey60", linewidth = 0.6),
      panel.grid.major = element_line(linewidth = 0.45, colour = "grey80"),
      panel.grid.minor = element_line(linewidth = 0.25, colour = "grey88"),
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(colour = "black"),
      panel.spacing    = unit(0.6, "lines"),
      legend.position  = "bottom"
    )
  
  
  print(p_obs_profiles_full_facet_all)
}


## ============================================================
## 4. Full-CSL: continuous covariate-specific analysis
## ============================================================

if (task == "full_continuous"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  
  n1 <- floor((n - n3) *0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               # Training indices
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] # Calibration indices
  idx3 <- split_indices[(n1 + n2 + 1):n]    # Testing indices
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  ## For full conformal, training and calibration are combined
  data_full <- rbind(training_set, calibration_set)
  
  X_train <- data_full[, all_x_vars, drop = FALSE]
  y_train <- data_full$y
  n_train <- length(y_train)
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  ## ------------------------------------------------------------
  ## Super Learner weight estimation via V-fold CV
  ## ------------------------------------------------------------
  fold_id <- sample(rep(1:V, length.out = n_train))
  folds_list <- lapply(1:V, function(v) which(fold_id == v))
  
  ## Cross-validated predictions for the first five learners
  Z_base <- matrix(NA, nrow = n_train, ncol = 5)
  colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    X_tr <- X_train[idx_tr, , drop = FALSE]
    y_tr <- y_train[idx_tr]
    X_te <- X_train[idx_te, , drop = FALSE]
    
    for (k in 1:5) {
      fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
      Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
    }
  }
  
  ## Cross-validated predictions for GAMLSS
  Z_gamlss <- rep(NA, n_train)
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    data_fold_train <- data.frame(
      X_train[idx_tr, , drop = FALSE],
      y = y_train[idx_tr]
    )
    
    data_fold_test <- X_train[idx_te, , drop = FALSE]
    
    fit_g <- gamlss(
      formula        = y ~ .,
      sigma.formula  = ~ .,
      data           = data_fold_train,
      family         = NO(),
      trace          = FALSE
    )
    
    Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
  }
  
  ## Combine all cross-validated predictions
  Z_all <- cbind(Z_base, Z_gamlss)
  
  ## Estimate Super Learner weights by non-negative least squares
  w_hat <- nnls(Z_all, y_train)$x
  w_hat <- w_hat / sum(w_hat)
  
  print(w_hat)
  
  ## Active learners: positive weight
  ## Dominant learner: weight greater than 0.5
  active_idx   <- which(w_hat > 0)
  dominant_idx <- which(w_hat > 0.5)
  
  
  ## ------------------------------------------------------------
  ## Continuous covariate-specific Full-CSL curves under representative profiles
  ## ------------------------------------------------------------
  
  ## Continuous covariates to be varied
  vars_all <- paste0("x", 1:12)
  var_labels <- c(
    x1  = "Albumin (LBXSAL)",
    x2  = "Total Protein (LBXSTP)",
    x3  = "Uric Acid (LBXSUA)",
    x4  = "Triglycerides (LBXSTR)",
    x5  = "Total Cholesterol (LBXSCH)",
    x6  = "Serum Calcium (LBXSCA)",
    x7  = "Serum Phosphorus (LBXSPH)",
    x8  = "Age (RIDAGEYR)",
    x9  = "Body Mass Index (BMXBMI)",
    x10 = "Glycohemoglobin (LBXGH)",
    x11 = "Waist circumference (BMXWAIST)",
    x12 = "Systolic blood pressure (BPXOSY1)"
  )
  
  short_var_labels <- c(
    x1  = "LBXSAL",
    x2  = "LBXSTP",
    x3  = "LBXSUA",
    x4  = "LBXSTR",
    x5  = "LBXSCH",
    x6  = "LBXSCA",
    x7  = "LBXSPH",
    x8  = "RIDAGEYR",
    x9  = "BMXBMI",
    x10 = "LBXGH",
    x11 = "BMXWAIST",
    x12 = "BPXOSY1"
  )
  
  X_all <- dataset[, paste0("x", 1:12), drop = FALSE]
  
  ## ------------------------------------------------------------
  ## Select representative profiles from the test set
  ## based on the 10th, 50th, and 90th percentiles of the response
  ## ------------------------------------------------------------
  
  ord <- order(y_test_raw)
  idx_low  <- ord[round(0.10 * length(y_test_raw))]
  idx_mid  <- ord[round(0.50 * length(y_test_raw))]
  idx_high <- ord[round(0.90 * length(y_test_raw))]
  
  x_ref_low  <- X_test[idx_low,  , drop = FALSE]
  x_ref_mid  <- X_test[idx_mid,  , drop = FALSE]
  x_ref_high <- X_test[idx_high, , drop = FALSE]
  
  obs_profile_list <- list(
    "Low observed profile"    = x_ref_low,
    "Middle observed profile" = x_ref_mid,
    "High observed profile"   = x_ref_high
  )
  
  print(c(low = idx_low, mid = idx_mid, high = idx_high))
  print(y_test_raw[c(idx_low, idx_mid, idx_high)])
  
  ## ------------------------------------------------------------
  ## Fit the active learners once on the full training data
  ## ------------------------------------------------------------
  base_fits_full <- vector("list", length(SL.library))
  
  for (k in active_idx) {
    if (k %in% 1:5) {
      base_fits_full[[k]] <- fit_base_manual(k, X_train, y_train)
    } else {
      base_fits_full[[k]] <- gamlss(
        formula       = y ~ .,
        sigma.formula = ~ .,
        data          = data.frame(X_train, y = y_train),
        family        = NO(),
        trace         = FALSE
      )
    }
  }
  
  ## ------------------------------------------------------------
  ## Compute one covariate-specific full-CSL curve
  ## for one chosen profile
  ## ------------------------------------------------------------
  compute_full_curve_csl <- function(v, x_ref, X_all, X_train, y_train,
                                     base_fits_full, active_idx, dominant_idx,
                                     w_hat, alpha, n_grid = 15) {
    
    n_train_local <- length(y_train)
    
    ## Grid over the empirical 5th to 95th percentile range
    grid_vals <- seq(
      quantile(as.numeric(X_all[[v]]), 0.05, na.rm = TRUE),
      quantile(as.numeric(X_all[[v]]), 0.95, na.rm = TRUE),
      length.out = n_grid
    )
    
    ## Age is rounded to integers
    if (v == "x8") {
      grid_vals <- unique(round(grid_vals))
    }
    
    out <- data.frame(
      value = grid_vals,
      pred  = NA_real_,
      L     = NA_real_,
      U     = NA_real_
    )
    
    range_extension <- 3 * sd(y_train)
    
    for (t in seq_along(grid_vals)) {
      
      print(t)
      
      ## Replace only the selected covariate, keeping the remaining profile fixed
      newX <- x_ref
      newX[[v]] <- grid_vals[t]
      
      ## -----------------------------
      ## Case 1: a dominant learner exists
      ## -----------------------------
      if (length(dominant_idx) == 1) {
        
        k_dom <- dominant_idx
        
        if (k_dom %in% 1:5) {
          fit0 <- base_fits_full[[k_dom]]
          pred0 <- pred_base_manual(k_dom, fit0, newX)
          
          y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
          y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
          y_grid <- seq(y_min, y_max, by = 1e-4)
          
          f_ind <- function(y_candidate) {
            X_aug <- rbind(X_train, newX)
            y_aug <- c(y_train, y_candidate)
            fit_aug  <- fit_base_manual(k_dom, X_aug, y_aug)
            yhat_aug <- pred_base_manual(k_dom, fit_aug, X_aug)
            s_aug <- abs(y_aug - yhat_aug)
            q <- conformal_threshold_full(s_aug[1:n_train_local], alpha)
            s_new <- s_aug[length(s_aug)]
            (s_new <= q)
          }
          
          intv <- find_true_interval(f = f_ind, grid = y_grid)
          
          out$pred[t] <- pred0
          out$L[t] <- intv[1]
          out$U[t] <- intv[2]
          
        } else {
          
          ## GAMLSS case
          fit0 <- base_fits_full[[k_dom]]
          pred0 <- as.numeric(predict(fit0, newdata = newX, what = "mu", type = "response"))
          
          y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
          y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
          y_grid <- seq(y_min, y_max, by = 1e-4)
          
          f_ind <- function(y_candidate) {
            X_aug <- rbind(X_train, newX)
            y_aug <- c(y_train, y_candidate)
            fit_aug <- gamlss(
              formula       = y ~ .,
              sigma.formula = ~ .,
              data          = data.frame(X_aug, y = y_aug),
              family        = NO(),
              trace         = FALSE
            )
            mu_hat <- fitted(fit_aug, what = "mu")
            sg_hat <- fitted(fit_aug, what = "sigma")
            F_all <- pNO(y_aug, mu = mu_hat, sigma = sg_hat)
            qres  <- qnorm(F_all)
            s_all <- abs(qres)
            q <- conformal_threshold_full(s_all[1:n_train_local], alpha)
            s_new <- s_all[length(s_all)]
            (s_new <= q)
          }
          
          intv <- find_true_interval(f = f_ind, grid = y_grid)
          
          out$pred[t] <- pred0
          out$L[t] <- intv[1]
          out$U[t] <- intv[2]
        }
        
      } else {
        
        ## -----------------------------
        ## Case 2: no dominant learner
        ## Combine learner-specific full conformal intervals by WMV
        ## -----------------------------
        intervals_k <- vector("list", length(SL.library))
        pred_weighted <- 0
        
        for (k in active_idx) {
          
          if (k %in% 1:5) {
            fit0 <- base_fits_full[[k]]
            pred0 <- pred_base_manual(k, fit0, newX)
            pred_weighted <- pred_weighted + w_hat[k] * pred0
            
            y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
            y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
            y_grid <- seq(y_min, y_max, by = 1e-4)
            
            f_ind <- function(y_candidate) {
              X_aug <- rbind(X_train, newX)
              y_aug <- c(y_train, y_candidate)
              fit_aug  <- fit_base_manual(k, X_aug, y_aug)
              yhat_aug <- pred_base_manual(k, fit_aug, X_aug)
              s_aug <- abs(y_aug - yhat_aug)
              q <- conformal_threshold_full(s_aug[1:n_train_local], alpha)
              s_new <- s_aug[length(s_aug)]
              (s_new <= q)
            }
            
            intervals_k[[k]] <- find_true_interval(f = f_ind, grid = y_grid)
            
          } else {
            fit0 <- base_fits_full[[k]]
            pred0 <- as.numeric(predict(fit0, newdata = newX, what = "mu", type = "response"))
            pred_weighted <- pred_weighted + w_hat[k] * pred0
            
            y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
            y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
            y_grid <- seq(y_min, y_max, by = 1e-4)
            
            f_ind <- function(y_candidate) {
              X_aug <- rbind(X_train, newX)
              y_aug <- c(y_train, y_candidate)
              fit_aug <- gamlss(
                formula       = y ~ .,
                sigma.formula = ~ .,
                data          = data.frame(X_aug, y = y_aug),
                family        = NO(),
                trace         = FALSE
              )
              mu_hat <- fitted(fit_aug, what = "mu")
              sg_hat <- fitted(fit_aug, what = "sigma")
              F_all <- pNO(y_aug, mu = mu_hat, sigma = sg_hat)
              qres  <- qnorm(F_all)
              s_all <- abs(qres)
              q <- conformal_threshold_full(s_all[1:n_train_local], alpha)
              s_new <- s_all[length(s_all)]
              (s_new <= q)
            }
            
            intervals_k[[k]] <- find_true_interval(f = f_ind, grid = y_grid)
          }
        }
        
        ## Combine learner-specific intervals by weighted majority vote
        endpoints <- c()
        for (k in active_idx) endpoints <- c(endpoints, intervals_k[[k]])
        endpoints <- sort(unique(endpoints))
        
        range_ext2 <- 0.1 * (max(endpoints) - min(endpoints))
        endpoints <- c(min(endpoints) - range_ext2, endpoints, max(endpoints) + range_ext2)
        
        test_points <- seq(min(endpoints), max(endpoints), by = 0.0001)
        vote_scores <- numeric(length(test_points))
        
        for (k in active_idx) {
          intv <- intervals_k[[k]]
          in_interval <- (test_points >= intv[1] & test_points <= intv[2])
          vote_scores <- vote_scores + in_interval * w_hat[k]
        }
        
        above_threshold <- vote_scores > 0.5
        
        out$pred[t] <- pred_weighted
        
        if (any(above_threshold)) {
          regions <- rle(above_threshold)
          
          ## Retain the widest accepted region
          start_idx <- 1
          best_region <- NULL
          max_width <- -Inf
          
          for (j in seq_along(regions$values)) {
            if (regions$values[j]) {
              region_start <- start_idx
              region_end <- start_idx + regions$lengths[j] - 1
              region_width <- test_points[region_end] - test_points[region_start]
              if (region_width > max_width) {
                max_width <- region_width
                best_region <- list(start = region_start, end = region_end)
              }
            }
            start_idx <- start_idx + regions$lengths[j]
          }
          
          out$L[t] <- test_points[best_region$start]
          out$U[t] <- test_points[best_region$end]
        }
      }
    }
    
    out$width <- out$U - out$L
    out
  }
  
  ## ------------------------------------------------------------
  ## Construct full-CSL interval curves for all continuous covariates
  ## under the three representative profiles
  ## ------------------------------------------------------------
  
  obs_profile_plot_df_all <- bind_rows(
    lapply(vars_all[1:12], function(v) {
      bind_rows(
        lapply(names(obs_profile_list), function(pname) {
          compute_full_curve_csl(
            v = v,
            x_ref = obs_profile_list[[pname]],
            X_all = X_all,
            X_train = X_train,
            y_train = y_train,
            base_fits_full = base_fits_full,
            active_idx = active_idx,
            dominant_idx = dominant_idx,
            w_hat = w_hat,
            alpha = alpha,
            n_grid = 15
          ) %>%
            mutate(
              var = v,
              label = var_labels[v],
              profile = pname
            )
        })
      )
    })
  )
  
  ## Back-transform predictions and intervals to the original scale
  obs_profile_plot_df_all <- obs_profile_plot_df_all %>%
    mutate(
      pred = exp(pred),
      L = exp(L),
      U = exp(U),
      width = U - L
    )
  
  print(obs_profile_plot_df_all)
  
  ## Set facet order
  obs_profile_plot_df_all$label <- factor(
    short_var_labels[obs_profile_plot_df_all$var],
    levels = c(
      "LBXSAL", "LBXSTP", "LBXSUA", "LBXSTR", "LBXSCH",
      "LBXSCA", "LBXSPH", "RIDAGEYR", "BMXBMI", "LBXGH",
      "BMXWAIST", "BPXOSY1"
    )
  )
  
  obs_profile_plot_df_all$profile <- factor(
    obs_profile_plot_df_all$profile,
    levels = c("High observed profile", "Middle observed profile", "Low observed profile")
  )
  
  ## ------------------------------------------------------------
  ## Faceted plot of continuous covariate-specific Full-CSL interval curves
  ## ------------------------------------------------------------
  
  p_obs_profiles_full_facet_all <- ggplot(
    obs_profile_plot_df_all,
    aes(x = value)
  ) +
    geom_ribbon(
      aes(ymin = L, ymax = U, fill = "Prediction interval"),
      alpha = 0.32
    ) +
    geom_line(
      aes(y = L, colour = "Lower/upper bound"),
      linewidth = 0.9
    ) +
    geom_line(
      aes(y = U, colour = "Lower/upper bound"),
      linewidth = 0.9
    ) +
    geom_line(
      aes(y = pred, colour = "Point prediction"),
      linewidth = 0.9,
      linetype = "dashed"
    ) +
    facet_grid(profile ~ label, scales = "free_x") +
    scale_fill_manual(
      values = c("Prediction interval" = "#E8A6A1")
    ) +
    scale_colour_manual(
      values = c(
        "Lower/upper bound" = "blue",
        "Point prediction" = "red"
      )
    ) +
    labs(
      x = NULL,
      y = "Prediction interval for serum creatinine (LBXSCR)",
      fill = NULL,
      colour = NULL
    ) +
    theme_gray(base_size = 12) +
    
    coord_cartesian(ylim = c(0.3, 1.9)) +
    scale_y_continuous(breaks = c(0.5, 1.0, 1.5)) +
    
    theme(
      strip.text = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey90", colour = "grey60", linewidth = 0.6),
      panel.grid.major = element_line(linewidth = 0.45, colour = "grey80"),
      panel.grid.minor = element_line(linewidth = 0.25, colour = "grey88"),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black"),
      panel.spacing = unit(0.6, "lines"),
      legend.position = "bottom"
    )
  
  print(p_obs_profiles_full_facet_all)
}

## ============================================================
## 5. Split-CSL: categorical covariate-specific analysis
## ============================================================

if (task == "split_categorical"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  
  n1 <- floor((n - n3) *0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               # Training indices
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] # Calibration indices
  idx3 <- split_indices[(n1 + n2 + 1):n]    # Testing indices
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  X_train <- training_set[, all_x_vars, drop = FALSE]
  y_train <- training_set$y
  n_train <- length(y_train)
  
  X_calib <- calibration_set[, all_x_vars, drop = FALSE]
  y_calib <- calibration_set$y
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  ## ------------------------------------------------------------
  ## Super Learner weight estimation via V-fold CV
  ## ------------------------------------------------------------
  fold_id <- sample(rep(1:V, length.out = n_train))
  folds_list <- lapply(1:V, function(v) which(fold_id == v))
  
  ## Cross-validated predictions for the first five learners
  Z_base <- matrix(NA, nrow = n_train, ncol = 5)
  colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    X_tr <- X_train[idx_tr, , drop = FALSE]
    y_tr <- y_train[idx_tr]
    X_te <- X_train[idx_te, , drop = FALSE]
    
    for (k in 1:5) {
      fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
      Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
    }
  }
  
  ## Cross-validated predictions for GAMLSS
  Z_gamlss <- rep(NA, n_train)
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    data_fold_train <- data.frame(
      X_train[idx_tr, , drop = FALSE],
      y = y_train[idx_tr]
    )
    
    data_fold_test <- X_train[idx_te, , drop = FALSE]
    
    fit_g <- gamlss(
      formula        = y ~ .,
      sigma.formula  = ~ .,
      data           = data_fold_train,
      family         = NO(),
      trace          = TRUE
    )
    
    converged <- fit_g$converged
    if (!converged) warning("GAMLSS did not converge in fold ", v)
    
    Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
  }
  
  ## Combine all cross-validated predictions
  Z_all <- cbind(Z_base, Z_gamlss)
  
  ## Estimate Super Learner weights by non-negative least squares
  w_hat <- nnls(Z_all, y_train)$x
  w_hat <- w_hat / sum(w_hat)
  
  print(w_hat)
  
  ## Active learners: positive weight
  ## Dominant learner: weight greater than 0.5
  active_idx <- which(w_hat > 0)
  dominant_idx <- which(w_hat > 0.5)
  
  
  ## ------------------------------------------------------------
  ## Fitted models/algorithms together with threshold for active learners
  ## ------------------------------------------------------------
  base_intervals <- list()
  
  for (k in active_idx) {
    
    if (k %in% 1:5) {
      
      ## Base learners 1--5:
      ## use absolute residuals as non-conformity scores
      fit_k <- fit_base_manual(k, X_train, y_train)
      yhat_cal <- pred_base_manual(k, fit_k, X_calib)
      q_k <- conformal_threshold(abs(y_calib - yhat_cal), alpha)
      
      base_intervals[[k]] <- list(
        fit = fit_k,
        q = q_k
      )
      
    } else {
      
      ## GAMLSS learner:
      ## use absolute quantile residuals as non-conformity scores
      data_train_gamlss <- data.frame(X_train, y = y_train)
      
      fit_g <- gamlss(
        formula       = y ~ .,
        sigma.formula = ~ .,
        data          = data_train_gamlss,
        family        = NO(),
        trace         = TRUE
      )
      
      mu_cal <- predict(fit_g, newdata = X_calib, what = "mu", type = "response")
      sg_cal <- predict(fit_g, newdata = X_calib, what = "sigma", type = "response")
      
      F_cal <- pNO(y_calib, mu = mu_cal, sigma = sg_cal)
      qres_cal <- qnorm(F_cal)
      q_gamlss <- conformal_threshold(abs(qres_cal), alpha)
      
      base_intervals[[k]] <- list(
        fit = fit_g,
        q = q_gamlss
      )
    }
  }
  
  
  
  ## ------------------------------------------------------------
  ## Categorical covariate-specific Split-CSL curves under representative profiles
  ## ------------------------------------------------------------
  
  ## Labels for the categorical covariates
  cat_var_labels <- c(
    x13 = "RIAGENDR",
    x18 = "RIDRETH3",
    x14 = "MCQ160L",
    x15 = "DIQ010",
    x16 = "BPQ020",
    x17 = "RXQ033"
  )
  
  ## Order used in the final plot
  cat_var_order   <- c("x13", "x18", "x14", "x15", "x16", "x17")
  cat_label_order <- cat_var_labels[cat_var_order]
  
  vars_cat <- cat_var_order
  
  
  X_all_cat <- dataset[, all_x_vars, drop = FALSE]
  
  ## ------------------------------------------------------------
  ## Compute one categorical Split-CSL summary
  ## for one chosen profile
  ## ------------------------------------------------------------
  compute_split_curve_cat <- function(v, x_ref, X_all, base_intervals, active_idx, w_hat,
                                      dominant_idx) {
    
    levs <- levels(X_all[[v]])
    
    out <- data.frame(
      value = levs,
      pred  = NA_real_,
      L     = NA_real_,
      U     = NA_real_,
      stringsAsFactors = FALSE
    )
    
    for (t in seq_along(levs)) {
      
      print(t)
      
      newX <- x_ref
      newX[[v]] <- factor(levs[t], levels = levels(X_all[[v]]))
      
      ## -------------------------
      ## Case 1: a dominant learner exists
      ## -------------------------
      if (length(dominant_idx) == 1) {
        
        k_dom <- dominant_idx
        
        if (k_dom %in% 1:5) {
          fit_dom <- base_intervals[[k_dom]]$fit
          q_dom   <- base_intervals[[k_dom]]$q
          
          pred_dom <- pred_base_manual(k_dom, fit_dom, newX)
          
          out$pred[t] <- pred_dom
          out$L[t] <- pred_dom - q_dom
          out$U[t] <- pred_dom + q_dom
          
        } else {
          fit_dom <- base_intervals[[k_dom]]$fit
          q_dom   <- base_intervals[[k_dom]]$q
          
          mu_new <- predict(fit_dom, newdata = newX, what = "mu", type = "response")
          sg_new <- predict(fit_dom, newdata = newX, what = "sigma", type = "response")
          
          p_lower <- pnorm(-q_dom)
          p_upper <- pnorm(q_dom)
          
          out$pred[t] <- mu_new
          out$L[t] <- qNO(p_lower, mu = mu_new, sigma = sg_new)
          out$U[t] <- qNO(p_upper, mu = mu_new, sigma = sg_new)
        }
        
      } else {
        
        ## -------------------------
        ## Case 2: no dominant learner
        ## Combine learner-specific split conformal intervals by WMV
        ## -------------------------
        intervals_k <- matrix(NA_real_, nrow = 2, ncol = length(SL.library))
        pred_weighted <- 0
        
        for (k in active_idx) {
          
          if (k %in% 1:5) {
            fit_k <- base_intervals[[k]]$fit
            q_k   <- base_intervals[[k]]$q
            
            pred_k <- pred_base_manual(k, fit_k, newX)
            pred_weighted <- pred_weighted + w_hat[k] * pred_k
            
            intervals_k[1, k] <- pred_k - q_k
            intervals_k[2, k] <- pred_k + q_k
            
          } else {
            fit_g <- base_intervals[[k]]$fit
            q_g   <- base_intervals[[k]]$q
            
            mu_k <- predict(fit_g, newdata = newX, what = "mu", type = "response")
            sg_k <- predict(fit_g, newdata = newX, what = "sigma", type = "response")
            
            pred_weighted <- pred_weighted + w_hat[k] * mu_k
            
            p_lower <- pnorm(-q_g)
            p_upper <- pnorm(q_g)
            
            intervals_k[1, k] <- qNO(p_lower, mu = mu_k, sigma = sg_k)
            intervals_k[2, k] <- qNO(p_upper, mu = mu_k, sigma = sg_k)
          }
        }
        
        endpoints <- sort(unique(c(intervals_k[1, active_idx], intervals_k[2, active_idx])))
        range_extension <- 0.1 * (max(endpoints) - min(endpoints))
        endpoints <- c(
          min(endpoints) - range_extension,
          endpoints,
          max(endpoints) + range_extension
        )
        
        test_points <- seq(min(endpoints), max(endpoints), by = 0.0001)
        vote_scores <- numeric(length(test_points))
        
        for (j in seq_along(test_points)) {
          y_grid <- test_points[j]
          in_interval <- numeric(length(SL.library))
          
          for (k in active_idx) {
            if (y_grid >= intervals_k[1, k] && y_grid <= intervals_k[2, k]) {
              in_interval[k] <- w_hat[k]
            }
          }
          vote_scores[j] <- sum(in_interval)
        }
        
        above_threshold <- vote_scores > 0.5
        
        out$pred[t] <- pred_weighted
        
        if (any(above_threshold)) {
          regions <- rle(above_threshold)
          
          start_idx <- 1
          best_region <- NULL
          max_width <- -Inf
          
          for (u in seq_along(regions$values)) {
            if (regions$values[u]) {
              region_start <- start_idx
              region_end   <- start_idx + regions$lengths[u] - 1
              region_width <- test_points[region_end] - test_points[region_start]
              
              if (region_width > max_width) {
                max_width <- region_width
                best_region <- list(start = region_start, end = region_end)
              }
            }
            start_idx <- start_idx + regions$lengths[u]
          }
          
          out$L[t] <- test_points[best_region$start]
          out$U[t] <- test_points[best_region$end]
        }
      }
    }
    
    out
  }
  
  ## ------------------------------------------------------------
  ## Select representative profiles from the test set
  ## based on the 10th, 50th, and 90th percentiles of the response
  ## ------------------------------------------------------------
  ord        <- order(y_test_raw)
  x_ref_low  <- X_test[ord[round(0.10 * length(y_test))], , drop = FALSE]
  x_ref_mid  <- X_test[ord[round(0.50 * length(y_test))], , drop = FALSE]
  x_ref_high <- X_test[ord[round(0.90 * length(y_test))], , drop = FALSE]
  
  obs_profile_list <- list(
    "Low observed profile"    = x_ref_low,
    "Middle observed profile" = x_ref_mid,
    "High observed profile"   = x_ref_high
  )
  
  ## ------------------------------------------------------------
  ## Construct categorical Split-CSL summaries
  ## under the three representative profiles
  ## ------------------------------------------------------------
  obs_profile_plot_df_cat <- bind_rows(
    lapply(vars_cat, function(v) {
      bind_rows(lapply(names(obs_profile_list), function(pname) {
        compute_split_curve_cat(
          v = v,
          x_ref = obs_profile_list[[pname]],
          X_all = X_all_cat,
          base_intervals = base_intervals,
          active_idx = active_idx,
          w_hat = w_hat,
          dominant_idx = dominant_idx
        ) %>%
          mutate(
            var = v,
            label = cat_var_labels[v],
            profile = pname
          )
      }))
    })
  ) %>%
    mutate(
      pred = exp(pred),
      L = exp(L),
      U = exp(U),
      short_label = factor(cat_var_labels[var], levels = cat_label_order),
      profile = factor(profile, levels = c(
        "High observed profile",
        "Middle observed profile",
        "Low observed profile"
      )),
      width = U - L
    )
  
  print(obs_profile_plot_df_cat)
  
  
  
  ## ------------------------------------------------------------
  ## Reorder RIDRETH3 levels for plotting
  ## ------------------------------------------------------------
  
  ridreth3_order <- c(
    "Mexican American",
    "Non-Hispanic Asian",
    "Non-Hispanic Black",
    "Non-Hispanic White",
    "Other Hispanic",
    "Other Race - Including Multi-Racial"
  )
  
  obs_profile_plot_df_cat <- obs_profile_plot_df_cat %>%
    mutate(
      value = case_when(
        var == "x13" ~ factor(as.character(value), levels = c("Male", "Female")),
        var == "x18" ~ factor(as.character(value), levels = ridreth3_order),
        var == "x14" ~ factor(as.character(value), levels = c("Yes", "No")),
        var == "x15" ~ factor(as.character(value), levels = c("Yes", "No", "Borderline")),
        var == "x16" ~ factor(as.character(value), levels = c("Yes", "No")),
        var == "x17" ~ factor(as.character(value), levels = c("Yes", "No")),
        TRUE ~ factor(as.character(value))
      )
    )
  
  
  ## ------------------------------------------------------------
  ## Facet plot for categorical Split-CSL summaries
  ## ------------------------------------------------------------
  p_obs_profiles_cat <- ggplot(
    obs_profile_plot_df_cat,
    aes(x = value, y = pred)
  ) +
    geom_errorbar(
      aes(ymin = L, ymax = U, colour = "Prediction interval"),
      width = 0.15, linewidth = 0.9
    ) +
    geom_point(aes(colour = "Point prediction"), size = 2.2) +
    facet_grid(profile ~ short_label, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = c(
      "Prediction interval" = "blue",
      "Point prediction" = "red"
    )) +
    labs(
      x = NULL,
      y = "Prediction interval for serum creatinine (LBXSCR)",
      colour = NULL
    ) +
    theme_gray(base_size = 12) +
    coord_cartesian(ylim = c(0.3, 1.9)) +
    scale_y_continuous(breaks = c(0.5, 1.0, 1.5)) +
    theme(
      strip.text       = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey90", colour = "grey60", linewidth = 0.6),
      panel.grid.major = element_line(linewidth = 0.45, colour = "grey80"),
      panel.grid.minor = element_line(linewidth = 0.25, colour = "grey88"),
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(colour = "black", angle = 25, hjust = 1),
      panel.spacing    = unit(0.6, "lines"),
      legend.position  = "bottom"
    )
  
  print(p_obs_profiles_cat)
}

## ============================================================
## 6. Full-CSL: categorical covariate-specific analysis
## ============================================================

if (task == "full_categorical"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  
  n1 <- floor((n - n3) *0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               # Training indices
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] # Calibration indices
  idx3 <- split_indices[(n1 + n2 + 1):n]    # Testing indices
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  ## For full conformal, training and calibration are combined
  data_full <- rbind(training_set, calibration_set)
  
  X_train <- data_full[, all_x_vars, drop = FALSE]
  y_train <- data_full$y
  n_train <- length(y_train)
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  ## ------------------------------------------------------------
  ## Super Learner weight estimation via V-fold CV
  ## ------------------------------------------------------------
  fold_id <- sample(rep(1:V, length.out = n_train))
  folds_list <- lapply(1:V, function(v) which(fold_id == v))
  
  ## Cross-validated predictions for the first five learners
  Z_base <- matrix(NA, nrow = n_train, ncol = 5)
  colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    X_tr <- X_train[idx_tr, , drop = FALSE]
    y_tr <- y_train[idx_tr]
    X_te <- X_train[idx_te, , drop = FALSE]
    
    for (k in 1:5) {
      fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
      Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
    }
  }
  
  ## Cross-validated predictions for GAMLSS
  Z_gamlss <- rep(NA, n_train)
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    data_fold_train <- data.frame(
      X_train[idx_tr, , drop = FALSE],
      y = y_train[idx_tr]
    )
    
    data_fold_test <- X_train[idx_te, , drop = FALSE]
    
    fit_g <- gamlss(
      formula        = y ~ .,
      sigma.formula  = ~ .,
      data           = data_fold_train,
      family         = NO(),
      trace          = FALSE
    )
    
    Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
  }
  
  ## Combine all cross-validated predictions
  Z_all <- cbind(Z_base, Z_gamlss)
  
  ## Estimate Super Learner weights by non-negative least squares
  w_hat <- nnls(Z_all, y_train)$x
  w_hat <- w_hat / sum(w_hat)
  
  print(w_hat)
  
  ## Active learners: positive weight
  ## Dominant learner: weight greater than 0.5
  active_idx   <- which(w_hat > 0)
  dominant_idx <- which(w_hat > 0.5)
  
  
  ## ------------------------------------------------------------
  ## Categorical covariate-specific Full-CSL curves under representative profiles
  ## ------------------------------------------------------------
  
  ## Labels for the categorical covariates
  cat_var_labels <- c(
    x13 = "RIAGENDR",
    x18 = "RIDRETH3",
    x14 = "MCQ160L",
    x15 = "DIQ010",
    x16 = "BPQ020",
    x17 = "RXQ033"
  )
  
  ## Order used in the final plot
  cat_var_order <- c("x13", "x18", "x14", "x15", "x16", "x17")
  cat_label_order <- cat_var_labels[cat_var_order]
  
  vars_cat <- cat_var_order
  
  X_all_cat <- dataset[, all_x_vars, drop = FALSE]
  
  ## ------------------------------------------------------------
  ## Select representative profiles from the test set
  ## based on the 10th, 50th, and 90th percentiles of the response
  ## ------------------------------------------------------------
  ord <- order(y_test_raw)
  idx_low  <- ord[round(0.10 * length(y_test_raw))]
  idx_mid  <- ord[round(0.50 * length(y_test_raw))]
  idx_high <- ord[round(0.90 * length(y_test_raw))]
  
  x_ref_low  <- X_test[idx_low,  , drop = FALSE]
  x_ref_mid  <- X_test[idx_mid,  , drop = FALSE]
  x_ref_high <- X_test[idx_high, , drop = FALSE]
  
  ## Align factor levels with the full categorical design matrix
  for (v in vars_cat) {
    x_ref_low[[v]]  <- factor(as.character(x_ref_low[[v]]),  levels = levels(X_all_cat[[v]]))
    x_ref_mid[[v]]  <- factor(as.character(x_ref_mid[[v]]),  levels = levels(X_all_cat[[v]]))
    x_ref_high[[v]] <- factor(as.character(x_ref_high[[v]]), levels = levels(X_all_cat[[v]]))
  }
  
  obs_profile_list <- list(
    "Low observed profile"    = x_ref_low,
    "Middle observed profile" = x_ref_mid,
    "High observed profile"   = x_ref_high
  )
  
  print(c(low = idx_low, mid = idx_mid, high = idx_high))
  print(y_test_raw[c(idx_low, idx_mid, idx_high)])
  
  ## ------------------------------------------------------------
  ## Fit the active learners once on the full training data
  ## ------------------------------------------------------------
  base_fits_full <- vector("list", length(SL.library))
  
  for (k in active_idx) {
    if (k %in% 1:5) {
      base_fits_full[[k]] <- fit_base_manual(k, X_train, y_train)
    } else {
      base_fits_full[[k]] <- gamlss(
        formula       = y ~ .,
        sigma.formula = ~ .,
        data          = data.frame(X_train, y = y_train),
        family        = NO(),
        trace         = FALSE
      )
    }
  }
  
  ## ------------------------------------------------------------
  ## Compute one categorical full-CSL summary
  ## for one chosen profile
  ## ------------------------------------------------------------
  compute_full_curve_csl_cat <- function(v, x_ref, X_all, X_train, y_train,
                                         base_fits_full, active_idx, dominant_idx,
                                         w_hat, alpha) {
    
    n_train_local <- length(y_train)
    levs <- levels(X_all[[v]])
    
    out <- data.frame(
      value = levs,
      pred  = NA_real_,
      L     = NA_real_,
      U     = NA_real_,
      stringsAsFactors = FALSE
    )
    
    range_extension <- 3 * sd(y_train)
    
    for (t in seq_along(levs)) {
      
      cat(t)
      
      ## Replace only the selected categorical covariate
      newX <- x_ref
      newX[[v]] <- factor(levs[t], levels = levels(X_all[[v]]))
      
      ## -----------------------------
      ## Case 1: a dominant learner exists
      ## -----------------------------
      if (length(dominant_idx) == 1) {
        
        k_dom <- dominant_idx
        
        if (k_dom %in% 1:5) {
          fit0  <- base_fits_full[[k_dom]]
          pred0 <- pred_base_manual(k_dom, fit0, newX)
          
          y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
          y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
          y_grid <- seq(y_min, y_max, by = 1e-4)
          
          f_ind <- function(y_candidate) {
            X_aug <- rbind(X_train, newX)
            y_aug <- c(y_train, y_candidate)
            fit_aug  <- fit_base_manual(k_dom, X_aug, y_aug)
            yhat_aug <- pred_base_manual(k_dom, fit_aug, X_aug)
            s_aug <- abs(y_aug - yhat_aug)
            q <- conformal_threshold_full(s_aug[1:n_train_local], alpha)
            s_new <- s_aug[length(s_aug)]
            (s_new <= q)
          }
          
          intv <- find_true_interval(f = f_ind, grid = y_grid)
          
          out$pred[t] <- pred0
          out$L[t] <- intv[1]
          out$U[t] <- intv[2]
          
        } else {
          
          ## GAMLSS case
          fit0  <- base_fits_full[[k_dom]]
          pred0 <- as.numeric(predict(fit0, newdata = newX, what = "mu", type = "response"))
          
          y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
          y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
          y_grid <- seq(y_min, y_max, by = 1e-4)
          
          f_ind <- function(y_candidate) {
            X_aug <- rbind(X_train, newX)
            y_aug <- c(y_train, y_candidate)
            fit_aug <- gamlss(
              formula       = y ~ .,
              sigma.formula = ~ .,
              data          = data.frame(X_aug, y = y_aug),
              family        = NO(),
              trace         = FALSE
            )
            mu_hat <- fitted(fit_aug, what = "mu")
            sg_hat <- fitted(fit_aug, what = "sigma")
            F_all <- pNO(y_aug, mu = mu_hat, sigma = sg_hat)
            qres  <- qnorm(F_all)
            s_all <- abs(qres)
            q <- conformal_threshold_full(s_all[1:n_train_local], alpha)
            s_new <- s_all[length(s_all)]
            (s_new <= q)
          }
          
          intv <- find_true_interval(f = f_ind, grid = y_grid)
          
          out$pred[t] <- pred0
          out$L[t] <- intv[1]
          out$U[t] <- intv[2]
        }
      } else {
        
        ## -----------------------------
        ## Case 2: no dominant learner
        ## Combine learner-specific full conformal intervals by WMV
        ## -----------------------------
        intervals_k <- vector("list", length(SL.library))
        pred_weighted <- 0
        
        for (k in active_idx) {
          
          if (k %in% 1:5) {
            fit0  <- base_fits_full[[k]]
            pred0 <- pred_base_manual(k, fit0, newX)
            pred_weighted <- pred_weighted + w_hat[k] * pred0
            
            y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
            y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
            y_grid <- seq(y_min, y_max, by = 1e-4)
            
            f_ind <- function(y_candidate) {
              X_aug <- rbind(X_train, newX)
              y_aug <- c(y_train, y_candidate)
              fit_aug  <- fit_base_manual(k, X_aug, y_aug)
              yhat_aug <- pred_base_manual(k, fit_aug, X_aug)
              s_aug <- abs(y_aug - yhat_aug)
              q <- conformal_threshold_full(s_aug[1:n_train_local], alpha)
              s_new <- s_aug[length(s_aug)]
              (s_new <= q)
            }
            
            intervals_k[[k]] <- find_true_interval(f = f_ind, grid = y_grid)
            
          } else {
            fit0  <- base_fits_full[[k]]
            pred0 <- as.numeric(predict(fit0, newdata = newX, what = "mu", type = "response"))
            pred_weighted <- pred_weighted + w_hat[k] * pred0
            
            y_min <- min(pred0 - range_extension, min(y_train) - sd(y_train))
            y_max <- max(pred0 + range_extension, max(y_train) + sd(y_train))
            y_grid <- seq(y_min, y_max, by = 1e-4)
            
            f_ind <- function(y_candidate) {
              X_aug <- rbind(X_train, newX)
              y_aug <- c(y_train, y_candidate)
              fit_aug <- gamlss(
                formula       = y ~ .,
                sigma.formula = ~ .,
                data          = data.frame(X_aug, y = y_aug),
                family        = NO(),
                trace         = FALSE
              )
              mu_hat <- fitted(fit_aug, what = "mu")
              sg_hat <- fitted(fit_aug, what = "sigma")
              F_all <- pNO(y_aug, mu = mu_hat, sigma = sg_hat)
              qres  <- qnorm(F_all)
              s_all <- abs(qres)
              q <- conformal_threshold_full(s_all[1:n_train_local], alpha)
              s_new <- s_all[length(s_all)]
              (s_new <= q)
            }
            
            intervals_k[[k]] <- find_true_interval(f = f_ind, grid = y_grid)
          }
        }
        
        ## Combine learner-specific intervals by weighted majority vote
        endpoints <- c()
        for (k in active_idx) endpoints <- c(endpoints, intervals_k[[k]])
        endpoints <- sort(unique(endpoints))
        
        range_ext2 <- 0.1 * (max(endpoints) - min(endpoints))
        endpoints <- c(min(endpoints) - range_ext2, endpoints, max(endpoints) + range_ext2)
        
        test_points <- seq(min(endpoints), max(endpoints), by = 0.0001)
        vote_scores <- numeric(length(test_points))
        
        for (k in active_idx) {
          intv <- intervals_k[[k]]
          in_interval <- (test_points >= intv[1] & test_points <= intv[2])
          vote_scores <- vote_scores + in_interval * w_hat[k]
        }
        
        above_threshold <- vote_scores > 0.5
        
        out$pred[t] <- pred_weighted
        
        if (any(above_threshold)) {
          regions <- rle(above_threshold)
          
          ## Retain the widest accepted region
          start_idx <- 1
          best_region <- NULL
          max_width <- -Inf
          
          for (j in seq_along(regions$values)) {
            if (regions$values[j]) {
              region_start <- start_idx
              region_end   <- start_idx + regions$lengths[j] - 1
              region_width <- test_points[region_end] - test_points[region_start]
              
              if (region_width > max_width) {
                max_width <- region_width
                best_region <- list(start = region_start, end = region_end)
              }
            }
            start_idx <- start_idx + regions$lengths[j]
          }
          
          out$L[t] <- test_points[best_region$start]
          out$U[t] <- test_points[best_region$end]
        }
      }
    }
    
    out$width <- out$U - out$L
    out
  }
  
  ## ------------------------------------------------------------
  ## Construct categorical full-CSL summaries
  ## under the three representative profiles
  ## ------------------------------------------------------------
  obs_profile_plot_df_cat_full <- bind_rows(
    lapply(vars_cat, function(v) {
      bind_rows(
        lapply(names(obs_profile_list), function(pname) {
          compute_full_curve_csl_cat(
            v = v,
            x_ref = obs_profile_list[[pname]],
            X_all = X_all_cat,
            X_train = X_train,
            y_train = y_train,
            base_fits_full = base_fits_full,
            active_idx = active_idx,
            dominant_idx = dominant_idx,
            w_hat = w_hat,
            alpha = alpha
          ) %>%
            mutate(
              var = v,
              label = cat_var_labels[v],
              profile = pname
            )
        })
      )
    })
  )
  
  ## Back-transform predictions and intervals to the original scale
  obs_profile_plot_df_cat_full <- obs_profile_plot_df_cat_full %>%
    mutate(
      pred = exp(pred),
      L = exp(L),
      U = exp(U),
      width = U - L
    )
  
  ## Set factor order for plotting
  obs_profile_plot_df_cat_full <- obs_profile_plot_df_cat_full %>%
    mutate(
      short_label = factor(cat_var_labels[var], levels = cat_label_order),
      profile = factor(
        profile,
        levels = c("High observed profile", "Middle observed profile", "Low observed profile")
      ),
      value = case_when(
        var == "x13" ~ factor(value, levels = levels(X_all_cat$x13)),
        var == "x18" ~ factor(value, levels = levels(X_all_cat$x18)),
        var == "x14" ~ factor(value, levels = levels(X_all_cat$x14)),
        var == "x15" ~ factor(value, levels = levels(X_all_cat$x15)),
        var == "x16" ~ factor(value, levels = levels(X_all_cat$x16)),
        var == "x17" ~ factor(value, levels = levels(X_all_cat$x17)),
        TRUE ~ factor(value)
      )
    )
  
  print(obs_profile_plot_df_cat_full)
  
  ## ------------------------------------------------------------
  ## Faceted plot of categorical covariate-specific Full-CSL interval curves
  ## ------------------------------------------------------------
  
  p_obs_profiles_full_cat <- ggplot(
    obs_profile_plot_df_cat_full,
    aes(x = value, y = pred)
  ) +
    geom_errorbar(
      aes(ymin = L, ymax = U, colour = "Prediction interval"),
      width = 0.15,
      linewidth = 0.9
    ) +
    geom_point(
      aes(colour = "Point prediction"),
      size = 2.2
    ) +
    facet_grid(profile ~ short_label, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = c(
      "Prediction interval" = "blue",
      "Point prediction" = "red"
    )) +
    labs(
      x = NULL,
      y = "Prediction interval for serum creatinine (LBXSCR)",
      colour = NULL
    ) +
    theme_gray(base_size = 12) +
    coord_cartesian(ylim = c(0.3, 1.9)) +
    scale_y_continuous(breaks = c(0.5, 1.0, 1.5)) +
    theme(
      strip.text       = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey90", colour = "grey60", linewidth = 0.6),
      panel.grid.major = element_line(linewidth = 0.45, colour = "grey80"),
      panel.grid.minor = element_line(linewidth = 0.25, colour = "grey88"),
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(colour = "black", angle = 25, hjust = 1),
      panel.spacing    = unit(0.6, "lines"),
      legend.position  = "bottom"
    )
  
  print(p_obs_profiles_full_cat)
}

## ============================================================
## 7. Classical prediction intervals
## ============================================================

if (task == "classical_pi"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  
  n1 <- floor((n - n3) * 0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] 
  idx3 <- split_indices[(n1 + n2 + 1):n]    
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  ## training and calibration are combined
  data_full <- rbind(training_set, calibration_set)
  
  X_train <- data_full[, all_x_vars, drop = FALSE]
  y_train <- data_full$y
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test_raw <- testing_set$y_raw
  
  fit_lm_model <- fit_lm(X_train, y_train)
  
  lm_pred <- predict(
    fit_lm_model,
    newdata = X_test,
    interval = "prediction",
    level = 0.90
  )
  
  L_log <- lm_pred[, "lwr"]
  U_log <- lm_pred[, "upr"]
  
  L <- exp(L_log)
  U <- exp(U_log)
  
  coverage_lm <- mean(y_test_raw >= L & y_test_raw <= U)
  mean_width_lm <- mean(U - L)
  
  print(round(coverage_lm, 3))
  print(round(mean_width_lm, 4))
}

## ============================================================
## 8. Sensitivity analysis: splitting rules
## ============================================================

if (task == "split_sensitivity"){
  ## Training proportions within the training-calibration set
  split_ratios <- c(0.7, 0.6, 0.5, 0.4, 0.3, 0.2)
  
  ## Storage for sensitivity-analysis results
  results_list <- list()
  
  ## ------------------------------------------------------------
  ## Fix the overall train-calibration-test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  ## Test set is fixed at 10%
  n3 <- floor(0.1 * n)
  idx3 <- split_indices[(n - n3 + 1):n]
  testing_set <- dataset[idx3, ]
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  ## Remaining observations are split into training and calibration
  remaining_indices <- split_indices[1:(n - n3)]
  n_remaining <- length(remaining_indices)
  
  ## ------------------------------------------------------------
  ## Sensitivity analysis over training-calibration split ratios
  ## ------------------------------------------------------------
  for (ratio in split_ratios) {
    
    cat("\n\n========================================================\n")
    cat("SPLIT RATIO:", ratio * 100, ":", (1 - ratio) * 100, "(Train:Calib)\n")
    cat("========================================================\n")
    
    ## Split remaining data according to the current ratio
    n1 <- floor(n_remaining * ratio)
    n2 <- n_remaining - n1
    
    idx1 <- remaining_indices[1:n1]
    idx2 <- remaining_indices[(n1 + 1):n_remaining]
    
    training_set <- dataset[idx1, ]
    calibration_set <- dataset[idx2, ]
    
    X_train <- training_set[, all_x_vars, drop = FALSE]
    y_train <- training_set$y
    
    X_calib <- calibration_set[, all_x_vars, drop = FALSE]
    y_calib <- calibration_set$y
    
    cat("Training size:", length(y_train), "\n")
    cat("Calibration size:", length(y_calib), "\n")
    cat("Test size:", n_test, "\n")
    
    ## Objects for storing interval results
    L_final <- rep(NA, n_test)
    U_final <- rep(NA, n_test)
    y_pred_plot <- rep(NA_real_, n_test)
    multi_interval_idx <- integer(0)
    multi_interval_count <- 0
    
    ## --------------------------------------------------------
    ## Super Learner weight estimation via V-fold CV
    ## --------------------------------------------------------
    n_train <- length(y_train)
    fold_id <- sample(rep(1:V, length.out = n_train))
    folds_list <- lapply(1:V, function(v) which(fold_id == v))
    
    ## Cross-validated predictions for the first five learners
    Z_base <- matrix(NA, nrow = n_train, ncol = 5)
    colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
    
    for (v in 1:V) {
      idx_te <- folds_list[[v]]
      idx_tr <- setdiff(1:n_train, idx_te)
      
      X_tr <- X_train[idx_tr, , drop = FALSE]
      y_tr <- y_train[idx_tr]
      X_te <- X_train[idx_te, , drop = FALSE]
      
      for (k in 1:5) {
        fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
        Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
      }
    }
    
    ## Cross-validated predictions for GAMLSS
    Z_gamlss <- rep(NA, n_train)
    
    for (v in 1:V) {
      idx_te <- folds_list[[v]]
      idx_tr <- setdiff(1:n_train, idx_te)
      
      data_fold_train <- data.frame(
        X_train[idx_tr, , drop = FALSE],
        y = y_train[idx_tr]
      )
      data_fold_test <- X_train[idx_te, , drop = FALSE]
      
      fit_g <- gamlss(
        formula        = y ~ .,
        sigma.formula  = ~ .,
        data           = data_fold_train,
        family         = NO(),
        trace          = FALSE
      )
      
      Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
    }
    
    ## Combine all cross-validated predictions
    Z_all <- cbind(Z_base, Z_gamlss)
    
    ## Estimate Super Learner weights by non-negative least squares
    w_hat <- nnls(Z_all, y_train)$x
    w_hat <- w_hat / sum(w_hat)
    
    cat("\nSL Weights:\n")
    names(w_hat) <- c("lm", "gam", "nnet", "rf", "lasso", "gamlss")
    print(round(w_hat, 4))
    
    ## Active learners: positive weight
    ## Dominant learner: weight greater than 0.5
    active_idx <- which(w_hat > 0)
    dominant_idx <- which(w_hat > 0.5)
    
    ## --------------------------------------------------------
    ## Split-CSL on the testing set
    ## --------------------------------------------------------
    if (length(dominant_idx) == 1) {
      
      ## Case 1: a dominant learner exists
      k <- dominant_idx
      cat("\nDominant learner detected, k =", k, " weight =", w_hat[k], "\n")
      
      if (k %in% 1:5) {
        ## Base learners 1--5:
        ## use absolute residuals as non-conformity scores
        fit_k <- fit_base_manual(k, X_train, y_train)
        yhat_cal <- pred_base_manual(k, fit_k, X_calib)
        q_k <- conformal_threshold(abs(y_calib - yhat_cal), alpha)
        
        for (i in 1:n_test) {
          newX_i <- X_test[i, , drop = FALSE]
          yhat_i <- pred_base_manual(k, fit_k, newX_i)
          y_pred_plot[i] <- yhat_i
          L_final[i] <- yhat_i - q_k
          U_final[i] <- yhat_i + q_k
        }
      } else {
        ## GAMLSS learner:
        ## use absolute quantile residuals as non-conformity scores
        data_train_gamlss <- data.frame(X_train, y = y_train)
        fit_g <- gamlss(
          formula       = y ~ .,
          sigma.formula = ~ .,
          data          = data_train_gamlss,
          family        = NO(),
          trace         = FALSE
        )
        
        mu_cal <- predict(fit_g, newdata = X_calib, what = "mu", type = "response")
        sg_cal <- predict(fit_g, newdata = X_calib, what = "sigma", type = "response")
        F_cal <- pNO(y_calib, mu = mu_cal, sigma = sg_cal)
        qres_cal <- qnorm(F_cal)
        q_gamlss <- conformal_threshold(abs(qres_cal), alpha)
        
        p_lower <- pnorm(-q_gamlss)
        p_upper <- pnorm(q_gamlss)
        
        for (i in 1:n_test) {
          newX_i <- X_test[i, , drop = FALSE]
          mu_i <- predict(fit_g, newdata = newX_i, what = "mu", type = "response")
          sg_i <- predict(fit_g, newdata = newX_i, what = "sigma", type = "response")
          y_pred_plot[i] <- mu_i
          L_final[i] <- qNO(p_lower, mu = mu_i, sigma = sg_i)
          U_final[i] <- qNO(p_upper, mu = mu_i, sigma = sg_i)
        }
      }
    } else {
      ## Case 2: no dominant learner
      ## construct learner-specific split conformal intervals and combine by WMV
      cat("\nNo dominant learner. Constructing split CP intervals for active learners...\n")
      cat("Active learners:", active_idx, "\n")
      
      intervals_k <- matrix(NA, nrow = 2, ncol = length(SL.library))
      base_intervals <- list()
      
      for (k in active_idx) {
        if (k %in% 1:5) {
          fit_k <- fit_base_manual(k, X_train, y_train)
          yhat_cal <- pred_base_manual(k, fit_k, X_calib)
          q_k <- conformal_threshold(abs(y_calib - yhat_cal), alpha)
          base_intervals[[k]] <- list(fit = fit_k, q = q_k)
        } else {
          data_train_gamlss <- data.frame(X_train, y = y_train)
          fit_g <- gamlss(
            formula       = y ~ .,
            sigma.formula = ~ .,
            data          = data_train_gamlss,
            family        = NO(),
            trace         = FALSE
          )
          
          mu_cal <- predict(fit_g, newdata = X_calib, what = "mu", type = "response")
          sg_cal <- predict(fit_g, newdata = X_calib, what = "sigma", type = "response")
          F_cal <- pNO(y_calib, mu = mu_cal, sigma = sg_cal)
          qres_cal <- qnorm(F_cal)
          q_gamlss <- conformal_threshold(abs(qres_cal), alpha)
          base_intervals[[k]] <- list(fit = fit_g, q = q_gamlss)
        }
      }
      
      for (i in 1:n_test) {
        newX_i <- X_test[i, , drop = FALSE]
        pred_i_weighted <- 0
        
        for (k in active_idx) {
          if (k %in% 1:5) {
            fit_k <- base_intervals[[k]]$fit
            q_k <- base_intervals[[k]]$q
            pred_i <- pred_base_manual(k, fit_k, newX_i)
            pred_i_weighted <- pred_i_weighted + w_hat[k] * pred_i
            intervals_k[1, k] <- pred_i - q_k
            intervals_k[2, k] <- pred_i + q_k
          } else {
            fit_g <- base_intervals[[k]]$fit
            q_gamlss <- base_intervals[[k]]$q
            mu_i <- predict(fit_g, newdata = newX_i, what = "mu", type = "response")
            sg_i <- predict(fit_g, newdata = newX_i, what = "sigma", type = "response")
            pred_i_weighted <- pred_i_weighted + w_hat[k] * mu_i
            p_lower <- pnorm(-q_gamlss)
            p_upper <- pnorm(q_gamlss)
            intervals_k[1, k] <- qNO(p_lower, mu = mu_i, sigma = sg_i)
            intervals_k[2, k] <- qNO(p_upper, mu = mu_i, sigma = sg_i)
          }
        }
        
        y_pred_plot[i] <- pred_i_weighted
        
        ## Combine learner-specific intervals by weighted majority vote
        endpoints <- sort(unique(c(intervals_k[1, active_idx], intervals_k[2, active_idx])))
        range_extension <- 0.1 * (max(endpoints) - min(endpoints))
        endpoints <- c(min(endpoints) - range_extension, endpoints, max(endpoints) + range_extension)
        
        test_points <- seq(min(endpoints), max(endpoints), by = 0.0001)
        vote_scores <- numeric(length(test_points))
        
        for (j in seq_along(test_points)) {
          y_grid <- test_points[j]
          in_interval <- numeric(length(SL.library))
          for (k in active_idx) {
            if (y_grid >= intervals_k[1, k] && y_grid <= intervals_k[2, k]) {
              in_interval[k] <- w_hat[k]
            }
          }
          vote_scores[j] <- sum(in_interval)
        }
        
        above_threshold <- vote_scores > 0.5
        
        if (any(above_threshold)) {
          regions <- rle(above_threshold)
          n_regions <- sum(regions$values)
          if (n_regions > 1) {
            multi_interval_idx <- c(multi_interval_idx, i)
            multi_interval_count <- multi_interval_count + 1
          }
          
          start_idx <- 1
          best_region <- NULL
          max_width <- -Inf
          
          for (u in seq_along(regions$values)) {
            if (regions$values[u]) {
              region_start <- start_idx
              region_end <- start_idx + regions$lengths[u] - 1
              region_width <- test_points[region_end] - test_points[region_start]
              if (region_width > max_width) {
                max_width <- region_width
                best_region <- list(start = region_start, end = region_end)
              }
            }
            start_idx <- start_idx + regions$lengths[u]
          }
          
          L_final[i] <- test_points[best_region$start]
          U_final[i] <- test_points[best_region$end]
        } else {
          L_final[i] <- NA
          U_final[i] <- NA
        }
      }
    }
    
    ## --------------------------------------------------------
    ## Back-transform intervals and predictions to the original scale
    ## --------------------------------------------------------
    y_pred_plot_raw <- exp(y_pred_plot)
    L_final_raw <- exp(L_final)
    U_final_raw <- exp(U_final)
    
    ## Empirical coverage and mean interval width on the original scale
    cover_test <- (y_test_raw >= L_final_raw) & (y_test_raw <= U_final_raw)
    width_test <- U_final_raw - L_final_raw
    
    coverage <- mean(cover_test, na.rm = TRUE)
    mean_width <- mean(width_test, na.rm = TRUE)
    
    cat("\n--- Results for", ratio * 100, ":", (1 - ratio) * 100, "split ---\n")
    cat("Coverage:", round(coverage, 3), "\n")
    cat("Mean width:", round(mean_width, 4), "\n")
    cat("Multi-interval count:", multi_interval_count, "\n")
    
    ## Store results for the current split ratio
    results_list[[as.character(ratio)]] <- list(
      split_ratio = ratio,
      n_train = length(y_train),
      n_calib = length(y_calib),
      weights = w_hat,
      coverage = coverage,
      mean_width = mean_width,
      multi_interval_count = multi_interval_count
    )
  }
  
  cat("\n\n========================================================\n")
  cat("SENSITIVITY ANALYSIS SUMMARY\n")
  cat("========================================================\n\n")
  
  # Create summary data frame
  summary_df <- data.frame(
    Split = paste0(split_ratios * 100, ":", (1 - split_ratios) * 100),
    N_Train = sapply(results_list, function(x) x$n_train),
    N_Calib = sapply(results_list, function(x) x$n_calib),
    Coverage = sapply(results_list, function(x) round(x$coverage, 3)),
    Mean_Width = sapply(results_list, function(x) round(x$mean_width, 4)),
    Multi_Intervals = sapply(results_list, function(x) x$multi_interval_count)
  )
  rownames(summary_df) <- NULL
  
  print(summary_df)
  
  ## Table of Super Learner weights across split ratios
  cat("\n\nSL Weights by Split Ratio:\n")
  weights_df <- do.call(rbind, lapply(results_list, function(x) round(x$weights, 4)))
  rownames(weights_df) <- paste0(split_ratios * 100, ":", (1 - split_ratios) * 100)
  colnames(weights_df) <- c("lm", "gam", "nnet", "rf", "lasso", "gamlss")
  print(weights_df)
}


## ============================================================
## 9. Variable importance and regression tree
## ============================================================

if (task == "tree_plots"){
  ## ------------------------------------------------------------
  ## Train / calibration / test split
  ## ------------------------------------------------------------
  set.seed(66666)
  
  n <- nrow(dataset)
  split_indices <- sample(1:n)
  
  n3 <- floor(0.1 * n)
  
  n1 <- floor((n - n3) *0.8)
  n2 <- n - n3 - n1
  
  idx1 <- split_indices[1:n1]               # Training indices
  idx2 <- split_indices[(n1 + 1):(n1 + n2)] # Calibration indices
  idx3 <- split_indices[(n1 + n2 + 1):n]    # Testing indices
  
  training_set <- dataset[idx1, ]
  calibration_set <- dataset[idx2, ]
  testing_set <- dataset[idx3, ]
  
  ## For full conformal, training and calibration are combined
  data_full <- rbind(training_set, calibration_set)
  
  X_train <- data_full[, all_x_vars, drop = FALSE]
  y_train <- data_full$y
  n_train <- length(y_train)
  
  X_test <- testing_set[, all_x_vars, drop = FALSE]
  y_test <- testing_set$y
  y_test_raw <- testing_set$y_raw
  n_test <- nrow(X_test)
  
  ## ------------------------------------------------------------
  ## Super Learner weight estimation via V-fold CV
  ## ------------------------------------------------------------
  fold_id <- sample(rep(1:V, length.out = n_train))
  folds_list <- lapply(1:V, function(v) which(fold_id == v))
  
  ## Cross-validated predictions for the first five learners
  Z_base <- matrix(NA, nrow = n_train, ncol = 5)
  colnames(Z_base) <- c("lm", "gam", "nnet", "rf", "lasso")
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    X_tr <- X_train[idx_tr, , drop = FALSE]
    y_tr <- y_train[idx_tr]
    X_te <- X_train[idx_te, , drop = FALSE]
    
    for (k in 1:5) {
      fit_k_cv <- fit_base_manual(k, X_tr, y_tr)
      Z_base[idx_te, k] <- pred_base_manual(k, fit_k_cv, X_te)
    }
  }
  
  ## Cross-validated predictions for GAMLSS
  Z_gamlss <- rep(NA, n_train)
  
  for (v in 1:V) {
    idx_te <- folds_list[[v]]
    idx_tr <- setdiff(1:n_train, idx_te)
    
    data_fold_train <- data.frame(
      X_train[idx_tr, , drop = FALSE],
      y = y_train[idx_tr]
    )
    
    data_fold_test <- X_train[idx_te, , drop = FALSE]
    
    fit_g <- gamlss(
      formula        = y ~ .,
      sigma.formula  = ~ .,
      data           = data_fold_train,
      family         = NO(),
      trace          = FALSE
    )
    
    Z_gamlss[idx_te] <- predict(fit_g, newdata = data_fold_test, what = "mu", type = "response")
  }
  
  ## Combine all cross-validated predictions
  Z_all <- cbind(Z_base, Z_gamlss)
  
  ## Estimate Super Learner weights by non-negative least squares
  w_hat <- nnls(Z_all, y_train)$x
  w_hat <- w_hat / sum(w_hat)
  
  print(w_hat)
  
  colnames(Z_all) <- c("lm", "gam", "nnet", "rf", "lasso", "gamlss")
  
  ## Correlation matrix of cross-validated predictions
  cor_mat <- cor(Z_all, method = "pearson", use = "complete.obs")
  print(round(cor_mat, 4))
  
  ## Cross-validated RMSE on the original response scale
  y_train_raw <- data_full$y_raw
  
  cv_rmse <- apply(Z_all, 2, function(pred) {
    sqrt(mean((y_train_raw - exp(pred))^2))
  })
  
  print(cv_rmse)
  
  ## ------------------------------------------------------------
  ## Fit all learners on the full training data
  ## ------------------------------------------------------------
  fits_full <- vector("list", 6)
  
  for (k in 1:5) {
    fits_full[[k]] <- fit_base_manual(k, X_train, y_train)
  }
  
  data_train_gamlss <- data.frame(X_train, y = y_train)
  fit_gamlss_full <- gamlss(
    formula       = y ~ .,
    sigma.formula = ~ .,
    data          = data_train_gamlss,
    family        = NO(),
    trace         = TRUE
  )
  fits_full[[6]] <- fit_gamlss_full
  
  ## ------------------------------------------------------------
  ## RF variable importance and regression tree
  ## ------------------------------------------------------------
  
  # Extract the fitted RF model from base_intervals
  rf_final <- fits_full[[4]]
  
  ## ------------------------------------------------------------
  ## Random forest variable importance
  ## ------------------------------------------------------------
  rf_imp <- importance(rf_final)
  
  var_labels <- c(
    
    x1  = "Albumin (LBXSAL)",
    x2  = "Total Protein (LBXSTP)",
    x3  = "Uric Acid (LBXSUA)",
    x4  = "Triglycerides (LBXSTR)",
    x5  = "Total Cholesterol (LBXSCH)",
    x6  = "Serum Calcium (LBXSCA)",
    x7  = "Serum Phosphorus (LBXSPH)",
    x8  = "Age (RIDAGEYR)",
    x9  = "Body Mass Index (BMXBMI)",
    x10 = "Glycohemoglobin (LBXGH)",
    x11 = "Waist Circumference (BMXWAIST)",
    x12 = "Systolic Blood Pressure (BPXOSY1)",
    x13 = "Sex (RIAGENDR)",
    x14 = "Liver Condition (MCQ160L)",
    x15 = "Diabetes Status (DIQ010)",
    x16 = "High Blood Pressure (BPQ020)",
    x17 = "Prescription Medicine Use (RXQ033)",
    x18 = "Race/Ethnicity (RIDRETH3)"
  )
  
  rf_imp_df <- data.frame(
    var = rownames(rf_imp),
    IncNodePurity = rf_imp[, "IncNodePurity"],
    row.names = NULL
  ) %>%
    mutate(label = var_labels[var]) %>%
    arrange(desc(IncNodePurity))
  
  print(rf_imp_df)
  
  ## Plot: variable importance
  p_imp <- ggplot(rf_imp_df, aes(x = reorder(label, IncNodePurity), y = IncNodePurity)) +
    geom_col(fill = "grey") +
    coord_flip() +
    xlab(NULL) +
    ylab("IncNodePurity") +
    # ggtitle("Random forest variable importance") +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 10),
      plot.title = element_text(face = "bold")
    )
  
  print(p_imp)
  
  ## ------------------------------------------------------------
  ## Surrogate regression tree on the original response scale
  ## ------------------------------------------------------------
  X_train_named <- X_train
  colnames(X_train_named) <- c(
    "Albumin", "TotProtein", "UricAcid", "Triglycerides",
    "Cholesterol", "Calcium", "Phosphorus", "Age",
    "BMI", "HbA1c", "Waist", "SysBP",
    "Sex", "LiverCond", "Diabetes", "HighBP", "RxMeds", "Race"
  )
  
  ## Shorten race/ethnicity labels for the plot
  levels(X_train_named$Race) <- c("MexAm", "OthHisp", "White", "Black", "Asian", "Multi")
  
  tree_fit <- rpart(
    y_raw ~ .,
    data = data.frame(X_train_named, y_raw = exp(y_train))
  )
  
  rpart.plot(
    tree_fit,
    type = 4,
    extra = 101,
    under = TRUE,
    fallen.leaves = FALSE,
    branch = 1,
    box.palette = 0,
    roundint = FALSE,
    digits = 3,
    faclen = 0,
    tweak = 1.2
  )
}

## ============================================================
## 10. Full-CSL: plotting testing set intervals
## ============================================================

## The Excel files contain the numerical results obtained from
## the Full-CSL testing set analysis (task = "full_test").
## These results were computed on the HPC cluster and saved
## separately for the full and outlier-removed data sets.
## The following code reproduces the corresponding figures
## without repeating the computationally expensive procedures.
##
## Set the working directory to the root of the CSL repository.

if (task == "plot_full_test"){
  if (remove_outliers) {
    files <- "Full-CSL-Testing Set Performance/results_full_csl_test_outlier_removed.xlsx"
  } else {
    files <- "Full-CSL-Testing Set Performance/results_full_csl_test_full_data.xlsx"
  }
  plot_test_df <- lapply(files, read_xlsx) %>%
    bind_rows() %>%
    mutate(
      y_true = as.numeric(y_true),
      y_pred = as.numeric(y_pred),
      L      = as.numeric(L),
      U      = as.numeric(U)
    ) %>%
    filter(!is.na(y_true), !is.na(y_pred), !is.na(L), !is.na(U)) %>%
    mutate(
      y_pred = round(y_pred, 6),
      L      = round(L, 5),
      U      = round(U, 5)
    ) %>%
    arrange(y_true) %>%
    mutate(
      order_id = row_number(),
      width    = U - L,
      mid      = (L + U) / 2
    )
  
  print(plot_test_df)
  
  ## Coverage and mean width
  coverage   <- mean(plot_test_df$y_true >= plot_test_df$L &
                       plot_test_df$y_true <= plot_test_df$U)
  mean_width <- mean(plot_test_df$width)
  
  cat(sprintf("Coverage:   %.3f\n", coverage))
  cat(sprintf("Mean width: %.4f\n", mean_width))
  
  p_all_test <- ggplot(plot_test_df, aes(x = order_id)) +
    geom_linerange(
      aes(ymin = L, ymax = U),
      color     = "blue",
      alpha     = 0.35,
      linewidth = 0.3
    ) +
    geom_point(
      aes(y = y_pred, shape = "Point prediction", color = "Point prediction"),
      size   = 1.4,
      stroke = 0.7
    ) +
    geom_point(
      aes(y = y_true, shape = "True value", color = "True value"),
      size  = 1.4,
      alpha = 0.85
    ) +
    scale_shape_manual(
      values = c("Point prediction" = 4, "True value" = 16)
    ) +
    scale_color_manual(
      values = c("Point prediction" = "red", "True value" = "darkturquoise")
    ) +
    labs(
      x     = "Ordered Testing Point",
      y     = "Serum creatinine (LBXSCR)",
      shape = NULL,
      color = NULL
    ) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "bottom")
  
  print(p_all_test)
}

## ============================================================
## 11. Full-CSL: plotting continuous covariate-specific intervals
## ============================================================

## The Excel files contain the numerical results obtained from
## the continuous covariate-specific Full-CSL analysis
## (task = "full_continuous").
## These results were computed on the HPC cluster and saved
## separately for the full and outlier-removed data sets.
## The following code reproduces the corresponding figures
## without repeating the computationally expensive procedures.
##
## Set the working directory to the root of the CSL repository.

if (task == "plot_full_continuous"){
  if (remove_outliers) {
    files <- "Full-CSL-Covariate-specific Analysis/results_full_csl_profiles_outlier_removed.xlsx"
  } else {
    files <- "Full-CSL-Covariate-specific Analysis/results_full_csl_profiles_full_data.xlsx"
  }
  short_var_labels <- c(
    x1  = "LBXSAL",
    x2  = "LBXSTP",
    x3  = "LBXSUA",
    x4  = "LBXSTR",
    x5  = "LBXSCH",
    x6  = "LBXSCA",
    x7  = "LBXSPH",
    x8  = "RIDAGEYR",
    x9  = "BMXBMI",
    x10 = "LBXGH",
    x11 = "BMXWAIST",
    x12 = "BPXOSY1"
  )
  
  var_order <- c("x8", "x9", "x11", "x12", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x10")
  label_order <- short_var_labels[var_order]  # ordered short labels
  
  obs_profile_plot_df_all <- lapply(files, function(f) {
    read_xlsx(f) %>%
      mutate(
        value   = as.numeric(value),
        pred    = as.numeric(pred),
        L       = as.numeric(L),
        U       = as.numeric(U),
        width   = as.numeric(width),
        var     = as.character(var),
        label   = as.character(label),
        profile = as.character(profile)
      )
  }) %>%
    bind_rows() %>%
    mutate(
      # Replace label with short abbreviation, ordered
      short_label = factor(short_var_labels[var], levels = label_order),
      profile = factor(profile, levels = c(
        "High observed profile",
        "Middle observed profile",
        "Low observed profile"
      ))
    )
  
  p_obs_profiles_full_facet_all <- ggplot(
    obs_profile_plot_df_all,
    aes(x = value)
  ) +
    geom_ribbon(
      aes(ymin = L, ymax = U, fill = "Prediction interval"),
      alpha = 0.32
    ) +
    geom_line(
      aes(y = L, colour = "Lower/upper bound"),
      linewidth = 0.9
    ) +
    geom_line(
      aes(y = U, colour = "Lower/upper bound"),
      linewidth = 0.9
    ) +
    geom_line(
      aes(y = pred, colour = "Point prediction"),
      linewidth = 0.9,
      linetype = "dashed"
    ) +
    facet_grid(profile ~ short_label, scales = "free_x") +
    scale_fill_manual(
      values = c("Prediction interval" = "#E8A6A1")
    ) +
    scale_colour_manual(
      values = c(
        "Lower/upper bound" = "blue",
        "Point prediction"  = "red"
      )
    ) +
    labs(
      x      = NULL,
      y      = "Prediction interval for serum creatinine (LBXSCR)",
      fill   = NULL,
      colour = NULL
    ) +
    theme_gray(base_size = 12) +
    coord_cartesian(ylim = c(0.3, 1.9)) +
    scale_y_continuous(breaks = c(0.5, 1.0, 1.5)) +
    theme(
      strip.text       = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey90", colour = "grey60", linewidth = 0.6),
      panel.grid.major = element_line(linewidth = 0.45, colour = "grey80"),
      panel.grid.minor = element_line(linewidth = 0.25, colour = "grey88"),
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(colour = "black"),
      panel.spacing    = unit(0.6, "lines"),
      legend.position  = "bottom"
    )
  
  print(p_obs_profiles_full_facet_all)
}

