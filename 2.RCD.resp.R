library(tidyverse)
library(glmnet)
library(pROC)
library(caret)
library(kernlab)
library(xgboost)
library(randomForest)
library(class)
library(naivebayes)

set.seed(123456)

response_col <- "Response"

prepare_dataset <- function(exp_mat, cli_df, geneset, response_col = "Response") {
  
  common_samples <- intersect(colnames(exp_mat), rownames(cli_df))
  
  exp_mat <- exp_mat[, common_samples, drop = FALSE]
  cli_df <- cli_df[common_samples, , drop = FALSE]
  
  cli_df <- cli_df[!is.na(cli_df[[response_col]]), , drop = FALSE]
  exp_mat <- exp_mat[, rownames(cli_df), drop = FALSE]
  
  cli_df[[response_col]] <- factor(
    cli_df[[response_col]],
    levels = c("NR", "R")
  )
  
  x <- t(exp_mat[geneset, , drop = FALSE])
  x <- as.data.frame(x, check.names = FALSE)
  
  dat <- cbind(x, Response = cli_df[[response_col]])
  dat <- dat[complete.cases(dat), , drop = FALSE]
  
  x <- as.matrix(dat[, geneset, drop = FALSE])
  mode(x) <- "numeric"
  
  y_factor <- factor(dat$Response, levels = c("NR", "R"))
  y_binary <- ifelse(y_factor == "R", 1, 0)
  
  return(list(
    x = x,
    y_factor = y_factor,
    y_binary = y_binary,
    sample_id = rownames(dat)
  ))
}

scale_by_training <- function(x_train, x_valid) {
  
  train_mean <- apply(x_train, 2, mean, na.rm = TRUE)
  train_sd <- apply(x_train, 2, sd, na.rm = TRUE)
  
  train_sd[is.na(train_sd) | train_sd == 0] <- 1
  
  x_train_scaled <- sweep(x_train, 2, train_mean, "-")
  x_train_scaled <- sweep(x_train_scaled, 2, train_sd, "/")
  
  x_valid_scaled <- sweep(x_valid, 2, train_mean, "-")
  x_valid_scaled <- sweep(x_valid_scaled, 2, train_sd, "/")
  
  return(list(
    x_train = x_train_scaled,
    x_valid = x_valid_scaled,
    center = train_mean,
    scale = train_sd
  ))
}

get_train_youden_cutoff <- function(y_true, prob) {
  
  prob <- as.numeric(prob)
  
  roc_obj <- pROC::roc(
    response = y_true,
    predictor = prob,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  
  cutoff <- pROC::coords(
    roc_obj,
    x = "best",
    best.method = "youden",
    ret = "threshold",
    transpose = FALSE
  )
  
  cutoff <- as.numeric(cutoff[1, 1])
  
  if (is.na(cutoff) || !is.finite(cutoff)) {
    cutoff <- 0.5
  }
  
  return(cutoff)
}

evaluate_binary_model <- function(y_true, prob, cutoff = 0.5) {
  
  prob <- as.numeric(prob)
  
  roc_obj <- pROC::roc(
    response = y_true,
    predictor = prob,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  
  pred_class <- ifelse(prob >= cutoff, 1, 0)
  
  accuracy <- mean(pred_class == y_true)
  sensitivity <- sum(pred_class == 1 & y_true == 1) / sum(y_true == 1)
  specificity <- sum(pred_class == 0 & y_true == 0) / sum(y_true == 0)
  balanced_accuracy <- mean(c(sensitivity, specificity), na.rm = TRUE)
  
  return(list(
    auc = as.numeric(pROC::auc(roc_obj)),
    accuracy = accuracy,
    sensitivity = sensitivity,
    specificity = specificity,
    balanced_accuracy = balanced_accuracy,
    cutoff = cutoff,
    roc = roc_obj,
    pred_class = pred_class,
    prob = prob
  ))
}

geneset <- intersect(c(geneset1, geneset2), rownames(train_exp))
geneset <- intersect(geneset, rownames(valid_exp))
geneset <- unique(geneset)

if (length(geneset) < 2) {
  stop("Too few overlapping genes between geneset and expression matrices.")
}

train_obj <- prepare_dataset(
  exp_mat = train_exp,
  cli_df = train_cli,
  geneset = geneset,
  response_col = response_col
)

valid_obj <- prepare_dataset(
  exp_mat = valid_exp,
  cli_df = valid_cli,
  geneset = geneset,
  response_col = response_col
)

x_train <- train_obj$x
y_train <- train_obj$y_binary
y_train_factor <- train_obj$y_factor

x_valid <- valid_obj$x
y_valid <- valid_obj$y_binary
y_valid_factor <- valid_obj$y_factor

if (length(unique(y_train)) < 2) {
  stop("The training cohort contains only one response class.")
}

if (length(unique(y_valid)) < 2) {
  stop("The validation cohort contains only one response class.")
}

scaler <- scale_by_training(
  x_train = x_train,
  x_valid = x_valid
)

x_train_scaled <- scaler$x_train
x_valid_scaled <- scaler$x_valid

feature_names <- make.names(colnames(x_train_scaled), unique = TRUE)
colnames(x_train_scaled) <- feature_names
colnames(x_valid_scaled) <- feature_names

x_train_df <- as.data.frame(x_train_scaled, check.names = FALSE)
x_valid_df <- as.data.frame(x_valid_scaled, check.names = FALSE)

y_train_caret <- factor(
  ifelse(y_train == 1, "R", "NR"),
  levels = c("R", "NR")
)

y_valid_caret <- factor(
  ifelse(y_valid == 1, "R", "NR"),
  levels = c("R", "NR")
)

min_class_n <- min(table(y_train_caret))

if (min_class_n < 3) {
  stop("Too few samples in at least one response class for reliable cross-validation.")
}

nfolds_use <- min(5, min_class_n)

fold_list <- caret::createFolds(
  y_train_caret,
  k = nfolds_use,
  returnTrain = FALSE
)

fold_id <- rep(NA_integer_, length(y_train))

for (i in seq_along(fold_list)) {
  fold_id[fold_list[[i]]] <- i
}

ctrl_auc <- caret::trainControl(
  method = "repeatedcv",
  number = nfolds_use,
  repeats = 3,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  allowParallel = TRUE
)

performance_list <- list()
model_list <- list()

set.seed(123456)

cv_lasso <- cv.glmnet(
  x = x_train_scaled,
  y = y_train,
  family = "binomial",
  alpha = 1,
  foldid = fold_id,
  type.measure = "auc",
  nlambda = 200
)

lasso_prob_train <- predict(
  cv_lasso,
  newx = x_train_scaled,
  s = "lambda.min",
  type = "response"
)

lasso_prob_valid <- predict(
  cv_lasso,
  newx = x_valid_scaled,
  s = "lambda.min",
  type = "response"
)

lasso_prob_train <- as.vector(lasso_prob_train)
lasso_prob_valid <- as.vector(lasso_prob_valid)

lasso_cutoff <- get_train_youden_cutoff(
  y_true = y_train,
  prob = lasso_prob_train
)

performance_list[["LASSO"]] <- evaluate_binary_model(
  y_true = y_valid,
  prob = lasso_prob_valid,
  cutoff = lasso_cutoff
)

model_list[["LASSO"]] <- cv_lasso

set.seed(123456)

cv_ridge <- cv.glmnet(
  x = x_train_scaled,
  y = y_train,
  family = "binomial",
  alpha = 0,
  foldid = fold_id,
  type.measure = "auc",
  nlambda = 200
)

ridge_prob_train <- predict(
  cv_ridge,
  newx = x_train_scaled,
  s = "lambda.min",
  type = "response"
)

ridge_prob_valid <- predict(
  cv_ridge,
  newx = x_valid_scaled,
  s = "lambda.min",
  type = "response"
)

ridge_prob_train <- as.vector(ridge_prob_train)
ridge_prob_valid <- as.vector(ridge_prob_valid)

ridge_cutoff <- get_train_youden_cutoff(
  y_true = y_train,
  prob = ridge_prob_train
)

performance_list[["Ridge"]] <- evaluate_binary_model(
  y_true = y_valid,
  prob = ridge_prob_valid,
  cutoff = ridge_cutoff
)

model_list[["Ridge"]] <- cv_ridge

set.seed(123456)

sigma_est <- as.numeric(kernlab::sigest(as.matrix(x_train_scaled)))[2]

svm_grid <- expand.grid(
  sigma = unique(sigma_est * c(0.25, 0.5, 1, 2, 4)),
  C = 2^seq(-3, 5, by = 1)
)

svm_model <- caret::train(
  x = x_train_df,
  y = y_train_caret,
  method = "svmRadial",
  metric = "ROC",
  tuneGrid = svm_grid,
  trControl = ctrl_auc
)

svm_prob_train <- predict(
  svm_model,
  newdata = x_train_df,
  type = "prob"
)[, "R"]

svm_prob_valid <- predict(
  svm_model,
  newdata = x_valid_df,
  type = "prob"
)[, "R"]

svm_cutoff <- get_train_youden_cutoff(
  y_true = y_train,
  prob = svm_prob_train
)

performance_list[["SVM"]] <- evaluate_binary_model(
  y_true = y_valid,
  prob = svm_prob_valid,
  cutoff = svm_cutoff
)

model_list[["SVM"]] <- svm_model

set.seed(123456)

xgb_train <- xgb.DMatrix(
  data = x_train_scaled,
  label = y_train
)

xgb_valid <- xgb.DMatrix(
  data = x_valid_scaled,
  label = y_valid
)

xgb_grid <- expand.grid(
  max_depth = c(2, 3, 4),
  eta = c(0.01, 0.03, 0.05),
  subsample = c(0.7, 0.9),
  colsample_bytree = c(0.7, 0.9),
  min_child_weight = c(1, 3),
  nrounds = c(50, 100, 200)
)

xgb_cv_results <- lapply(seq_len(nrow(xgb_grid)), function(i) {
  
  params_i <- list(
    booster = "gbtree",
    objective = "binary:logistic",
    eval_metric = "auc",
    max_depth = xgb_grid$max_depth[i],
    eta = xgb_grid$eta[i],
    subsample = xgb_grid$subsample[i],
    colsample_bytree = xgb_grid$colsample_bytree[i],
    min_child_weight = xgb_grid$min_child_weight[i]
  )
  
  cv_i <- xgb.cv(
    params = params_i,
    data = xgb_train,
    nrounds = xgb_grid$nrounds[i],
    nfold = nfolds_use,
    stratified = TRUE,
    early_stopping_rounds = 20,
    maximize = TRUE,
    verbose = 0
  )
  
  data.frame(
    max_depth = xgb_grid$max_depth[i],
    eta = xgb_grid$eta[i],
    subsample = xgb_grid$subsample[i],
    colsample_bytree = xgb_grid$colsample_bytree[i],
    min_child_weight = xgb_grid$min_child_weight[i],
    nrounds = xgb_grid$nrounds[i],
    best_iteration = cv_i$best_iteration,
    best_auc = cv_i$best_score
  )
})

xgb_cv_results <- do.call(rbind, xgb_cv_results)

best_xgb <- xgb_cv_results[which.max(xgb_cv_results$best_auc), ]

xgb_params <- list(
  booster = "gbtree",
  objective = "binary:logistic",
  eval_metric = "auc",
  max_depth = best_xgb$max_depth,
  eta = best_xgb$eta,
  subsample = best_xgb$subsample,
  colsample_bytree = best_xgb$colsample_bytree,
  min_child_weight = best_xgb$min_child_weight
)

xgb_model <- xgb.train(
  params = xgb_params,
  data = xgb_train,
  nrounds = best_xgb$best_iteration,
  verbose = 0
)

xgb_prob_train <- predict(
  xgb_model,
  newdata = xgb_train
)

xgb_prob_valid <- predict(
  xgb_model,
  newdata = xgb_valid
)

xgb_cutoff <- get_train_youden_cutoff(
  y_true = y_train,
  prob = xgb_prob_train
)

performance_list[["XGBoost"]] <- evaluate_binary_model(
  y_true = y_valid,
  prob = xgb_prob_valid,
  cutoff = xgb_cutoff
)

model_list[["XGBoost"]] <- xgb_model

set.seed(123456)

p <- ncol(x_train_scaled)

rf_grid <- expand.grid(
  mtry = unique(pmax(
    1,
    pmin(
      p,
      round(c(
        sqrt(p),
        p / 10,
        p / 5,
        p / 3,
        p / 2
      ))
    )
  ))
)

rf_model <- caret::train(
  x = x_train_df,
  y = y_train_caret,
  method = "rf",
  metric = "ROC",
  tuneGrid = rf_grid,
  trControl = ctrl_auc,
  ntree = 500,
  importance = TRUE
)

rf_prob_train <- predict(
  rf_model,
  newdata = x_train_df,
  type = "prob"
)[, "R"]

rf_prob_valid <- predict(
  rf_model,
  newdata = x_valid_df,
  type = "prob"
)[, "R"]

rf_cutoff <- get_train_youden_cutoff(
  y_true = y_train,
  prob = rf_prob_train
)

performance_list[["RF"]] <- evaluate_binary_model(
  y_true = y_valid,
  prob = rf_prob_valid,
  cutoff = rf_cutoff
)

model_list[["RF"]] <- rf_model

set.seed(123456)

max_k <- min(31, nrow(x_train_scaled) - 1)

knn_k <- seq(3, max_k, by = 2)

if (length(knn_k) == 0) {
  knn_k <- 1
}

knn_grid <- expand.grid(
  k = knn_k
)

knn_model <- caret::train(
  x = x_train_df,
  y = y_train_caret,
  method = "knn",
  metric = "ROC",
  tuneGrid = knn_grid,
  trControl = ctrl_auc
)

knn_prob_train <- predict(
  knn_model,
  newdata = x_train_df,
  type = "prob"
)[, "R"]

knn_prob_valid <- predict(
  knn_model,
  newdata = x_valid_df,
  type = "prob"
)[, "R"]

knn_cutoff <- get_train_youden_cutoff(
  y_true = y_train,
  prob = knn_prob_train
)

performance_list[["KNN"]] <- evaluate_binary_model(
  y_true = y_valid,
  prob = knn_prob_valid,
  cutoff = knn_cutoff
)

model_list[["KNN"]] <- knn_model

set.seed(123456)

nb_grid <- expand.grid(
  laplace = c(0, 0.5, 1),
  usekernel = c(TRUE, FALSE),
  adjust = c(0.5, 1, 2)
)

nb_model <- caret::train(
  x = x_train_df,
  y = y_train_caret,
  method = "naive_bayes",
  metric = "ROC",
  tuneGrid = nb_grid,
  trControl = ctrl_auc
)

nb_prob_train <- predict(
  nb_model,
  newdata = x_train_df,
  type = "prob"
)[, "R"]

nb_prob_valid <- predict(
  nb_model,
  newdata = x_valid_df,
  type = "prob"
)[, "R"]

nb_cutoff <- get_train_youden_cutoff(
  y_true = y_train,
  prob = nb_prob_train
)

performance_list[["NB"]] <- evaluate_binary_model(
  y_true = y_valid,
  prob = nb_prob_valid,
  cutoff = nb_cutoff
)

model_list[["NB"]] <- nb_model

model_performance <- do.call(rbind, lapply(names(performance_list), function(model_name) {
  data.frame(
    Model = model_name,
    AUC = performance_list[[model_name]]$auc,
    Accuracy = performance_list[[model_name]]$accuracy,
    Sensitivity = performance_list[[model_name]]$sensitivity,
    Specificity = performance_list[[model_name]]$specificity,
    Balanced_Accuracy = performance_list[[model_name]]$balanced_accuracy,
    Cutoff = performance_list[[model_name]]$cutoff
  )
}))

model_performance <- model_performance %>%
  arrange(desc(AUC))

print(model_performance)

roc_list <- lapply(performance_list, function(x) x$roc)

roc_df <- do.call(rbind, lapply(names(roc_list), function(model_name) {
  
  roc_obj <- roc_list[[model_name]]
  
  data.frame(
    fpr = 1 - roc_obj$specificities,
    tpr = roc_obj$sensitivities,
    model = model_name,
    auc = as.numeric(pROC::auc(roc_obj))
  )
  
}))

pred_df <- do.call(cbind, lapply(names(performance_list), function(model_name) {
  performance_list[[model_name]]$prob
}))

pred_df <- as.data.frame(pred_df)
colnames(pred_df) <- names(performance_list)

pred_df <- cbind(
  Sample = valid_obj$sample_id,
  Response = y_valid_factor,
  pred_df
)

print(head(pred_df))