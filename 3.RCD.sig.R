required_packages <- c(
  "dplyr",
  "survival",
  "parallel",
  "foreach",
  "doParallel",
  "glmnet",
  "CoxBoost",
  "snowfall",
  "caret",
  "randomForest",
  "Boruta",
  "spls",
  "infotheo",
  "randomForestSRC",
  "xgboost",
  "superpc",
  "plsRcox",
  "brms"
)

invisible(lapply(required_packages, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste0("Required package is not installed: ", pkg))
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))

set.seed(123456)

if (!exists("df")) {
  stop("Object df was not found. Required format: rows = genes, columns = samples.")
}

if (!exists("clinical")) {
  stop("Object clinical was not found. Required columns: OS and OS_event.")
}

if (!all(c("OS", "OS_event") %in% colnames(clinical))) {
  stop("clinical must contain OS and OS_event.")
}

clean_feature_names <- function(x) {
  make.names(gsub("-", ".", x), unique = TRUE)
}

safe_subset_matrix <- function(mat, genes) {
  genes <- intersect(genes, colnames(mat))
  if (length(genes) == 0) {
    stop("No valid genes remained after matching with the expression matrix.")
  }
  mat[, genes, drop = FALSE]
}

make_model_formula <- function(response, predictors) {
  reformulate(termlabels = predictors, response = response)
}

make_survival_dataset <- function(expr, clinical_data) {
  expr <- as.matrix(expr)
  mode(expr) <- "numeric"
  exp_df <- data.frame(t(expr), check.names = FALSE)
  cli <- data.frame(
    OS = clinical_data$OS,
    OS_event = clinical_data$OS_event,
    row.names = rownames(clinical_data),
    check.names = FALSE
  )
  cli <- na.omit(cli)
  cli$OS <- as.numeric(as.character(cli$OS))
  cli$OS_event <- as.numeric(as.character(cli$OS_event))
  cli <- cli[cli$OS > 0 & cli$OS_event %in% c(0, 1), c("OS", "OS_event"), drop = FALSE]
  common_samples <- intersect(rownames(cli), rownames(exp_df))
  if (length(common_samples) < 5) {
    stop("Too few matched samples between expression and clinical data.")
  }
  exp_df <- exp_df[common_samples, , drop = FALSE]
  cli <- cli[common_samples, , drop = FALSE]
  rt <- cbind(cli, exp_df)
  rt <- na.omit(rt)
  colnames(rt) <- c("OS", "OS_event", clean_feature_names(colnames(rt)[-(1:2)]))
  rt
}

fit_minmax <- function(train_df) {
  feature_df <- train_df[, -(1:2), drop = FALSE]
  mins <- vapply(feature_df, min, numeric(1), na.rm = TRUE)
  maxs <- vapply(feature_df, max, numeric(1), na.rm = TRUE)
  ranges <- maxs - mins
  zero_range <- ranges == 0 | is.na(ranges)
  ranges[zero_range] <- 1
  list(mins = mins, ranges = ranges, zero_range = zero_range)
}

apply_minmax <- function(data_df, norm_param) {
  feature_names <- intersect(names(norm_param$mins), colnames(data_df))
  out <- data_df[, c("OS", "OS_event", feature_names), drop = FALSE]
  for (gene in feature_names) {
    out[[gene]] <- (out[[gene]] - norm_param$mins[[gene]]) / norm_param$ranges[[gene]]
    out[[gene]][is.na(out[[gene]])] <- 0
  }
  out
}

fit_univariate_cox <- function(data_df, p_cutoff = 0.05, n_cores = max(1, parallel::detectCores() - 1)) {
  feature_names <- colnames(data_df)[-(1:2)]
  cl <- parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)
  on.exit({
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }, add = TRUE)
  res <- foreach::foreach(
    gene = feature_names,
    .combine = rbind,
    .packages = "survival"
  ) %dopar% {
    tmp <- data.frame(
      OS = data_df$OS,
      OS_event = data_df$OS_event,
      gene_value = data_df[[gene]]
    )
    fit <- tryCatch(
      survival::coxph(survival::Surv(OS, OS_event) ~ gene_value, data = tmp),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      return(NULL)
    }
    fit_sum <- summary(fit)
    p_value <- fit_sum$coefficients[, "Pr(>|z|)"]
    if (!is.na(p_value) && p_value < p_cutoff) {
      data.frame(
        id = gene,
        HR = exp(fit_sum$coefficients[, "coef"]),
        HR.95L = fit_sum$conf.int[, "lower .95"],
        HR.95H = fit_sum$conf.int[, "upper .95"],
        pvalue = p_value,
        stringsAsFactors = FALSE
      )
    } else {
      NULL
    }
  }
  if (is.null(res)) {
    res <- data.frame(
      id = character(),
      HR = numeric(),
      HR.95L = numeric(),
      HR.95H = numeric(),
      pvalue = numeric(),
      stringsAsFactors = FALSE
    )
  }
  res
}

select_glmnet_genes <- function(x, y, alpha_value, type_measure = "C", nfolds = 10, nlambda = 500) {
  cv_fit <- glmnet::cv.glmnet(
    x = x,
    y = y,
    family = "cox",
    type.measure = type_measure,
    nfolds = nfolds,
    alpha = alpha_value,
    nlambda = nlambda
  )
  fit <- glmnet::glmnet(
    x = x,
    y = y,
    family = "cox",
    alpha = alpha_value,
    nlambda = nlambda
  )
  lambda_min <- cv_fit$lambda.min
  coef_mat <- coef(fit, s = lambda_min)
  idx <- which(as.vector(coef_mat) != 0)
  selected_genes <- rownames(coef_mat)[idx]
  coef_df <- data.frame(
    Gene = selected_genes,
    Coefficient = as.vector(coef_mat)[idx],
    stringsAsFactors = FALSE
  )
  list(fit = fit, cv_fit = cv_fit, lambda = lambda_min, genes = selected_genes, coef = coef_df)
}

select_coxboost_genes <- function(x, time, status, n_cores = max(1, parallel::detectCores() - 1), maxstepno = 1000) {
  snowfall::sfInit(parallel = TRUE, cpus = n_cores)
  on.exit(snowfall::sfStop(), add = TRUE)
  penalty_fit <- CoxBoost::optimCoxBoostPenalty(
    time = time,
    status = status,
    x = x,
    trace = TRUE,
    parallel = TRUE
  )
  best_penalty <- penalty_fit$penalty
  cv_fit <- CoxBoost::cv.CoxBoost(
    time = time,
    status = status,
    x = x,
    maxstepno = maxstepno,
    K = 10,
    type = "verweij",
    penalty = best_penalty
  )
  best_stepno <- cv_fit$optimal.step
  fit <- CoxBoost::CoxBoost(
    time = time,
    status = status,
    x = x,
    stepno = best_stepno,
    penalty = best_penalty
  )
  coef_vec <- fit$coefficients[best_stepno, ]
  selected_genes <- fit$xnames[which(coef_vec != 0)]
  coef_df <- data.frame(
    Gene = selected_genes,
    Coefficient = coef_vec[which(coef_vec != 0)],
    stringsAsFactors = FALSE
  )
  list(
    fit = fit,
    genes = selected_genes,
    coef = coef_df,
    best_penalty = best_penalty,
    best_stepno = best_stepno
  )
}

select_svm_rfe_genes <- function(x, status, n_cores = max(1, parallel::detectCores() - 1)) {
  y <- factor(status, levels = c(0, 1), labels = c("alive", "dead"))
  cl <- parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)
  on.exit({
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }, add = TRUE)
  ctrl <- caret::rfeControl(
    functions = caret::treebagFuncs,
    method = "cv",
    number = 10,
    allowParallel = TRUE
  )
  fit <- caret::rfe(
    x = x,
    y = y,
    sizes = seq_len(ncol(x)),
    rfeControl = ctrl,
    metric = "Accuracy"
  )
  list(fit = fit, genes = caret::predictors(fit))
}

select_boruta_genes <- function(train_df) {
  boruta_df <- train_df[, -1, drop = FALSE]
  boruta_df$OS_event <- factor(boruta_df$OS_event, levels = c(0, 1), labels = c("alive", "dead"))
  fit <- Boruta::Boruta(OS_event ~ ., data = boruta_df, doTrace = 2, pValue = 0.01, maxRuns = 1000)
  genes <- Boruta::getSelectedAttributes(fit, withTentative = FALSE)
  list(fit = fit, genes = genes)
}

select_spls_genes <- function(train_df) {
  x <- as.matrix(train_df[, -(1:2), drop = FALSE])
  y <- as.matrix(train_df$OS)
  fit <- spls::spls(
    x = x,
    y = y,
    K = 4,
    eta = 0.8,
    kappa = 0.5,
    select = "pls2",
    fit = "simpls",
    scale.x = TRUE,
    scale.y = FALSE,
    eps = 1e-4,
    maxstep = 100,
    trace = TRUE
  )
  coef_mat <- coef(fit)
  genes <- rownames(coef_mat)[as.vector(coef_mat) != 0]
  list(fit = fit, genes = unique(genes))
}

select_mi_genes <- function(train_df, top_n = 20, nbins = 10) {
  gene_df <- train_df[, -(1:2), drop = FALSE]
  time_discretized <- infotheo::discretize(train_df$OS, disc = "equalfreq", nbins = nbins)[, 1]
  combined_target <- factor(paste0(time_discretized, "_", train_df$OS_event))
  genes_discretized <- as.data.frame(lapply(gene_df, function(x) {
    infotheo::discretize(x, disc = "equalfreq", nbins = nbins)[, 1]
  }))
  mi_scores <- vapply(seq_len(ncol(genes_discretized)), function(i) {
    infotheo::mutinformation(combined_target, genes_discretized[[i]])
  }, numeric(1))
  mi_df <- data.frame(
    Gene = colnames(gene_df),
    MI = mi_scores,
    stringsAsFactors = FALSE
  )
  mi_df <- mi_df[order(mi_df$MI, decreasing = TRUE), , drop = FALSE]
  genes <- head(mi_df$Gene, min(top_n, nrow(mi_df)))
  list(scores = mi_df, genes = genes)
}

select_rsf_genes <- function(train_df, top_n = 20) {
  tuned <- randomForestSRC::tune.rfsrc(
    formula = survival::Surv(OS, OS_event) ~ .,
    data = train_df,
    mtryStart = max(1, floor((ncol(train_df) - 2) / 2)),
    nodesizeTry = c(1:9, seq(10, 100, by = 5)),
    ntreeTry = 1000,
    sampsize = function(x) min(x * 0.632, max(150, x^(3/4))),
    nsplit = 10,
    stepFactor = 1.25,
    improve = 1e-3,
    strikeout = 3,
    maxIter = 25,
    trace = TRUE,
    doBest = TRUE
  )
  best_index <- which.min(tuned[["results"]][, "err"])
  best_nodesize <- tuned[["results"]][best_index, "nodesize"]
  best_mtry <- tuned[["results"]][best_index, "mtry"]
  fit <- randomForestSRC::rfsrc(
    formula = survival::Surv(OS, OS_event) ~ .,
    data = train_df,
    importance = TRUE,
    forest = TRUE,
    ntree = 1000,
    mtry = best_mtry,
    nodesize = best_nodesize
  )
  importance_df <- data.frame(Importance = fit[["importance"]])
  importance_df$Gene <- rownames(importance_df)
  importance_df <- importance_df[order(importance_df$Importance, decreasing = TRUE), , drop = FALSE]
  genes <- head(importance_df$Gene, min(top_n, nrow(importance_df)))
  list(
    fit = fit,
    genes = genes,
    importance = importance_df,
    best_nodesize = best_nodesize,
    best_mtry = best_mtry
  )
}

select_xgboost_genes <- function(train_df, top_n = 20) {
  x <- as.matrix(train_df[, -(1:2), drop = FALSE])
  y <- ifelse(train_df$OS_event == 1, train_df$OS, -train_df$OS)
  dtrain <- xgboost::xgb.DMatrix(data = x, label = y)
  params <- list(
    booster = "gbtree",
    objective = "survival:cox",
    eval_metric = "cox-nloglik",
    eta = 0.01,
    max_depth = 6,
    subsample = 0.5,
    colsample_bytree = 0.5
  )
  fit <- xgboost::xgb.train(params = params, data = dtrain, nrounds = 500, verbose = 2)
  importance_df <- xgboost::xgb.importance(feature_names = colnames(x), model = fit)
  genes <- head(importance_df$Feature, min(top_n, nrow(importance_df)))
  list(fit = fit, genes = genes, importance = importance_df)
}

make_gene_sets <- function(x_train, feature_vectors) {
  out <- list(All = colnames(x_train))
  for (nm in names(feature_vectors)) {
    genes <- intersect(feature_vectors[[nm]], colnames(x_train))
    if (length(genes) > 0) {
      out[[nm]] <- genes
    }
  }
  out
}

predict_glmnet_risk <- function(x_train, y_train, x_internal, x_external, gene_sets, alpha_value, label) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    x1 <- x_train[, genes, drop = FALSE]
    x2 <- x_internal[, genes, drop = FALSE]
    x3 <- x_external[, genes, drop = FALSE]
    fit <- glmnet::glmnet(x1, y_train, family = "cox", alpha = alpha_value, nlambda = 500)
    cv_fit <- glmnet::cv.glmnet(x1, y_train, family = "cox", type.measure = "C", nfolds = 10, alpha = alpha_value)
    lambda_min <- cv_fit$lambda.min
    coef_mat <- coef(fit, s = lambda_min)
    idx <- which(as.vector(coef_mat) != 0)
    coef_df <- data.frame(
      Gene = rownames(coef_mat)[idx],
      Coefficient = as.vector(coef_mat)[idx],
      stringsAsFactors = FALSE
    )
    out[[gene_set_name]] <- list(
      train = as.vector(predict(fit, newx = x1, s = lambda_min, type = "link")),
      internal_validation = as.vector(predict(fit, newx = x2, s = lambda_min, type = "link")),
      external_validation = as.vector(predict(fit, newx = x3, s = lambda_min, type = "link")),
      fit = fit,
      lambda = lambda_min,
      coefficient = coef_df,
      model = label
    )
  }
  out
}

predict_coxboost_risk <- function(train_data, internal_data, external_data, gene_sets, n_cores = max(1, parallel::detectCores() - 1)) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    x1 <- as.matrix(train_data[, genes, drop = FALSE])
    x2 <- as.matrix(internal_data[, genes, drop = FALSE])
    x3 <- as.matrix(external_data[, genes, drop = FALSE])
    snowfall::sfInit(parallel = TRUE, cpus = n_cores)
    pen <- tryCatch({
      CoxBoost::optimCoxBoostPenalty(
        time = train_data$OS,
        status = train_data$OS_event,
        x = x1,
        trace = TRUE,
        parallel = TRUE
      )
    }, finally = {
      snowfall::sfStop()
    })
    best_penalty <- pen$penalty
    cv_fit <- CoxBoost::cv.CoxBoost(
      time = train_data$OS,
      status = train_data$OS_event,
      x = x1,
      maxstepno = 500,
      K = 10,
      type = "verweij",
      penalty = best_penalty
    )
    best_stepno <- cv_fit$optimal.step
    fit <- CoxBoost::CoxBoost(
      time = train_data$OS,
      status = train_data$OS_event,
      x = x1,
      stepno = best_stepno,
      penalty = best_penalty
    )
    coef_vec <- fit$coefficients[best_stepno, ]
    selected <- which(coef_vec != 0)
    coef_df <- data.frame(
      Gene = fit$xnames[selected],
      Coefficient = coef_vec[selected],
      stringsAsFactors = FALSE
    )
    out[[gene_set_name]] <- list(
      train = as.vector(predict(fit, newdata = x1, type = "lp")),
      internal_validation = as.vector(predict(fit, newdata = x2, type = "lp")),
      external_validation = as.vector(predict(fit, newdata = x3, type = "lp")),
      fit = fit,
      best_penalty = best_penalty,
      best_stepno = best_stepno,
      coefficient = coef_df
    )
  }
  out
}

predict_superpc_risk <- function(train_data, internal_data, external_data, gene_sets, n_cores = max(1, parallel::detectCores() - 1)) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    x1 <- as.matrix(train_data[, genes, drop = FALSE])
    x2 <- as.matrix(internal_data[, genes, drop = FALSE])
    x3 <- as.matrix(external_data[, genes, drop = FALSE])
    train_list <- list(
      x = t(x1),
      y = train_data$OS,
      censoring.status = train_data$OS_event,
      featurenames = genes
    )
    internal_list <- list(
      x = t(x2),
      y = internal_data$OS,
      censoring.status = internal_data$OS_event,
      featurenames = genes
    )
    external_list <- list(
      x = t(x3),
      y = external_data$OS,
      censoring.status = external_data$OS_event,
      featurenames = genes
    )
    param_grid <- expand.grid(s0_perc = seq(0, 1, by = 0.1), n_components = 1)
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    grid_results <- tryCatch({
      foreach::foreach(
        idx = seq_len(nrow(param_grid)),
        .combine = rbind,
        .packages = c("superpc", "survival")
      ) %dopar% {
        s0_perc <- param_grid$s0_perc[idx]
        n_components <- param_grid$n_components[idx]
        fit <- superpc::superpc.train(data = train_list, type = "survival", s0.perc = s0_perc)
        cv_fit <- superpc::superpc.cv(fit = fit, data = train_list, n.fold = 10, n.threshold = 100)
        threshold <- cv_fit$thresholds[which.max(cv_fit$scor[1, ])]
        pred <- superpc::superpc.predict(
          object = fit,
          data = train_list,
          newdata = train_list,
          threshold = threshold,
          n.components = n_components
        )$v.pred
        cox_fit <- survival::coxph(survival::Surv(train_list$y, train_list$censoring.status) ~ pred)
        data.frame(
          cindex = summary(cox_fit)$concordance[1],
          threshold = threshold,
          s0_perc = s0_perc,
          n_components = n_components
        )
      }
    }, finally = {
      parallel::stopCluster(cl)
      foreach::registerDoSEQ()
    })
    best_row <- grid_results[which.max(grid_results$cindex), , drop = FALSE]
    fit <- superpc::superpc.train(data = train_list, type = "survival", s0.perc = best_row$s0_perc)
    out[[gene_set_name]] <- list(
      train = as.vector(superpc::superpc.predict(fit, train_list, train_list, best_row$threshold, best_row$n_components)$v.pred),
      internal_validation = as.vector(superpc::superpc.predict(fit, train_list, internal_list, best_row$threshold, best_row$n_components)$v.pred),
      external_validation = as.vector(superpc::superpc.predict(fit, train_list, external_list, best_row$threshold, best_row$n_components)$v.pred),
      fit = fit,
      optimal_threshold = best_row$threshold,
      optimal_s0_perc = best_row$s0_perc,
      optimal_n_components = best_row$n_components,
      parameter_grid = grid_results
    )
  }
  out
}

predict_svm_risk <- function(train_data, internal_data, external_data, gene_sets, n_cores = max(1, parallel::detectCores() - 1)) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    selected_columns <- c("OS", "OS_event", genes)
    data_train <- train_data[, selected_columns, drop = FALSE]
    data_internal <- internal_data[, selected_columns, drop = FALSE]
    data_external <- external_data[, selected_columns, drop = FALSE]
    data_train$OS_event <- factor(data_train$OS_event, levels = c(0, 1), labels = c("alive", "dead"))
    data_internal$OS_event <- factor(data_internal$OS_event, levels = c(0, 1), labels = c("alive", "dead"))
    data_external$OS_event <- factor(data_external$OS_event, levels = c(0, 1), labels = c("alive", "dead"))
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    on.exit({
      try(parallel::stopCluster(cl), silent = TRUE)
      foreach::registerDoSEQ()
    }, add = TRUE)
    train_control <- caret::trainControl(
      method = "cv",
      number = 10,
      classProbs = TRUE,
      allowParallel = TRUE,
      savePredictions = "final",
      summaryFunction = caret::twoClassSummary
    )
    kernels <- c("svmLinear", "svmRadial")
    perf <- data.frame(Kernel = character(), AUC = numeric(), stringsAsFactors = FALSE)
    best_list <- list()
    model_formula <- make_model_formula("OS_event", genes)
    for (kernel in kernels) {
      if (kernel == "svmLinear") {
        tune_grid <- expand.grid(C = seq(0.001, 1, length.out = 10))
      } else {
        tune_grid <- expand.grid(C = seq(0.001, 1, length.out = 10), sigma = seq(0.001, 1, length.out = 10))
      }
      model <- caret::train(
        model_formula,
        data = data_train,
        method = kernel,
        trControl = train_control,
        tuneGrid = tune_grid,
        metric = "ROC",
        control = list(maxIter = 10000)
      )
      auc_value <- max(model$results$ROC, na.rm = TRUE)
      best_param <- model$bestTune
      best_param$Kernel <- kernel
      best_param$AUC <- auc_value
      best_list[[kernel]] <- best_param
      perf <- rbind(perf, data.frame(Kernel = kernel, AUC = auc_value))
    }
    best_kernel <- perf$Kernel[which.max(perf$AUC)]
    best_param <- best_list[[best_kernel]]
    if (best_kernel == "svmLinear") {
      tune_grid <- expand.grid(C = best_param$C)
    } else {
      tune_grid <- expand.grid(C = best_param$C, sigma = best_param$sigma)
    }
    fit <- caret::train(
      model_formula,
      data = data_train,
      method = best_kernel,
      trControl = train_control,
      tuneGrid = tune_grid,
      metric = "ROC",
      control = list(maxIter = 10000)
    )
    out[[gene_set_name]] <- list(
      train = as.vector(predict(fit, newdata = data_train, type = "prob")[, "dead"]),
      internal_validation = as.vector(predict(fit, newdata = data_internal, type = "prob")[, "dead"]),
      external_validation = as.vector(predict(fit, newdata = data_external, type = "prob")[, "dead"]),
      fit = fit,
      best_kernel = best_kernel,
      best_parameters = best_param,
      performance = perf
    )
    try(parallel::stopCluster(cl), silent = TRUE)
    foreach::registerDoSEQ()
  }
  out
}

predict_rsf_risk <- function(train_data, internal_data, external_data, gene_sets) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    selected_columns <- c("OS", "OS_event", genes)
    data_train <- train_data[, selected_columns, drop = FALSE]
    data_internal <- internal_data[, selected_columns, drop = FALSE]
    data_external <- external_data[, selected_columns, drop = FALSE]
    tuned <- randomForestSRC::tune.rfsrc(
      formula = survival::Surv(OS, OS_event) ~ .,
      data = data_train,
      mtryStart = max(1, floor(length(genes) / 3)),
      nodesizeTry = seq(30, 100, by = 5),
      ntreeTry = 1000,
      sampsize = function(x) min(x * 0.632, max(150, x^(3/4))),
      nsplit = 10,
      stepFactor = 1.25,
      improve = 1e-3,
      strikeout = 3,
      maxIter = 25,
      trace = TRUE,
      doBest = TRUE,
      nsplitCross = 10
    )
    best_index <- which.min(tuned[["results"]][, "err"])
    best_nodesize <- tuned[["results"]][best_index, "nodesize"]
    best_mtry <- tuned[["results"]][best_index, "mtry"]
    fit <- randomForestSRC::rfsrc(
      formula = survival::Surv(OS, OS_event) ~ .,
      data = data_train,
      importance = TRUE,
      forest = TRUE,
      ntree = 1000,
      mtry = best_mtry,
      nodesize = best_nodesize
    )
    vimp <- randomForestSRC::var.select(fit)
    out[[gene_set_name]] <- list(
      train = as.vector(predict(fit, newdata = data_train)$predicted),
      internal_validation = as.vector(predict(fit, newdata = data_internal)$predicted),
      external_validation = as.vector(predict(fit, newdata = data_external)$predicted),
      fit = fit,
      best_nodesize = best_nodesize,
      best_mtry = best_mtry,
      vimp = vimp,
      genes = vimp$topvars
    )
  }
  out
}

predict_xgboost_risk <- function(train_data, internal_data, external_data, gene_sets) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    x1 <- as.matrix(train_data[, genes, drop = FALSE])
    x2 <- as.matrix(internal_data[, genes, drop = FALSE])
    x3 <- as.matrix(external_data[, genes, drop = FALSE])
    y1 <- ifelse(train_data$OS_event == 1, train_data$OS, -train_data$OS)
    y2 <- ifelse(internal_data$OS_event == 1, internal_data$OS, -internal_data$OS)
    y3 <- ifelse(external_data$OS_event == 1, external_data$OS, -external_data$OS)
    d1 <- xgboost::xgb.DMatrix(data = x1, label = y1)
    d2 <- xgboost::xgb.DMatrix(data = x2, label = y2)
    d3 <- xgboost::xgb.DMatrix(data = x3, label = y3)
    params <- list(
      booster = "gbtree",
      objective = "survival:cox",
      eval_metric = "cox-nloglik",
      eta = 0.01,
      max_depth = 1,
      subsample = 0.8,
      colsample_bytree = 0.8
    )
    fit <- xgboost::xgb.train(params = params, data = d1, nrounds = 500, verbose = 2)
    out[[gene_set_name]] <- list(
      train = as.vector(predict(fit, d1)),
      internal_validation = as.vector(predict(fit, d2)),
      external_validation = as.vector(predict(fit, d3)),
      fit = fit
    )
  }
  out
}

predict_plsrcox_risk <- function(train_data, internal_data, external_data, gene_sets) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    x1 <- as.matrix(train_data[, genes, drop = FALSE])
    x2 <- as.matrix(internal_data[, genes, drop = FALSE])
    x3 <- as.matrix(external_data[, genes, drop = FALSE])
    fit <- plsRcox::plsRcox(
      Xplan = x1,
      time = train_data$OS,
      event = train_data$OS_event,
      nt = min(5, ncol(x1)),
      scaleX = TRUE,
      scaleY = FALSE,
      verbose = TRUE
    )
    out[[gene_set_name]] <- list(
      train = as.vector(predict(fit, x1)),
      internal_validation = as.vector(predict(fit, x2)),
      external_validation = as.vector(predict(fit, x3)),
      fit = fit
    )
  }
  out
}

predict_bayesian_cox_risk <- function(train_data, internal_data, external_data, gene_sets) {
  out <- list()
  pb <- txtProgressBar(min = 0, max = length(gene_sets), style = 3)
  on.exit(close(pb), add = TRUE)
  for (i in seq_along(gene_sets)) {
    setTxtProgressBar(pb, i)
    gene_set_name <- names(gene_sets)[i]
    genes <- gene_sets[[i]]
    data_train <- train_data[, c("OS", "OS_event", genes), drop = FALSE]
    data_train$censoring_status <- 1 - data_train$OS_event
    model_formula <- brms::bf(as.formula(paste0("OS | cens(censoring_status) ~ ", paste(genes, collapse = " + "))))
    priors <- c(brms::set_prior("normal(0, 5)", class = "b"))
    fit <- brms::brm(
      formula = model_formula,
      data = data_train,
      family = brms::cox(),
      prior = priors,
      chains = 4,
      iter = 2000,
      warmup = 1000,
      seed = 123
    )
    coef_mat <- brms::fixef(fit)
    coef_names <- rownames(coef_mat)
    coef_names <- coef_names[coef_names %in% genes]
    coefficients <- coef_mat[coef_names, "Estimate"]
    train_exp <- as.matrix(train_data[, coef_names, drop = FALSE])
    internal_exp <- as.matrix(internal_data[, coef_names, drop = FALSE])
    external_exp <- as.matrix(external_data[, coef_names, drop = FALSE])
    out[[gene_set_name]] <- list(
      train = as.vector(train_exp %*% coefficients),
      internal_validation = as.vector(internal_exp %*% coefficients),
      external_validation = as.vector(external_exp %*% coefficients),
      fit = fit,
      coefficients = coefficients
    )
  }
  out
}

rt <- make_survival_dataset(df, clinical)

outTab <- fit_univariate_cox(rt, p_cutoff = 0.05)
unicox_genes <- outTab$id

if (length(unicox_genes) == 0) {
  stop("No significant genes were identified by univariate Cox analysis.")
}

rt <- rt[, c("OS", "OS_event", unicox_genes), drop = FALSE]

sample_indices <- sample(seq_len(nrow(rt)), size = floor(0.7 * nrow(rt)))
train_data <- rt[sample_indices, , drop = FALSE]
internal_validation_data <- rt[-sample_indices, , drop = FALSE]

if (exists("TCGA_ALL_OS_EXP")) {
  external_validation_data <- TCGA_ALL_OS_EXP
  colnames(external_validation_data) <- c("OS", "OS_event", clean_feature_names(colnames(external_validation_data)[-(1:2)]))
  external_validation_data <- external_validation_data[, intersect(colnames(rt), colnames(external_validation_data)), drop = FALSE]
  missing_external_genes <- setdiff(colnames(rt), colnames(external_validation_data))
  if (length(missing_external_genes) > 0) {
    stop(paste0("External validation data is missing required genes: ", paste(missing_external_genes, collapse = ", ")))
  }
  external_validation_data <- external_validation_data[, colnames(rt), drop = FALSE]
} else {
  external_validation_data <- internal_validation_data
  message("TCGA_ALL_OS_EXP was not found. Internal validation data was reused as external_validation_data.")
}

norm_param <- fit_minmax(train_data)
train_data <- apply_minmax(train_data, norm_param)
internal_validation_data <- apply_minmax(internal_validation_data, norm_param)
external_validation_data <- apply_minmax(external_validation_data, norm_param)

x_train <- as.matrix(train_data[, -(1:2), drop = FALSE])
y_train <- survival::Surv(train_data$OS, train_data$OS_event)

x_internal_validation <- as.matrix(internal_validation_data[, -(1:2), drop = FALSE])
y_internal_validation <- survival::Surv(internal_validation_data$OS, internal_validation_data$OS_event)

x_external_validation <- as.matrix(external_validation_data[, -(1:2), drop = FALSE])
y_external_validation <- survival::Surv(external_validation_data$OS, external_validation_data$OS_event)

Lasso_result <- select_glmnet_genes(x_train, y_train, alpha_value = 1, nlambda = 100)
Lasso_Gene <- Lasso_result$genes

alpha_values <- seq(0.1, 0.9, by = 0.1)
Enet_results <- list()
for (alpha_value in alpha_values) {
  Enet_results[[paste0("Enet_alpha_", alpha_value)]] <- select_glmnet_genes(
    x_train,
    y_train,
    alpha_value = alpha_value,
    nlambda = 500
  )
}

Enet_alpha_0.1_Gene <- Enet_results[["Enet_alpha_0.1"]]$genes
Enet_alpha_0.2_Gene <- Enet_results[["Enet_alpha_0.2"]]$genes
Enet_alpha_0.3_Gene <- Enet_results[["Enet_alpha_0.3"]]$genes
Enet_alpha_0.4_Gene <- Enet_results[["Enet_alpha_0.4"]]$genes
Enet_alpha_0.5_Gene <- Enet_results[["Enet_alpha_0.5"]]$genes
Enet_alpha_0.6_Gene <- Enet_results[["Enet_alpha_0.6"]]$genes
Enet_alpha_0.7_Gene <- Enet_results[["Enet_alpha_0.7"]]$genes
Enet_alpha_0.8_Gene <- Enet_results[["Enet_alpha_0.8"]]$genes
Enet_alpha_0.9_Gene <- Enet_results[["Enet_alpha_0.9"]]$genes

Coxboost_result <- select_coxboost_genes(x_train, train_data$OS, train_data$OS_event)
Coxboost_Gene <- Coxboost_result$genes

SVM_RFE_result <- select_svm_rfe_genes(x_train, train_data$OS_event)
SVM_RFE_Gene <- SVM_RFE_result$genes

Boruta_result <- select_boruta_genes(train_data)
Boruta_Gene <- Boruta_result$genes

SPLS_result <- select_spls_genes(train_data)
SPLS_Gene <- SPLS_result$genes

MI_result <- select_mi_genes(train_data, top_n = 20)
MI_Gene <- MI_result$genes

RSF_result <- select_rsf_genes(train_data, top_n = 20)
RSF_Gene <- RSF_result$genes

XGboost_result <- select_xgboost_genes(train_data, top_n = 20)
XGboost_Gene <- XGboost_result$genes

feature_vectors <- list(
  Lasso = Lasso_Gene,
  Enet_alpha_0.2 = Enet_alpha_0.2_Gene,
  Enet_alpha_0.4 = Enet_alpha_0.4_Gene,
  Enet_alpha_0.6 = Enet_alpha_0.6_Gene,
  Enet_alpha_0.8 = Enet_alpha_0.8_Gene,
  Coxboost = Coxboost_Gene,
  SVM_RFE = SVM_RFE_Gene,
  Boruta = Boruta_Gene,
  SPLS = SPLS_Gene,
  MI = MI_Gene,
  RSF = RSF_Gene,
  XGboost = XGboost_Gene
)

duplicate_names <- character()
for (i in seq_len(length(feature_vectors) - 1)) {
  for (j in (i + 1):length(feature_vectors)) {
    if (identical(feature_vectors[[i]], feature_vectors[[j]])) {
      duplicate_names <- c(duplicate_names, paste(names(feature_vectors)[i], "and", names(feature_vectors)[j], "are identical"))
    }
  }
}

if (length(duplicate_names) > 0) {
  cat("Identical feature vectors were detected:\n")
  cat(paste(duplicate_names, collapse = "\n"), "\n")
} else {
  cat("No identical feature vectors were detected.\n")
}

gene_sets_lasso <- make_gene_sets(
  x_train,
  list(
    Coxboost = Coxboost_Gene,
    SVM_RFE = SVM_RFE_Gene,
    Boruta = Boruta_Gene,
    SPLS = SPLS_Gene,
    MI = MI_Gene,
    RSF = RSF_Gene,
    XGboost = XGboost_Gene
  )
)

gene_sets_general <- make_gene_sets(x_train, feature_vectors)

Lasso_Risk_Scores <- predict_glmnet_risk(
  x_train,
  y_train,
  x_internal_validation,
  x_external_validation,
  gene_sets_lasso,
  alpha_value = 1,
  label = "Lasso"
)

Ridge_Risk_Scores <- predict_glmnet_risk(
  x_train,
  y_train,
  x_internal_validation,
  x_external_validation,
  gene_sets_general[names(gene_sets_general) != "Lasso"],
  alpha_value = 0,
  label = "Ridge"
)

Enet_Risk_Scores <- list()
for (alpha_value in c(0.2, 0.4, 0.6, 0.8)) {
  Enet_Risk_Scores[[paste0("Enet_alpha_", alpha_value)]] <- predict_glmnet_risk(
    x_train,
    y_train,
    x_internal_validation,
    x_external_validation,
    list(All = colnames(x_train)),
    alpha_value = alpha_value,
    label = paste0("Enet_alpha_", alpha_value)
  )
}

Coxboost_Risk_Scores <- predict_coxboost_risk(
  train_data,
  internal_validation_data,
  external_validation_data,
  gene_sets_general
)

SuperPC_Risk_Scores <- predict_superpc_risk(
  train_data,
  internal_validation_data,
  external_validation_data,
  gene_sets_general
)

SVM_Risk_Scores <- predict_svm_risk(
  train_data,
  internal_validation_data,
  external_validation_data,
  gene_sets_general
)

RSF_Risk_Scores <- predict_rsf_risk(
  train_data,
  internal_validation_data,
  external_validation_data,
  gene_sets_general
)

XGboost_Risk_Scores <- predict_xgboost_risk(
  train_data,
  internal_validation_data,
  external_validation_data,
  gene_sets_general
)

plsRcox_Risk_Scores <- predict_plsrcox_risk(
  train_data,
  internal_validation_data,
  external_validation_data,
  gene_sets_general
)

BayesianCox_Risk_Scores <- predict_bayesian_cox_risk(
  train_data,
  internal_validation_data,
  external_validation_data,
  gene_sets_general
)
