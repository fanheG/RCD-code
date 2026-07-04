library(NMF)
library(GSVA)
library(tidyverse)
library(dplyr)
library(openxlsx)
library(doParallel)
library(nnls)
library(foreach)

set.seed(123456)

if (!exists("df")) {
  stop("Please provide the training expression matrix df. Required format: rows = genes, columns = samples.")
}

if (is.null(rownames(df)) || is.null(colnames(df))) {
  stop("df must have both gene row names and sample column names.")
}

Gene <- openxlsx::read.xlsx(
  "Supplementary Table.xlsx",
  sheet = "Supplementary Table S3"
)

set_names <- colnames(Gene)

geneSet <- list()

for (i in set_names) {
  x <- as.character(Gene[[i]])
  x <- x[!is.na(x)]
  x <- x[nchar(x) != 0]
  x <- unique(x)
  geneSet[[i]] <- x
}

geneSet <- geneSet[lengths(geneSet) > 0]

if (length(geneSet) < 2) {
  stop("Too few valid RCD pathways. Please check Supplementary Table S3.")
}

fit_pathway_minmax <- function(mat) {
  
  mat <- as.matrix(mat)
  mode(mat) <- "numeric"
  
  if (is.null(rownames(mat))) {
    stop("The matrix must have pathway row names.")
  }
  
  if (is.null(colnames(mat))) {
    stop("The matrix must have sample column names.")
  }
  
  row_min <- apply(mat, 1, min, na.rm = TRUE)
  row_max <- apply(mat, 1, max, na.rm = TRUE)
  row_range <- row_max - row_min
  
  zero_range <- row_range == 0 | is.na(row_range)
  
  if (any(zero_range)) {
    message(
      "Note: ",
      sum(zero_range),
      " pathways show no variation in the training cohort. These pathways will contribute little to NMF after normalization."
    )
  }
  
  row_range[zero_range] <- 1
  
  mat_norm <- sweep(mat, 1, row_min, "-")
  mat_norm <- sweep(mat_norm, 1, row_range, "/")
  
  mat_norm[is.na(mat_norm)] <- 0
  mat_norm[mat_norm < 0] <- 0
  
  norm_param <- data.frame(
    pathway = rownames(mat),
    min = row_min,
    max = row_max,
    range = row_range,
    zero_range = zero_range,
    row.names = rownames(mat),
    check.names = FALSE
  )
  
  return(list(
    V_norm = mat_norm,
    norm_param = norm_param
  ))
}

apply_train_pathway_minmax <- function(
    mat,
    norm_param_train,
    pathway_order,
    clip = TRUE
) {
  
  mat <- as.matrix(mat)
  mode(mat) <- "numeric"
  
  if (is.null(rownames(mat))) {
    stop("The external ssGSEA matrix must have pathway row names.")
  }
  
  if (is.null(colnames(mat))) {
    stop("The external ssGSEA matrix must have sample column names.")
  }
  
  missing_pathways <- setdiff(pathway_order, rownames(mat))
  
  if (length(missing_pathways) > 0) {
    stop(
      paste0(
        "The external ssGSEA matrix is missing the following training RCD pathways: ",
        paste(missing_pathways, collapse = ", ")
      )
    )
  }
  
  mat <- mat[pathway_order, , drop = FALSE]
  norm_param_use <- norm_param_train[pathway_order, , drop = FALSE]
  
  mat_norm <- sweep(mat, 1, norm_param_use$min, "-")
  mat_norm <- sweep(mat_norm, 1, norm_param_use$range, "/")
  
  mat_norm[is.na(mat_norm)] <- 0
  
  if (clip) {
    mat_norm[mat_norm < 0] <- 0
    mat_norm[mat_norm > 1] <- 1
  } else {
    mat_norm[mat_norm < 0] <- 0
  }
  
  return(mat_norm)
}

prepare_external_ssgsea_matrix <- function(mat, pathway_order) {
  
  mat <- as.matrix(mat)
  mode(mat) <- "numeric"
  
  row_hit <- length(intersect(rownames(mat), pathway_order))
  col_hit <- length(intersect(colnames(mat), pathway_order))
  
  if (row_hit == length(pathway_order)) {
    message("External ssGSEA matrix format detected: pathways x samples.")
    return(mat)
  }
  
  if (col_hit == length(pathway_order)) {
    message("External ssGSEA matrix format detected: samples x pathways. The matrix has been transposed.")
    return(t(mat))
  }
  
  stop(
    paste0(
      "Unable to determine the orientation of the external ssGSEA matrix. Number of training pathways = ",
      length(pathway_order),
      "; matched row names = ",
      row_hit,
      "; matched column names = ",
      col_hit,
      "."
    )
  )
}

assign_rcd_subtype <- function(
    H,
    prefix = "RCD",
    core_cutoff = 0.5
) {
  
  H <- as.matrix(H)
  mode(H) <- "numeric"
  
  if (is.null(rownames(H))) {
    stop("The H matrix must have component row names.")
  }
  
  if (is.null(colnames(H))) {
    stop("The H matrix must have sample column names.")
  }
  
  sample_names <- colnames(H)
  component_names <- rownames(H)
  
  H_sum <- colSums(H)
  H_sum[H_sum == 0 | is.na(H_sum)] <- NA_real_
  
  H_score <- sweep(H, 2, H_sum, "/")
  H_score[is.na(H_score)] <- 0
  
  max_component_id <- apply(H, 2, which.max)
  max_score <- H_score[cbind(max_component_id, seq_along(sample_names))]
  
  cluster_df <- data.frame(
    Sample = sample_names,
    cluster = paste0(prefix, max_component_id),
    cluster_membership_score = max_score,
    cluster_core = max_score > core_cutoff,
    check.names = FALSE
  )
  
  H_score_t <- as.data.frame(t(H_score), check.names = FALSE)
  colnames(H_score_t) <- component_names
  
  cluster_df <- cbind(cluster_df, H_score_t)
  rownames(cluster_df) <- cluster_df$Sample
  
  cluster_df <- cluster_df %>%
    dplyr::arrange(cluster, desc(cluster_membership_score))
  
  return(list(
    cluster = cluster_df,
    H_score = H_score
  ))
}

extract_nmf_rank_measures <- function(nmf_rank_object, rank_range) {
  
  m <- as.data.frame(nmf_rank_object$measures)
  
  if (!all(c("cophenetic", "dispersion") %in% colnames(m))) {
    m <- as.data.frame(t(nmf_rank_object$measures))
  }
  
  if (!all(c("cophenetic", "dispersion") %in% colnames(m))) {
    stop("Unable to extract cophenetic and dispersion from the NMF rank result. Please check the structure of res$measures.")
  }
  
  if ("rank" %in% colnames(m)) {
    m$rank <- as.numeric(m$rank)
  } else {
    possible_rank <- suppressWarnings(as.numeric(rownames(m)))
    
    if (all(!is.na(possible_rank))) {
      m$rank <- possible_rank
    } else if (nrow(m) == length(rank_range)) {
      m$rank <- rank_range
    } else {
      stop("Unable to determine the rank corresponding to each row.")
    }
  }
  
  m$score <- m$cophenetic * m$dispersion
  
  m <- m %>%
    dplyr::arrange(rank)
  
  return(m)
}

expr_train <- as.matrix(df)
mode(expr_train) <- "numeric"

gsvapar_train <- ssgseaParam(
  exprData = expr_train,
  geneSets = geneSet,
  normalize = TRUE
)

ssgsea_train <- gsva(gsvapar_train)

V_train_raw <- as.matrix(ssgsea_train)

norm_train <- fit_pathway_minmax(V_train_raw)

V_train <- norm_train$V_norm
norm_param_train <- norm_train$norm_param

if (any(V_train < 0, na.rm = TRUE)) {
  stop("V_train contains negative values. NMF cannot accept negative values.")
}

num_cores <- min(31, max(1, parallel::detectCores() - 1))

cl <- parallel::makeCluster(num_cores)
doParallel::registerDoParallel(cl)
nmf.options(parallel = cl)

rank_range <- 2:8

tryCatch({
  
  res <- nmf(
    V_train,
    rank = rank_range,
    seed = 123456,
    nrun = 50,
    .pbackend = cl
  )
  
  plot(res)
  
  rank_measure <- extract_nmf_rank_measures(
    nmf_rank_object = res,
    rank_range = rank_range
  )
  
  optimal.rank <- rank_measure$rank[
    which.max(rank_measure$cophenetic * rank_measure$dispersion)
  ]
  
  cat("Optimal rank selected by cophenetic x dispersion:", optimal.rank, "\n")
  
  nmf_fit <- nmf(
    V_train,
    rank = optimal.rank,
    seed = 123456,
    nrun = 50,
    .pbackend = cl
  )
  
}, finally = {
  
  parallel::stopCluster(cl)
  foreach::registerDoSEQ()
  
})

W_train <- basis(nmf_fit)
H_train <- coef(nmf_fit)

colnames(W_train) <- paste0("RCD", seq_len(optimal.rank))
rownames(H_train) <- paste0("RCD", seq_len(optimal.rank))

train_assign <- assign_rcd_subtype(
  H = H_train,
  prefix = "RCD",
  core_cutoff = 0.5
)

train_cluster <- train_assign$cluster
H_score_train <- train_assign$H_score

cat("Training cohort RCD subtype distribution:\n")
print(table(train_cluster$cluster))

project_external_ssgsea_by_nnls <- function(
    V_ext_raw,
    W_train,
    norm_param_train,
    prefix = "RCD",
    core_cutoff = 0.5,
    clip = TRUE
) {
  
  V_ext_raw <- as.matrix(V_ext_raw)
  mode(V_ext_raw) <- "numeric"
  
  if (is.null(rownames(V_ext_raw))) {
    stop("The external ssGSEA matrix must have pathway row names.")
  }
  
  if (is.null(colnames(V_ext_raw))) {
    stop("The external ssGSEA matrix must have sample column names.")
  }
  
  pathway_order <- rownames(W_train)
  
  V_ext_raw <- prepare_external_ssgsea_matrix(
    mat = V_ext_raw,
    pathway_order = pathway_order
  )
  
  V_ext <- apply_train_pathway_minmax(
    mat = V_ext_raw,
    norm_param_train = norm_param_train,
    pathway_order = pathway_order,
    clip = clip
  )
  
  if (any(V_ext < 0, na.rm = TRUE)) {
    stop("V_ext contains negative values. NNLS and NMF projection cannot accept negative values.")
  }
  
  if (!identical(rownames(V_ext), rownames(W_train))) {
    stop("The pathway order of V_ext and W_train is inconsistent.")
  }
  
  H_ext <- vapply(seq_len(ncol(V_ext)), function(j) {
    
    y <- as.numeric(V_ext[, j])
    
    fit <- nnls::nnls(
      A = as.matrix(W_train),
      b = y
    )
    
    fit$x
    
  }, numeric(ncol(W_train)))
  
  H_ext <- as.matrix(H_ext)
  rownames(H_ext) <- colnames(W_train)
  colnames(H_ext) <- colnames(V_ext)
  
  ext_assign <- assign_rcd_subtype(
    H = H_ext,
    prefix = prefix,
    core_cutoff = core_cutoff
  )
  
  ext_cluster <- ext_assign$cluster
  H_score_ext <- ext_assign$H_score
  
  V_reconstruct <- as.matrix(W_train) %*% as.matrix(H_ext)
  
  reconstruction_error <- apply(seq_len(ncol(V_ext)), function(j) {
    sqrt(sum((V_ext[, j] - V_reconstruct[, j])^2))
  })
  
  reconstruction_error <- data.frame(
    Sample = colnames(V_ext),
    reconstruction_error = reconstruction_error,
    row.names = colnames(V_ext),
    check.names = FALSE
  )
  
  return(list(
    V_ext_normalized = V_ext,
    H_ext = H_ext,
    H_score_ext = H_score_ext,
    cluster = ext_cluster,
    reconstruction_error = reconstruction_error
  ))
}

if (exists("res_ext")) {
  
  ext_result <- project_external_ssgsea_by_nnls(
    V_ext_raw = res_ext,
    W_train = W_train,
    norm_param_train = norm_param_train,
    prefix = "RCD",
    core_cutoff = 0.5,
    clip = TRUE
  )
  
  V_ext_normalized <- ext_result$V_ext_normalized
  H_ext <- ext_result$H_ext
  H_score_ext <- ext_result$H_score_ext
  ext_cluster <- ext_result$cluster
  ext_reconstruction_error <- ext_result$reconstruction_error
  
  cat("External cohort RCD subtype distribution:\n")
  print(table(ext_cluster$cluster))
  
} else {
  
  message("res_ext was not detected. External cohort NNLS projection was skipped.")
  
}