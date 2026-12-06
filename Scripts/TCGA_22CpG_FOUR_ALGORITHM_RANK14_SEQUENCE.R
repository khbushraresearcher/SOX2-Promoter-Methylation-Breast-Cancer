# =====================================================================
# COMPLETE TCGA-BRCA 22-CpG ANALYSIS
# One continuous script: Elastic Net baseline + four-algorithm comparison
# + manuscript figures and additional analyses
#
# INPUT OBJECTS REQUIRED IN THE R SESSION:
#   tcga_mat   : CpGs x TCGA samples, beta values
#   tcga_meta  : sample_id, class
#   geo_mat_22 : CpGs x GSE69914 samples, beta values
#   geo_meta   : sample_id, class
#
# RUN THIS ENTIRE FILE FROM TOP TO BOTTOM.
# Do not run the component scripts separately.
#
# This script preserves the original analytical stages:
#   1. Elastic Net nested patient-grouped pipeline
#   2. Elastic Net baseline compared with RF, RBF-SVM and XGBoost
#   3. Manuscript figures and additional analyses for Elastic Net
#      baseline pipeline
#
# Important interpretation:
# All four algorithms use the same fold-specific limma screen.
# Feature stability measures the common screen across outer folds;
# it is NOT independent model-specific feature selection.
# =====================================================================



# =====================================================================
# SECTION 1 — ELASTIC NET BASELINE NESTED PIPELINE
# =====================================================================

# ================================================================
# 22-CpG BREAST CANCER CLASSIFIER
# Patient-grouped nested cross-validation
# TCGA development -> untouched TCGA internal test -> GEO assessment
#
# Required objects already loaded in R:
#   tcga_mat : CpGs x TCGA samples (beta values)
#   tcga_meta: sample_id, class
#   geo_mat_22: CpGs x GEO samples (beta values)
#   geo_meta : sample_id, class
#
# This script:
#   1. Keeps all samples from one TCGA patient in the same partition.
#   2. Uses patient-blocked limma screening inside each inner training fold.
#   3. Estimates imputation medians inside each training fold only.
#   4. Tunes Elastic Net lambda using patient-grouped inner CV.
#   5. Estimates outer-CV performance without using outer validation data
#      for screening, imputation, lambda selection, or threshold selection.
#   6. Fits the final model on TCGA training data only, then evaluates the
#      locked model on the untouched TCGA test set and GSE69914.
#
# No pooled TCGA-GEO batch correction is performed.
# ================================================================

set.seed(20261204)

# --------------------------- 0. Settings ---------------------------

CPGS <- c(
  "cg14783675","cg08062338","cg00666105","cg12930100",
  "cg05664581","cg25933341","cg01023203","cg11142406",
  "cg27331851","cg02573703","cg11129008","cg08464053",
  "cg04948892","cg19258425","cg18148179","cg17051733",
  "cg15106134","cg07747133","cg01340005","cg13049182",
  "cg20106776","cg24782772"
)

FDR_CUTOFF <- 0.05
DELTA_BETA_CUTOFF <- 0.10
TRAIN_FRACTION <- 0.80
OUTER_FOLDS <- 5
INNER_FOLDS <- 5
ALPHA_VALUE <- 0.5

# Fixed lambda grid shared across folds; selected only using inner-CV data.
LAMBDA_GRID <- exp(seq(log(1), log(1e-4), length.out=100))
THRESHOLD_GRID <- seq(0.05, 0.95, by=0.005)
N_GROUP_ASSIGNMENTS <- 3000
SEED <- 20261204

# Optional metadata column names for technical batch assessment.
# Set to exact column names only if available; otherwise leave NULL.
TCGA_BATCH_COL <- NULL
GEO_BATCH_COL <- NULL

required_packages <- c("glmnet", "limma")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly=TRUE)
]
if (length(missing_packages)) install.packages(missing_packages)
suppressPackageStartupMessages({
  library(glmnet)
  library(limma)
})

# New independent results directory; previous results are preserved.
out <- file.path(
  path.expand("~/Desktop/CDK1_SOX2_Analysis/results"),
  paste0("TCGA_22CpG_four_algorithm_rank14_sequences_", format(Sys.time(), "%Y%m%d_%H%M%S"))
)
subdirs <- c(
  "01_QC", "02_batch_assessment", "03_feature_screening",
  "04_model", "05_internal_validation", "06_GEO_assessment",
  "07_figures", "08_logs"
)
for (d in subdirs) {
  dir.create(file.path(out, d), recursive=TRUE, showWarnings=FALSE)
}
log_file <- file.path(out, "08_logs", "analysis_log.txt")
sink(log_file, split=TRUE)

cat("Started:", as.character(Sys.time()), "\n")
cat("Output:", out, "\n")

# -------------------- 1. Validate and align inputs --------------------

if (!exists("tcga_mat") || !exists("tcga_meta") ||
    !exists("geo_mat_22") || !exists("geo_meta")) {
  stop("Load tcga_mat, tcga_meta, geo_mat_22 and geo_meta before running.")
}
stopifnot(
  all(CPGS %in% rownames(tcga_mat)),
  all(CPGS %in% rownames(geo_mat_22)),
  all(c("sample_id", "class") %in% names(tcga_meta)),
  all(c("sample_id", "class") %in% names(geo_meta))
)
if (anyDuplicated(tcga_meta$sample_id) || anyDuplicated(geo_meta$sample_id)) {
  stop("Duplicate sample IDs found in metadata.")
}

tcga_idx <- match(colnames(tcga_mat), as.character(tcga_meta$sample_id))
geo_idx <- match(colnames(geo_mat_22), as.character(geo_meta$sample_id))
if (anyNA(tcga_idx) || anyNA(geo_idx)) {
  stop("Matrix columns and metadata sample_id values do not align.")
}
tcga_meta_aligned <- tcga_meta[tcga_idx, , drop=FALSE]
geo_meta_aligned <- geo_meta[geo_idx, , drop=FALSE]

y_all <- factor(as.character(tcga_meta_aligned$class),
                levels=c("Normal", "Tumour"))
y_geo <- factor(as.character(geo_meta_aligned$class),
                levels=c("Normal", "Tumour"))
if (anyNA(y_all) || anyNA(y_geo)) {
  stop("class must contain exactly 'Normal' and 'Tumour'.")
}

X_all <- t(as.matrix(tcga_mat[CPGS, , drop=FALSE]))
X_geo <- t(as.matrix(geo_mat_22[CPGS, , drop=FALSE]))
storage.mode(X_all) <- "double"
storage.mode(X_geo) <- "double"
colnames(X_all) <- CPGS
colnames(X_geo) <- CPGS

if (nrow(X_all) != length(y_all) || nrow(X_geo) != length(y_geo)) {
  stop("Sample counts do not match class labels.")
}
write.csv(data.frame(sample_id=tcga_meta_aligned$sample_id, class=y_all),
          file.path(out, "01_QC", "TCGA_sample_manifest.csv"), row.names=FALSE)
write.csv(data.frame(sample_id=geo_meta_aligned$sample_id, class=y_geo),
          file.path(out, "01_QC", "GEO_sample_manifest.csv"), row.names=FALSE)

cat("\nTCGA classes:\n"); print(table(y_all))
cat("\nGEO classes:\n"); print(table(y_geo))

# ------------------------- 2. Beta QC -------------------------

qc_one <- function(x, cohort) {
  data.frame(
    CpG=colnames(x), Cohort=cohort,
    Missing_percent=colMeans(!is.finite(x))*100,
    Minimum=vapply(seq_len(ncol(x)), function(j) {
      z <- x[,j]; if (all(!is.finite(z))) NA_real_ else min(z, na.rm=TRUE)
    }, numeric(1)),
    Maximum=vapply(seq_len(ncol(x)), function(j) {
      z <- x[,j]; if (all(!is.finite(z))) NA_real_ else max(z, na.rm=TRUE)
    }, numeric(1))
  )
}
qc <- rbind(qc_one(X_all, "TCGA"), qc_one(X_geo, "GEO"))
write.csv(qc, file.path(out, "01_QC", "beta_value_QC.csv"), row.names=FALSE)
if (any(qc$Minimum < 0, na.rm=TRUE) || any(qc$Maximum > 1, na.rm=TRUE)) {
  stop("Values outside beta range [0,1]. Check whether input is beta or M-values.")
}
if (any(qc$Missing_percent == 100)) stop("At least one CpG is entirely missing.")

# --------------------- 3. Batch assessment only ---------------------

batch_test <- function(x, batch, cohort) {
  batch <- as.factor(batch)
  if (sum(!is.na(batch)) == 0 || nlevels(droplevels(batch)) < 2) return(NULL)
  ans <- lapply(colnames(x), function(g) {
    ok <- is.finite(x[,g]) & !is.na(batch)
    if (length(unique(batch[ok])) < 2) return(NULL)
    p <- tryCatch(kruskal.test(x[ok,g] ~ droplevels(batch[ok]))$p.value,
                  error=function(e) NA_real_)
    data.frame(CpG=g, Cohort=cohort, P_value=p)
  })
  ans <- Filter(Negate(is.null), ans)
  if (!length(ans)) return(NULL)
  z <- do.call(rbind, ans)
  z$FDR <- p.adjust(z$P_value, "BH")
  z
}
if (!is.null(TCGA_BATCH_COL) && TCGA_BATCH_COL %in% names(tcga_meta_aligned)) {
  z <- batch_test(X_all, tcga_meta_aligned[[TCGA_BATCH_COL]], "TCGA")
  if (!is.null(z)) write.csv(z, file.path(out, "02_batch_assessment",
                                         "TCGA_batch_association.csv"), row.names=FALSE)
} else cat("\nTCGA batch assessment skipped: no batch column specified.\n")
if (!is.null(GEO_BATCH_COL) && GEO_BATCH_COL %in% names(geo_meta_aligned)) {
  z <- batch_test(X_geo, geo_meta_aligned[[GEO_BATCH_COL]], "GEO")
  if (!is.null(z)) write.csv(z, file.path(out, "02_batch_assessment",
                                         "GEO_batch_association.csv"), row.names=FALSE)
} else cat("GEO batch assessment skipped: no batch column specified.\n")

# Cohort PCA is descriptive only; it does not drive feature selection/model fitting.
pca_x <- rbind(X_all, X_geo)
for (j in seq_len(ncol(pca_x))) {
  bad <- !is.finite(pca_x[,j])
  med <- median(pca_x[,j], na.rm=TRUE)
  if (!is.finite(med)) med <- 0.5
  pca_x[bad,j] <- med
}
pca <- prcomp(pca_x, center=TRUE, scale.=TRUE)
pca_df <- data.frame(
  PC1=pca$x[,1], PC2=pca$x[,2],
  Cohort=c(rep("TCGA", nrow(X_all)), rep("GEO", nrow(X_geo))),
  Class=c(as.character(y_all), as.character(y_geo))
)
write.csv(pca_df, file.path(out, "02_batch_assessment",
                            "PCA_TCGA_GEO_22CpG.csv"), row.names=FALSE)
pdf(file.path(out, "07_figures", "PCA_cohort_class.pdf"), 8, 6)
plot(pca_df$PC1, pca_df$PC2,
     col=ifelse(pca_df$Cohort=="TCGA", "steelblue", "tomato"),
     pch=ifelse(pca_df$Class=="Tumour", 16, 17),
     xlab="PC1", ylab="PC2", main="PCA of 22 CpG beta values")
legend("topright", c("TCGA","GEO"), col=c("steelblue","tomato"), pch=16)
legend("bottomright", c("Normal","Tumour"), pch=c(17,16))
dev.off()

# -------------------- 4. Patient-grouped splitting --------------------

# Use the first 12 characters of TCGA barcodes as patient identifiers.
patient_id_all <- substr(as.character(tcga_meta_aligned$sample_id), 1, 12)
if (anyNA(patient_id_all) || any(patient_id_all == "")) {
  stop("Could not derive patient IDs from TCGA sample barcodes.")
}

# Group assignment balances Normal and Tumour sample counts while keeping
# every sample from a patient together. Patients may contribute both classes.
assign_group_folds <- function(groups, y, k=5, repeats=3000, seed=1) {
  groups <- as.character(groups)
  y <- as.character(y)
  group_levels <- unique(groups)
  group_counts <- t(vapply(group_levels, function(g) {
    c(Normal=sum(y[groups==g]=="Normal"), Tumour=sum(y[groups==g]=="Tumour"))
  }, numeric(2)))
  target <- colSums(group_counts)/k
  target_total <- sum(group_counts)/k
  best_score <- Inf
  best_assignment <- NULL
  set.seed(seed)
  for (it in seq_len(repeats)) {
    a <- sample(rep(seq_len(k), length.out=length(group_levels)))
    fc <- matrix(0, nrow=k, ncol=2, dimnames=list(NULL,c("Normal","Tumour")))
    for (f in seq_len(k)) fc[f,] <- colSums(group_counts[a==f,,drop=FALSE])
    if (any(fc==0)) next
    score <- sum(sweep(fc, 2, target, "-")^2/pmax(target,1)) +
      sum((rowSums(fc)-target_total)^2/max(target_total,1))
    if (score < best_score) {
      best_score <- score
      best_assignment <- a
    }
  }
  if (is.null(best_assignment)) stop("Unable to create class-balanced grouped folds.")
  map <- setNames(best_assignment, group_levels)
  unname(map[groups])
}

# 5-fold grouped allocation; fold 1 is held out as the internal test set.
split_fold <- assign_group_folds(patient_id_all, y_all, k=5,
                                 repeats=N_GROUP_ASSIGNMENTS, seed=SEED)
test_idx <- which(split_fold == 1)
train_idx <- which(split_fold != 1)
if (length(intersect(unique(patient_id_all[train_idx]),
                     unique(patient_id_all[test_idx]))) != 0) {
  stop("Patient leakage detected between TCGA train and internal test.")
}
X_train <- X_all[train_idx,,drop=FALSE]
X_test <- X_all[test_idx,,drop=FALSE]
y_train <- droplevels(y_all[train_idx])
y_test <- droplevels(y_all[test_idx])
groups_train <- patient_id_all[train_idx]

write.csv(data.frame(
  sample_id=tcga_meta_aligned$sample_id,
  patient_id=patient_id_all,
  class=y_all,
  partition=ifelse(seq_along(y_all) %in% test_idx, "Internal_test", "Training")
), file.path(out, "01_QC", "TCGA_patient_grouped_partition.csv"), row.names=FALSE)

cat("\nTraining partition:\n"); print(table(y_train))
cat("\nInternal test partition:\n"); print(table(y_test))
cat("Training patients:", length(unique(groups_train)),
    " Test patients:", length(unique(patient_id_all[test_idx])), "\n")

# ----------------------- 5. Core functions -----------------------

# Imputation medians are estimated from the training rows only.
impute_from_train <- function(train, newdata) {
  med <- vapply(seq_len(ncol(train)), function(j) {
    z <- train[,j]
    if (all(!is.finite(z))) NA_real_ else median(z[is.finite(z)])
  }, numeric(1))
  names(med) <- colnames(train)
  if (any(!is.finite(med))) stop("A CpG has no finite values in a training fold.")
  a <- train
  b <- newdata
  for (j in seq_len(ncol(a))) {
    a[!is.finite(a[,j]),j] <- med[j]
    b[!is.finite(b[,j]),j] <- med[j]
  }
  list(train=a, newdata=b, medians=med)
}

# Patient-blocked differential methylation screening.
# limma uses all samples in the inner-training partition and accounts for
# paired/repeated samples from the same patient through duplicateCorrelation.
screen_cpgs_blocked <- function(x, y, groups) {
  y <- factor(as.character(y), levels=c("Normal","Tumour"))
  design <- model.matrix(~ y)
  if (!"yTumour" %in% colnames(design)) stop("Unexpected limma design matrix.")
  block <- factor(groups)
  corfit <- tryCatch(
    duplicateCorrelation(t(x), design=design, block=block),
    error=function(e) NULL
  )
  if (is.null(corfit) || !is.finite(corfit$consensus)) {
    fit <- lmFit(t(x), design)
  } else {
    fit <- lmFit(t(x), design, block=block, correlation=corfit$consensus)
  }
  fit <- eBayes(fit)
  tt <- topTable(fit, coef="yTumour", number=Inf, sort.by="none")
  normal <- y=="Normal"
  tumour <- y=="Tumour"
  delta <- vapply(colnames(x), function(g) {
    median(x[tumour,g])-median(x[normal,g])
  }, numeric(1))
  ans <- data.frame(
    CpG=rownames(tt),
    logFC=tt$logFC,
    P_value=tt$P.Value,
    FDR=tt$adj.P.Val,
    Normal_n=sum(normal),
    Tumour_n=sum(tumour),
    Normal_median=vapply(colnames(x), function(g) median(x[normal,g]), numeric(1)),
    Tumour_median=vapply(colnames(x), function(g) median(x[tumour,g]), numeric(1)),
    Delta_beta=delta[rownames(tt)],
    stringsAsFactors=FALSE
  )
  ans$Retained <- ans$FDR < FDR_CUTOFF &
    abs(ans$Delta_beta) >= DELTA_BETA_CUTOFF
  ans
}

balanced_accuracy <- function(y, pred) {
  cm <- table(factor(y, levels=c("Normal","Tumour")),
              factor(pred, levels=c("Normal","Tumour")))
  sens <- if (sum(cm[2,]) > 0) cm[2,2]/sum(cm[2,]) else NA_real_
  spec <- if (sum(cm[1,]) > 0) cm[1,1]/sum(cm[1,]) else NA_real_
  mean(c(sens,spec))
}

choose_threshold <- function(y, probability) {
  scores <- vapply(THRESHOLD_GRID, function(th) {
    balanced_accuracy(y, ifelse(probability >= th, "Tumour", "Normal"))
  }, numeric(1))
  best <- which(scores == max(scores, na.rm=TRUE))
  # Tie-break toward 0.5 to avoid extreme cutoffs when BA is tied.
  chosen <- best[which.min(abs(THRESHOLD_GRID[best]-0.5))]
  list(threshold=THRESHOLD_GRID[chosen],
       table=data.frame(Threshold=THRESHOLD_GRID, Balanced_accuracy=scores))
}

# Inner CV: each validation fold is excluded from imputation, screening,
# and model fitting. Lambda is chosen by pooled inner-OOF log loss.
tune_inner <- function(x, y, groups, k=5, seed=1, label="inner") {
  inner_id <- assign_group_folds(groups, y, k=k,
                                 repeats=N_GROUP_ASSIGNMENTS, seed=seed)
  pred_mat <- matrix(NA_real_, nrow=nrow(x), ncol=length(LAMBDA_GRID))
  colnames(pred_mat) <- paste0("lambda_", seq_along(LAMBDA_GRID))
  screen_list <- vector("list", k)
  for (f in seq_len(k)) {
    itr <- which(inner_id != f)
    iva <- which(inner_id == f)
    if (length(unique(y[itr])) < 2 || length(unique(y[iva])) < 2) {
      stop("Both classes must occur in every inner training and validation fold.")
    }
    imp <- impute_from_train(x[itr,,drop=FALSE], x[iva,,drop=FALSE])
    scr <- screen_cpgs_blocked(imp$train, y[itr], groups[itr])
    selected <- scr$CpG[scr$Retained]
    if (length(selected) < 1) {
      stop(paste0("No CpGs passed the prespecified screening in ", label,
                  " fold ", f, ". Do not silently relax the filter."))
    }
    screen_list[[f]] <- scr
    fit <- glmnet(
      x=as.matrix(imp$train[,selected,drop=FALSE]),
      y=as.numeric(y[itr]=="Tumour"),
      family="binomial", alpha=ALPHA_VALUE,
      lambda=LAMBDA_GRID, standardize=TRUE
    )
    p <- predict(fit, newx=as.matrix(imp$newdata[,selected,drop=FALSE]),
                 s=LAMBDA_GRID, type="response")
    pred_mat[iva,] <- as.matrix(p)
  }
  if (anyNA(pred_mat)) stop("Inner CV did not generate complete OOF predictions.")
  # Choose lambda by minimum pooled OOF binomial log loss.
  yy <- as.numeric(y=="Tumour")
  eps <- 1e-15
  logloss <- vapply(seq_len(ncol(pred_mat)), function(j) {
    p <- pmin(pmax(pred_mat[,j], eps), 1-eps)
    -mean(yy*log(p)+(1-yy)*log(1-p))
  }, numeric(1))
  best_lambda_index <- which.min(logloss)
  threshold <- choose_threshold(y, pred_mat[,best_lambda_index])
  list(
    lambda=LAMBDA_GRID[best_lambda_index],
    lambda_index=best_lambda_index,
    inner_oof_probability=pred_mat[,best_lambda_index],
    threshold=threshold$threshold,
    threshold_table=threshold$table,
    logloss_table=data.frame(lambda=LAMBDA_GRID, log_loss=logloss),
    screening=screen_list,
    fold_id=inner_id
  )
}

fit_locked_model <- function(x, y, groups, lambda) {
  imp <- impute_from_train(x, x)
  scr <- screen_cpgs_blocked(imp$train, y, groups)
  selected <- scr$CpG[scr$Retained]
  if (length(selected) < 1) stop("No CpGs passed final TCGA training screening.")
  fit <- glmnet(
    x=as.matrix(imp$train[,selected,drop=FALSE]),
    y=as.numeric(y=="Tumour"),
    family="binomial", alpha=ALPHA_VALUE,
    lambda=lambda, standardize=TRUE
  )
  list(model=fit, selected=selected, screen=scr, medians=imp$medians)
}

predict_locked <- function(object, newdata) {
  z <- newdata[,object$selected,drop=FALSE]
  for (j in seq_len(ncol(z))) {
    z[!is.finite(z[,j]),j] <- object$medians[colnames(z)[j]]
  }
  as.numeric(predict(object$model, newx=as.matrix(z), s=object$lambda,
                     type="response"))
}

# ------------------- 6. Outer grouped nested CV -------------------

outer_id <- assign_group_folds(groups_train, y_train, k=OUTER_FOLDS,
                               repeats=N_GROUP_ASSIGNMENTS, seed=SEED+1)
outer_oof <- rep(NA_real_, length(y_train))
outer_threshold <- rep(NA_real_, OUTER_FOLDS)
outer_lambda <- rep(NA_real_, OUTER_FOLDS)
outer_selected <- vector("list", OUTER_FOLDS)
outer_log <- vector("list", OUTER_FOLDS)

for (f in seq_len(OUTER_FOLDS)) {
  cat("\nOuter fold", f, "of", OUTER_FOLDS, "\n")
  otr <- which(outer_id != f)
  ova <- which(outer_id == f)
  inner <- tune_inner(
    X_train[otr,,drop=FALSE], y_train[otr], groups_train[otr],
    k=INNER_FOLDS, seed=SEED+100+f, label=paste0("outer ",f," inner")
  )
  model_f <- fit_locked_model(
    X_train[otr,,drop=FALSE], y_train[otr], groups_train[otr], inner$lambda
  )
  outer_oof[ova] <- predict_locked(model_f, X_train[ova,,drop=FALSE])
  outer_threshold[f] <- inner$threshold
  outer_lambda[f] <- inner$lambda
  outer_selected[[f]] <- model_f$selected
  write.csv(model_f$screen,
            file.path(out, "03_feature_screening",
                      paste0("outer_",f,"_training_screen.csv")), row.names=FALSE)
  write.csv(inner$logloss_table,
            file.path(out, "05_internal_validation",
                      paste0("outer_",f,"_inner_lambda_logloss.csv")), row.names=FALSE)
  write.csv(inner$threshold_table,
            file.path(out, "05_internal_validation",
                      paste0("outer_",f,"_inner_thresholds.csv")), row.names=FALSE)
  outer_log[[f]] <- data.frame(
    Outer_fold=f, N_train=length(otr), N_validation=length(ova),
    Patients_train=length(unique(groups_train[otr])),
    Patients_validation=length(unique(groups_train[ova])),
    Selected_CpGs=length(model_f$selected),
    CpGs=paste(model_f$selected, collapse=";"),
    Lambda=inner$lambda, Threshold=inner$threshold
  )
}
if (anyNA(outer_oof)) stop("Outer OOF predictions are incomplete.")
outer_log <- do.call(rbind, outer_log)
write.csv(outer_log, file.path(out, "05_internal_validation",
                               "nested_outer_fold_summary.csv"), row.names=FALSE)

# Outer OOF performance uses fold-specific thresholds learned inside each
# corresponding outer-training set.
outer_pred <- ifelse(outer_oof >= outer_threshold[outer_id], "Tumour", "Normal")
outer_cm <- table(Actual=factor(y_train, levels=c("Normal","Tumour")),
                  Predicted=factor(outer_pred, levels=c("Normal","Tumour")))
write.csv(as.data.frame.matrix(outer_cm),
          file.path(out, "05_internal_validation",
                    "nested_outer_OOF_confusion_matrix.csv"))

# ------------------- 7. Final TCGA-only tuning -------------------

final_tuning <- tune_inner(
  X_train, y_train, groups_train, k=INNER_FOLDS,
  seed=SEED+999, label="final TCGA training"
)
final_fit <- fit_locked_model(X_train, y_train, groups_train, final_tuning$lambda)
best_threshold <- final_tuning$threshold

write.csv(final_fit$screen,
          file.path(out, "03_feature_screening",
                    "final_TCGA_training_blocked_limma_screen.csv"), row.names=FALSE)
write.csv(final_tuning$logloss_table,
          file.path(out, "04_model", "final_inner_lambda_logloss.csv"), row.names=FALSE)
write.csv(final_tuning$threshold_table,
          file.path(out, "04_model", "final_inner_threshold_selection.csv"), row.names=FALSE)

cat("\nFinal selected CpGs:\n"); print(final_fit$selected)
cat("Selected lambda:", final_tuning$lambda, "\n")
cat("Selected threshold:", best_threshold, "\n")

# ------------------- 8. Metrics and locked validation -------------------

auc_rank <- function(y, p) {
  y <- as.character(y)
  ok <- !is.na(y) & is.finite(p)
  y <- y[ok]; p <- p[ok]
  n1 <- sum(y=="Tumour"); n0 <- sum(y=="Normal")
  if (n1==0 || n0==0) return(NA_real_)
  r <- rank(p, ties.method="average")
  (sum(r[y=="Tumour"])-n1*(n1+1)/2)/(n1*n0)
}

metrics <- function(y, p, threshold, cohort) {
  pred <- ifelse(p >= threshold, "Tumour", "Normal")
  cm <- table(Actual=factor(y, levels=c("Normal","Tumour")),
              Predicted=factor(pred, levels=c("Normal","Tumour")))
  tn <- cm[1,1]; fp <- cm[1,2]; fn <- cm[2,1]; tp <- cm[2,2]
  sens <- if (tp+fn>0) tp/(tp+fn) else NA_real_
  spec <- if (tn+fp>0) tn/(tn+fp) else NA_real_
  precision <- if (tp+fp>0) tp/(tp+fp) else NA_real_
  f1 <- if (2*tp+fp+fn>0) 2*tp/(2*tp+fp+fn) else NA_real_
  list(
    table=data.frame(
      Cohort=cohort, N=length(y), TP=tp, TN=tn, FP=fp, FN=fn,
      Sensitivity=sens, Specificity=spec,
      Accuracy=(tp+tn)/sum(cm),
      Balanced_accuracy=mean(c(sens,spec)),
      Precision=precision, F1=f1, AUC=auc_rank(y,p),
      Threshold=threshold
    ),
    confusion=cm, prediction=pred
  )
}

test_prob <- predict_locked(final_fit, X_test)
geo_prob <- predict_locked(final_fit, X_geo)
test_res <- metrics(y_test, test_prob, best_threshold, "TCGA_internal_test")
geo_res <- metrics(y_geo, geo_prob, best_threshold, "GSE69914_external")

cat("\nNested outer OOF confusion matrix:\n"); print(outer_cm)
cat("\nUntouched TCGA internal test:\n"); print(test_res$table); print(test_res$confusion)
cat("\nGSE69914 external assessment:\n"); print(geo_res$table); print(geo_res$confusion)

write.csv(rbind(test_res$table, geo_res$table),
          file.path(out, "05_internal_validation",
                    "TCGA_test_GEO_external_metrics.csv"), row.names=FALSE)
write.csv(as.data.frame.matrix(test_res$confusion),
          file.path(out, "05_internal_validation",
                    "TCGA_internal_test_confusion_matrix.csv"))
write.csv(as.data.frame.matrix(geo_res$confusion),
          file.path(out, "06_GEO_assessment",
                    "GSE69914_confusion_matrix.csv"))

write.csv(data.frame(
  sample_id=tcga_meta_aligned$sample_id[test_idx],
  patient_id=patient_id_all[test_idx],
  actual=as.character(y_test), probability=test_prob,
  predicted=test_res$prediction
), file.path(out, "05_internal_validation",
             "TCGA_internal_test_predictions.csv"), row.names=FALSE)

write.csv(data.frame(
  sample_id=geo_meta_aligned$sample_id,
  actual=as.character(y_geo), probability=geo_prob,
  predicted=geo_res$prediction
), file.path(out, "06_GEO_assessment",
             "GSE69914_locked_model_predictions.csv"), row.names=FALSE)

write.csv(data.frame(
  sample_id=tcga_meta_aligned$sample_id[train_idx],
  patient_id=groups_train, actual=as.character(y_train),
  probability=outer_oof, fold=outer_id,
  fold_threshold=outer_threshold[outer_id],
  predicted=outer_pred
), file.path(out, "05_internal_validation",
             "nested_outer_OOF_predictions.csv"), row.names=FALSE)

# ------------------- 9. Save model and coefficients -------------------

coef_mat <- as.matrix(coef(final_fit$model, s=final_tuning$lambda))
coef_df <- data.frame(Feature=rownames(coef_mat),
                      Coefficient=as.numeric(coef_mat[,1]))
write.csv(coef_df, file.path(out, "04_model",
                             "final_model_coefficients.csv"), row.names=FALSE)

final_model <- list(
  model=final_fit$model,
  selected_CpGs=final_fit$selected,
  medians=final_fit$medians,
  alpha=ALPHA_VALUE,
  lambda=final_tuning$lambda,
  threshold=best_threshold,
  threshold_source="Patient-grouped inner OOF predictions within TCGA training set",
  input_CpGs=CPGS,
  FDR_cutoff=FDR_CUTOFF,
  absolute_delta_beta_cutoff=DELTA_BETA_CUTOFF,
  training_cohort="TCGA training partition only",
  external_cohort="GSE69914",
  note=paste(
    "GEO labels were not used for feature screening, model fitting,",
    "lambda selection, or threshold selection."
  )
)
saveRDS(final_model, file.path(out, "04_model",
                               "TCGA_22CpG_nested_final_model.rds"))

# ------------------- 10. ROC curves and final report -------------------

roc_xy <- function(y, p) {
  thresholds <- c(Inf, sort(unique(p), decreasing=TRUE), -Inf)
  sens <- vapply(thresholds, function(t) {
    sum(p[y=="Tumour"] >= t)/sum(y=="Tumour")
  }, numeric(1))
  spec <- vapply(thresholds, function(t) {
    sum(p[y=="Normal"] < t)/sum(y=="Normal")
  }, numeric(1))
  data.frame(FPR=1-spec, TPR=sens)
}
pdf(file.path(out, "07_figures", "TCGA_GEO_ROC.pdf"), 7, 7)
plot(roc_xy(y_test,test_prob)$FPR, roc_xy(y_test,test_prob)$TPR,
     type="l", lwd=2, xlim=c(0,1), ylim=c(0,1),
     xlab="1 - Specificity", ylab="Sensitivity",
     main="Locked TCGA model")
lines(roc_xy(y_geo,geo_prob)$FPR, roc_xy(y_geo,geo_prob)$TPR,
      lwd=2, lty=2)
abline(0,1,lty=3)
legend("bottomright", c("TCGA internal test","GSE69914 external"),
       lty=c(1,2), lwd=2)
dev.off()

cat("\n================ ANALYSIS COMPLETED ================\n")
cat("Selected CpGs:", paste(final_fit$selected, collapse=", "), "\n")
cat("Lambda:", final_tuning$lambda, "\n")
cat("Threshold:", best_threshold, "\n")
cat("\nNested outer OOF confusion matrix:\n"); print(outer_cm)
cat("\nInternal test metrics:\n"); print(test_res$table)
cat("\nGEO external metrics:\n"); print(geo_res$table)
cat("\nResults saved to:\n", out, "\n")
cat("Completed:", as.character(Sys.time()), "\n")
sink()


# =====================================================================
# SECTION 2 — FOUR-ALGORITHM NESTED COMPARISON
# Elastic Net baseline from Section 1 + Random Forest + RBF-SVM + XGBoost
# =====================================================================

# Preserve the single Elastic Net baseline. It is NOT refitted here.
baseline_outer_id <- outer_id
baseline_outer_oof <- outer_oof
baseline_outer_threshold <- outer_threshold
baseline_outer_log <- outer_log
baseline_outer_pred <- outer_pred
baseline_outer_cm <- outer_cm
baseline_final_tuning <- final_tuning
baseline_final_fit <- final_fit
baseline_best_threshold <- best_threshold
baseline_test_prob <- test_prob
baseline_geo_prob <- geo_prob
baseline_test_res <- test_res
baseline_geo_res <- geo_res

required_objects <- c(
  "out","CPGS","X_train","X_test","X_geo","y_train","y_test","y_geo",
  "groups_train","tcga_meta_aligned","geo_meta_aligned",
  "screen_cpgs_blocked","impute_from_train","assign_group_folds",
  "FDR_CUTOFF","DELTA_BETA_CUTOFF"
)
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits=TRUE)
]
if(length(missing_objects)) {
  stop("Missing objects: ",paste(missing_objects,collapse=", "),
       ". Run the Elastic Net baseline section first.")
}

pkgs <- c("ranger","e1071","xgboost","ggplot2")
missing_pkgs <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_pkgs)) install.packages(missing_pkgs)
suppressPackageStartupMessages({
  library(ranger)
  library(e1071)
  library(xgboost)
  library(ggplot2)
})

comparison_out <- file.path(out,"09_four_algorithm_comparison")
for(d in c("01_nested_CV","02_final_models","03_validation",
           "04_figures","05_tables","06_logs","07_CpG_ranking",
           "08_sequence_retrieval")) {
  dir.create(file.path(comparison_out,d),recursive=TRUE,showWarnings=FALSE)
}
sink(file.path(comparison_out,"06_logs","four_algorithm_comparison_log.txt"),split=TRUE)
cat("Four-algorithm comparison started:",as.character(Sys.time()),"\n")

# Use exactly the same patient-grouped outer folds as the Elastic Net baseline.
K_OUTER <- OUTER_FOLDS
K_INNER <- INNER_FOLDS
N_REPEATS <- N_GROUP_ASSIGNMENTS
SEED_COMPARE <- SEED + 1
outer_id <- assign_group_folds(groups_train,y_train,k=K_OUTER,
                               repeats=N_REPEATS,seed=SEED_COMPARE)
if(!identical(as.integer(outer_id),as.integer(baseline_outer_id))) {
  stop("Outer folds differ from the Elastic Net baseline; direct model comparison stopped.")
}

THRESHOLDS <- seq(.05,.95,by=.005)
RF_MTRY_FRACTIONS <- c(.25,.5,1)
RF_MIN_NODE <- c(5,10)
RF_TREES <- 1000
SVM_COST_GRID <- c(.1,1,10)
SVM_GAMMA_MULTIPLIERS <- c(.5,1,2)
XGB_DEPTH_GRID <- c(2,3,4)
XGB_ETA_GRID <- c(.03,.10)
XGB_ROUNDS_GRID <- c(200,500)
XGB_MIN_CHILD_GRID <- c(1,5)

auc_rank <- function(y,p) {
  y<-as.character(y); ok<-!is.na(y)&is.finite(p); y<-y[ok]; p<-p[ok]
  n1<-sum(y=="Tumour"); n0<-sum(y=="Normal")
  if(!n1||!n0) return(NA_real_)
  r<-rank(p,ties.method="average")
  (sum(r[y=="Tumour"])-n1*(n1+1)/2)/(n1*n0)
}
ba_score <- function(y,p,threshold) {
  pred<-ifelse(p>=threshold,"Tumour","Normal")
  mean(c(mean(pred[y=="Tumour"]=="Tumour"),
         mean(pred[y=="Normal"]=="Normal")))
}
select_threshold <- function(y,p) {
  sc<-vapply(THRESHOLDS,function(t) ba_score(y,p,t),numeric(1))
  ix<-which(sc==max(sc,na.rm=TRUE))
  ix<-ix[which.min(abs(THRESHOLDS[ix]-.5))]
  list(threshold=THRESHOLDS[ix],
       curve=data.frame(threshold=THRESHOLDS,balanced_accuracy=sc))
}
log_loss <- function(y,p) {
  yy<-as.numeric(y=="Tumour")
  p<-pmin(pmax(p,1e-15),1-1e-15)
  -mean(yy*log(p)+(1-yy)*log(1-p))
}
get_metrics <- function(y,p,threshold,model,cohort) {
  pred<-ifelse(p>=threshold,"Tumour","Normal")
  cm<-table(factor(y,levels=c("Normal","Tumour")),
            factor(pred,levels=c("Normal","Tumour")))
  tn<-cm[1,1]; fp<-cm[1,2]; fn<-cm[2,1]; tp<-cm[2,2]
  se<-if(tp+fn) tp/(tp+fn) else NA_real_
  sp<-if(tn+fp) tn/(tn+fp) else NA_real_
  ppv<-if(tp+fp) tp/(tp+fp) else NA_real_
  data.frame(Model=model,Cohort=cohort,N=length(y),TP=tp,TN=tn,FP=fp,FN=fn,
    Sensitivity=se,Specificity=sp,Accuracy=(tp+tn)/sum(cm),
    Balanced_accuracy=mean(c(se,sp)),Precision=ppv,
    F1=if(is.finite(ppv+se)&&ppv+se>0) 2*ppv*se/(ppv+se) else NA_real_,
    AUC=auc_rank(y,p),Log_loss=log_loss(y,p),Threshold=threshold)
}

model_names <- c("RandomForest","RBF_SVM","XGBoost")
make_candidates <- function(model_name,p) {
  if(model_name=="RandomForest") {
    z<-expand.grid(mtry_fraction=RF_MTRY_FRACTIONS,min_node=RF_MIN_NODE)
  } else if(model_name=="RBF_SVM") {
    z<-expand.grid(cost=SVM_COST_GRID,gamma_multiplier=SVM_GAMMA_MULTIPLIERS)
  } else if(model_name=="XGBoost") {
    z<-expand.grid(max_depth=XGB_DEPTH_GRID,eta=XGB_ETA_GRID,
                   nrounds=XGB_ROUNDS_GRID,
                   min_child_weight=XGB_MIN_CHILD_GRID)
  } else stop("Unknown comparator: ",model_name)
  z
}

fit_candidate <- function(model_name,params,x,y) {
  if(model_name=="RandomForest") {
    mtry<-max(1,min(ncol(x),round(params$mtry_fraction*ncol(x))))
    ranger::ranger(x=as.data.frame(x),
      y=factor(y,levels=c("Normal","Tumour")),
      num.trees=RF_TREES,mtry=mtry,min.node.size=params$min_node,
      probability=TRUE,importance="none",seed=SEED_COMPARE)
  } else if(model_name=="RBF_SVM") {
    e1071::svm(x=as.matrix(x),y=factor(y,levels=c("Normal","Tumour")),
      kernel="radial",cost=params$cost,
      gamma=params$gamma_multiplier/ncol(x),
      probability=TRUE,scale=TRUE)
  } else if(model_name=="XGBoost") {
    dtrain<-xgboost::xgb.DMatrix(data=as.matrix(x),
                                label=as.numeric(y=="Tumour"))
    pars<-list(objective="binary:logistic",eval_metric="logloss",
      max_depth=params$max_depth,eta=params$eta,
      min_child_weight=params$min_child_weight,
      subsample=.8,colsample_bytree=.8,nthread=1,
      seed=SEED_COMPARE,verbosity=0)
    xgboost::xgb.train(params=pars,data=dtrain,
                       nrounds=params$nrounds,verbose=0)
  } else stop("Unknown model: ",model_name)
}

predict_candidate <- function(fit,model_name,x) {
  if(model_name=="RandomForest") {
    pr<-predict(fit,data=as.data.frame(x))$predictions
    as.numeric(pr[,"Tumour"])
  } else if(model_name=="RBF_SVM") {
    pred<-predict(fit,newdata=as.matrix(x),probability=TRUE)
    probs<-attr(pred,"probabilities")
    if(is.null(probs)||!"Tumour"%in%colnames(probs))
      stop("SVM probability estimates unavailable for Tumour class.")
    as.numeric(probs[,"Tumour"])
  } else {
    as.numeric(predict(fit,xgboost::xgb.DMatrix(as.matrix(x))))
  }
}

tune_one_model <- function(x,y,groups,model_name,inner_id) {
  candidates<-make_candidates(model_name,ncol(x))
  oof<-matrix(NA_real_,nrow=nrow(x),ncol=nrow(candidates))
  fold_selected<-vector("list",K_INNER)
  for(f in seq_len(K_INNER)) {
    itr<-which(inner_id!=f); iva<-which(inner_id==f)
    if(length(unique(y[itr]))<2||length(unique(y[iva]))<2)
      stop("Both classes must occur in every inner split.")
    imp<-impute_from_train(x[itr,,drop=FALSE],x[iva,,drop=FALSE])
    scr<-screen_cpgs_blocked(imp$train,y[itr],groups[itr])
    selected<-scr$CpG[scr$Retained]
    if(!length(selected))
      stop("No CpGs passed the prespecified screen in ",model_name,
           " inner fold ",f,". Do not silently relax the filter.")
    fold_selected[[f]]<-selected
    xtr<-imp$train[,selected,drop=FALSE]
    xva<-imp$newdata[,selected,drop=FALSE]
    for(j in seq_len(nrow(candidates))) {
      pars<-as.list(candidates[j,,drop=FALSE])
      fit<-fit_candidate(model_name,pars,xtr,y[itr])
      oof[iva,j]<-predict_candidate(fit,model_name,xva)
    }
    cat(model_name," inner fold ",f,"/",K_INNER,
        " screened ",length(selected)," CpGs\n",sep="")
  }
  if(anyNA(oof)) stop("Incomplete inner OOF predictions for ",model_name)
  losses<-apply(oof,2,function(p) log_loss(y,p))
  best<-which.min(losses)
  th<-select_threshold(y,oof[,best])
  list(best_parameters=candidates[best,,drop=FALSE],
       best_oof=oof[,best],best_logloss=losses[best],
       threshold=th$threshold,threshold_curve=th$curve,
       candidate_results=cbind(candidates,log_loss=losses),
       fold_selected=fold_selected)
}

fit_final_model <- function(x,y,groups,model_name,params) {
  imp<-impute_from_train(x,x)
  scr<-screen_cpgs_blocked(imp$train,y,groups)
  selected<-scr$CpG[scr$Retained]
  if(!length(selected)) stop("No CpGs pass final training screen for ",model_name)
  fit<-fit_candidate(model_name,as.list(params[1,,drop=FALSE]),
                     imp$train[,selected,drop=FALSE],y)
  list(model=fit,selected=selected,screen=scr,medians=imp$medians,
       model_name=model_name,params=params)
}
predict_final_model <- function(object,newdata) {
  z<-newdata[,object$selected,drop=FALSE]
  for(j in seq_len(ncol(z))) {
    bad<-!is.finite(z[,j])
    z[bad,j]<-object$medians[colnames(z)[j]]
  }
  predict_candidate(object$model,object$model_name,z)
}

# Elastic Net baseline results are imported from Section 1, not refitted.
outer_predictions <- list(
  ElasticNet=data.frame(Model="ElasticNet",Actual=as.character(y_train),
    Probability=baseline_outer_oof,Outer_fold=baseline_outer_id,
    Threshold=baseline_outer_threshold[baseline_outer_id],
    Predicted=baseline_outer_pred)
)
outer_cm_en<-table(factor(y_train,levels=c("Normal","Tumour")),
                   factor(baseline_outer_pred,levels=c("Normal","Tumour")))
outer_summaries<-list(ElasticNet=data.frame(
  Model="ElasticNet",TP=outer_cm_en[2,2],TN=outer_cm_en[1,1],
  FP=outer_cm_en[1,2],FN=outer_cm_en[2,1],
  Sensitivity=outer_cm_en[2,2]/sum(outer_cm_en[2,]),
  Specificity=outer_cm_en[1,1]/sum(outer_cm_en[1,]),
  Accuracy=sum(diag(outer_cm_en))/sum(outer_cm_en),
  Balanced_accuracy=mean(c(outer_cm_en[2,2]/sum(outer_cm_en[2,]),
                           outer_cm_en[1,1]/sum(outer_cm_en[1,]))),
  AUC=auc_rank(y_train,baseline_outer_oof),
  Mean_fold_threshold=mean(baseline_outer_threshold)))
outer_thresholds<-list(ElasticNet=baseline_outer_threshold)
final_models<-list(ElasticNet=baseline_final_fit)
final_thresholds<-c(ElasticNet=baseline_best_threshold)
test_probabilities<-list(ElasticNet=baseline_test_prob)
geo_probabilities<-list(ElasticNet=baseline_geo_prob)
validation_rows<-list(
  ElasticNet_TCGA=get_metrics(y_test,baseline_test_prob,
    baseline_best_threshold,"ElasticNet","TCGA_internal_test"),
  ElasticNet_GEO=get_metrics(y_geo,baseline_geo_prob,
    baseline_best_threshold,"ElasticNet","GSE69914_external")
)

# Three alternative algorithms use the same patient-grouped outer partitions.
for(model_name in model_names) {
  cat("\n================ ",model_name," ================\n",sep="")
  pred<-rep(NA_real_,length(y_train))
  fold_threshold<-rep(NA_real_,K_OUTER)
  fold_rows<-list()
  for(of in seq_len(K_OUTER)) {
    otr<-which(outer_id!=of); ova<-which(outer_id==of)
    inner_id<-assign_group_folds(groups_train[otr],y_train[otr],
      k=K_INNER,repeats=N_REPEATS,
      seed=SEED_COMPARE+100*of+match(model_name,model_names))
    tuned<-tune_one_model(X_train[otr,,drop=FALSE],y_train[otr],
      groups_train[otr],model_name,inner_id)
    fitted_outer<-fit_final_model(X_train[otr,,drop=FALSE],y_train[otr],
      groups_train[otr],model_name,tuned$best_parameters)
    pred[ova]<-predict_final_model(fitted_outer,X_train[ova,,drop=FALSE])
    fold_threshold[of]<-tuned$threshold
    fold_rows[[of]]<-data.frame(Model=model_name,Outer_fold=of,
      N_train=length(otr),N_validation=length(ova),
      Selected_CpGs=length(fitted_outer$selected),
      CpGs=paste(fitted_outer$selected,collapse=";"),
      Parameters=paste(names(tuned$best_parameters),
        unlist(tuned$best_parameters[1,]),sep="=",collapse=";"),
      Inner_log_loss=tuned$best_logloss,Threshold=tuned$threshold)
    write.csv(tuned$candidate_results,
      file.path(comparison_out,"01_nested_CV",
        paste0(model_name,"_outer",of,"_inner_candidates.csv")),row.names=FALSE)
  }
  if(anyNA(pred)) stop("Missing outer predictions for ",model_name)
  pred_class<-ifelse(pred>=fold_threshold[outer_id],"Tumour","Normal")
  cm<-table(factor(y_train,levels=c("Normal","Tumour")),
            factor(pred_class,levels=c("Normal","Tumour")))
  outer_predictions[[model_name]]<-data.frame(Model=model_name,
    Actual=as.character(y_train),Probability=pred,Outer_fold=outer_id,
    Threshold=fold_threshold[outer_id],Predicted=pred_class)
  outer_summaries[[model_name]]<-data.frame(Model=model_name,
    TP=cm[2,2],TN=cm[1,1],FP=cm[1,2],FN=cm[2,2]*0+cm[2,1],
    Sensitivity=cm[2,2]/sum(cm[2,]),
    Specificity=cm[1,1]/sum(cm[1,]),
    Accuracy=sum(diag(cm))/sum(cm),
    Balanced_accuracy=mean(c(cm[2,2]/sum(cm[2,]),
                             cm[1,1]/sum(cm[1,]))),
    AUC=auc_rank(y_train,pred),Mean_fold_threshold=mean(fold_threshold))
  outer_thresholds[[model_name]]<-fold_threshold
  write.csv(cm,file.path(comparison_out,"01_nested_CV",
    paste0(model_name,"_outer_OOF_confusion.csv")))
  write.csv(do.call(rbind,fold_rows),file.path(comparison_out,"01_nested_CV",
    paste0(model_name,"_outer_fold_summary.csv")),row.names=FALSE)
  write.csv(outer_predictions[[model_name]],file.path(comparison_out,"01_nested_CV",
    paste0(model_name,"_outer_OOF_predictions.csv")),row.names=FALSE)

  inner_id<-assign_group_folds(groups_train,y_train,k=K_INNER,
    repeats=N_REPEATS,seed=SEED_COMPARE+9000+match(model_name,model_names))
  tuned<-tune_one_model(X_train,y_train,groups_train,model_name,inner_id)
  fitted<-fit_final_model(X_train,y_train,groups_train,model_name,tuned$best_parameters)
  final_models[[model_name]]<-fitted
  final_thresholds[model_name]<-tuned$threshold
  test_probabilities[[model_name]]<-predict_final_model(fitted,X_test)
  geo_probabilities[[model_name]]<-predict_final_model(fitted,X_geo)
  validation_rows[[paste0(model_name,"_TCGA")]]<-
    get_metrics(y_test,test_probabilities[[model_name]],tuned$threshold,
                model_name,"TCGA_internal_test")
  validation_rows[[paste0(model_name,"_GEO")]]<-
    get_metrics(y_geo,geo_probabilities[[model_name]],tuned$threshold,
                model_name,"GSE69914_external")
  write.csv(fitted$screen,file.path(comparison_out,"02_final_models",
    paste0(model_name,"_final_blocked_limma_screen.csv")),row.names=FALSE)
  write.csv(tuned$candidate_results,file.path(comparison_out,"02_final_models",
    paste0(model_name,"_final_inner_tuning.csv")),row.names=FALSE)
  saveRDS(fitted,file.path(comparison_out,"02_final_models",
    paste0(model_name,"_final_model.rds")))
  write.csv(data.frame(sample_id=tcga_meta_aligned$sample_id[test_idx],
    actual=as.character(y_test),probability=test_probabilities[[model_name]],
    predicted=ifelse(test_probabilities[[model_name]]>=tuned$threshold,
                     "Tumour","Normal")),
    file.path(comparison_out,"03_validation",
      paste0(model_name,"_TCGA_internal_test_predictions.csv")),row.names=FALSE)
  write.csv(data.frame(sample_id=geo_meta_aligned$sample_id,
    actual=as.character(y_geo),probability=geo_probabilities[[model_name]],
    predicted=ifelse(geo_probabilities[[model_name]]>=tuned$threshold,
                     "Tumour","Normal")),
    file.path(comparison_out,"03_validation",
      paste0(model_name,"_GEO_external_predictions.csv")),row.names=FALSE)
}

outer_summary<-do.call(rbind,outer_summaries)
validation_metrics<-do.call(rbind,validation_rows)
write.csv(outer_summary,file.path(comparison_out,"05_tables",
  "four_algorithm_nested_outer_CV_comparison.csv"),row.names=FALSE)
write.csv(validation_metrics,file.path(comparison_out,"05_tables",
  "four_algorithm_internal_external_metrics.csv"),row.names=FALSE)

# Save baseline Elastic Net and all comparator predictions in one table.
outer_long<-do.call(rbind,outer_predictions)
write.csv(outer_long,file.path(comparison_out,"01_nested_CV",
  "all_four_algorithms_outer_OOF_predictions.csv"),row.names=FALSE)

# ------------------------ CpG ranking: top 14 ------------------------
# Rank is based on Elastic Net baseline outer-fold selection stability,
# final training-set blocked-limma FDR, and absolute median beta difference.
# No model-agreement term is used because all models share the same screen.
screen_rank<-baseline_final_fit$screen
fold_selected<-strsplit(baseline_outer_log$CpGs,";",fixed=TRUE)
selected_all<-unlist(fold_selected,use.names=FALSE)
selection_frequency<-table(factor(selected_all,levels=CPGS))/K_OUTER
rank14<-data.frame(
  CpG=CPGS,
  Outer_fold_selection_frequency=as.numeric(selection_frequency),
  FDR=screen_rank$FDR[match(CPGS,screen_rank$CpG)],
  Delta_beta=screen_rank$Delta_beta[match(CPGS,screen_rank$CpG)],
  Absolute_delta_beta=abs(screen_rank$Delta_beta[match(CPGS,screen_rank$CpG)]),
  stringsAsFactors=FALSE
)
rank01<-function(x,high_better=TRUE) {
  z<-if(high_better) x else -x
  if(all(!is.finite(z))) return(rep(0,length(z)))
  r<-rank(z,na.last="keep",ties.method="average")
  out<-(r-1)/max(1,sum(is.finite(r))-1)
  out[!is.finite(out)]<-0
  out
}
rank14$Stability_score<-rank01(rank14$Outer_fold_selection_frequency)
rank14$FDR_score<-rank01(-log10(pmax(rank14$FDR,.Machine$double.xmin)))
rank14$Effect_size_score<-rank01(rank14$Absolute_delta_beta)
rank14$Priority_score<-
  .50*rank14$Stability_score+.25*rank14$FDR_score+
  .25*rank14$Effect_size_score
rank14<-rank14[order(-rank14$Priority_score,
                     -rank14$Outer_fold_selection_frequency,
                     rank14$FDR),]
rank14$Rank<-seq_len(nrow(rank14))
rank14<-rank14[,c("Rank","CpG","Priority_score",
  "Outer_fold_selection_frequency","FDR","Delta_beta",
  "Absolute_delta_beta","Stability_score","FDR_score","Effect_size_score")]
top14_cpgs<-head(rank14,14)
write.csv(rank14,file.path(comparison_out,"07_CpG_ranking",
  "all_22_CpGs_ranked_by_stability_and_methylation_evidence.csv"),row.names=FALSE)
write.csv(top14_cpgs,file.path(comparison_out,"07_CpG_ranking",
  "top14_ranked_CpG_candidates.csv"),row.names=FALSE)

# ------------------------ Retrieve sequences for top 8 ------------------------
# Illumina 450K probe coordinates are taken from the hg19 annotation.
# The extracted sequence is a genomic flanking window, NOT a validated MSP primer.
sequence_out<-file.path(comparison_out,"08_sequence_retrieval")
SEQUENCE_GENOME_BUILD<-"hg19"
FLANK_BP<-50
top8_cpgs<-head(top14_cpgs,8)
write.csv(top8_cpgs,file.path(sequence_out,"top8_CpGs_for_sequence_retrieval.csv"),
          row.names=FALSE)

sequence_status<-tryCatch({
  seq_pkgs<-c("IlluminaHumanMethylation450kanno.ilmn12.hg19",
              "minfi","BSgenome.Hsapiens.UCSC.hg19","GenomicRanges",
              "Biostrings")
  if(!requireNamespace("BiocManager",quietly=TRUE))
    install.packages("BiocManager")
  missing_seq_pkgs<-seq_pkgs[
    !vapply(seq_pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing_seq_pkgs))
    BiocManager::install(missing_seq_pkgs,ask=FALSE,update=FALSE)
  anno_obj<-get("IlluminaHumanMethylation450kanno.ilmn12.hg19",
                envir=asNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19"))
  anno<-minfi::getAnnotation(anno_obj)
  required_anno<-c("chr","pos")
  if(!all(required_anno%in%names(anno)))
    stop("450K annotation does not contain expected chr/pos columns.")
  anno$CpG<-rownames(anno)
  idx<-match(top8_cpgs$CpG,anno$CpG)
  coord<-anno[idx,,drop=FALSE]
  coord$CpG<-top8_cpgs$CpG
  coord$Rank<-top8_cpgs$Rank
  # Preserve probe-level sequence fields when supplied by the annotation release.
  probe_seq_cols<-intersect(
    c("ProbeSeq","Forward_Sequence","AlleleA_ProbeSeq","AlleleB_ProbeSeq"),
    names(anno))
  for(sc in probe_seq_cols) coord[[sc]]<-anno[idx,sc]
  coord$Genome_build<-SEQUENCE_GENOME_BUILD
  coord$Start<-pmax(1L,as.integer(coord$pos)-FLANK_BP)
  coord$End<-as.integer(coord$pos)+FLANK_BP
  coord<-coord[!is.na(coord$chr)&!is.na(coord$pos),,drop=FALSE]
  if(nrow(coord)!=8) stop("Could not map all eight CpGs in the hg19 450K annotation.")
  genome<-get("Hsapiens",envir=asNamespace("BSgenome.Hsapiens.UCSC.hg19"))
  gr<-GenomicRanges::GRanges(seqnames=coord$chr,
    ranges=IRanges::IRanges(start=coord$Start,end=coord$End))
  seqs<-Biostrings::getSeq(genome,gr)
  coord$Flanking_sequence_101bp<-as.character(seqs)
  coord$Sequence_length<-Biostrings::width(seqs)
  write.csv(coord,file.path(sequence_out,
    "top8_CpG_hg19_coordinates_and_101bp_flanking_sequences.csv"),
    row.names=FALSE)
  fasta<-Biostrings::DNAStringSet(as.character(seqs))
  names(fasta)<-paste0(coord$CpG,"_rank",coord$Rank,
                       "_hg19_",coord$Start,"-",coord$End)
  Biostrings::writeXStringSet(fasta,file.path(sequence_out,
    "top8_CpG_hg19_flanking_sequences.fasta"))
  "SUCCESS: eight hg19 flanking sequences retrieved."
},error=function(e) {
  msg<-paste("Sequence retrieval not completed:",conditionMessage(e))
  writeLines(msg,file.path(sequence_out,"SEQUENCE_RETRIEVAL_STATUS.txt"))
  msg
})
cat(sequence_status,"\n")

# ------------------------ Comparison plots and outputs ------------------------
roc_fun<-function(y,p) {
  th<-c(Inf,sort(unique(p),decreasing=TRUE),-Inf)
  do.call(rbind,lapply(th,function(t) {
    pr<-p>=t
    data.frame(FPR=sum(pr & y=="Normal")/sum(y=="Normal"),
               TPR=sum(pr & y=="Tumour")/sum(y=="Tumour"))
  }))
}
roc_all<-do.call(rbind,lapply(names(outer_predictions),function(m) {
  z<-roc_fun(as.character(y_train),outer_predictions[[m]]$Probability)
  z$Model<-m;z
}))
p_roc<-ggplot(roc_all,aes(FPR,TPR,colour=Model))+
  geom_path(linewidth=1)+geom_abline(slope=1,intercept=0,linetype=2)+
  coord_equal()+theme_classic(base_size=11)+
  labs(title="Four-algorithm patient-grouped nested-CV ROC comparison",
       x="1 - Specificity",y="Sensitivity")
ggsave(file.path(comparison_out,"04_figures","Four_algorithm_nested_CV_ROC.pdf"),
       p_roc,width=8,height=6)
ggsave(file.path(comparison_out,"04_figures","Four_algorithm_nested_CV_ROC.tiff"),
       p_roc,width=8,height=6,dpi=600,compression="lzw")

metric_long<-rbind(
  data.frame(Model=outer_summary$Model,Cohort="Nested outer OOF",
             Balanced_accuracy=outer_summary$Balanced_accuracy),
  data.frame(Model=validation_metrics$Model,
             Cohort=validation_metrics$Cohort,
             Balanced_accuracy=validation_metrics$Balanced_accuracy)
)
p_perf<-ggplot(metric_long,aes(Model,Balanced_accuracy,fill=Cohort))+
  geom_col(position=position_dodge(.8),width=.7)+
  coord_cartesian(ylim=c(0,1))+theme_classic(base_size=11)+
  labs(title="Balanced accuracy across validation stages",
       x=NULL,y="Balanced accuracy")
ggsave(file.path(comparison_out,"04_figures","Four_algorithm_performance.pdf"),
       p_perf,width=10,height=5)
ggsave(file.path(comparison_out,"04_figures","Four_algorithm_performance.tiff"),
       p_perf,width=10,height=5,dpi=600,compression="lzw")

cat("\n================ FOUR-ALGORITHM COMPARISON COMPLETE ================\n")
print(outer_summary)
print(validation_metrics)
cat("\nTop 14 ranked CpGs:\n");print(top14_cpgs)
cat("\nSequence retrieval:",sequence_status,"\n")
cat("\nSaved to:",comparison_out,"\n")
sink()


# =====================================================================
# SECTION 3 — MANUSCRIPT FIGURES AND ADDITIONAL ANALYSES
# =====================================================================

# Restore the single Elastic Net baseline objects for manuscript figures.
outer_id <- baseline_outer_id
final_tuning <- baseline_final_tuning
outer_oof <- baseline_outer_oof
outer_threshold <- baseline_outer_threshold
outer_log <- baseline_outer_log
outer_pred <- baseline_outer_pred
outer_cm <- baseline_outer_cm
final_fit <- baseline_final_fit
test_prob <- baseline_test_prob
geo_prob <- baseline_geo_prob
test_res <- baseline_test_res
geo_res <- baseline_geo_res
best_threshold <- baseline_best_threshold

# ================================================================
# MANUSCRIPT FIGURES + ADDITIONAL VALIDATION ANALYSES
# Uses the single Elastic Net baseline from Section 1.
# The four-algorithm comparison is generated separately in Section 2.
#
# Run this in the SAME R session after the main pipeline, or after
# loading its saved objects and matrices as described below.
#
# Required objects:
#   out, CPGS, X_train, X_test, X_geo, y_train, y_test, y_geo,
#   patient_id_all, train_idx, test_idx, tcga_meta_aligned,
#   geo_meta_aligned, final_fit, final_tuning, best_threshold,
#   test_prob, geo_prob, test_res, geo_res, outer_oof, outer_pred,
#   outer_id, outer_cm, outer_threshold, outer_log
#
# The script creates a separate manuscript_figures_and_analysis folder.
# It does not refit the model or alter the locked test/GEO predictions.
# ================================================================

required_objects <- c(
  "out","CPGS","X_train","X_test","X_geo","y_train","y_test","y_geo",
  "patient_id_all","train_idx","test_idx","tcga_meta_aligned",
  "geo_meta_aligned","final_fit","final_tuning","best_threshold",
  "test_prob","geo_prob","test_res","geo_res","outer_oof","outer_pred",
  "outer_id","outer_cm","outer_threshold","outer_log",
  "OUTER_FOLDS","FDR_CUTOFF","DELTA_BETA_CUTOFF"
)
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits=TRUE)
]
if (length(missing_objects)) {
  stop(
    "Missing objects: ", paste(missing_objects, collapse=", "),
    ". Run the main pipeline first in this R session. ",
    "This script intentionally does not reconstruct or refit the model."
  )
}

pkgs <- c("ggplot2", "pheatmap", "scales")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_pkgs)) install.packages(missing_pkgs)
suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(scales)
})

fig_out <- file.path(out, "manuscript_figures_and_analysis")
dirs <- c("Main_Figures", "Supplementary_Figures",
          "Additional_Analyses", "Tables")
for (d in dirs) dir.create(file.path(fig_out,d), recursive=TRUE, showWarnings=FALSE)
main_dir <- file.path(fig_out,"Main_Figures")
supp_dir <- file.path(fig_out,"Supplementary_Figures")
add_dir <- file.path(fig_out,"Additional_Analyses")
tab_dir <- file.path(fig_out,"Tables")

# Save vector PDF and high-resolution TIFF for every ggplot.
save_plot <- function(p, stem, folder, width=7, height=5) {
  ggsave(file.path(folder,paste0(stem,".pdf")), p,
         width=width, height=height, device=cairo_pdf)
  ggsave(file.path(folder,paste0(stem,".tiff")), p,
         width=width, height=height, dpi=600,
         compression="lzw")
}

# -------------------- Common data and metrics --------------------

as_num <- function(x) as.numeric(as.character(x))
auc_rank <- function(y,p) {
  y <- as.character(y)
  ok <- !is.na(y) & is.finite(p)
  y <- y[ok]; p <- p[ok]
  n1 <- sum(y=="Tumour"); n0 <- sum(y=="Normal")
  if (!n1 || !n0) return(NA_real_)
  r <- rank(p, ties.method="average")
  (sum(r[y=="Tumour"])-n1*(n1+1)/2)/(n1*n0)
}
pr_xy <- function(y,p) {
  y <- as.character(y)
  thresholds <- c(Inf, sort(unique(p), decreasing=TRUE), -Inf)
  precision <- sensitivity <- numeric(length(thresholds))
  for (i in seq_along(thresholds)) {
    pred <- p >= thresholds[i]
    tp <- sum(pred & y=="Tumour")
    fp <- sum(pred & y=="Normal")
    fn <- sum(!pred & y=="Tumour")
    precision[i] <- if (tp+fp==0) 1 else tp/(tp+fp)
    sensitivity[i] <- if (tp+fn==0) NA_real_ else tp/(tp+fn)
  }
  data.frame(Recall=sensitivity, Precision=precision)
}
roc_xy <- function(y,p) {
  y <- as.character(y)
  thresholds <- c(Inf, sort(unique(p),decreasing=TRUE),-Inf)
  z <- lapply(thresholds,function(t) {
    pred <- p>=t
    tp <- sum(pred & y=="Tumour"); fn <- sum(!pred & y=="Tumour")
    tn <- sum(!pred & y=="Normal"); fp <- sum(pred & y=="Normal")
    data.frame(FPR=if(tn+fp) fp/(tn+fp) else NA_real_,
               TPR=if(tp+fn) tp/(tp+fn) else NA_real_)
  })
  do.call(rbind,z)
}
confusion_metrics <- function(y,p,threshold,cohort) {
  y <- factor(as.character(y),levels=c("Normal","Tumour"))
  pred <- factor(ifelse(p>=threshold,"Tumour","Normal"),
                 levels=c("Normal","Tumour"))
  cm <- table(Actual=y,Predicted=pred)
  tn<-cm[1,1]; fp<-cm[1,2]; fn<-cm[2,1]; tp<-cm[2,2]
  sens<-tp/(tp+fn); spec<-tn/(tn+fp)
  precision<-if(tp+fp) tp/(tp+fp) else NA_real_
  data.frame(
    Cohort=cohort,N=length(y),TP=tp,TN=tn,FP=fp,FN=fn,
    Sensitivity=sens,Specificity=spec,
    Accuracy=(tp+tn)/sum(cm),Balanced_accuracy=mean(c(sens,spec)),
    Precision=precision,F1=2*precision*sens/(precision+sens),
    AUC=auc_rank(y,p),Threshold=threshold
  )
}
cohort_pred <- rbind(
  data.frame(Cohort="TCGA internal test",Actual=as.character(y_test),
             Probability=test_prob),
  data.frame(Cohort="GSE69914 external",Actual=as.character(y_geo),
             Probability=geo_prob)
)
cohort_pred$Cohort <- factor(cohort_pred$Cohort,
                             levels=c("TCGA internal test","GSE69914 external"))
cohort_pred$Actual <- factor(cohort_pred$Actual,levels=c("Normal","Tumour"))

# ---------------- Figure 1: study workflow ----------------
# Editable vector diagram generated as a ggplot.
workflow <- data.frame(
  x=c(1,1,1,1,1,1),
  y=c(6,5,4,3,2,1),
  label=c(
    "TCGA-BRCA methylation data\n22 prespecified CpG sites",
    "Patient-level partition\n80% training / 20% internal test",
    "Training partition\n5-fold grouped outer CV",
    "Inner grouped CV\nImputation + blocked limma screening + model tuning",
    "Four algorithms\nElastic Net, RF, RBF-SVM, XGBoost",
    "Validation\nUntouched TCGA test + GSE69914 external cohort"
  )
)
p1 <- ggplot(workflow,aes(x,y,label=label))+
  geom_label(fill="white",colour="black",size=3.5,
             label.padding=unit(0.35,"lines"))+
  geom_segment(data=data.frame(y=c(5.55,4.55,3.55,2.55,1.55)),
               aes(x=1,xend=1,y=y,yend=y-0.45),
               inherit.aes=FALSE,arrow=arrow(length=unit(0.12,"inches")))+
  coord_cartesian(xlim=c(-2.2,4.2),ylim=c(0.45,6.55),clip="off")+
  theme_void()+labs(title="Study design and analytical workflow")+
  theme(plot.title=element_text(face="bold",hjust=.5,size=14))
save_plot(p1,"Figure1_study_workflow",main_dir,8,8)

# ---------------- Figure 2: methylation heatmap ----------------
# Display TCGA training samples only to avoid using held-out outcomes
# to construct the feature-selection visualization.
heat_x <- t(X_train)
heat_x <- heat_x[CPGS,,drop=FALSE]
heat_x[!is.finite(heat_x)] <- NA
for (i in seq_len(nrow(heat_x))) {
  med <- median(heat_x[i,],na.rm=TRUE)
  if (!is.finite(med)) med <- 0.5
  heat_x[i,is.na(heat_x[i,])] <- med
}
# Limit display to a reproducible, class-balanced subset for legibility.
set.seed(20261204)
n_per_class <- min(60, sum(y_train=="Normal"),sum(y_train=="Tumour"))
heat_keep <- c(
  sample(which(y_train=="Normal"),n_per_class),
  sample(which(y_train=="Tumour"),n_per_class)
)
heat_x <- heat_x[,heat_keep,drop=FALSE]
ann <- data.frame(Class=factor(y_train[heat_keep],levels=c("Normal","Tumour")))
rownames(ann) <- colnames(heat_x)
pdf(file.path(main_dir,"Figure2_22CpG_TCGA_training_heatmap.pdf"),
    width=13,height=8)
pheatmap(heat_x,scale="row",annotation_col=ann,
         show_colnames=FALSE,fontsize_row=8,
         clustering_method="complete",
         main="22-CpG methylation profile in TCGA training samples")
dev.off()
tiff(file.path(main_dir,"Figure2_22CpG_TCGA_training_heatmap.tiff"),
     width=13,height=8,units="in",res=600,compression="lzw")
pheatmap(heat_x,scale="row",annotation_col=ann,
         show_colnames=FALSE,fontsize_row=8,
         clustering_method="complete",
         main="22-CpG methylation profile in TCGA training samples")
dev.off()

# ---------------- Figure 3: blocked limma volcano ----------------
screen <- final_fit$screen
screen$MinusLog10FDR <- -log10(pmax(screen$FDR, .Machine$double.xmin))
screen$Status <- ifelse(screen$Retained,"Selected",
                        ifelse(screen$FDR<FDR_CUTOFF,"FDR only","Not selected"))
p3 <- ggplot(screen,aes(x=Delta_beta,y=MinusLog10FDR,
                        colour=Status,label=CpG))+
  geom_point(size=2.8)+
  geom_vline(xintercept=c(-DELTA_BETA_CUTOFF,DELTA_BETA_CUTOFF),
             linetype=2,colour="grey40")+
  geom_hline(yintercept=-log10(FDR_CUTOFF),linetype=2,colour="grey40")+
  geom_text(data=subset(screen,Retained),aes(label=CpG),
            size=2.7,nudge_y=.15,check_overlap=TRUE,show.legend=FALSE)+
  scale_colour_manual(values=c("Selected"="#C0392B",
                               "FDR only"="#D4A017",
                               "Not selected"="grey65"))+
  labs(title="Differential methylation in TCGA training data",
       x="Tumour minus normal median beta value",
       y="-log10(FDR)",colour=NULL)+
  theme_classic(base_size=11)+theme(legend.position="top")
save_plot(p3,"Figure3_TCGA_blocked_limma_volcano",main_dir,8,6)

# ---------------- Figure 4: coefficients and tuning ----------------
cf <- as.matrix(coef(final_fit$model,s=final_tuning$lambda))
coef_df <- data.frame(CpG=rownames(cf),Coefficient=as.numeric(cf[,1]))
coef_df <- subset(coef_df,CpG!="(Intercept)" & Coefficient!=0)
coef_df$CpG <- factor(coef_df$CpG,
                      levels=coef_df$CpG[order(coef_df$Coefficient)])
p4a <- ggplot(coef_df,aes(CpG,Coefficient,fill=Coefficient>0))+
  geom_col(width=.72)+coord_flip()+
  scale_fill_manual(values=c("#2874A6","#C0392B"),guide="none")+
  labs(title="Final Elastic Net coefficients",
       x=NULL,y="Coefficient")+
  theme_classic(base_size=11)
save_plot(p4a,"Figure4A_ElasticNet_coefficients",main_dir,7,6)

ll <- final_tuning$logloss_table
p4b <- ggplot(ll,aes(lambda,log_loss))+
  geom_line(linewidth=.8)+
  scale_x_log10()+
  geom_vline(xintercept=final_tuning$lambda,linetype=2,colour="#C0392B")+
  labs(title="Inner cross-validation lambda selection",
       x="Lambda (log scale)",y="Pooled inner-OOF log loss")+
  theme_classic(base_size=11)
save_plot(p4b,"Figure4B_lambda_selection",main_dir,7,5)

# ---------------- Figure 5: ROC + confusion matrices ----------------
roc_df <- do.call(rbind,lapply(levels(cohort_pred$Cohort),function(cc) {
  d<-subset(cohort_pred,Cohort==cc)
  z<-roc_xy(d$Actual,d$Probability); z$Cohort<-cc; z
}))
p5a <- ggplot(roc_df,aes(FPR,TPR,colour=Cohort))+
  geom_path(linewidth=1.1)+geom_abline(slope=1,intercept=0,linetype=2)+
  coord_equal()+labs(title="ROC curves in internal and external validation",
                     x="1 - Specificity",y="Sensitivity",colour=NULL)+
  theme_classic(base_size=11)+theme(legend.position="bottom")
save_plot(p5a,"Figure5A_ROC_internal_external",main_dir,7,6)

cm_long <- do.call(rbind,lapply(levels(cohort_pred$Cohort),function(cc) {
  d<-subset(cohort_pred,Cohort==cc)
  pred<-ifelse(d$Probability>=best_threshold,"Tumour","Normal")
  z <- as.data.frame(table(Actual=factor(d$Actual,levels=c("Normal","Tumour")),
                           Predicted=factor(pred,levels=c("Normal","Tumour"))))
  z$Cohort <- cc
  z
}))
p5b <- ggplot(cm_long,aes(Predicted,Actual,fill=Freq))+
  geom_tile(colour="white",linewidth=1)+
  geom_text(aes(label=Freq),size=5)+
  facet_wrap(~Cohort)+
  scale_fill_gradient(low="white",high="#21618C")+
  labs(title=paste0("Confusion matrices (threshold = ",
                    format(best_threshold,nsmall=2),")"),
       x="Predicted class",y="Actual class",fill="Samples")+
  theme_minimal(base_size=11)
save_plot(p5b,"Figure5B_confusion_matrices",main_dir,9,5)

# ---------------- Figure 6: predicted probability ----------------
p6 <- ggplot(cohort_pred,aes(Actual,Probability,fill=Actual))+
  geom_violin(trim=FALSE,alpha=.45,colour=NA)+
  geom_boxplot(width=.18,outlier.shape=NA,alpha=.8)+
  geom_hline(yintercept=best_threshold,linetype=2,colour="#C0392B")+
  facet_wrap(~Cohort)+
  scale_fill_manual(values=c("Normal"="#2874A6","Tumour"="#C0392B"))+
  coord_cartesian(ylim=c(0,1))+
  labs(title="Predicted tumour probabilities",
       subtitle=paste("Dashed line: locked threshold =",best_threshold),
       x=NULL,y="Predicted probability of tumour",fill=NULL)+
  theme_classic(base_size=11)+theme(legend.position="none")
save_plot(p6,"Figure6_predicted_probability",main_dir,9,5)

# ---------------- Supplementary Figure S1: PCA ----------------
# PCA is descriptive. It is not used to train or correct the classifier.
pca_input <- rbind(rbind(X_train,X_test),X_geo)
pca_input <- as.matrix(pca_input)
for(j in seq_len(ncol(pca_input))) {
  bad<-!is.finite(pca_input[,j])
  med<-median(pca_input[,j],na.rm=TRUE)
  if(!is.finite(med)) med<-.5
  pca_input[bad,j]<-med
}
pca_fit <- prcomp(pca_input,center=TRUE,scale.=TRUE)
pca_df <- data.frame(
  PC1=pca_fit$x[,1],PC2=pca_fit$x[,2],
  Cohort=c(rep("TCGA",nrow(X_train)+nrow(X_test)),rep("GSE69914",nrow(X_geo))),
  Class=c(as.character(c(y_train,y_test)),as.character(y_geo))
)
pS1 <- ggplot(pca_df,aes(PC1,PC2,colour=Cohort,shape=Class))+
  geom_point(alpha=.65,size=1.8)+
  labs(title="PCA of 22 CpG beta values",colour="Cohort",shape="Class")+
  theme_classic(base_size=11)
save_plot(pS1,"FigureS1_PCA_TCGA_GEO",supp_dir,7,6)

# ---------------- Supplementary Figure S2: grouped folds ----------------
fold_df <- data.frame(Fold=factor(outer_id),Class=factor(y_train,
                       levels=c("Normal","Tumour")))
pS2 <- ggplot(fold_df,aes(Fold,fill=Class))+
  geom_bar(position="stack")+
  labs(title="Patient-grouped outer cross-validation folds",
       x="Outer fold",y="Number of samples",fill="Class")+
  theme_classic(base_size=11)
save_plot(pS2,"FigureS2_outer_fold_class_distribution",supp_dir,7,5)

# ---------------- Supplementary Figure S3: 22 CpG distributions ----------------
dist_df <- rbind(
  data.frame(CpG=rep(CPGS,each=nrow(X_train)),
             Beta=as.vector(X_train),Class=rep(as.character(y_train),times=length(CPGS)),
             Cohort="TCGA training"),
  data.frame(CpG=rep(CPGS,each=nrow(X_geo)),
             Beta=as.vector(X_geo),Class=rep(as.character(y_geo),times=length(CPGS)),
             Cohort="GSE69914")
)
dist_df <- subset(dist_df,is.finite(Beta))
pS3 <- ggplot(dist_df,aes(Class,Beta,fill=Class))+
  geom_violin(scale="width",trim=TRUE,linewidth=.2)+
  facet_grid(Cohort~CpG)+
  scale_fill_manual(values=c("Normal"="#2874A6","Tumour"="#C0392B"))+
  labs(title="Beta-value distributions across the 22 CpG sites",
       x=NULL,y="Methylation beta value")+
  theme_bw(base_size=7)+theme(legend.position="none",
                              axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(supp_dir,"FigureS3_22CpG_beta_distributions.pdf"),
       pS3,width=16,height=7)
ggsave(file.path(supp_dir,"FigureS3_22CpG_beta_distributions.tiff"),
       pS3,width=16,height=7,dpi=600,compression="lzw")

# ---------------- Additional analysis 1: bootstrap CIs ----------------
# TCGA internal test: resample patients (clusters), preserving all samples
# from a sampled patient. GEO: sample-level bootstrap because no verified
# patient identifier is available in the saved GEO metadata.
set.seed(20261204)
B <- 2000
metric_names <- c("Sensitivity","Specificity","Accuracy",
                  "Balanced_accuracy","F1","AUC")
boot_metric <- function(y,p,threshold,idx) {
  z<-confusion_metrics(y[idx],p[idx],threshold,"bootstrap")
  as.numeric(z[1,metric_names])
}
patient_test <- substr(as.character(tcga_meta_aligned$sample_id[test_idx]),1,12)
unique_pat <- unique(patient_test)
boot_tcga <- matrix(NA_real_,B,length(metric_names),
                    dimnames=list(NULL,metric_names))
for(b in seq_len(B)) {
  sampled_pat <- sample(unique_pat,length(unique_pat),replace=TRUE)
  ii <- unlist(lapply(sampled_pat,function(id) which(patient_test==id)),
               use.names=FALSE)
  boot_tcga[b,] <- boot_metric(y_test,test_prob,best_threshold,ii)
}
boot_geo <- matrix(NA_real_,B,length(metric_names),
                   dimnames=list(NULL,metric_names))
for(b in seq_len(B)) {
  ii<-sample(seq_along(y_geo),length(y_geo),replace=TRUE)
  boot_geo[b,]<-boot_metric(y_geo,geo_prob,best_threshold,ii)
}
est_tcga <- as.numeric(confusion_metrics(y_test,test_prob,best_threshold,"x")[1,metric_names])
est_geo <- as.numeric(confusion_metrics(y_geo,geo_prob,best_threshold,"x")[1,metric_names])
ci_table <- rbind(
  data.frame(Cohort="TCGA_internal_test",Metric=metric_names,Estimate=est_tcga,
             Lower_95_CI=apply(boot_tcga,2,quantile,.025,na.rm=TRUE),
             Upper_95_CI=apply(boot_tcga,2,quantile,.975,na.rm=TRUE)),
  data.frame(Cohort="GSE69914_external",Metric=metric_names,Estimate=est_geo,
             Lower_95_CI=apply(boot_geo,2,quantile,.025,na.rm=TRUE),
             Upper_95_CI=apply(boot_geo,2,quantile,.975,na.rm=TRUE))
)
write.csv(ci_table,file.path(tab_dir,"bootstrap_95_percent_confidence_intervals.csv"),
          row.names=FALSE)

# ---------------- Additional analysis 2: calibration ----------------
calibration_data <- cohort_pred
calibration_data$Bin <- ave(calibration_data$Probability,
                            calibration_data$Cohort,
                            FUN=function(x) cut(
                              x,breaks=unique(quantile(x,probs=seq(0,1,.1),
                                                      na.rm=TRUE)),
                              include.lowest=TRUE,labels=FALSE))
calibration_data$PredictedClass <- ifelse(calibration_data$Probability>=best_threshold,
                                          "Tumour","Normal")
calibration <- aggregate(
  cbind(Observed=as.numeric(Actual=="Tumour"),
        Predicted=Probability) ~ Cohort+Bin,
  data=calibration_data,FUN=mean
)
calibration_counts <- aggregate(Probability ~ Cohort+Bin,
                                 data=calibration_data,FUN=length)
names(calibration_counts)[3] <- "N"
calibration <- merge(calibration,calibration_counts,by=c("Cohort","Bin"),
                     all.x=TRUE)
write.csv(calibration,file.path(add_dir,"calibration_data.csv"),row.names=FALSE)
pcal <- ggplot(calibration,aes(Predicted,Observed,colour=Cohort))+
  geom_point(aes(size=N))+geom_line()+
  geom_abline(slope=1,intercept=0,linetype=2)+
  coord_equal(xlim=c(0,1),ylim=c(0,1))+
  labs(title="Calibration of predicted tumour probabilities",
       x="Mean predicted probability",y="Observed tumour proportion",
       colour="Cohort",size="Bin size")+
  theme_classic(base_size=11)
save_plot(pcal,"Calibration_internal_external",add_dir,7,6)

# Brier scores (lower is better).
brier <- aggregate(I((Probability-as.numeric(Actual=="Tumour"))^2)~Cohort,
                   data=transform(cohort_pred,Actual=as.character(Actual)),
                   FUN=mean)
names(brier)[2] <- "Brier_score"
write.csv(brier,file.path(add_dir,"brier_scores.csv"),row.names=FALSE)

# ---------------- Additional analysis 3: precision-recall ----------------
pr_df <- do.call(rbind,lapply(levels(cohort_pred$Cohort),function(cc) {
  d<-subset(cohort_pred,Cohort==cc)
  z<-pr_xy(d$Actual,d$Probability); z$Cohort<-cc; z
}))
ppr <- ggplot(pr_df,aes(Recall,Precision,colour=Cohort))+
  geom_path(linewidth=1)+
  labs(title="Precision-recall curves",
       x="Recall (sensitivity)",y="Precision",colour=NULL)+
  theme_classic(base_size=11)+theme(legend.position="bottom")
save_plot(ppr,"Precision_recall_curves",add_dir,7,6)

# ---------------- Additional analysis 4: decision curve analysis ----------------
# Standard net benefit: TP/n - FP/n * threshold/(1-threshold).
# Treat-all and treat-none are reference strategies.
thresholds <- seq(.01,.99,by=.01)
dca_one <- function(y,p,cohort) {
  n<-length(y); prevalence<-mean(as.character(y)=="Tumour")
  model_nb<-vapply(thresholds,function(pt) {
    pred<-p>=pt
    tp<-sum(pred & as.character(y)=="Tumour")
    fp<-sum(pred & as.character(y)=="Normal")
    tp/n-(fp/n)*(pt/(1-pt))
  },numeric(1))
  all_nb<-prevalence-(1-prevalence)*(thresholds/(1-thresholds))
  none_nb<-rep(0,length(thresholds))
  data.frame(Threshold=thresholds,Net_benefit=c(model_nb,all_nb,none_nb),
             Strategy=rep(c("Model","Treat all","Treat none"),each=length(thresholds)),
             Cohort=cohort)
}
dca <- rbind(dca_one(y_test,test_prob,"TCGA internal test"),
             dca_one(y_geo,geo_prob,"GSE69914 external"))
write.csv(dca,file.path(add_dir,"decision_curve_analysis_data.csv"),row.names=FALSE)
pdca <- ggplot(dca,aes(Threshold,Net_benefit,colour=Strategy))+
  geom_line(linewidth=.8)+facet_wrap(~Cohort)+
  coord_cartesian(ylim=c(-.1,.8))+
  labs(title="Decision curve analysis",
       x="Threshold probability",y="Net benefit",colour=NULL)+
  theme_classic(base_size=11)+theme(legend.position="bottom")
save_plot(pdca,"Decision_curve_analysis",add_dir,10,5)

# ---------------- Additional analysis 5: performance table ----------------
performance <- rbind(
  confusion_metrics(y_test,test_prob,best_threshold,"TCGA_internal_test"),
  confusion_metrics(y_geo,geo_prob,best_threshold,"GSE69914_external")
)
write.csv(performance,file.path(tab_dir,"validation_performance_metrics.csv"),
          row.names=FALSE)
write.csv(as.data.frame.matrix(outer_cm),
          file.path(tab_dir,"nested_outer_OOF_confusion_matrix.csv"))

# Feature-selection stability across outer folds.
stability <- do.call(rbind,lapply(seq_along(outer_log$Outer_fold),function(i) {
  feats <- strsplit(outer_log$CpGs[i],";",fixed=TRUE)[[1]]
  data.frame(Outer_fold=outer_log$Outer_fold[i],CpG=feats)
}))
stability_summary <- as.data.frame(table(stability$CpG),stringsAsFactors=FALSE)
names(stability_summary)<-c("CpG","Outer_folds_selected")
stability_summary$Selection_frequency <- stability_summary$Outer_folds_selected/OUTER_FOLDS
write.csv(stability_summary,file.path(add_dir,
          "outer_fold_feature_selection_stability.csv"),row.names=FALSE)

# ---------------- Figure outputs index and session record ----------------
manifest <- data.frame(
  Figure=c("Figure 1","Figure 2","Figure 3","Figure 4A","Figure 4B",
           "Figure 5A","Figure 5B","Figure 6",
           "Figure S1","Figure S2","Figure S3"),
  Description=c(
    "Study design workflow",
    "22-CpG TCGA training heatmap",
    "Patient-blocked limma volcano plot",
    "Final Elastic Net coefficients",
    "Inner-CV lambda selection",
    "ROC curves for TCGA and GEO",
    "Confusion matrices for TCGA and GEO",
    "Predicted probability distributions",
    "PCA of TCGA and GEO",
    "Patient-grouped outer-fold class distributions",
    "Beta distributions for each CpG"
  ),
  Folder=c(rep("Main_Figures",8),rep("Supplementary_Figures",3))
)
write.csv(manifest,file.path(fig_out,"figure_manifest.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(fig_out,"R_sessionInfo.txt"))




# ============================================================
# FIGURE: Ranking of 14 prioritised SOX2 promoter CpGs
# Highlight the top 8 selected for MSP-PCR validation
# ============================================================

library(ggplot2)

# Use the existing top14_cpgs object generated in Section 2
plot_data <- top14_cpgs

# Mark the eight CpGs selected for experimental validation
plot_data$Validation <- ifelse(
  plot_data$Rank <= 8,
  "Selected for MSP-PCR",
  "Not selected"
)

# Preserve ranking order (1 at the top)
plot_data$CpG <- factor(
  plot_data$CpG,
  levels = rev(plot_data$CpG)
)

# Create the plot
p_rank14 <- ggplot(
  plot_data,
  aes(
    x = Priority_score,
    y = CpG,
    fill = Validation
  )
) +
  geom_col(
    width = 0.72,
    colour = "black",
    linewidth = 0.25
  ) +
  geom_text(
    aes(label = paste0("Rank ", Rank)),
    hjust = -0.15,
    size = 3.4
  ) +
  scale_fill_manual(
    values = c(
      "Selected for MSP-PCR" = "#356A9A",
      "Not selected" = "#C9CED6"
    )
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.18))
  ) +
  labs(
    x = "Composite priority score",
    y = "SOX2 promoter CpG sites",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(
      face = "bold",
      colour = "black"
    ),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.5),
    plot.margin = margin(10, 25, 10, 10)
  )

# Save publication-quality outputs
fig_dir <- file.path(comparison_out, "04_figures")

ggsave(
  file.path(fig_dir, "Figure_3D_CpG_Ranking_14.tiff"),
  plot = p_rank14,
  width = 8,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

ggsave(
  file.path(fig_dir, "Figure_3D_CpG_Ranking_14.pdf"),
  plot = p_rank14,
  width = 8,
  height = 6,
  units = "in"
)

ggsave(
  file.path(fig_dir, "Figure_3D_CpG_Ranking_14.png"),
  plot = p_rank14,
  width = 8,
  height = 6,
  units = "in",
  dpi = 600
)

print(p_rank14)

cat("\nFigure 3D saved successfully in:\n", fig_dir, "\n")


























# ================================================================
# PUBLICATION TABLES 4-7: SOX2-associated CpG methylation analysis
# Run AFTER the uploaded TCGA 22-CpG/four-algorithm pipeline.
#
# Required objects from the main pipeline:
#   tcga_mat, tcga_meta, CPGS, X_all, y_all, patient_id_all,
#   comparison_out, top14_cpgs
#
# Table 7 requires the actual eight MSP-PCR targets and primer
# sequences. Do not treat the 101-bp genomic flanking sequences
# retrieved by the main pipeline as MSP primers.
# ================================================================

options(stringsAsFactors = FALSE)

# --------------------------- USER SETTINGS ---------------------------

# Enter the EXACT eight CpGs experimentally used for MSP-PCR.
# The default uses the top eight ranked by the computational pipeline.
# Replace this vector if the wet-lab eight were different.
MSP_CPGS <- if (exists("top14_cpgs")) head(top14_cpgs$CpG, 8) else character(0)

# Enter validated MSP primer sequences in the same CpG order.
# Leave NA until the actual designed/validated primers are available.
# Do not copy the 101-bp flanking sequence into these fields.
MSP_PRIMERS <- data.frame(
  CpG = MSP_CPGS,
  Forward_primer = NA_character_,
  Reverse_primer = NA_character_
)

# Optional: provide a data.frame with columns CpG, Forward_primer,
# Reverse_primer to replace the blank template above.
# Example:
# MSP_PRIMERS <- read.csv("actual_validated_MSP_primers.csv")

# --------------------------- OUTPUT FOLDER ---------------------------

if (!exists("comparison_out")) {
  stop("comparison_out not found. Run the four-algorithm pipeline first.")
}
table_out <- file.path(comparison_out, "09_publication_tables")
dir.create(table_out, recursive = TRUE, showWarnings = FALSE)

# --------------------------- CHECK INPUTS ----------------------------

required_objects <- c("tcga_mat", "tcga_meta", "CPGS")
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects)) {
  stop("Missing required objects: ", paste(missing_objects, collapse = ", "))
}
if (!requireNamespace("limma", quietly = TRUE)) {
  stop("Install Bioconductor package 'limma' before running this script.")
}
if (!requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19",
                      quietly = TRUE) ||
    !requireNamespace("minfi", quietly = TRUE)) {
  message("For Table 7 genomic annotations, install ",
          "IlluminaHumanMethylation450kanno.ilmn12.hg19 and minfi.")
}

# Align TCGA metadata to matrix columns.
if (!all(CPGS %in% rownames(tcga_mat))) {
  stop("Some CpGs in CPGS are absent from rownames(tcga_mat).")
}
if (!all(c("sample_id", "class") %in% names(tcga_meta))) {
  stop("tcga_meta must contain sample_id and class columns.")
}
idx <- match(colnames(tcga_mat), as.character(tcga_meta$sample_id))
if (anyNA(idx)) stop("tcga_mat columns do not match tcga_meta$sample_id.")
meta <- tcga_meta[idx, , drop = FALSE]
class <- factor(as.character(meta$class), levels = c("Normal", "Tumour"))
if (anyNA(class)) stop("tcga_meta$class must contain 'Normal' and 'Tumour'.")

# Samples x CpGs matrix.
X <- t(as.matrix(tcga_mat[CPGS, , drop = FALSE]))
storage.mode(X) <- "double"
colnames(X) <- CPGS

# Patient identifiers are derived from TCGA barcodes.
patient_id <- substr(as.character(meta$sample_id), 1, 12)
if (anyNA(patient_id) || any(patient_id == "")) {
  stop("Unable to derive patient identifiers from TCGA barcodes.")
}

# ---------------- TABLE 4: DIFFERENTIAL METHYLATION ------------------

# Table 4 is a descriptive cohort-level comparison across the supplied
# TCGA samples. The paired/repeated-sample correlation is accounted for
# using duplicateCorrelation when estimable. This analysis is distinct
# from the training-only screening used for model development.

design <- model.matrix(~ class)
corfit <- tryCatch(
  limma::duplicateCorrelation(t(X), design = design, block = factor(patient_id)),
  error = function(e) NULL
)

if (!is.null(corfit) && is.finite(corfit$consensus)) {
  fit <- limma::lmFit(t(X), design, block = factor(patient_id),
                      correlation = corfit$consensus)
} else {
  fit <- limma::lmFit(t(X), design)
}
fit <- limma::eBayes(fit)
limma_tab <- limma::topTable(fit, coef = "classTumour",
                             number = Inf, sort.by = "none")

normal_mean <- colMeans(X[class == "Normal", , drop = FALSE], na.rm = TRUE)
tumour_mean <- colMeans(X[class == "Tumour", , drop = FALSE], na.rm = TRUE)

table4 <- data.frame(
  CpG_ID = rownames(limma_tab),
  Normal_mean_beta = as.numeric(normal_mean[rownames(limma_tab)]),
  Tumour_mean_beta = as.numeric(tumour_mean[rownames(limma_tab)]),
  Delta_beta = as.numeric(tumour_mean[rownames(limma_tab)] -
                            normal_mean[rownames(limma_tab)]),
  P_value = limma_tab$P.Value,
  FDR = limma_tab$adj.P.Val,
  stringsAsFactors = FALSE
)
table4 <- table4[match(CPGS, table4$CpG_ID), ]
table4$Normal_mean_beta <- round(table4$Normal_mean_beta, 4)
table4$Tumour_mean_beta <- round(table4$Tumour_mean_beta, 4)
table4$Delta_beta <- round(table4$Delta_beta, 4)
table4$P_value <- signif(table4$P_value, 4)
table4$FDR <- signif(table4$FDR, 4)
write.csv(table4, file.path(table_out, "Table4_Differential_methylation_22_CpGs.csv"),
          row.names = FALSE, na = "")

# ---------------- TABLE 5: FOUR-ALGORITHM PERFORMANCE ----------------

metrics_file <- file.path(comparison_out, "05_tables",
                          "four_algorithm_internal_external_metrics.csv")
if (!file.exists(metrics_file)) {
  stop("Cannot find four_algorithm_internal_external_metrics.csv. ",
       "Run Section 2 of the main pipeline first.")
}
metrics <- read.csv(metrics_file, check.names = FALSE)

required_metrics <- c("Model", "Cohort", "Accuracy", "Balanced_accuracy",
                      "Sensitivity", "Specificity", "F1", "AUC")
if (!all(required_metrics %in% names(metrics))) {
  stop("Four-algorithm metrics file is missing: ",
       paste(setdiff(required_metrics, names(metrics)), collapse = ", "))
}

table5 <- metrics[, required_metrics]
names(table5) <- c("Model", "Validation_cohort", "Accuracy",
                   "Balanced_accuracy", "Sensitivity", "Specificity",
                   "F1_score", "AUC")
# Convert proportions to percentages for conventional manuscript display.
metric_cols <- c("Accuracy", "Balanced_accuracy", "Sensitivity",
                 "Specificity", "F1_score", "AUC")
table5[metric_cols] <- lapply(table5[metric_cols], function(z) round(100*z, 1))
table5$Model <- factor(table5$Model,
                       levels = c("ElasticNet", "RandomForest", "RBF_SVM", "XGBoost"))
table5$Validation_cohort <- factor(
  table5$Validation_cohort,
  levels = c("TCGA_internal_test", "GSE69914_external")
)
table5 <- table5[order(table5$Model, table5$Validation_cohort), ]
table5$Model <- as.character(table5$Model)
table5$Validation_cohort <- as.character(table5$Validation_cohort)
write.csv(table5, file.path(table_out, "Table5_Four_algorithm_performance.csv"),
          row.names = FALSE, na = "")

# ---------------- TABLE 6: PRIORITISED CpG SITES ---------------------

rank_file <- file.path(comparison_out, "07_CpG_ranking",
                       "all_22_CpGs_ranked_by_stability_and_methylation_evidence.csv")
if (!file.exists(rank_file)) {
  stop("Cannot find all_22_CpGs_ranked_by_stability_and_methylation_evidence.csv. ",
       "Run the CpG ranking section of the main pipeline first.")
}
ranked <- read.csv(rank_file, check.names = FALSE)

required_rank <- c("Rank", "CpG", "Priority_score",
                   "Outer_fold_selection_frequency", "FDR", "Delta_beta")
if (!all(required_rank %in% names(ranked))) {
  stop("CpG ranking file is missing required columns: ",
       paste(setdiff(required_rank, names(ranked)), collapse = ", "))
}

table6 <- ranked[, required_rank]
names(table6) <- c("Rank", "CpG_ID", "Priority_score",
                   "Selection_frequency", "FDR", "Delta_beta")
table6$Priority_score <- round(table6$Priority_score, 4)
table6$Selection_frequency <- round(table6$Selection_frequency, 2)
table6$FDR <- signif(table6$FDR, 4)
table6$Delta_beta <- round(table6$Delta_beta, 4)
table6 <- table6[order(table6$Rank), ]
write.csv(table6, file.path(table_out, "Table6_Prioritised_CpG_sites.csv"),
          row.names = FALSE, na = "")

# ---------------- TABLE 7: EIGHT MSP-PCR TARGETS ---------------------

if (length(MSP_CPGS) != 8 || anyDuplicated(MSP_CPGS)) {
  stop("MSP_CPGS must contain exactly eight unique CpG IDs.")
}
if (!all(MSP_CPGS %in% CPGS)) {
  stop("One or more MSP_CPGS are not in the 22-CpG analysis list.")
}

# Retrieve Illumina 450K hg19 annotation for genomic position/context.
if (!requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19",
                      quietly = TRUE) ||
    !requireNamespace("minfi", quietly = TRUE)) {
  stop("Install IlluminaHumanMethylation450kanno.ilmn12.hg19 and minfi ",
       "to generate Table 7 genomic annotations.")
}









# Load and attach annotation package
suppressPackageStartupMessages({
  library(minfi)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})

# Load annotation data
data(
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  package = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  envir = .GlobalEnv
)

# Retrieve annotation object
anno_obj <- IlluminaHumanMethylation450kanno.ilmn12.hg19

# Extract annotation
anno <- minfi::getAnnotation(anno_obj)

# Verify
cat("Annotation dimensions:", dim(anno), "\n")
print(head(anno))










packageVersion("minfi")
packageVersion("IlluminaHumanMethylation450kanno.ilmn12.hg19")

search()
class(anno_obj)




# Check whether the annotation object is valid
class(anno_obj)

# Inspect its available annotation data
methods(class = "IlluminaMethylationAnnotation")

# Try extracting annotation without reloading packages
anno <- tryCatch(
  minfi::getAnnotation(anno_obj),
  error = function(e) {
    message("getAnnotation failed: ", conditionMessage(e))
    NULL
  }
)




















library(minfi)

library(IlluminaHumanMethylation450kanno.ilmn12.hg19)

anno_obj <- getAnnotation(
  IlluminaHumanMethylation450kanno.ilmn12.hg19
)

anno <- as.data.frame(anno_obj)

d
head(aim(anno)nno)






anno <- minfi::getAnnotation(anno_obj)
anno$CpG_ID <- rownames(anno)

anno_cols <- intersect(
  c("chr", "pos", "strand", "UCSC_RefGene_Name",
    "UCSC_RefGene_Group", "Relation_to_UCSC_CpG_Island"),
  names(anno)
)
anno_sub <- anno[match(MSP_CPGS, anno$CpG_ID), anno_cols, drop = FALSE]
anno_sub$CpG_ID <- MSP_CPGS

if (anyNA(anno_sub$chr) || anyNA(anno_sub$pos)) {
  warning("Some selected CpGs could not be mapped in the hg19 450K annotation.")
}

# Primer sequences must be supplied from the actual MSP-PCR design/validation.
if (!all(c("CpG", "Forward_primer", "Reverse_primer") %in% names(MSP_PRIMERS))) {
  stop("MSP_PRIMERS must contain CpG, Forward_primer and Reverse_primer.")
}
if (anyDuplicated(MSP_PRIMERS$CpG) ||
    !setequal(MSP_PRIMERS$CpG, MSP_CPGS)) {
  stop("MSP_PRIMERS must have exactly one row for each MSP_CPGS.")
}
primer_sub <- MSP_PRIMERS[match(MSP_CPGS, MSP_PRIMERS$CpG),
                          c("Forward_primer", "Reverse_primer"), drop = FALSE]

table7 <- data.frame(
  Rank = match(MSP_CPGS, ranked$CpG),
  CpG_ID = MSP_CPGS,
  Genome_build = "hg19",
  Chromosome = if ("chr" %in% names(anno_sub)) anno_sub$chr else NA,
  Position_hg19 = if ("pos" %in% names(anno_sub)) anno_sub$pos else NA,
  Strand = if ("strand" %in% names(anno_sub)) anno_sub$strand else NA,
  Gene_annotation = if ("UCSC_RefGene_Name" %in% names(anno_sub))
    anno_sub$UCSC_RefGene_Name else NA,
  Genomic_context = if ("UCSC_RefGene_Group" %in% names(anno_sub))
    anno_sub$UCSC_RefGene_Group else NA,
  CpG_island_relation = if ("Relation_to_UCSC_CpG_Island" %in% names(anno_sub))
    anno_sub$Relation_to_UCSC_CpG_Island else NA,
  Forward_MSP_primer_5to3 = primer_sub$Forward_primer,
  Reverse_MSP_primer_5to3 = primer_sub$Reverse_primer,
  stringsAsFactors = FALSE
)
table7 <- table7[order(table7$Rank), ]
write.csv(table7, file.path(table_out, "Table7_MSP_CpG_annotation_and_primers.csv"),
          row.names = FALSE, na = "")

# ---------------- OPTIONAL: COMBINED EXCEL WORKBOOK ------------------

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  table_list <- list(
    "Table 4" = table4,
    "Table 5" = table5,
    "Table 6" = table6,
    "Table 7" = table7
  )
  for (nm in names(table_list)) {
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeDataTable(wb, nm, table_list[[nm]], withFilter = TRUE)
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(table_list[[nm]])),
                           widths = "auto")
  }
  openxlsx::saveWorkbook(
    wb, file.path(table_out, "Publication_Tables_4_to_7.xlsx"), overwrite = TRUE
  )
} else {
  message("Install 'openxlsx' to also create a combined Excel workbook.")
}

cat("\nPublication tables generated in:\n", normalizePath(table_out), "\n")
cat("Files:\n")
print(list.files(table_out))
cat("\nImportant: Table 7 primer fields remain blank until actual validated ",
    "MSP-PCR primer sequences are entered.\n")


cat("\nManuscript figures and additional analyses completed.\n")
cat("Output folder:\n",fig_out,"\n")
cat("Main figures: ",main_dir,"\n")
cat("Supplementary figures: ",supp_dir,"\n")
cat("Additional analyses: ",add_dir,"\n")
cat("Tables: ",tab_dir,"\n")
