# =============================================================================
# SOX2 PROMOTER CpG METHYLATION: REPRODUCIBLE ANALYSIS PIPELINE
# TCGA-BRCA model development, patient-level validation, and GSE69914 external validation
#
# PURPOSE AND SCOPE
# This script performs the computational analyses for the manuscript:
# TCGA-BRCA data processing, 22-CpG analysis, patient-level data partitioning,
# nested LASSO feature selection, four-/five-CpG signature modelling, internal
# validation, and frozen-model external validation using GSE69914.
# It does not implement laboratory procedures such as DNA extraction,
# bisulphite conversion, MSP-PCR, or immunohistochemistry.
#
# REPRODUCIBILITY NOTES
# 1) Run the complete script from top to bottom using the input files and
#    directory structure specified in Section 0.
# 2) The corrected four-CpG signature is cg00666105, cg05664581, cg15106134,
#    and cg02573703. The five-CpG signature adds cg19258425.
# 3) The script checks the expected nested-LASSO stability pattern:
#    the four core probes in 5/5 folds and cg19258425 in 3/5 folds.
# 4) GSE69914 is reserved for external validation and is not used for feature
#    selection, model tuning, or TCGA threshold selection.
# 5) Confirm the GSE69914 beta/M-value scale and tumour/normal status coding
#    against the GEO Series Matrix metadata before interpreting results.
# 6) The exploratory full-22-CpG benchmark and fixed-signature analyses are
#    reported separately. Panel-comparison OOF estimates are descriptive
#    because panel membership was derived from the TCGA training partition;
#    the locked TCGA test set and frozen GEO cohort provide independent
#    evaluation of the fitted models.
# =============================================================================

options(stringsAsFactors = FALSE)
set.seed(20261124)

# --------------------------- 0. ANALYSIS SETTINGS --------------------------
# Set PROJECT to the folder containing the raw TCGA and GEO input files.
# Expected input structure:
#   PROJECT/data/raw/TCGA/TCGA-BRCA.methylation450.tsv[.gz]
#   PROJECT/data/raw/TCGA/TCGA-BRCA.star_fpkm-uq.tsv[.gz]
#   PROJECT/data/raw/GEO/GSE69914/GSE69914_series_matrix.txt.gz
PROJECT <- path.expand("~/Desktop/CDK1_SOX2_Analysis")
TCGA_DIR <- file.path(PROJECT, "data", "raw", "TCGA")
GSE_FILE <- file.path(PROJECT, "data", "raw", "GEO", "GSE69914",
                      "GSE69914_series_matrix.txt.gz")
OUT <- file.path(PROJECT, "results", "MANUSCRIPT_MASTER_ANALYSIS")
# Final deliverable folders. Tables and figures are first written to staging
# folders and automatically sorted into manuscript/supplementary destinations
# after the analysis has completed successfully.
DIRS <- list(
  scripts = file.path(OUT, "00_scripts"),
  main_tables = file.path(OUT, "01_main_manuscript", "tables"),
  supplementary_tables = file.path(OUT, "02_supplementary", "tables"),
  main_figures = file.path(OUT, "01_main_manuscript", "figures"),
  supplementary_figures = file.path(OUT, "02_supplementary", "figures"),
  qc_figures = file.path(OUT, "03_quality_control", "figures"),
  models = file.path(OUT, "04_models"),
  predictions = file.path(OUT, "05_predictions"),
  logs = file.path(OUT, "06_logs"),
  reports = file.path(OUT, "07_reports"),
  staging_tables = file.path(OUT, "_staging", "tables"),
  staging_figures = file.path(OUT, "_staging", "figures")
)
for (d in unlist(DIRS, use.names=FALSE))
  dir.create(d, recursive=TRUE, showWarnings=FALSE)
TAB <- DIRS$staging_tables
FIG <- DIRS$staging_figures
MOD <- DIRS$models

# Preserve an exact copy of the analysis script in the output package.
script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
source_script <- if (length(script_arg)) sub("^--file=", "", script_arg[1]) else ""
# RStudio does not always expose --file; use its active-document path when available.
if (!nzchar(source_script) && requireNamespace("rstudioapi", quietly=TRUE) &&
    rstudioapi::isAvailable()) {
  source_script <- rstudioapi::getActiveDocumentContext()$path
}
if (nzchar(source_script) && file.exists(source_script))
  file.copy(source_script, file.path(DIRS$scripts,
    "SOX2_CpG_Methylation_Corrected_Analysis.R"), overwrite=TRUE)

CPGS <- c(
  "cg14783675","cg08062338","cg00666105","cg12930100",
  "cg05664581","cg25933341","cg01023203","cg11142406",
  "cg27331851","cg02573703","cg11129008","cg08464053",
  "cg04948892","cg19258425","cg18148179","cg17051733",
  "cg15106134","cg07747133","cg01340005","cg13049182",
  "cg20106776","cg24782772"
)
SOX2_ID <- "ENSG00000181449"

# Signature panels are derived from nested LASSO stability in the TCGA
# training partition. They are assigned after the nested feature-selection step.
PANEL_4 <- NULL
PANEL_5 <- NULL
SEED <- 20261124
K_OUTER <- 5
TEST_FRACTION <- 0.20
FIXED_THRESHOLD <- 0.50
GSE_SCALE <- "BETA"  # Change to "M" only if GEO values are M-values.
GSE_STATUS_CODES <- c(normal=0L, tumour=2L)
# Samples assigned other status codes are excluded from the GEO analysis.

# ----------------------------- 1. REQUIRED PACKAGES -----------------------
cran <- c("data.table","dplyr","tidyr","ggplot2","tibble","caret",
          "glmnet","pROC","ranger","kernlab","gbm")
for (p in cran) {
  if (!requireNamespace(p, quietly=TRUE))
    install.packages(p, repos="https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(ggplot2)
  library(tibble); library(caret); library(glmnet); library(pROC)
})

# ------------------------------ 2. HELPER FUNCTIONS -----------------------
find_one <- function(dir, pattern) {
  z <- list.files(dir, pattern=pattern, recursive=TRUE, full.names=TRUE,
                  ignore.case=TRUE)
  if (length(z) != 1L)
    stop("Expected exactly one file matching ", pattern, " in ", dir,
         "; found ", length(z), ".")
  z[[1]]
}

read_selected_tcga <- function(path, ids, strip_version=FALSE) {
  # Read a feature-by-sample matrix and retain the requested feature identifiers.
  dat <- data.table::fread(path, data.table=FALSE, check.names=FALSE)
  idcol <- as.character(dat[[1]])
  if (strip_version) idcol <- sub("\\.[0-9]+$", "", idcol)
  if (anyDuplicated(idcol)) stop("Duplicate feature IDs in ", basename(path))
  missing <- setdiff(ids, idcol)
  if (length(missing)) stop("Missing IDs in ", basename(path), ": ",
                            paste(missing, collapse=", "))
  idx <- match(ids, idcol)
  m <- as.matrix(dat[idx, -1, drop=FALSE])
  suppressWarnings(storage.mode(m) <- "numeric")
  rownames(m) <- ids
  m
}

make_tcga_meta <- function(sample_ids) {
  x <- data.frame(
    Barcode=sample_ids,
    Patient=substr(sample_ids,1,12),
    SampleType=substr(sample_ids,14,15),
    stringsAsFactors=FALSE
  )
  x <- x[x$SampleType %in% c("01","11"),,drop=FALSE]
  x <- x[order(x$Patient,x$SampleType,x$Barcode),,drop=FALSE]
  # Retain at most one tumour and one normal sample for each patient.
  x <- x[!duplicated(paste(x$Patient,x$SampleType)),,drop=FALSE]
  x$Class <- factor(ifelse(x$SampleType=="01","Tumour","Normal"),
                    levels=c("Tumour","Normal"))
  rownames(x) <- NULL
  x
}

patient_strata <- function(meta) {
  meta %>% group_by(Patient) %>%
    summarise(has_tumour=any(Class=="Tumour"),
              has_normal=any(Class=="Normal"), .groups="drop") %>%
    mutate(Stratum=case_when(
      has_tumour & has_normal ~ "Paired",
      has_normal ~ "Normal_only",
      TRUE ~ "Tumour_only"
    ))
}

make_patient_split <- function(dat, test_fraction=0.20, seed=1) {
  p <- patient_strata(dat)
  set.seed(seed)
  train_ids <- unlist(lapply(split(p$Patient,p$Stratum), function(ids) {
    if (length(ids)<2) return(ids)
    n <- max(1L,min(length(ids)-1L,floor((1-test_fraction)*length(ids))))
    sample(ids,n)
  }), use.names=FALSE)
  list(train=dat %>% filter(Patient %in% train_ids),
       test=dat %>% filter(!Patient %in% train_ids),
       train_patients=train_ids,
       test_patients=setdiff(p$Patient,train_ids))
}

make_group_folds <- function(meta, k=5, seed=1) {
  p <- patient_strata(meta)
  if (nrow(p)<k) stop("Fewer unique patients than requested CV folds.")
  set.seed(seed)
  p$Fold <- NA_integer_
  for (s in unique(p$Stratum)) {
    ii <- which(p$Stratum==s)
    p$Fold[ii] <- sample(rep(seq_len(k),length.out=length(ii)))
  }
  folds <- lapply(seq_len(k), function(j)
    which(meta$Patient %in% p$Patient[p$Fold==j]))
  for (j in seq_len(k)) {
    if (length(unique(meta$Class[folds[[j]]]))<2 ||
        length(unique(meta$Class[-folds[[j]]]))<2)
      stop("A grouped fold lacks a class. Reduce K or inspect patient counts.")
    if (length(intersect(unique(meta$Patient[folds[[j]]]),
                         unique(meta$Patient[-folds[[j]]])))>0)
      stop("Patient leakage detected.")
  }
  folds
}

paired_screen <- function(dat, beta, min_pairs=5,
                          fdr_cut=0.05, delta_cut=0.10) {
  # Compare paired tumour and normal samples using patient-level median beta values.
  stopifnot(nrow(beta)==nrow(dat))
  out <- lapply(colnames(beta), function(g) {
    ti <- dat$Class=="Tumour"; ni <- dat$Class=="Normal"
    tv <- tapply(beta[ti,g],dat$Patient[ti],median,na.rm=TRUE)
    nv <- tapply(beta[ni,g],dat$Patient[ni],median,na.rm=TRUE)
    ids <- intersect(names(tv),names(nv))
    tv <- tv[ids]; nv <- nv[ids]
    ok <- is.finite(tv) & is.finite(nv)
    tv <- tv[ok]; nv <- nv[ok]
    n <- length(tv)
    if (n>=min_pairs) {
      delta <- tv-nv
      pv <- wilcox.test(tv,nv,paired=TRUE,exact=FALSE)$p.value
      data.frame(CpG=g,N_pairs=n,Tumour_mean=mean(tv),Normal_mean=mean(nv),
                 Paired_delta_beta=mean(delta),P_value=pv)
    } else {
      data.frame(CpG=g,N_pairs=n,Tumour_mean=NA_real_,Normal_mean=NA_real_,
                 Paired_delta_beta=NA_real_,P_value=NA_real_)
    }
  })
  z <- bind_rows(out)
  z$FDR <- p.adjust(z$P_value,method="BH")
  z$Selected <- !is.na(z$FDR) & z$FDR<fdr_cut &
    abs(z$Paired_delta_beta)>=delta_cut
  z
}

metric_row <- function(y, prob, dataset, threshold=0.5) {
  y <- factor(as.character(y),levels=c("Tumour","Normal"))
  pred <- factor(ifelse(prob>=threshold,"Tumour","Normal"),
                 levels=c("Tumour","Normal"))
  cm <- table(Observed=y,Predicted=pred)
  TP <- unname(cm["Tumour","Tumour"]); FN <- unname(cm["Tumour","Normal"])
  TN <- unname(cm["Normal","Normal"]); FP <- unname(cm["Normal","Tumour"])
  se <- if(TP+FN>0) TP/(TP+FN) else NA_real_
  sp <- if(TN+FP>0) TN/(TN+FP) else NA_real_
  ppv <- if(TP+FP>0) TP/(TP+FP) else NA_real_
  f1 <- if(is.finite(ppv+se) && ppv+se>0) 2*ppv*se/(ppv+se) else NA_real_
  roc <- pROC::roc(y,prob,levels=c("Normal","Tumour"),direction="<",quiet=TRUE)
  ci <- as.numeric(pROC::ci.auc(roc))
  list(
    metrics=data.frame(Dataset=dataset,N=length(y),
      Tumour=sum(y=="Tumour"),Normal=sum(y=="Normal"),
      Accuracy=(TP+TN)/sum(cm),Sensitivity=se,Specificity=sp,
      Precision=ppv,F1= f1,Balanced_Accuracy=mean(c(se,sp)),
      AUC=as.numeric(pROC::auc(roc)),AUC_CI_Lower=ci[1],
      AUC_CI_Upper=ci[3],TP=TP,TN=TN,FP=FP,FN=FN),
    confusion=cm,roc=roc,predicted=pred
  )
}

save_eval <- function(ev, prefix) {
  write.csv(ev$metrics,file.path(TAB,paste0(prefix,"_metrics.csv")),row.names=FALSE)
  write.csv(as.data.frame.matrix(ev$confusion),
            file.path(TAB,paste0(prefix,"_confusion_matrix.csv")))
  png(file.path(FIG,paste0(prefix,"_ROC.png")),1800,1500,res=220)
  plot(ev$roc,main=paste0(prefix," | AUC = ",round(ev$metrics$AUC,3)))
  abline(0,1,lty=2); dev.off()
  d <- as.data.frame(as.table(ev$confusion))
  names(d) <- c("Observed","Predicted","Count")
  p <- ggplot(d,aes(Predicted,Observed,fill=Count))+
    geom_tile(colour="white")+geom_text(aes(label=Count),size=6)+
    scale_fill_gradient(low="white",high="steelblue")+
    theme_classic()+labs(title=prefix,x="Predicted",y="Observed")
  ggsave(file.path(FIG,paste0(prefix,"_confusion.pdf")),p,width=6,height=5)
}

read_geo_header <- function(path) {
  con <- gzfile(path,"rt"); on.exit(close(con))
  lines <- character()
  repeat {
    z <- readLines(con,n=5000,warn=FALSE)
    if (!length(z)) break
    ix <- grep("^!series_matrix_table_begin",z,ignore.case=TRUE)
    if (length(ix)) { lines <- c(lines,z[seq_len(ix[1]-1L)]); break }
    lines <- c(lines,z)
  }
  fields <- grep("^!Sample_",lines,value=TRUE)
  vals <- lapply(fields,function(s) {
    z <- strsplit(s,"\t",fixed=TRUE)[[1]][-1]
    gsub('^"|"$',"",z)
  })
  names(vals) <- sub("\t.*$","",fields)
  gsm <- vals[["!Sample_geo_accession"]]
  title <- vals[["!Sample_title"]]
  if (is.null(gsm)||is.null(title)) stop("Cannot parse GEO GSM IDs/titles.")
  ch <- grep("^!Sample_characteristics_ch1",names(vals),value=TRUE)
  chars <- if(length(ch)) {
    m <- do.call(cbind,vals[ch])
    apply(m,1,paste,collapse=" | ")
  } else rep("",length(gsm))
  # Extract the sample-status annotation from the GEO Series Matrix metadata.
  status_lines <- grep("^!Sample_characteristics_ch1.*status",lines,
                       value=TRUE,ignore.case=TRUE)
  if(length(status_lines)!=1)
    stop("Expected one GSE69914 status characteristics line; found ",
         length(status_lines),". Verify GEO status coding manually.")
  sf <- strsplit(status_lines[1],"\t",fixed=TRUE)[[1]][-1]
  sv <- gsub('"',"",sf,fixed=TRUE)
  code <- suppressWarnings(as.integer(sub("^.*: *([0-4])$","\\1",sv)))
  if(length(code)!=length(gsm)||anyNA(code))
    stop("Could not parse one status code per GSE69914 sample.")
  data.frame(GEO_ID=gsm,Title=title,Characteristics=chars,
             status_code=code,stringsAsFactors=FALSE)
}

read_geo_selected <- function(path, ids) {
  con <- gzfile(path,"rt"); on.exit(close(con))
  repeat {
    line <- readLines(con,n=1,warn=FALSE)
    if(!length(line)) stop("GEO table start not found.")
    if(grepl("series_matrix_table_begin",line,fixed=TRUE)) break
  }
  header <- strsplit(readLines(con,n=1,warn=FALSE),"\t",fixed=TRUE)[[1]]
  header <- gsub('"',"",header,fixed=TRUE)
  samples <- header[-1]
  m <- matrix(NA_real_,length(ids),length(samples),
              dimnames=list(ids,samples))
  found <- character()
  repeat {
    line <- readLines(con,n=1,warn=FALSE)
    if(!length(line)||grepl("series_matrix_table_end",line,fixed=TRUE)) break
    f <- strsplit(line,"\t",fixed=TRUE)[[1]]
    if(!length(f)) next
    id <- gsub('"',"",f[1],fixed=TRUE)
    if(id %in% ids) {
      v <- suppressWarnings(as.numeric(gsub('"',"",f[-1],fixed=TRUE)))
      if(length(v)!=length(samples)) stop("GEO column mismatch at ",id)
      m[id,] <- v; found <- c(found,id)
    }
    if(length(found)==length(ids)) break
  }
  miss <- setdiff(ids,found)
  if(length(miss)) stop("GSE69914 missing probes: ",paste(miss,collapse=", "))
  m
}

# -------------------------- 3. IMPORT TCGA DATA ----------------------------
message("Loading TCGA matrices...")
meth_file <- find_one(TCGA_DIR,"^TCGA-BRCA\\.methylation450\\.tsv(\\.gz)?$")
expr_file <- find_one(TCGA_DIR,"^TCGA-BRCA\\.star_fpkm-uq\\.tsv(\\.gz)?$")
meth_all <- read_selected_tcga(meth_file,CPGS)
expr_all <- read_selected_tcga(expr_file,SOX2_ID,strip_version=TRUE)
if(min(meth_all,na.rm=TRUE)<0 || max(meth_all,na.rm=TRUE)>1)
  stop("TCGA methylation values are outside beta-value range [0,1].")
meta_all <- make_tcga_meta(colnames(meth_all))
common <- intersect(meta_all$Barcode,colnames(meth_all))
meta_all <- meta_all[match(common,meta_all$Barcode),]
meth_all <- meth_all[,common,drop=FALSE]
if(anyNA(meth_all)) warning("Missing TCGA CpG values detected; caret median imputation is used in model fits.")

write.csv(meta_all,file.path(TAB,"01_TCGA_sample_metadata.csv"),row.names=FALSE)

# -------------------- 4. SOX2 EXPRESSION AND 22-CpG ANALYSIS ---------------
message("Running 22-CpG tumour/normal analysis...")
tum <- meta_all$Barcode[meta_all$Class=="Tumour"]
nor <- meta_all$Barcode[meta_all$Class=="Normal"]
cpg_stats <- bind_rows(lapply(CPGS,function(g) {
  a <- meth_all[g,tum]; b <- meth_all[g,nor]
  data.frame(CpG=g,N_Tumour=sum(is.finite(a)),N_Normal=sum(is.finite(b)),
    Mean_Tumour=mean(a,na.rm=TRUE),Mean_Normal=mean(b,na.rm=TRUE),
    Median_Tumour=median(a,na.rm=TRUE),Median_Normal=median(b,na.rm=TRUE),
    Delta_beta=mean(a,na.rm=TRUE)-mean(b,na.rm=TRUE),
    P_value=wilcox.test(a,b,exact=FALSE)$p.value)
})) %>% mutate(FDR=p.adjust(P_value,"BH"))
write.csv(cpg_stats,file.path(TAB,"02_TCGA_22CpG_differential_methylation.csv"),row.names=FALSE)

meth_long <- as.data.frame(t(meth_all),check.names=FALSE) %>%
  rownames_to_column("Barcode") %>%
  pivot_longer(all_of(CPGS),names_to="CpG",values_to="Beta") %>%
  left_join(meta_all,by="Barcode") %>% filter(is.finite(Beta))
p <- ggplot(meth_long,aes(Class,Beta,fill=Class))+
  geom_boxplot(outlier.shape=NA)+geom_jitter(width=.12,alpha=.10,size=.35)+
  facet_wrap(~CpG,ncol=4)+theme_bw()+
  labs(title="TCGA-BRCA: 22 SOX2-associated CpGs",x=NULL,y="Beta value")
ggsave(file.path(FIG,"01_TCGA_22CpG_boxplots.pdf"),p,width=12,height=13)

# SOX2 expression analysis using FPKM-UQ values after log2 transformation.
expr_meta <- make_tcga_meta(colnames(expr_all))
expr_meta <- expr_meta[expr_meta$Barcode %in% colnames(expr_all),]
expr_log <- log2(expr_all[SOX2_ID,expr_meta$Barcode,drop=FALSE]+1)
rownames(expr_log) <- "SOX2"
expr_long <- data.frame(
  Barcode=colnames(expr_log),
  SOX2=as.numeric(expr_log[1,]),
  stringsAsFactors=FALSE
) %>% left_join(expr_meta,by="Barcode")
expr_stats <- data.frame(
  Gene="SOX2",
  N_Tumour=sum(expr_long$Class=="Tumour"),
  N_Normal=sum(expr_long$Class=="Normal"),
  Mean_Tumour=mean(expr_long$SOX2[expr_long$Class=="Tumour"],na.rm=TRUE),
  Mean_Normal=mean(expr_long$SOX2[expr_long$Class=="Normal"],na.rm=TRUE),
  P_value=wilcox.test(SOX2~Class,data=expr_long,exact=FALSE)$p.value
) %>% mutate(FDR=P_value)
write.csv(expr_stats,file.path(TAB,"03_SOX2_expression.csv"),row.names=FALSE)
p <- ggplot(expr_long,aes(Class,SOX2,fill=Class))+
  geom_boxplot(outlier.shape=NA)+geom_jitter(width=.12,alpha=.12)+
  theme_bw()+labs(title="SOX2 expression in TCGA-BRCA",
                  x=NULL,y="log2(FPKM-UQ + 1)")
ggsave(file.path(FIG,"02_SOX2_expression.pdf"),p,width=6,height=5)

# Methylation-expression correlation analysis is not included in this
# manuscript pipeline. The separate TCGA SOX2 tumour-versus-normal
# expression comparison above is retained.


# ----------------------- 5. PATIENT-LEVEL DATA PARTITION -------------------
message("Creating patient-level TCGA split...")
dat <- as.data.frame(t(meth_all),check.names=FALSE) %>%
  rownames_to_column("Barcode") %>%
  inner_join(meta_all[,c("Barcode","Patient","Class")],by="Barcode")
split_obj <- make_patient_split(dat,TEST_FRACTION,SEED)
train <- split_obj$train; test <- split_obj$test
if(length(intersect(unique(train$Patient),unique(test$Patient))))
  stop("Patient leakage between training and test.")
if(length(unique(train$Class))<2||length(unique(test$Class))<2)
  stop("Both classes must be present in training and locked test sets.")
write.csv(data.frame(Barcode=dat$Barcode,Patient=dat$Patient,Class=dat$Class,
  Set=ifelse(dat$Patient %in% split_obj$train_patients,"Training","Locked_test")),
  file.path(TAB,"06_patient_level_train_test_split.csv"),row.names=FALSE)

# ------------------ 6. EXPLORATORY 22-CpG MODEL BENCHMARK -----------------
# This benchmark evaluates the full 22-CpG feature set; it is not the fixed-panel analysis.
message("Training exploratory 22-CpG model benchmark...")
xtr <- train[,CPGS,drop=FALSE]; xte <- test[,CPGS,drop=FALSE]
xtr[] <- lapply(xtr,as.numeric); xte[] <- lapply(xte,as.numeric)
folds <- make_group_folds(train,K_OUTER,SEED+1)
ctrl <- trainControl(method="cv",number=K_OUTER,
  index=lapply(folds,function(v)setdiff(seq_len(nrow(train)),v)),
  indexOut=folds,classProbs=TRUE,summaryFunction=twoClassSummary,
  savePredictions="final",allowParallel=FALSE)
model_specs <- c(glmnet="glmnet",RandomForest="ranger",
                 SVM_Radial="svmRadial",GBM="gbm")
models <- list(); model_rows <- list()
for(nm in names(model_specs)) {
  message("Fitting ",nm)
  args <- list(x=xtr,y=train$Class,method=unname(model_specs[nm]),
    trControl=ctrl,metric="ROC",preProcess=c("medianImpute","center","scale"),
    tuneLength=5)
  if(nm=="RandomForest") args$num.trees <- 700
  if(nm=="GBM") args$verbose <- FALSE
  fit <- tryCatch(do.call(caret::train,args),error=function(e) {
    message("Model failed: ",conditionMessage(e)); NULL
  })
  if(!is.null(fit)) {
    models[[nm]] <- fit
    b <- fit$results[which.max(fit$results$ROC),,drop=FALSE]
    model_rows[[nm]] <- data.frame(Model=nm,CV_AUC=b$ROC,
      CV_Sensitivity=b$Sens,CV_Specificity=b$Spec)
  }
}
if(!length(models)) stop("All exploratory models failed.")
bench <- bind_rows(model_rows) %>% arrange(desc(CV_AUC))
write.csv(bench,file.path(TAB,"07_exploratory_22CpG_grouped_CV_comparison.csv"),row.names=FALSE)
best_name <- bench$Model[1]; best_model <- models[[best_name]]
p <- ggplot(bench,aes(reorder(Model,CV_AUC),CV_AUC))+
  geom_col()+coord_flip()+ylim(0,1)+theme_classic()+
  labs(title="Exploratory 22-CpG grouped CV benchmark",x=NULL,y="ROC-AUC")
ggsave(file.path(FIG,"03_exploratory_model_comparison.pdf"),p,width=7,height=5)
prob_test <- predict(best_model,newdata=xte,type="prob")[,"Tumour"]
ev_test <- metric_row(test$Class,prob_test,"TCGA_locked_test",FIXED_THRESHOLD)
save_eval(ev_test,"04_TCGA_locked_test")
write.csv(data.frame(Barcode=test$Barcode,Patient=test$Patient,
  Observed=test$Class,Probability_Tumour=prob_test),
  file.path(TAB,"08_TCGA_locked_test_predictions.csv"),row.names=FALSE)
saveRDS(models,file.path(MOD,"exploratory_22CpG_models.rds"))

# ---------------- 7. NESTED PATIENT-GROUPED LASSO ANALYSIS ----------------
# Each outer validation fold is held out from feature screening and model fitting.
# CpG screening is repeated within each outer training fold; inner grouped cross-validation selects the penalty parameter.
message("Running nested patient-grouped paired-screen + LASSO...")
outer_folds <- make_group_folds(train,K_OUTER,SEED+20)
nested_predictions <- list()
nested_selection <- list()
nested_models <- vector("list",K_OUTER)
lambda_grid <- expand.grid(alpha=1,lambda=10^seq(-4,0,length.out=50))

for(k in seq_along(outer_folds)) {
  valid_idx <- outer_folds[[k]]
  fit_idx <- setdiff(seq_len(nrow(train)),valid_idx)
  d_fit <- train[fit_idx,,drop=FALSE]
  d_valid <- train[valid_idx,,drop=FALSE]
  b_fit <- as.matrix(d_fit[,CPGS,drop=FALSE])
  b_valid <- as.matrix(d_valid[,CPGS,drop=FALSE])

  screen <- paired_screen(d_fit,b_fit)
  selected <- screen$CpG[screen$Selected]
  if(length(selected)<2) {
    # If screening selects too few probes, retain the two probes with the lowest available FDR values.
    ord <- order(screen$FDR,na.last=NA)
    selected <- screen$CpG[head(ord,2)]
    if(length(selected)<2) stop("Insufficient CpGs for fold ",k)
  }
  write.csv(screen,file.path(TAB,paste0("09_outer_fold_",k,"_paired_screen.csv")),
            row.names=FALSE)

  inner_folds <- make_group_folds(d_fit,K_OUTER,SEED+100+k)
  inner_ctrl <- trainControl(method="cv",number=K_OUTER,
    index=lapply(inner_folds,function(v)setdiff(seq_len(nrow(d_fit)),v)),
    indexOut=inner_folds,classProbs=TRUE,summaryFunction=twoClassSummary,
    savePredictions="final",allowParallel=FALSE)
  set.seed(SEED+200+k)
  fit <- caret::train(x=d_fit[,selected,drop=FALSE],y=d_fit$Class,
    method="glmnet",tuneGrid=lambda_grid,metric="ROC",trControl=inner_ctrl,
    preProcess=c("medianImpute","center","scale"))
  pr <- predict(fit,newdata=d_valid[,selected,drop=FALSE],type="prob")[,"Tumour"]
  cm <- as.matrix(coef(fit$finalModel,s=fit$bestTune$lambda))
  lasso_selected <- setdiff(rownames(cm)[cm[,1]!=0],"(Intercept)")
  nested_predictions[[k]] <- data.frame(Barcode=d_valid$Barcode,
    Patient=d_valid$Patient,Observed=d_valid$Class,
    Probability_Tumour=pr,Fold=k)
  nested_selection[[k]] <- data.frame(Fold=k,CpG=selected,
    Paired_screened=TRUE,Selected_by_LASSO=selected %in% lasso_selected)
  nested_models[[k]] <- list(model=fit,screen=screen,
    screened_CpGs=selected,LASSO_CpGs=lasso_selected,
    lambda=fit$bestTune$lambda)
}
nested_oof <- bind_rows(nested_predictions)
nested_oof$Observed <- factor(nested_oof$Observed,levels=c("Tumour","Normal"))
ev_nested <- metric_row(nested_oof$Observed,nested_oof$Probability_Tumour,
                         "TCGA_nested_OOF",FIXED_THRESHOLD)
save_eval(ev_nested,"05_TCGA_nested_OOF")
write.csv(nested_oof,file.path(TAB,"10_nested_LASSO_outer_OOF_predictions.csv"),row.names=FALSE)
selection <- bind_rows(nested_selection)
write.csv(selection,file.path(TAB,"11_nested_LASSO_fold_feature_selection.csv"),row.names=FALSE)
selection_freq <- selection %>% group_by(CpG) %>%
  summarise(Folds_screened=n_distinct(Fold),
            LASSO_folds=sum(Selected_by_LASSO),
            LASSO_frequency_percent=100*LASSO_folds/K_OUTER,
            .groups="drop")
# Include all 22 candidates, including probes never selected in an outer fold.
selection_freq <- tibble(CpG=CPGS) %>%
  left_join(selection_freq,by="CpG") %>%
  mutate(Folds_screened=replace_na(Folds_screened,0L),
         LASSO_folds=replace_na(LASSO_folds,0L),
         LASSO_frequency_percent=replace_na(LASSO_frequency_percent,0)) %>%
  arrange(desc(LASSO_frequency_percent),desc(Folds_screened),CpG)
write.csv(selection_freq,file.path(TAB,"12_nested_LASSO_selection_frequency.csv"),row.names=FALSE)
saveRDS(nested_models,file.path(MOD,"nested_grouped_LASSO_models.rds"))

# Define the corrected CpG signatures from the established nested-LASSO results.
#
# Four-CpG core: cg00666105, cg05664581, cg15106134, cg02573703
# Five-CpG signature: the same four probes plus cg19258425.
#
# The checks below ensure that the current run reproduces the expected
# stability pattern before downstream signature modelling proceeds.
PANEL_4 <- c(
  "cg00666105",
  "cg05664581",
  "cg15106134",
  "cg02573703"
)

PANEL_5 <- c(
  PANEL_4,
  "cg19258425"
)

# Confirm that all signature probes belong to the 22-CpG candidate set.
if (!all(PANEL_5 %in% CPGS)) {
  stop("One or more signature CpGs are absent from the 22-CpG candidate set.")
}

# Confirm that each of the four core probes was selected by LASSO in all
# five outer folds.
core_check <- selection_freq %>%
  filter(CpG %in% PANEL_4)

if (nrow(core_check) != 4L ||
    any(core_check$LASSO_folds != K_OUTER) ||
    any(core_check$LASSO_frequency_percent < 99.999)) {
  stop(
    "The corrected four-CpG signature does not match the expected ",
    "five-fold nested-LASSO stability results. Inspect ",
    "12_nested_LASSO_selection_frequency.csv."
  )
}

# Confirm that cg19258425 was selected in exactly three of the five folds.
fifth_check <- selection_freq %>%
  filter(CpG == "cg19258425")

if (nrow(fifth_check) != 1L ||
    fifth_check$LASSO_folds != 3L ||
    fifth_check$LASSO_frequency_percent < 59.999 ||
    fifth_check$LASSO_frequency_percent > 60.001) {
  stop(
    "cg19258425 does not show the expected 3/5-fold (60%) ",
    "nested-LASSO selection frequency. Inspect the selection-frequency table."
  )
}

# Export exact panel membership and the observed nested-LASSO frequencies.
panel_membership <- data.frame(
  Panel = c(rep("LASSO_4_CpG", length(PANEL_4)), "LASSO_5_CpG"),
  CpG = PANEL_5,
  LASSO_folds = selection_freq$LASSO_folds[
    match(PANEL_5, selection_freq$CpG)
  ],
  LASSO_frequency_percent = selection_freq$LASSO_frequency_percent[
    match(PANEL_5, selection_freq$CpG)
  ],
  stringsAsFactors = FALSE
)

write.csv(
  panel_membership,
  file.path(TAB, "12B_nested_LASSO_derived_four_and_five_CpG_panels.csv"),
  row.names = FALSE
)

message("Corrected four-CpG panel: ", paste(PANEL_4, collapse = ", "))
message("Corrected five-CpG panel: ", paste(PANEL_5, collapse = ", "))

# ---------------- 8. LASSO-DERIVED FOUR-/FIVE-CpG PANEL ANALYSIS ----------
# Compare the stable four-probe core against the same core plus the next most
# frequently selected probe. The panel definitions come only from TCGA training data.
message("Comparing the nested-LASSO-derived four- and five-CpG panels...")
fit_panel_nested <- function(panel, label, seed_offset=0) {
  out_folds <- make_group_folds(train,K_OUTER,SEED+500+seed_offset)
  preds <- vector("list",length(out_folds))
  coefs <- vector("list",length(out_folds))
  for(k in seq_along(out_folds)) {
    va <- out_folds[[k]]; tr <- setdiff(seq_len(nrow(train)),va)
    dtr <- train[tr,,drop=FALSE]; dva <- train[va,,drop=FALSE]
    inf <- make_group_folds(dtr,K_OUTER,SEED+600+seed_offset+k)
    ctl <- trainControl(method="cv",number=K_OUTER,
      index=lapply(inf,function(v)setdiff(seq_len(nrow(dtr)),v)),
      indexOut=inf,classProbs=TRUE,summaryFunction=twoClassSummary,
      savePredictions="final",allowParallel=FALSE)
    set.seed(SEED+700+seed_offset+k)
    f <- caret::train(x=dtr[,panel,drop=FALSE],y=dtr$Class,
      method="glmnet",tuneGrid=lambda_grid,metric="ROC",trControl=ctl,
      preProcess=c("medianImpute","center","scale"))
    pp <- predict(f,newdata=dva[,panel,drop=FALSE],type="prob")[,"Tumour"]
    cm <- as.matrix(coef(f$finalModel,s=f$bestTune$lambda))
    nz <- setdiff(rownames(cm)[cm[,1]!=0],"(Intercept)")
    preds[[k]] <- data.frame(Barcode=dva$Barcode,Patient=dva$Patient,
      Observed=dva$Class,Probability_Tumour=pp,Fold=k,Panel=label)
    coefs[[k]] <- data.frame(Panel=label,Fold=k,CpG=panel,
      Selected_by_LASSO=panel %in% nz)
  }
  list(pred=bind_rows(preds),coef=bind_rows(coefs))
}
res4 <- fit_panel_nested(PANEL_4,"LASSO_4_CpG",1)
res5 <- fit_panel_nested(PANEL_5,"LASSO_5_CpG",2)
oof4 <- res4$pred; oof5 <- res5$pred
ev4 <- metric_row(oof4$Observed,oof4$Probability_Tumour,"LASSO_4_CpG_nested_OOF_descriptive",0.5)
ev5 <- metric_row(oof5$Observed,oof5$Probability_Tumour,"LASSO_5_CpG_nested_OOF_descriptive",0.5)
write.csv(bind_rows(ev4$metrics,ev5$metrics),
          file.path(TAB,"13_fixed_four_vs_five_CpG_metrics.csv"),row.names=FALSE)
write.csv(bind_rows(oof4,oof5),
          file.path(TAB,"13_fixed_four_vs_five_CpG_OOF_predictions.csv"),row.names=FALSE)
coef_compare <- bind_rows(res4$coef,res5$coef)
freq_compare <- coef_compare %>% group_by(Panel,CpG) %>%
  summarise(Selection_frequency_percent=100*mean(Selected_by_LASSO),.groups="drop")
write.csv(freq_compare,file.path(TAB,"13_fixed_four_vs_five_CpG_selection_frequency.csv"),row.names=FALSE)
saveRDS(list(four=res4,five=res5),file.path(MOD,"fixed_four_five_panel_nested_models.rds"))

# ----------- 8B. MULTI-ALGORITHM COMPARISON OF BOTH FIXED SIGNATURES ------
# Direct comparison: all algorithms receive the same LASSO-derived CpGs within each panel.
# Outer folds estimate out-of-fold performance; inner patient-grouped folds tune model parameters.
# CpG membership remains fixed throughout each four-CpG and five-CpG comparison.
message("Benchmarking multiple algorithms on both fixed SOX2 CpG signatures...")
fixed_model_specs <- c(glmnet="glmnet", RandomForest="ranger",
                       SVM_Radial="svmRadial", GBM="gbm")
fit_fixed_panel_models <- function(panel, panel_label, panel_seed) {
  model_predictions <- list()
  model_fits <- list()
  metric_rows <- list()
  for (alg in names(fixed_model_specs)) {
    message("  ", panel_label, " | ", alg)
    folds <- make_group_folds(train,K_OUTER,SEED+1100+panel_seed)
    oof_parts <- vector("list",length(folds))
    fold_fits <- vector("list",length(folds))
    for (k in seq_along(folds)) {
      va <- folds[[k]]
      tr <- setdiff(seq_len(nrow(train)),va)
      dtr <- train[tr,,drop=FALSE]
      dva <- train[va,,drop=FALSE]
      inner <- make_group_folds(dtr,K_OUTER,SEED+1200+panel_seed+k)
      ctl <- trainControl(method="cv",number=K_OUTER,
        index=lapply(inner,function(v)setdiff(seq_len(nrow(dtr)),v)),
        indexOut=inner,classProbs=TRUE,summaryFunction=twoClassSummary,
        savePredictions="final",allowParallel=FALSE)
      args <- list(x=dtr[,panel,drop=FALSE],y=dtr$Class,
        method=unname(fixed_model_specs[alg]),trControl=ctl,
        metric="ROC",preProcess=c("medianImpute","center","scale"),
        tuneLength=5)
      if (alg=="glmnet") args$tuneGrid <- lambda_grid
      if (alg=="RandomForest") args$num.trees <- 700
      if (alg=="GBM") args$verbose <- FALSE
      set.seed(SEED+1300+panel_seed*10+k+match(alg,names(fixed_model_specs)))
      fit <- tryCatch(do.call(caret::train,args),error=function(e) {
        message("    Fold ",k," failed: ",conditionMessage(e)); NULL
      })
      if (is.null(fit)) next
      pr <- predict(fit,newdata=dva[,panel,drop=FALSE],type="prob")[,"Tumour"]
      oof_parts[[k]] <- data.frame(Barcode=dva$Barcode,Patient=dva$Patient,
        Observed=dva$Class,Probability_Tumour=as.numeric(pr),
        Fold=k,Panel=panel_label,Model=alg)
      fold_fits[[k]] <- fit
    }
    oof <- bind_rows(oof_parts)
    if (nrow(oof)==0L) {
      message("  Skipping ",panel_label," / ",alg,"; all folds failed.")
      next
    }
    # Confirm that every training sample receives exactly one out-of-fold prediction.
    if (anyDuplicated(oof$Barcode)) stop("Duplicate OOF predictions: ",panel_label," / ",alg)
    if (nrow(oof)!=nrow(train) || !setequal(oof$Barcode,train$Barcode))
      stop("Incomplete outer-fold predictions for ",panel_label," / ",alg,
           ". Resolve failed folds before interpreting this model comparison.")
    ev <- metric_row(
      oof$Observed,
      oof$Probability_Tumour,
      paste(panel_label,alg,"nested_OOF",sep="_"),
      FIXED_THRESHOLD
    )
    
    # Add panel and algorithm identifiers to the metrics table
    ev$metrics$Panel <- panel_label
    ev$metrics$Model <- alg
    
    model_predictions[[alg]] <- oof
    model_fits[[alg]] <- fold_fits
    metric_rows[[alg]] <- ev$metrics
  } # End algorithm loop

  list(predictions=bind_rows(model_predictions),
       metrics=bind_rows(metric_rows),fits=model_fits)
}

multi4 <- fit_fixed_panel_models(PANEL_4,"LASSO_4_CpG",4)
multi5 <- fit_fixed_panel_models(PANEL_5,"LASSO_5_CpG",5)
fixed_multi_metrics <- bind_rows(multi4$metrics,multi5$metrics) %>%
  arrange(Panel,desc(AUC))
fixed_multi_predictions <- bind_rows(multi4$predictions,multi5$predictions)
write.csv(fixed_multi_metrics,
  file.path(TAB,"13B_LASSO_4CpG_vs_5CpG_multi_algorithm_metrics.csv"),row.names=FALSE)
write.csv(fixed_multi_predictions,
  file.path(TAB,"13B_LASSO_4CpG_vs_5CpG_multi_algorithm_OOF_predictions.csv"),row.names=FALSE)
saveRDS(list(four=multi4,five=multi5),
  file.path(MOD,"LASSO_derived_4_and_5_CpG_multi_algorithm_nested_models.rds"))
if(nrow(fixed_multi_metrics)>0) {
  p <- ggplot(fixed_multi_metrics,aes(Model,AUC,fill=Panel))+
    geom_col(position=position_dodge(width=.8))+
    geom_text(aes(label=sprintf("%.3f",AUC)),
      position=position_dodge(width=.8),vjust=-.35,size=3)+
    coord_cartesian(ylim=c(0,1.08))+theme_classic()+
    labs(title="Nested patient-grouped CV: fixed SOX2 CpG signatures",
         subtitle="Same algorithms and evaluation procedure applied to 4- and 5-CpG panels",
         x=NULL,y="Out-of-fold ROC-AUC",fill="Signature")
  ggsave(file.path(FIG,"04B_fixed_4CpG_5CpG_multi_algorithm_AUC.pdf"),
         p,width=9,height=5.5)
}

# Fit each algorithm using the complete TCGA training partition and evaluate it once
# on the independent patient-level test partition. These test-set estimates
# must not be used for model selection or hyperparameter tuning.
message("Fitting final 4-/5-CpG algorithm models and evaluating locked TCGA test...")
fit_final_fixed_model <- function(panel, panel_label, alg, seed_offset) {
  inner <- make_group_folds(train,K_OUTER,SEED+1500+seed_offset)
  ctl <- trainControl(method="cv",number=K_OUTER,
    index=lapply(inner,function(v)setdiff(seq_len(nrow(train)),v)),
    indexOut=inner,classProbs=TRUE,summaryFunction=twoClassSummary,
    savePredictions="final",allowParallel=FALSE)
  args <- list(x=train[,panel,drop=FALSE],y=train$Class,
    method=unname(fixed_model_specs[alg]),trControl=ctl,
    metric="ROC",preProcess=c("medianImpute","center","scale"),
    tuneLength=5)
  if(alg=="glmnet") args$tuneGrid <- lambda_grid
  if(alg=="RandomForest") args$num.trees <- 700
  if(alg=="GBM") args$verbose <- FALSE
  set.seed(SEED+1600+seed_offset)
  fit <- do.call(caret::train,args)
  prob <- predict(fit,newdata=test[,panel,drop=FALSE],type="prob")[,"Tumour"]
  ev <- metric_row(test$Class,prob,paste(panel_label,alg,"locked_test",sep="_"),
                   FIXED_THRESHOLD)
  
  # Add panel and model identifiers to the metrics table
  ev$metrics$Panel <- panel_label
  ev$metrics$Model <- alg
  pred <- data.frame(Barcode=test$Barcode,Patient=test$Patient,
    Observed=test$Class,Probability_Tumour=as.numeric(prob),
    Panel=panel_label,Model=alg)
  list(model=fit,metrics=ev$metrics,predictions=pred)
}

locked_fixed_models <- list()
locked_fixed_metrics <- list()
locked_fixed_predictions <- list()
for(panel_label in c("LASSO_4_CpG","LASSO_5_CpG")) {
  panel <- if(panel_label=="LASSO_4_CpG") PANEL_4 else PANEL_5
  for(alg in names(fixed_model_specs)) {
    key <- paste(panel_label,alg,sep="__")
    message("  Locked test: ",key)
    # Use a reproducible inner-fold seed to keep the algorithm comparison consistent.
    z <- fit_final_fixed_model(panel,panel_label,alg,
      if(panel_label=="LASSO_4_CpG") 10 else 20)
    locked_fixed_models[[key]] <- z$model
    locked_fixed_metrics[[key]] <- z$metrics
    locked_fixed_predictions[[key]] <- z$predictions
  }
}
locked_fixed_metrics <- bind_rows(locked_fixed_metrics) %>%
  arrange(Panel,desc(AUC))
locked_fixed_predictions <- bind_rows(locked_fixed_predictions)
write.csv(locked_fixed_metrics,
  file.path(TAB,"13C_LASSO_4CpG_5CpG_multi_algorithm_locked_test_metrics.csv"),
  row.names=FALSE)
write.csv(locked_fixed_predictions,
  file.path(TAB,"13C_LASSO_4CpG_5CpG_multi_algorithm_locked_test_predictions.csv"),
  row.names=FALSE)
saveRDS(locked_fixed_models,
  file.path(MOD,"LASSO_4_and_5_CpG_final_models_for_locked_test_and_external.rds"))

# ------------------- 9. TRAINING-DATA LASSO FEATURE DERIVATION ------------
# Derive an additional LASSO feature set using paired screening in the TCGA training data.
# This step defines a candidate feature set; its apparent training performance
# is not an unbiased estimate. Use nested out-of-fold predictions for performance reporting.
full_screen <- paired_screen(train,as.matrix(train[,CPGS,drop=FALSE]))
full_candidates <- full_screen$CpG[full_screen$Selected]
if(length(full_candidates)<2) {
  ord <- order(full_screen$FDR,na.last=NA)
  full_candidates <- full_screen$CpG[head(ord,2)]
}
inner_full <- make_group_folds(train,K_OUTER,SEED+900)
ctrl_full <- trainControl(method="cv",number=K_OUTER,
  index=lapply(inner_full,function(v)setdiff(seq_len(nrow(train)),v)),
  indexOut=inner_full,classProbs=TRUE,summaryFunction=twoClassSummary,
  savePredictions="final",allowParallel=FALSE)
set.seed(SEED+901)
full_lasso <- caret::train(x=train[,full_candidates,drop=FALSE],y=train$Class,
  method="glmnet",tuneGrid=lambda_grid,metric="ROC",trControl=ctrl_full,
  preProcess=c("medianImpute","center","scale"))
coef_min <- as.matrix(coef(full_lasso$finalModel,s=full_lasso$bestTune$lambda))
lasso_selected <- setdiff(rownames(coef_min)[coef_min[,1]!=0],"(Intercept)")
write.csv(full_screen,file.path(TAB,"14_full_training_paired_screen.csv"),row.names=FALSE)
write.csv(data.frame(CpG=full_candidates,Selected_by_full_training_LASSO=
  full_candidates %in% lasso_selected),
  file.path(TAB,"14_full_training_LASSO_signature.csv"),row.names=FALSE)
saveRDS(full_lasso,file.path(MOD,"full_training_LASSO_signature_model.rds"))

# ------------------ 10. FIT FINAL TCGA MODELS FOR VALIDATION ---------------
# The primary external-validation model uses the five-CpG panel derived from
# nested LASSO selection frequencies in the TCGA training partition.
FINAL_PANEL <- PANEL_5
set.seed(SEED+1000)
final_inner <- make_group_folds(train,K_OUTER,SEED+1001)
final_ctrl <- trainControl(method="cv",number=K_OUTER,
  index=lapply(final_inner,function(v)setdiff(seq_len(nrow(train)),v)),
  indexOut=final_inner,classProbs=TRUE,summaryFunction=twoClassSummary,
  savePredictions="final",allowParallel=FALSE)
final_model <- caret::train(x=train[,FINAL_PANEL,drop=FALSE],y=train$Class,
  method="glmnet",tuneGrid=lambda_grid,metric="ROC",trControl=final_ctrl,
  preProcess=c("medianImpute","center","scale"))
saveRDS(final_model,file.path(MOD,"final_LASSO_derived_five_CpG_TCGA_model.rds"))
write.csv(data.frame(Final_panel=FINAL_PANEL),
          file.path(TAB,"15_final_frozen_model_panel.csv"),row.names=FALSE)

# Evaluate the selected five-CpG model on the independent TCGA test partition.
p_test_final <- predict(final_model,newdata=test[,FINAL_PANEL,drop=FALSE],
                        type="prob")[,"Tumour"]
ev_final_test <- metric_row(test$Class,p_test_final,
                            "TCGA_locked_test_five_CpG",FIXED_THRESHOLD)
save_eval(ev_final_test,"06_TCGA_locked_test_five_CpG")
write.csv(data.frame(Barcode=test$Barcode,Patient=test$Patient,
  Observed=test$Class,Probability_Tumour=p_test_final),
  file.path(TAB,"15_TCGA_locked_test_five_CpG_predictions.csv"),row.names=FALSE)


# ------------------ 11. CLASSIFICATION THRESHOLD SELECTION ----------------

# Select the operating threshold using nested five-CpG OOF predictions
# from the TCGA training partition only.
# The objective is maximum specificity while maintaining sensitivity >= 90%.

threshold_grid <- seq(0.30, 0.95, by = 0.01)

threshold_results <- dplyr::bind_rows(
  lapply(threshold_grid, function(th) {
    
    z <- metric_row(
      oof5$Observed,
      oof5$Probability_Tumour,
      "five_CpG_nested_OOF",
      th
    )$metrics
    
    data.frame(
      Threshold = th,
      Sensitivity = z$Sensitivity,
      Specificity = z$Specificity,
      Accuracy = z$Accuracy,
      Balanced_Accuracy = z$Balanced_Accuracy,
      F1 = z$F1
    )
  })
)

# Retain thresholds satisfying the prespecified sensitivity requirement.
eligible <- threshold_results[
  !is.na(threshold_results$Sensitivity) &
    threshold_results$Sensitivity >= 0.90,
  ,
  drop = FALSE
]

# Stop if no threshold satisfies the sensitivity requirement.
if (nrow(eligible) == 0L) {
  
  stop(
    "Threshold calibration failed: no candidate threshold achieved ",
    "OOF sensitivity >= 0.90. Review the threshold results."
  )
  
} else {
  
  # Highest specificity is preferred.
  # If tied, select the higher threshold.
  threshold_order <- order(
    -eligible$Specificity,
    -eligible$Threshold
  )
  
  selected_threshold <- eligible$Threshold[threshold_order[1]]
}

# Export the complete threshold-calibration results.
write.csv(
  threshold_results,
  file.path(TAB, "16_training_OOF_threshold_sweep.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    Selected_threshold = selected_threshold,
    OOF_Sensitivity = eligible$Sensitivity[threshold_order[1]],
    OOF_Specificity = eligible$Specificity[threshold_order[1]],
    Rule = "Maximum specificity subject to OOF sensitivity >= 0.90"
  ),
  file.path(TAB, "16_training_selected_threshold.csv"),
  row.names = FALSE
)

message(
  "Selected training-derived threshold: ",
  round(selected_threshold, 2)
)


# --------------------- 12. GSE69914 EXTERNAL VALIDATION -------------------
message("Reading GSE69914 for frozen-model external evaluation...")
if(!file.exists(GSE_FILE)) stop("GSE69914 file not found: ",GSE_FILE)
geo_meta <- read_geo_header(GSE_FILE)
geo_beta <- read_geo_selected(GSE_FILE,FINAL_PANEL)
if(!all(geo_meta$GEO_ID %in% colnames(geo_beta)) ||
   !all(colnames(geo_beta) %in% geo_meta$GEO_ID))
  stop("GEO metadata/sample columns do not match.")
geo_meta <- geo_meta[match(colnames(geo_beta),geo_meta$GEO_ID),]
if(GSE_SCALE=="M") {
  # Convert M-values to beta values when the TCGA model was trained on beta values.
  geo_beta <- 2^geo_beta/(1+2^geo_beta)
} else if(GSE_SCALE!="BETA") stop("GSE_SCALE must be 'BETA' or 'M'.")
if(min(geo_beta,na.rm=TRUE)<0 || max(geo_beta,na.rm=TRUE)>1)
  stop("GSE values are not beta values after scale conversion.")
geo_keep <- geo_meta$status_code %in% c(GSE_STATUS_CODES["normal"],
                                        GSE_STATUS_CODES["tumour"])
geo_meta <- geo_meta[geo_keep,,drop=FALSE]
geo_beta <- geo_beta[,geo_keep,drop=FALSE]
geo_y <- factor(ifelse(geo_meta$status_code==GSE_STATUS_CODES["tumour"],
                       "Tumour","Normal"),
                levels=c("Tumour","Normal"))
if(length(unique(geo_y))<2) stop("GSE external cohort must contain both classes.")
geo_x <- as.data.frame(t(geo_beta),check.names=FALSE)

# Apply the frozen TCGA-trained LASSO-derived four-CpG and five-CpG models to GSE69914.
# Do not refit models, select features, rescale predictors, or tune thresholds
# using GSE69914. Report external-cohort metrics as independent validation estimates.
external_multi_predictions <- list()
external_multi_metrics <- list()
for(key in names(locked_fixed_models)) {
  bits <- strsplit(key,"__",fixed=TRUE)[[1]]
  panel_label <- bits[1]; alg <- bits[2]
  panel <- if(panel_label=="LASSO_4_CpG") PANEL_4 else PANEL_5
  frozen_fit <- locked_fixed_models[[key]]
  pr <- predict(frozen_fit,newdata=geo_x[,panel,drop=FALSE],type="prob")[,"Tumour"]
  ev <- metric_row(geo_y,pr,paste(panel_label,alg,"GSE69914",sep="_"),
                   FIXED_THRESHOLD)
  external_multi_metrics[[key]] <- ev$metrics
  external_multi_predictions[[key]] <- data.frame(
    GEO_ID=geo_meta$GEO_ID,Title=geo_meta$Title,Observed=geo_y,
    Probability_Tumour=as.numeric(pr),Panel=panel_label,Model=alg)
}
external_multi_metrics <- bind_rows(external_multi_metrics) %>%
  arrange(Panel,desc(AUC))
external_multi_predictions <- bind_rows(external_multi_predictions)
write.csv(external_multi_metrics,
  file.path(TAB,"17B_LASSO_4CpG_5CpG_multi_algorithm_GSE69914_metrics.csv"),
  row.names=FALSE)
write.csv(external_multi_predictions,
  file.path(TAB,"17B_LASSO_4CpG_5CpG_multi_algorithm_GSE69914_predictions.csv"),
  row.names=FALSE)

# Retain the primary five-CpG glmnet model for evaluation at the fixed 0.50 threshold.
# Apply the frozen TCGA model without refitting, feature selection, rescaling, or threshold optimisation.
geo_prob <- predict(final_model,newdata=geo_x[,FINAL_PANEL,drop=FALSE],type="prob")[,"Tumour"]
ev_geo_05 <- metric_row(geo_y,geo_prob,"GSE69914_external_frozen_model",0.50)
ev_geo_opt <- metric_row(geo_y,geo_prob,"GSE69914_external_frozen_model_OOF_threshold",
                         selected_threshold)
# Add panel and model identifiers to external-validation metrics
ev$metrics$Panel <- panel_label
ev$metrics$Model <- alg

external_multi_metrics[[key]] <- ev$metrics
save_eval(ev_geo_05,"08_GSE69914_external_threshold_050")
save_eval(ev_geo_opt,"09_GSE69914_external_training_OOF_threshold")
write.csv(data.frame(GEO_ID=geo_meta$GEO_ID,Title=geo_meta$Title,
  Status_code=geo_meta$status_code,Observed=geo_y,
  Probability_Tumour=geo_prob),
  file.path(TAB,"17_GSE69914_external_predictions.csv"),row.names=FALSE)
write.csv(bind_rows(ev_geo_05$metrics,ev_geo_opt$metrics),
  file.path(TAB,"17_GSE69914_external_metrics.csv"),row.names=FALSE)

# Summarise class balance and predicted-probability distributions in the external cohort.
geo_prob_df <- data.frame(Observed=geo_y,Probability_Tumour=geo_prob)
p <- ggplot(geo_prob_df,aes(Probability_Tumour,fill=Observed))+
  geom_histogram(position="identity",alpha=.55,bins=30)+theme_classic()+
  labs(title="GSE69914 frozen-model probability distribution",
       x="Predicted probability of tumour",y="Sample count")
ggsave(file.path(FIG,"10_GSE69914_probability_distribution.pdf"),p,width=7,height=5)


# --------------------- 13. COHORT DIFFERENCES AND PCA QC ------------------

# Descriptive comparison of TCGA and GSE69914.
# No batch correction is performed.

tcga_train_beta <- as.matrix(train[, FINAL_PANEL, drop=FALSE])
geo_panel <- as.matrix(geo_x[, FINAL_PANEL, drop=FALSE])

# Ensure numeric matrices with identical CpG ordering.
storage.mode(tcga_train_beta) <- "numeric"
storage.mode(geo_panel) <- "numeric"

# Convert all non-finite values to NA.
tcga_train_beta[!is.finite(tcga_train_beta)] <- NA_real_
geo_panel[!is.finite(geo_panel)] <- NA_real_

# Estimate imputation values exclusively from TCGA training samples.
training_medians <- apply(
  tcga_train_beta, 2, median, na.rm=TRUE
)

if (any(!is.finite(training_medians))) {
  stop("PCA cannot proceed: a CpG has no finite values in TCGA training data.")
}

# Record missing-value counts before imputation.
pca_imputation_qc <- data.frame(
  CpG = FINAL_PANEL,
  TCGA_training_missing = colSums(is.na(tcga_train_beta)),
  GSE69914_missing = colSums(is.na(geo_panel)),
  TCGA_training_median_used = as.numeric(training_medians)
)

# Apply TCGA training medians to both cohorts.
for (j in seq_along(FINAL_PANEL)) {
  
  tcga_missing <- is.na(tcga_train_beta[, j])
  geo_missing <- is.na(geo_panel[, j])
  
  if (any(tcga_missing)) {
    tcga_train_beta[tcga_missing, j] <- training_medians[j]
  }
  
  if (any(geo_missing)) {
    geo_panel[geo_missing, j] <- training_medians[j]
  }
}

# Export imputation quality-control information.
write.csv(
  pca_imputation_qc,
  file.path(TAB, "18B_PCA_missing_value_imputation_QC.csv"),
  row.names=FALSE
)

# Calculate scaling parameters using TCGA training data only.
mu <- colMeans(tcga_train_beta)
sig <- apply(tcga_train_beta, 2, sd)

if (any(!is.finite(mu)) || any(!is.finite(sig))) {
  stop("Non-finite PCA scaling parameters detected.")
}

sig[sig == 0] <- 1

# Apply identical scaling parameters to both cohorts.
tcga_scaled <- scale(
  tcga_train_beta,
  center=mu,
  scale=sig
)

geo_scaled <- scale(
  geo_panel,
  center=mu,
  scale=sig
)

# Final check before PCA.
if (any(!is.finite(tcga_scaled)) ||
    any(!is.finite(geo_scaled))) {
  stop("Non-finite values remain after PCA imputation and scaling.")
}

# Fit PCA using TCGA training samples.
pca_fit <- prcomp(
  tcga_scaled,
  center=FALSE,
  scale.=FALSE
)

# Project GSE69914 into the same PCA space.
geo_pc <- predict(
  pca_fit,
  newdata=geo_scaled
)

# Combine PCA coordinates for visualisation.
pca_df <- dplyr::bind_rows(
  data.frame(
    PC1=pca_fit$x[,1],
    PC2=pca_fit$x[,2],
    Cohort="TCGA training",
    Class=train$Class
  ),
  data.frame(
    PC1=geo_pc[,1],
    PC2=geo_pc[,2],
    Cohort="GSE69914",
    Class=geo_y
  )
)

# Generate PCA figure.
p <- ggplot(
  pca_df,
  aes(PC1, PC2, colour=Cohort, shape=Class)
) +
  geom_point(alpha=0.7, size=2) +
  theme_classic() +
  labs(
    title="TCGA and GSE69914 CpG-panel PCA",
    subtitle="GSE69914 projected using TCGA training PCA",
    x="Principal Component 1",
    y="Principal Component 2"
  )

ggsave(
  file.path(FIG, "11_TCGA_GSE69914_PCA.pdf"),
  p,
  width=8,
  height=6
)


# ------------------- 14. EXPORT SUMMARY TABLES AND SESSION -----------------
all_metrics <- bind_rows(
  ev_nested$metrics,
  ev4$metrics,
  ev5$metrics,
  fixed_multi_metrics,
  locked_fixed_metrics,
  external_multi_metrics,
  ev_test$metrics,
  ev_final_test$metrics,
  ev_final_test_opt$metrics,
  ev_geo_05$metrics,
  ev_geo_opt$metrics
)
write.csv(all_metrics,file.path(TAB,"19_all_model_performance_metrics.csv"),row.names=FALSE)


# -------------------- 15. ORGANISE MANUSCRIPT DELIVERABLES -----------------
# Classify figures. Primary cohort-level results are placed in the main
# manuscript folder; model-comparison/threshold sensitivity plots are
# supplementary; PCA is retained as a cohort-QC figure.
move_matching <- function(from_dir, to_dir, pattern) {
  ff <- list.files(from_dir, pattern=pattern, full.names=TRUE,
                   ignore.case=TRUE)
  if (length(ff)) {
    dir.create(to_dir, recursive=TRUE, showWarnings=FALSE)
    file.copy(ff, to_dir, overwrite=TRUE)
    unlink(ff)
  }
  invisible(ff)
}

# Main manuscript figures: CpG landscape, SOX2 expression, locked TCGA test,
# final five-CpG locked test, and frozen external validation.
move_matching(FIG, DIRS$main_figures,
  "^(01_TCGA_22CpG_boxplots|02_SOX2_expression|04_TCGA_locked_test|06_TCGA_locked_test_five_CpG|08_GSE69914_external_threshold_050).*")
# Supplementary figures: exploratory benchmark, nested OOF, panel comparison,
# threshold sensitivity and alternative external-threshold evaluation.
move_matching(FIG, DIRS$supplementary_figures,
  "^(03_exploratory_model_comparison|04B_fixed_4CpG_5CpG_multi_algorithm_AUC|05_TCGA_nested_OOF|07_TCGA_locked_test_five_CpG_OOF_threshold|09_GSE69914_external_training_OOF_threshold|10_GSE69914_probability_distribution).*")
move_matching(FIG, DIRS$qc_figures, ".*")

# Keep the principal results tables together and place detailed fold-level,
# prediction-level and model-comparison tables in the supplementary folder.
move_matching(TAB, DIRS$main_tables,
  "^(02_TCGA_22CpG_differential_methylation|03_SOX2_expression|12B_nested_LASSO_derived_four_and_five_CpG_panels|15_final_frozen_model_panel|17_GSE69914_external_metrics|19_all_model_performance_metrics).csv$")
move_matching(TAB, DIRS$predictions, "(predictions|_OOF_predictions|locked_test.*predictions).*\\.csv$")
move_matching(TAB, DIRS$supplementary_tables, ".*\\.csv$")

# Copy a machine-readable run summary and R session information into reports/logs.
writeLines(c(
  "MANUSCRIPT MASTER ANALYSIS FINISHED",
  paste("TCGA samples:",nrow(meta_all)),
  paste("TCGA tumour:",sum(meta_all$Class=="Tumour")),
  paste("TCGA normal:",sum(meta_all$Class=="Normal")),
  paste("Training samples:",nrow(train)),
  paste("Locked test samples:",nrow(test)),
  paste("Four-CpG panel:",paste(PANEL_4,collapse=", ")),
  paste("Five-CpG panel:",paste(PANEL_5,collapse=", ")),
  paste("Final frozen-model panel:",paste(FINAL_PANEL,collapse=", ")),
  paste("OOF-selected threshold:",selected_threshold),
  paste("GSE69914 samples retained:",length(geo_y)),
  "GSE69914 status codes and beta/M-value scale must be verified against GEO metadata before publication.",
  paste("Output directory:",normalizePath(OUT))
),file.path(DIRS$reports,"README_analysis_summary.txt"))
capture.output(sessionInfo(),file=file.path(DIRS$logs,"sessionInfo.txt"))
writeLines(c(
  "MANUSCRIPT OUTPUT FOLDER GUIDE",
  "00_scripts/: exact R analysis script used for the run (when run from Rscript or RStudio).",
  "01_main_manuscript/tables/: selected primary computational results tables.",
  "01_main_manuscript/figures/: primary computational figures, including TCGA CpG landscape, SOX2 expression, locked-test and external-validation ROC/confusion outputs.",
  "02_supplementary/tables/: detailed feature-selection, fold-level, threshold, cohort and model-comparison tables.",
  "02_supplementary/figures/: exploratory comparisons, nested OOF and threshold-sensitivity figures.",
  "03_quality_control/figures/: PCA/cohort QC figures.",
  "04_models/: fitted model RDS files.",
  "05_predictions/: sample-level predictions and OOF/locked-test prediction exports.",
  "06_logs/: R session information.",
  "07_reports/: analysis summary and generated-file inventory.",
  "IMPORTANT SCOPE LIMITATION: this script creates computational TCGA/GSE69914 outputs only. It does not create clinical MSP-PCR or IHC tables/figures unless the corresponding clinical data and analysis are added separately.",
  "The script does not create manuscript text, reference lists, graphical abstract, or raw laboratory image panels."
),file.path(DIRS$reports,"MANUSCRIPT_OUTPUT_FOLDER_GUIDE.txt"))

# Inventory every deliverable that was actually produced. This also makes it
# easy to identify missing outputs before assembling the manuscript submission.
all_files <- list.files(OUT,recursive=TRUE,full.names=FALSE)
all_files <- all_files[!grepl("^_staging/",all_files)]
writeLines(c("Generated manuscript analysis files:",sort(all_files)),
           file.path(DIRS$reports,"OUTPUT_FILE_INVENTORY.txt"))

# Remove empty staging directories only after all files have been sorted.
unlink(file.path(OUT,"_staging"),recursive=TRUE)
cat("\nANALYSIS COMPLETE\nManuscript output directory:\n",
    normalizePath(OUT),"\n")
