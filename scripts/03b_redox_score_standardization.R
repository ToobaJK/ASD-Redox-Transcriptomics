# GSE18123 redox-score standardization sensitivity (Section 3.3; Table S7).
# Run from the repository root after the Figure 1 fit and S2.
source("scripts/paths.R")
local({
needed <- c("readxl", "openxlsx")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install R packages: ", paste(missing, collapse = ", "))
fig1 <- file.path(output_root, "Revised Figure 1", "Figure1_revised_fit")
pilot <- file.path(output_root, "Supplementary Figure 2", "Cell_Composition_Pilot.xlsx")
if (!file.exists(pilot)) stop("Run the S2 leukocyte-estimate script first: ", pilot)
panel <- c("G6PD","PGD","PGLS","TKT","TALDO1","TXN","TXNRD1","TXNRD2",
           "PRDX1","PRDX2","PRDX3","PRDX4","PRDX5","PRDX6","GPX1","GPX2",
           "GPX3","GPX4","SOD1","SOD2","SOD3","CAT","GSR","GSS","GCLC",
           "GCLM","HMOX1","NQO1","KEAP1","NFE2L2","NOX1","NOX4","CYBB","GLRX","GLRX2","SRXN1")
platforms <- c("GPL570","GPL6244")
pilot_samples <- as.data.frame(readxl::read_excel(pilot,sheet="Sample_estimates"))
required <- c("platform","sample","group","sex","age_months","score","neutrophils","monocytes")
if(!all(required %in% names(pilot_samples)) || nrow(pilot_samples)!=285L ||
   anyDuplicated(pilot_samples$sample) || anyNA(pilot_samples[,required,drop=FALSE]) ||
   !setequal(pilot_samples$platform,platforms))
  stop("Unexpected pilot sample manifest.")

load_platform <- function(gpl) {
  pre <- file.path(fig1,paste0("GSE18123_",gpl))
  manifest <- paste0(pre,"_sample_manifest_all.csv")
  if(!file.exists(manifest)) manifest <- paste0(pre,"_sample_manifest_used.csv")
  files <- c(paste0(pre,"_expression_used.csv"),manifest)
  if(!all(file.exists(files))) stop("Missing Figure 1 inputs: ",paste(files[!file.exists(files)],collapse=", "))
  expr <- read.csv(files[1],check.names=FALSE,stringsAsFactors=FALSE)
  man <- read.csv(files[2],check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(all(c("included","sample","group","sex","age_months") %in% names(man)))
  man <- man[tolower(as.character(man$included)) %in% c("true","1"),,drop=FALSE]
  p <- pilot_samples[pilot_samples$platform==gpl,required,drop=FALSE]
  if(anyDuplicated(man$sample) || !setequal(p$sample,man$sample) ||
     names(expr)[1]!="gene_symbol" || anyDuplicated(names(expr)) ||
     !setequal(names(expr)[-1],man$sample) || anyDuplicated(expr$gene_symbol) ||
     !all(panel %in% expr$gene_symbol))
    stop(gpl,": expression, sample IDs or redox panel do not match.")
  m <- p[match(man$sample,p$sample),,drop=FALSE]
  if(!identical(as.character(m$group),as.character(man$group)) ||
     !identical(as.character(m$sex),as.character(man$sex)) ||
     !isTRUE(all.equal(as.numeric(m$age_months),as.numeric(man$age_months),tolerance=1e-10)) ||
     !all(m$group %in% c("Control","ASD")) || !all(m$sex %in% c("Male","Female")) ||
     !all(is.finite(as.matrix(m[c("age_months","score","neutrophils","monocytes")]))) ||
     any(m$neutrophils<0 | m$monocytes<0 | m$neutrophils+m$monocytes>1+1e-8))
    stop(gpl,": metadata or fractions do not match the Figure 1 analysis.")
  m$group <- factor(m$group,levels=c("Control","ASD"))
  m$sex <- factor(m$sex,levels=c("Male","Female"))
  expected <- if(gpl=="GPL570") c(33L,66L) else c(82L,104L)
  if(!identical(as.integer(table(m$group)),expected) ||
     (gpl=="GPL570" && any(m$sex!="Male")))
    stop(gpl,": unexpected diagnosis or sex counts.")
  Y <- t(as.matrix(expr[match(panel,expr$gene_symbol),m$sample,drop=FALSE]))
  colnames(Y) <- panel
  if(!is.numeric(Y) || any(!is.finite(Y)) || any(apply(Y,2,sd)<=0) ||
     max(abs(rowMeans(Y)-m$score))>1e-8)
    stop(gpl,": nonfinite/constant redox values or mismatch with the archived unweighted score.")
  covars <- if(gpl=="GPL570") "age_months" else c("age_months","sex")
  inputs <- data.frame(platform=gpl,file=basename(c(files,pilot)),
     md5=unname(tools::md5sum(c(files,pilot))))
  list(meta=m,Y=Y,covars=covars,inputs=inputs)
}
ref <- as.data.frame(readxl::read_excel(pilot,sheet="Score_models"))
refcols <- c("platform","model","n","ASD_minus_control","lower_95","upper_95","P")
stopifnot(all(refcols %in% names(ref)))

fit_score <- function(m,response,terms,gpl,score_type,model_name) {
 f <- reformulate(c(terms,"group"),response=response)
 X <- model.matrix(f,m)
 if(nrow(X)!=nrow(m) || qr(X)$rank!=ncol(X) ||
    !is.finite(kappa(cbind(1,scale(X[,-1,drop=FALSE])),exact=TRUE)) ||
    kappa(cbind(1,scale(X[,-1,drop=FALSE])),exact=TRUE)>1e6)
   stop(gpl,": score model design is not estimable.")
 fit <- lm(f,m,na.action=na.fail)
 ci <- confint(fit,"groupASD")
 data.frame(platform=gpl,score=score_type,model=model_name,n=nobs(fit),
   formula=paste(deparse(f),collapse=" "),estimate=unname(coef(fit)["groupASD"]),
   lower_95=ci[1],upper_95=ci[2],P_nominal=coef(summary(fit))["groupASD","Pr(>|t|)"])
}
analyze <- function(gpl) {
 a <- load_platform(gpl)
 m <- a$meta
 m$composite_raw <- rowMeans(a$Y)
 zz <- scale(a$Y,center=TRUE,scale=TRUE)
 m$composite_gene_z <- rowMeans(zz)
 types <- c(composite_raw="Mean log2 expression",composite_gene_z="Mean gene z score")
 groups <- c("Primary covariates","With estimated cell fractions")
 ans <- do.call(rbind,lapply(names(types),function(y) {
  rbind(fit_score(m,y,a$covars,gpl,types[[y]],groups[1]),
        fit_score(m,y,c(a$covars,"neutrophils","monocytes"),gpl,types[[y]],groups[2]))
 }))
 # The unweighted-score fits must reproduce both models in the frozen pilot.
 rr <- ref[ref$platform==gpl,]
 ix <- match(c("primary","cell"),ifelse(grepl("with estimated cell",tolower(rr$model)),"cell","primary"))
 if(nrow(rr)!=2L || anyNA(ix)) stop(gpl,": expected two archived score-model rows.")
 fields <- c("estimate","lower_95","upper_95","P_nominal","n")
 ref_fields <- c("ASD_minus_control","lower_95","upper_95","P","n")
 if(!isTRUE(all.equal(as.numeric(as.matrix(ans[1:2,fields])),
                     as.numeric(as.matrix(rr[ix,ref_fields])),tolerance=1e-8)))
   stop(gpl,": unweighted fits differ from the archived pilot.")
 scaling <- data.frame(platform=gpl,gene=panel,
     mean_log2=unname(attr(zz,"scaled:center")),sd_log2=unname(attr(zz,"scaled:scale")))
 list(models=ans,scaling=scaling,inputs=a$inputs)
}
res <- lapply(platforms,analyze)
pull <- function(n) do.call(rbind,lapply(res,function(x)x[[n]]))
ans <- pull("models")
out <- file.path(output_root, "Figure 3")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
outfile <- file.path(out, "GSE18123_Redox_Score_Standardization.xlsx")
openxlsx::write.xlsx(list(Standardization_models = ans, Gene_scaling = pull("scaling")),
                    file = outfile, overwrite = FALSE)
print(ans, row.names = FALSE)
message("Standardized redox-score sensitivity saved: ", normalizePath(outfile))
})
