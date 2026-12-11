# S3 correlation sensitivity
source("scripts/paths.R")

local({

# Run from the project folder, its outputs folder, or the local Revision folder.
# Set ASD_REVISION_DIR to override input/output location. See README.
required_packages <- c("readxl", "openxlsx", "ggplot2")
missing <- required_packages[!vapply(required_packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install R packages: ",paste(missing,collapse=", "))

locate_revision <- function() {
  explicit <- Sys.getenv("ASD_REVISION_DIR")
  project <- Sys.getenv("ASD_PROJECT_DIR",unset=getwd())
  candidates <- if(nzchar(explicit)) explicit else unique(c(file.path(project,"outputs"),project))
  valid <- vapply(candidates,function(p) {
    file.exists(file.path(p,"Revised Figure 1","Figure1_revised_fit","GSE18123_GPL570_expression_used.csv"))
  },logical(1))
  if(sum(valid)!=1L) stop("Set ASD_REVISION_DIR to the Revision folder containing Revised Figure 1/ and the pilot.")
  normalizePath(candidates[valid],mustWork=TRUE)
}
revision <- locate_revision()
fig1 <- file.path(revision,"Revised Figure 1","Figure1_revised_fit")
pilot_override <- Sys.getenv("ASD_PILOT_WORKBOOK")
pilot_candidates <- if(nzchar(pilot_override)) pilot_override else
  file.path(revision,"Supplementary Figure 2","Cell_Composition_Pilot.xlsx")
pilot_candidates <- pilot_candidates[file.exists(pilot_candidates)]
if(length(pilot_candidates)>1L && length(unique(tools::md5sum(pilot_candidates)))>1L)
  stop("Two different pilot workbooks found. Set ASD_PILOT_WORKBOOK to the verified workbook.")
if(!length(pilot_candidates)) stop("Cannot find Cell_Composition_Pilot.xlsx. Set ASD_PILOT_WORKBOOK.")
pilot <- pilot_candidates[1L]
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
save_plot <- function(p,out,stem,width,height) {
  for(ext in c("pdf","png","tiff")) {
    args <- list(filename=file.path(out,paste0(stem,".",ext)),plot=p,
                 width=width,height=height,dpi=600,bg="white")
    if(ext=="tiff") args$compression <- "lzw"
    if(ext=="pdf" && capabilities("cairo")) args$device <- grDevices::cairo_pdf
    do.call(ggplot2::ggsave,args)
  }
}

library(ggplot2)
figure_id <- Sys.getenv("ASD_CORRELATION_FIGURE",unset="S3")
if(!grepl("^S[1-9][0-9]*$",figure_id)) stop("ASD_CORRELATION_FIGURE must look like S3.")
if(figure_id %in% c("S1","S2")) stop("S1 and S2 are reserved for existing figures.")
out <- file.path(revision,paste("Supplementary Figure",figure_id))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
B <- 19999L
ci_draws <- 2000L
min_valid <- .90
contrast_names <- c("Primary covariates","With estimated cell fractions")
edge_idx <- which(lower.tri(matrix(0,length(panel),length(panel))),arr.ind=TRUE)
np <- nrow(edge_idx)
stopifnot(np==630L)
extract_edge <- function(mat) mat[edge_idx]
empty <- setNames(rep(NA_real_,np),seq_len(np))

analyze_network <- function(gpl) {
 a <- load_platform(gpl)
 m <- a$meta
 Y <- a$Y
 dd <- list(model.matrix(reformulate(a$covars),m),
            model.matrix(reformulate(c(a$covars,"neutrophils","monocytes")),m))
 rows <- split(seq_len(nrow(m)),m$group)
 if(!identical(names(rows),c("Control","ASD"))) stop("Unexpected group order.")
 fit_ranks <- function(y,x) {
   if(nrow(y)-ncol(x)<3L) return(empty)
   q <- qr(x)
   if(q$rank!=ncol(x)) return(empty)
   rr <- qr.resid(q,y)
   ok <- apply(rr,2,sd)>1e-10
   if(!all(ok)) {
     mat <- matrix(NA_real_,length(panel),length(panel))
     if(sum(ok)>1L) mat[ok,ok] <- cor(rr[,ok,drop=FALSE])
     return(extract_edge(mat))
   }
   extract_edge(cor(rr))
 }
 by_diagnosis <- function(ii) {
   ranks <- apply(Y[ii,,drop=FALSE],2,rank,ties.method="average")
   vapply(dd,function(x)fit_ranks(ranks,x[ii,,drop=FALSE]),numeric(np))
 }
 ctrl <- by_diagnosis(rows$Control)
 asd <- by_diagnosis(rows$ASD)
 observed <- asd-ctrl
 if(any(!is.finite(observed))) stop(gpl,": one or more original correlations were not estimable.")
 strata <- split(seq_len(nrow(m)),interaction(m$group,m$sex,drop=TRUE))
 draw <- function() unlist(lapply(strata,function(ii) {
   ii[sample.int(length(ii),length(ii),replace=TRUE)]
 }),use.names=FALSE)
 observed_global <- colMeans(observed^2)
 edge_valid <- edge_tail <- matrix(0L,np,2L)
 global_valid <- global_tail <- integer(2L)
 draws <- array(NA_real_,dim=c(np,2L,ci_draws))
 seed <- if(gpl=="GPL570") 18123574L else 18126248L
 set.seed(seed)
 for(b in seq_len(B)) {
   ii <- draw()
   # Keep all genes and covariates from each sampled participant together.
   delta <- by_diagnosis(ii[m$group[ii]=="ASD"])-by_diagnosis(ii[m$group[ii]=="Control"])
   if(b<=ci_draws) draws[,,b] <- delta
   err <- delta-observed
   ok <- is.finite(err)
   edge_valid <- edge_valid+ok
   edge_tail <- edge_tail+(ok & abs(err)>=abs(observed))
   for(j in 1:2) if(all(ok[,j])) {
     global_valid[j] <- global_valid[j]+1L
     global_tail[j] <- global_tail[j]+as.integer(mean(err[,j]^2)>=observed_global[j])
   }
   if(b%%2000L==0L) message(gpl,": ",b," / ",B," bootstrap draws")
 }
 intervals <- function(x) {
  x <- x[is.finite(x)]
  if(length(x)<min_valid*ci_draws) return(c(NA_real_,NA_real_))
  quantile(x,c(.025,.975),names=FALSE)
 }
 edge_table <- function(j) {
   cimat <- t(apply(draws[,j,],1,intervals))
   p <- ifelse(edge_valid[,j]>=min_valid*B,(edge_tail[,j]+1)/(edge_valid[,j]+1),NA_real_)
   data.frame(platform=gpl,model=contrast_names[j],gene1=panel[edge_idx[,1]],
     gene2=panel[edge_idx[,2]],rho_control=ctrl[,j],rho_ASD=asd[,j],delta_rho=observed[,j],
     lower_95=cimat[,1],upper_95=cimat[,2],valid_test_draws=edge_valid[,j],
     valid_CI_draws=rowSums(is.finite(draws[,j,])),P_bootstrap=p,
     FDR_BH=p.adjust(p,method="BH",n=np))
 }
 edges <- rbind(edge_table(1L),edge_table(2L))
 shifted <- observed[,2]-observed[,1]
 delta_ci <- t(apply(draws[,2,]-draws[,1,],1,intervals))
 paired <- data.frame(platform=gpl,gene1=panel[edge_idx[,1]],gene2=panel[edge_idx[,2]],
    delta_primary=observed[,1],delta_with_fractions=observed[,2],
    change_in_delta=shifted,change_lower_95=delta_ci[,1],change_upper_95=delta_ci[,2])
 global <- data.frame(platform=gpl,model=contrast_names,n_control=length(rows$Control),
    n_ASD=length(rows$ASD),candidate_pairs=np,mean_squared_delta=observed_global,
    valid_draws=global_valid,
    P_bootstrap=ifelse(global_valid>=min_valid*B,(global_tail+1)/(global_valid+1),NA_real_),
    edges_with_P=c(sum(edge_valid[,1]>=min_valid*B),sum(edge_valid[,2]>=min_valid*B)),
    edges_FDR_below_05=c(sum(edges$FDR_BH[1:np]<.05,na.rm=TRUE),
    sum(edges$FDR_BH[np+seq_len(np)]<.05,na.rm=TRUE)),seed=seed)
 summarize <- data.frame(platform=gpl,pairs=np,pearson_delta_agreement=cor(observed[,1],observed[,2]),
  median_absolute_change=median(abs(shifted)),max_absolute_change=max(abs(shifted)))
 list(edges=edges,paired=paired,global=global,summary=summarize,inputs=a$inputs)
}
res <- lapply(platforms,analyze_network)
pull <- function(n) do.call(rbind,lapply(res,function(x)x[[n]]))
paired <- pull("paired")
global <- pull("global")
notes <- data.frame(note=c(
 "Same 36 genes and samples in both models per platform. Signed delta rho is ASD minus control.",
 "Within each diagnosis group, gene-wise ranks (average ties) were regressed on covariates. Pearson correlations of these residual ranks give the reported rank-based partial correlations.",
 "Primary model covariates: age (GPL570); age and sex (GPL6244). Sensitivity models add estimated neutrophil and monocyte fractions.",
 "Bootstrap resamples whole participants within diagnosis-by-sex strata and re-ranks and refits each model for every draw. The two models use the same draws.",
 "Approximate two-sided edge P: compare |bootstrap delta - observed delta| with |observed delta|. Global P compares the mean squared centered bootstrap error with the observed mean squared delta.",
 "P values use 19,999 draws with plus-one correction. At least 90% valid draws are required. Edge P values use BH across all 630 candidate pairs within platform and model.",
 "Pointwise 95% percentile intervals use the first 2,000 draws. These are not simultaneous intervals. Paired intervals for changes between models are descriptive.",
 "Bootstrap calibration is approximate. The models treat estimated cell fractions as fixed and do not propagate deconvolution uncertainty.",
 "No inference of intracellular rewiring, cross-cohort replication or causal mediation follows from adjustment or from threshold crossings."))
file <- file.path(out,"GSE18123_Cell_Composition_Correlation_Sensitivity.xlsx")
openxlsx::write.xlsx(list(Global_tests=global,Agreement_summary=pull("summary"),
 Paired_edge_comparison=paired,All_edge_results=pull("edges"),Inputs=pull("inputs"),
 Notes=notes,Session=data.frame(info=capture.output(sessionInfo()))),file,overwrite=TRUE)
write.csv(paired,file.path(out,"GSE18123_Cell_Composition_Paired_Edges.csv"),row.names=FALSE)
write.csv(global,file.path(out,"GSE18123_Cell_Composition_Global_Tests.csv"),row.names=FALSE)
cap <- "Each point represents one of 630 gene pairs per platform. The diagonal marks equal estimates."
p <- ggplot(paired,aes(delta_primary,delta_with_fractions))+
 geom_hline(yintercept=0,colour="grey85")+geom_vline(xintercept=0,colour="grey85")+
 geom_abline(slope=1,intercept=0,linetype="dashed",colour="#444444")+
 geom_point(colour="#376a79",alpha=.55,size=1.25)+
 facet_wrap(~platform,nrow=1)+coord_equal()+
 labs(title="Differential-correlation sensitivity to estimated cell composition",
      x="ASD minus control correlation: primary covariates",
      y="ASD minus control correlation: with estimated fractions",caption=cap)+
 theme_bw(base_size=11)+theme(plot.title=element_text(face="bold"))
save_plot(p,out,paste0("Supplementary_Figure_",figure_id,"_Correlation_Sensitivity"),10,5.5)
print(global,row.names=FALSE)
message("Correlation sensitivity complete: ",normalizePath(out))
})
