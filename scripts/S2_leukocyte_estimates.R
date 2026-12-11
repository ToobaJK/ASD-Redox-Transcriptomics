# S2 leukocyte estimates
source("scripts/paths.R")

revision_dir <- output_root
geo_dir <- geo_root
fig1_dir <- file.path(revision_dir, "Revised Figure 1", "Figure1_revised_fit")
out <- file.path(revision_dir, "Supplementary Figure 2")
lm22_url <- "https://raw.githubusercontent.com/Moonerss/CIBERSORT/main/inst/extdata/LM22.txt"
# LM22.txt is a public mirror of the reference matrix (not the CIBERSORT code).
# Optional: set lm22_file to the path of a local verified TSV or the publisher spreadsheet.
lm22_file <- file.path(out, "LM22.txt")
min_coverage <- 0.70 # pragmatic screening rule for this pilot, not a validated cutoff
max_condition <- 1e6 # numerical design screen, not a biological validity criterion
platforms <- c("GPL570", "GPL6244")
redox <- c("G6PD","PGD","PGLS","TKT","TALDO1","TXN","TXNRD1","TXNRD2",
           "PRDX1","PRDX2","PRDX3","PRDX4","PRDX5","PRDX6","GPX1","GPX2","GPX3","GPX4",
           "SOD1","SOD2","SOD3","CAT","GSR","GSS","GCLC","GCLM","HMOX1","NQO1",
           "KEAP1","NFE2L2","NOX1","NOX4","CYBB","GLRX","GLRX2","SRXN1")

pkgs <- c("readxl","nnls","ggplot2","patchwork","openxlsx")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Install these packages first: ", paste(missing, collapse=", "))
if (!dir.exists(revision_dir)) stop("Set revision_dir to the existing Revision folder.")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
if (!dir.exists(out)) stop("Could not create ", out)
wcsv <- function(x, name) write.csv(x, file.path(out, name), row.names=FALSE)

# Archived CSV outputs first; the final S1/S2 workbooks are supported as a fallback.
from_figure1 <- function(gpl, suffix, workbook, sheet) {
  csv <- file.path(fig1_dir, paste0("GSE18123_",gpl,"_",suffix,".csv"))
  if (file.exists(csv)) return(read.csv(csv, check.names=FALSE))
  dirs <- c(fig1_dir, dirname(fig1_dir), revision_dir, out)
  p <- file.path(dirs, workbook)
  p <- p[file.exists(p)]
  if (!length(p)) stop("Missing ", csv, " or ", workbook, ". See README.")
  as.data.frame(readxl::read_excel(p[1], sheet=sheet), check.names=FALSE)
}
yes <- function(x) !is.na(x) & tolower(trimws(as.character(x))) %in% c("true","t","1","yes")
read_geo <- function(gpl) {
  stem <- paste0("GSE18123-",gpl,"_series_matrix.txt")
  candidates <- file.path(rep(c(geo_dir,fig1_dir,out),each=2),rep(c(stem,paste0(stem,".gz")),3))
  p <- candidates[file.exists(candidates)]
  if (!length(p)) {
    dst <- file.path(out, paste0(stem,".gz"))
    url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18123/matrix/", basename(dst))
    tryCatch(utils::download.file(url,dst,mode="wb",quiet=TRUE),
             error=function(e) {unlink(dst); stop("Could not download ", stem, ". Put it in geo_dir.")})
    p <- dst
  }
  con <- if (grepl("\\.gz$",p[1],ignore.case=TRUE)) gzfile(p[1],"rt") else file(p[1],"rt")
  on.exit(close(con))
  z <- readLines(con,warn=FALSE)
  lo <- grep("^!series_matrix_table_begin",z)
  hi <- grep("^!series_matrix_table_end",z)
  if(length(lo)!=1L || length(hi)!=1L || hi<=lo+1L) stop("Invalid GEO Series Matrix: ",p[1])
  x <- read.delim(text=paste(z[seq.int(lo+1L,hi-1L)],collapse="\n"),
                  check.names=FALSE, comment.char="", quote="\"", stringsAsFactors=FALSE)
  if (anyDuplicated(x[[1]]) || anyDuplicated(names(x)[-1])) stop("Duplicate GEO IDs.")
  m <- as.matrix(x[-1]); storage.mode(m)<-"double"; rownames(m)<-as.character(x[[1]])
  list(data=m,path=p[1])
}
norm <- function(x) gsub("[^a-z0-9]","",tolower(trimws(x)))
read_lm22 <- function(p) {
  if(!file.exists(p)) {
    tryCatch(utils::download.file(lm22_url,p,mode="wb",quiet=TRUE),
             error=function(e) {unlink(p); stop("LM22 download unavailable. Open lm22_url in your browser, save the raw file as LM22.txt in the output folder, and click Source again.")})
  }
  tabs <- if (grepl("\\.xlsx?$",p,ignore.case=TRUE)) {
    lapply(readxl::excel_sheets(p), function(s) as.data.frame(readxl::read_excel(
      p,s,col_names=FALSE,col_types="text",.name_repair="minimal")))
  } else list(read.delim(p,header=FALSE,check.names=FALSE,quote="",comment.char="",
                         colClasses="character"))
  for (tab in tabs) {
    idx <- which(apply(tab,1,function(x) all(c("neutrophils","monocytes") %in% norm(x))))
    if (!length(idx)) next
    i <- idx[1]
    header <- trimws(as.character(unlist(tab[i,],use.names=FALSE)))
    # The original signature table has one gene-symbol column then 22 cell columns.
    j <- which(norm(header) %in% c("genesymbol","genesymbols","gene","symbol"))
    if (!length(j)) j <- 1L else j <- j[1]
    use <- which(seq_along(header)>j & !is.na(header) & nzchar(header))
    if (length(use)!=22L || i>=nrow(tab)) next
    body <- tab[seq.int(i+1L,nrow(tab)),,drop=FALSE]
    m <- suppressWarnings(matrix(as.numeric(as.matrix(body[,use,drop=FALSE])),ncol=22L))
    genes <- trimws(as.character(body[[j]]))
    keep <- !is.na(genes) & nzchar(genes) & rowSums(is.finite(m))==22L
    m <- m[keep,,drop=FALSE]; rownames(m)<-genes[keep]; colnames(m)<-header[use]
    if (nrow(m)==547L && !anyDuplicated(rownames(m)) && !anyDuplicated(norm(colnames(m))) && all(m>=0)) return(m)
  }
  stop("Could not verify the original LM22 layout (547 unique genes, 22 cell types). Use the publisher spreadsheet or a tab-delimited LM22 copy.")
}
lm22 <- read_lm22(lm22_file)
run_platform <- function(gpl) {
  meta <- from_figure1(gpl,"sample_manifest_all","Supplementary_Table_S1_Cohort.xlsx",paste0(gpl,"_sample_manifest_all"))
  fmap <- from_figure1(gpl,"feature_map","Supplementary_Table_S2_Annotation.xlsx",paste0(gpl,"_feature_map"))
  stopifnot(all(c("sample","group","sex","age_months","included") %in% names(meta)),
            all(c("feature_id","gene_symbol","used_in_analysis") %in% names(fmap)))
  meta <- meta[yes(meta$included),c("sample","group","sex","age_months"),drop=FALSE]
  meta$group <- factor(meta$group,levels=c("Control","ASD"))
  meta$sex <- factor(meta$sex,levels=c("Male","Female"))
  meta$age_months <- as.numeric(meta$age_months)
  expected <- if(gpl=="GPL570") c(33L,66L) else c(82L,104L)
  if (anyNA(meta) || anyDuplicated(meta$sample) || !all(as.integer(table(meta$group))==expected))
    stop(gpl,": sample manifest does not match the verified cohort.")
  if(gpl=="GPL570" && any(meta$sex!="Male")) stop("GPL570 is expected to be all male.")
  fmap <- fmap[yes(fmap$used_in_analysis),,drop=FALSE]
  fmap$feature_id <- as.character(fmap$feature_id)
  fmap$gene_symbol <- trimws(as.character(fmap$gene_symbol))
  if(anyNA(fmap$gene_symbol) || any(!nzchar(fmap$gene_symbol)) || anyDuplicated(fmap$feature_id))
    stop(gpl,": invalid retained feature map.")
  src <- read_geo(gpl)
  if (!all(fmap$feature_id %in% rownames(src$data)) || !all(meta$sample %in% colnames(src$data)))
    stop(gpl,": GEO source does not match the verified sample/feature maps.")
  x <- src$data[fmap$feature_id,meta$sample,drop=FALSE]
  if (any(!is.finite(x)) || any(x<0)) stop(gpl,": expected nonnegative finite linear PLIER data.")
  collapse <- function(x) {
    g <- rowsum(x,fmap$gene_symbol,reorder=FALSE)
    g/as.numeric(table(fmap$gene_symbol)[rownames(g)])
  }
  # Linear-scale averages for reference fitting; log-then-collapse for the score.
  linear <- collapse(x)
  logged <- collapse(log2(x+1))
  if(nrow(linear)!=(if(gpl=="GPL570") 20823L else 18865L) || !all(redox %in% rownames(logged)))
    stop(gpl,": processed genes do not match the verified Figure 1 panel/coverage.")
  meta$score <- colMeans(logged[redox,,drop=FALSE])
  ref <- setdiff(rownames(lm22),redox)
  shared <- intersect(ref,rownames(linear))
  markers <- data.frame(platform=gpl,gene=rownames(lm22),
                        overlaps=rownames(lm22)%in%rownames(linear),excluded_redox=rownames(lm22)%in%redox,
                        used=rownames(lm22)%in%shared)
  wcsv(markers,paste0(gpl,"_LM22_marker_audit.csv"))
  cov <- data.frame(platform=gpl,reference_genes=nrow(lm22),eligible_reference_genes=length(ref),
                    matched=length(shared),coverage=length(shared)/length(ref))
  wcsv(cov,paste0(gpl,"_coverage.csv"))
  if(cov$coverage < min_coverage) stop(gpl,": low LM22 marker coverage. See saved marker audit; do not interpret fractions.")
  A <- lm22[shared,,drop=FALSE]
  y <- linear[shared,,drop=FALSE]
  # Use column norms for numerical conditioning; transform coefficients back.
  scale_A <- sqrt(colSums(A^2)); if(any(scale_A<=0)) stop(gpl,": unrepresented cell reference column.")
  B <- sweep(A,2,scale_A,"/")
  if(qr(B)$rank<ncol(B)) stop(gpl,": matched reference matrix has deficient rank.")
  do_fit <- function(B,A,scale_A,y) {
    do.call(rbind,lapply(seq_len(ncol(y)),function(i) {
      yy<-y[,i]
      coef<-as.numeric(nnls::nnls(B,yy)$x)/scale_A
      pred<-drop(A%*%coef)
      if (any(!is.finite(coef)) || sum(coef)<=0 || sd(yy)<=0 || sd(pred)<=0)
        stop(gpl,": invalid fit for ",colnames(y)[i])
      c(coef/sum(coef),fit_r=cor(yy,pred),
        relative_rmse=sqrt(mean((yy-pred)^2))/sqrt(mean(yy^2)))
    }))
  }
  z <- do_fit(B,A,scale_A,y)
  colnames(z) <- c(colnames(lm22),"fit_r","relative_rmse")
  wcsv(data.frame(platform=gpl,meta,z,check.names=FALSE),paste0(gpl,"_sample_fits.csv"))
  zcol <- match(c("neutrophils","monocytes"),norm(colnames(z)))
  # Marker-drop stability is descriptive, not validation. Do not remove samples by diagnosis or fit P values.
  set.seed(if(gpl=="GPL570") 18123570 else 18126244)
  stab <- lapply(seq_len(20), function(b) {
    k <- sort(sample(seq_len(nrow(A)),floor(.8*nrow(A))))
    zz <- do_fit(B[k,,drop=FALSE],A[k,,drop=FALSE],scale_A,y[k,,drop=FALSE])
    data.frame(platform=gpl,repeat_id=b,cell=c("Neutrophils","Monocytes"),
      spearman=vapply(zcol,function(j) suppressWarnings(cor(z[,j],zz[,j],method="spearman")),numeric(1)),
      mean_abs_difference=vapply(zcol,function(j) mean(abs(z[,j]-zz[,j])),numeric(1)))
  })
  stab <- do.call(rbind,stab)
  meta$neutrophils <- z[,zcol[1]]
  meta$monocytes <- z[,zcol[2]]
  f0 <- if(gpl=="GPL570") score ~ age_months + group else score ~ age_months + sex + group
  f1 <- update(f0,. ~ . + neutrophils + monocytes)
  for(f in list(f0,f1)) {
    X <- model.matrix(f,meta)
    Q <- cbind(1,scale(X[,-1,drop=FALSE]))
    if(any(!is.finite(Q)) || qr(X)$rank<ncol(X) || kappa(Q,exact=TRUE)>max_condition)
      stop(gpl,": adjusted pilot model is not estimable or is ill-conditioned; inspect sample fits.")
  }
  fit <- lapply(list(f0,f1),lm,data=meta,na.action=na.fail)
  est <- do.call(rbind,lapply(seq_along(fit),function(i) {
    f <- fit[[i]]
    ci <- confint(f,"groupASD")
    data.frame(platform=gpl, model=c("Age/sex model","With estimated cell composition")[i],
               formula=paste(deparse(formula(f)),collapse=" "), n=nobs(f),
               ASD_minus_control=unname(coef(f)["groupASD"]), lower_95=ci[1],upper_95=ci[2],
               P=coef(summary(f))["groupASD","Pr(>|t|)"])
  }))
  rel <- data.frame(platform=gpl,sample=meta$sample,group=meta$group,
                    neutrophils=meta$neutrophils,monocytes=meta$monocytes,
                    other=1-meta$neutrophils-meta$monocytes)
  comp <- do.call(rbind,lapply(c("neutrophils","monocytes","other"),function(nm)
    data.frame(platform=rel$platform,sample=rel$sample,group=rel$group,
               cell=nm,percent=100*rel[[nm]])))
  list(est=est,comp=comp,coverage=cov,markers=markers,stability=stab,
       fits=data.frame(platform=gpl,meta,z,check.names=FALSE),
       inputs=data.frame(platform=gpl,geofile=basename(src$path),geo_md5=unname(tools::md5sum(src$path)),
                         lm22_file=basename(lm22_file),lm22_download_url=lm22_url,lm22_md5=unname(tools::md5sum(lm22_file))))
}

ans <- lapply(platforms,run_platform)
pull <- function(x) do.call(rbind,lapply(ans,`[[`,x))
est <- pull("est")
# State the actual base model in the plot (GPL570 has age only).
est$model[est$model=="Age/sex model"] <- "Primary covariates only"
est$model <- factor(est$model,levels=c("With estimated cell composition","Primary covariates only"))
p1 <- ggplot2::ggplot(pull("comp"),ggplot2::aes(group,percent,fill=group)) +
  ggplot2::geom_boxplot(outlier.size=.65,width=.51) +
  ggplot2::facet_grid(platform~cell,scales="free_y") +
  ggplot2::scale_fill_manual(values=c(Control="#191919",ASD="#ED2728")) +
  ggplot2::labs(x=NULL,y="Estimated relative fraction (%)",title="A  Estimated leukocyte composition") +
  ggplot2::theme_bw(base_size=11)+ggplot2::theme(legend.position="none")
p2 <- ggplot2::ggplot(est,ggplot2::aes(x=ASD_minus_control,y=model)) +
  ggplot2::geom_vline(xintercept=0,linewidth=.35,linetype=2) +
  ggplot2::geom_segment(ggplot2::aes(x=lower_95,xend=upper_95,yend=model),linewidth=.6) +
  ggplot2::geom_point(size=2)+ggplot2::facet_wrap(~platform,ncol=1) +
  ggplot2::labs(x="ASD minus control (95% CI)",y=NULL,title="B  Mean redox-panel expression") +
  ggplot2::theme_bw(base_size=11)
panel <- patchwork::wrap_plots(p1,p2,widths=c(1.4,1))
for (ext in c("pdf","png","tiff")) {
  args <- list(filename=file.path(out,paste0("Supplementary_Figure_2_Cell_Composition_Pilot.",ext)),
               plot=panel,width=12,height=7,units="in",dpi=600,bg="white")
  if(ext=="tiff") args$compression<-"lzw"
  do.call(ggplot2::ggsave,args)
}
wb <- list(Coverage=pull("coverage"),Reference_genes=pull("markers"),Score_models=est,
           Marker_stability=pull("stability"),Sample_estimates=pull("fits"),
           Inputs=pull("inputs"),Session=data.frame(details=capture.output(sessionInfo())))
openxlsx::write.xlsx(wb,file.path(out,"Cell_Composition_Pilot.xlsx"),overwrite=TRUE)
writeLines(c("Pilot only: relative LM22 NNLS estimates, not measured counts or CIBERSORT output.",
 "Reference coverage and marker-drop results are diagnostics, not validated pass criteria.",
 "The score is the unweighted mean of the 36 log-scale gene values, not biochemical redox activity.",
 "P values and confidence intervals are nominal and exploratory; estimated fractions are treated as fixed.",
 "Compare effects and confidence intervals on identical samples. No genome-wide or network models were rerun."),
 file.path(out,"Interpretation.txt"))
print(est,row.names=FALSE)
message("Finished pilot: ", normalizePath(out))
