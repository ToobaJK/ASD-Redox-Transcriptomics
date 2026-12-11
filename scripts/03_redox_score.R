# 03 redox score
source("scripts/paths.R")

revision_dir <- Sys.getenv("CSBJ_REVISION_DIR",
  unset=output_root)
fig1_dir <- file.path(revision_dir,"Revised Figure 1","Figure1_revised_fit")
pilot_book <- file.path(revision_dir,"Supplementary Figure 2","Cell_Composition_Pilot.xlsx")
out <- file.path(revision_dir,"Figure 3")

pkgs <- c("ggplot2","patchwork","readxl","openxlsx")
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install these packages: ",paste(missing,collapse=", "))
if(!dir.exists(revision_dir)) stop("Set revision_dir to your existing Revision folder.")
if(!file.exists(pilot_book)) stop("Missing pilot workbook: ",pilot_book)
library(ggplot2)
tab <- function(file,sheet) as.data.frame(readxl::read_excel(file,sheet=sheet))
gpls <- c("GPL570","GPL6244")
redox <- c("G6PD","PGD","PGLS","TKT","TALDO1","TXN","TXNRD1","TXNRD2",
           "PRDX1","PRDX2","PRDX3","PRDX4","PRDX5","PRDX6","GPX1","GPX2","GPX3","GPX4",
           "SOD1","SOD2","SOD3","CAT","GSR","GSS","GCLC","GCLM","HMOX1","NQO1",
           "KEAP1","NFE2L2","NOX1","NOX4","CYBB","GLRX","GLRX2","SRXN1")
focus <- c("G6PD","GPX1","HMOX1")

decols <- c("entrez_id","gene_symbol","logFC","CI.L","CI.R","t","P.Value","adj.P.Val")
s3opts <- file.path(c(fig1_dir,dirname(fig1_dir),revision_dir,out),
                    "Supplementary_Table_S3_Differential_expression.xlsx")
read_de <- function(gpl,n) {
  csv <- file.path(fig1_dir,paste0("GSE18123_",gpl,"_DE_results.csv"))
  if(file.exists(csv)) {
    src <- csv
    d <- read.csv(csv,check.names=FALSE)
  } else {
    hit <- s3opts[file.exists(s3opts)]
    if(!length(hit)) stop("Missing ",csv,". Alternatively put Supplementary_Table_S3_Differential_expression.xlsx in the Revision folder.")
    src <- hit[1]
    d <- tab(src,paste0(gpl,"_DE_results"))
  }
  if(!all(decols %in% names(d))) stop(gpl,": missing columns in primary DE file.")
  d <- d[,decols]
  d$entrez_id <- trimws(as.character(d$entrez_id))
  d$gene_symbol <- trimws(as.character(d$gene_symbol))
  if(nrow(d)!=n || anyNA(d) || anyDuplicated(d$entrez_id) || anyDuplicated(d$gene_symbol) ||
     any(!grepl("^[0-9]+$", d$entrez_id)) || any(!nzchar(d$gene_symbol)) ||
     !all(vapply(d[-(1:2)],function(v) is.numeric(v) && all(is.finite(v)),logical(1))) ||
     any(d$adj.P.Val<0 | d$adj.P.Val>1) || any(d$CI.L>d$logFC | d$CI.R<d$logFC))
    stop(gpl,": does not match expected corrected primary DE data.")
  list(data=d,src=src)
}
r570 <- read_de("GPL570",20823L); r6244 <- read_de("GPL6244",18865L)
cross <- merge(r570$data,r6244$data,by="entrez_id",suffixes=c("_GPL570","_GPL6244"),sort=FALSE)
if(nrow(cross)!=17186L || any(cross$gene_symbol_GPL570!=cross$gene_symbol_GPL6244))
  stop("Unexpected Entrez intersection or gene-symbol mismatch.")
cross$gene_symbol <- cross$gene_symbol_GPL570
cross$curated_redox <- cross$gene_symbol %in% redox
cross$same_direction <- (sign(cross$logFC_GPL570)==sign(cross$logFC_GPL6244)) &
                        cross$logFC_GPL570!=0 & cross$logFC_GPL6244!=0
cross$direction <- ifelse(!cross$same_direction, "Discordant or zero",
                         ifelse(cross$logFC_GPL570>0,"Positive in both","Negative in both"))
cross$both_platform_FDR_lt_0.05 <- with(cross,adj.P.Val_GPL570<.05 & adj.P.Val_GPL6244<.05)
cross$same_direction_and_both_FDR_lt_0.05 <- cross$same_direction & cross$both_platform_FDR_lt_0.05
rx <- cross[cross$curated_redox,]
if(!setequal(rx$gene_symbol,redox) || nrow(rx)!=36L) stop("Expected all 36 panel genes.")
rx <- rx[match(redox,rx$gene_symbol),]
summarize_agreement <- function(d,set) data.frame(
  set=set,n=nrow(d),positive_in_both=sum(d$direction=="Positive in both"),
  negative_in_both=sum(d$direction=="Negative in both"),
  same_direction=sum(d$same_direction),pearson_r=cor(d$logFC_GPL570,d$logFC_GPL6244),
  spearman_rho=cor(d$logFC_GPL570,d$logFC_GPL6244,method="spearman"),
  both_platform_FDR_lt_0.05=sum(d$both_platform_FDR_lt_0.05),
  same_direction_and_both_FDR_lt_0.05=sum(d$same_direction_and_both_FDR_lt_0.05))
agreement <- rbind(summarize_agreement(cross,"All shared genes"),summarize_agreement(rx,"Curated redox genes"))

# Use the locked per-sample score (mean of 36 log-scale genes).
# Refit ONLY the score regression to verify the workbook's primary estimates.
scores <- tab(pilot_book,"Sample_estimates")
base <- tab(pilot_book,"Score_models")
required <- c("platform","sample","group","sex","age_months","score")
if(!all(required %in% names(scores))) stop("Unexpected pilot workbook schema.")
scores <- scores[,required]
if (nrow(scores)!=285L || anyNA(scores) || anyDuplicated(scores$sample) ||
    !all(scores$platform %in% gpls) || !all(scores$group %in% c("ASD","Control")) ||
    !all(scores$sex %in% c("Male","Female")) ||
    !all(is.finite(scores$age_months)) || !all(is.finite(scores$score)))
  stop("Pilot score inputs do not match the verified cohort.")
scores$group <- factor(scores$group,levels=c("Control","ASD"))
scores$sex <- factor(scores$sex,levels=c("Male","Female"))
primary <- do.call(rbind,lapply(gpls,function(gpl) {
  m <- scores[scores$platform==gpl,,drop=FALSE]
  expected <- if(gpl=="GPL570") c(33L,66L) else c(82L,104L)
  if(!all(as.integer(table(m$group))==expected) || (gpl=="GPL570" && any(m$sex!="Male")))
    stop(gpl,": unexpected sample groups.")
  manifest <- file.path(fig1_dir,paste0("GSE18123_",gpl,"_sample_manifest_all.csv"))
  if(file.exists(manifest)) {
    v <- read.csv(manifest,stringsAsFactors=FALSE)
    v <- v[toupper(as.character(v$included)) %in% c("TRUE","1"),]
    if(!setequal(v$sample,m$sample)) stop(gpl,": mismatched sample IDs.")
    v <- v[match(m$sample,v$sample),]
    if(any(v$group!=m$group | v$sex!=m$sex | v$age_months!=m$age_months))
      stop(gpl,": mismatched Figure 1 metadata.")
  }
  f <- if(gpl=="GPL570") score ~ age_months + group else score ~ age_months + sex + group
  fit <- lm(f,data=m,na.action=na.fail)
  b <- unname(coef(fit)["groupASD"])
  ci <- as.numeric(confint(fit,"groupASD"))
  p <- coef(summary(fit))["groupASD","Pr(>|t|)"]
  keep <- base$platform==gpl & base$model %in% c("Primary covariates only","Age/sex model")
  z <- base[keep,]
  if(nrow(z)!=1L || z$n!=nrow(m) ||
     !isTRUE(all.equal(c(b,ci,p),as.numeric(unlist(z[c("ASD_minus_control","lower_95","upper_95","P")],use.names=FALSE)),tolerance=1e-8)))
    stop(gpl,": score regression does not match the pilot's primary model.")
  data.frame(platform=gpl,formula=paste(deparse(f),collapse=" "),n=nrow(m),
             n_ASD=expected[2],n_control=expected[1],estimate=b,lower_95=ci[1],upper_95=ci[2],nominal_P=p)
}))

dplot <- do.call(rbind,lapply(gpls,function(gpl) {
 d <- if(gpl==gpls[1]) r570$data else r6244$data
 hit <- d[match(focus,d$gene_symbol),]
 data.frame(platform=gpl,hit)
}))
dplot$platform <- factor(dplot$platform,levels=gpls)
dplot$y <- match(dplot$gene_symbol,rev(focus)) + ifelse(dplot$platform=="GPL570",.12,-.12)
tt <- theme_bw(base_size=11)+theme(plot.title=element_text(face="bold"),
  panel.grid.minor=element_blank(),plot.subtitle=element_text(size=9),
  plot.caption=element_text(hjust=0),legend.position="bottom")
palette <- c(ASD="#c44b44",Control="#171717")
yr <- range(scores$score)
sc <- function(gpl) {
 d <- scores[scores$platform==gpl,]; a <- primary[primary$platform==gpl,]
 subtitle <- sprintf("ASD minus control: %.3f (95%% CI %.3f to %.3f)\n%s model; nominal P = %s",
   a$estimate,a$lower_95,a$upper_95,if(gpl=="GPL570") "Age-adjusted" else "Age- and sex-adjusted",
   format.pval(a$nominal_P,digits=2))
 ggplot(d,aes(group,score)) +
  geom_boxplot(aes(fill=group),width=.52,alpha=.18,outlier.shape=NA,colour="#444444") +
  geom_point(aes(colour=group),position=position_jitter(width=.11,height=0,seed=13),size=1.6,alpha=.72) +
  scale_fill_manual(values=palette)+scale_colour_manual(values=palette)+
  scale_x_discrete(labels=c(Control=sprintf("Control\n(n = %s)",a$n_control),ASD=sprintf("ASD\n(n = %s)",a$n_ASD)))+
  coord_cartesian(ylim=yr)+
  labs(title=paste(gpl,"redox score"),subtitle=subtitle,x=NULL,
       y=expression("Mean "*log[2]*"-scale expression (36 genes)"),caption="Points show observed scores, not covariate-adjusted values.")+
  tt+theme(legend.position="none")
}
a <- sc("GPL570"); b <- sc("GPL6244")
# Panel C: all 36 points are unlabeled; color and shape indicate direction, not FDR.
direction_levels <- c("Higher in ASD on both","Lower in ASD on both","Opposite directions")
stopifnot(all(rx$logFC_GPL570!=0),all(rx$logFC_GPL6244!=0))
rx$plot_direction <- factor(ifelse(rx$logFC_GPL570*rx$logFC_GPL6244<0,direction_levels[3],
  ifelse(rx$logFC_GPL570>0,direction_levels[1],direction_levels[2])),levels=direction_levels)
print(table(rx$plot_direction))
maxlim <- 1.11*max(abs(c(rx$logFC_GPL570,rx$logFC_GPL6244)))
cc <- ggplot(rx,aes(logFC_GPL570,logFC_GPL6244))+
  geom_abline(slope=1,intercept=0,linetype="dashed",colour="#BDBDBD")+
  geom_hline(yintercept=0,linetype="dotted",colour="#808080")+
  geom_vline(xintercept=0,linetype="dotted",colour="#808080")+
  geom_point(aes(colour=plot_direction,shape=plot_direction),size=2.8)+
  scale_colour_manual(values=setNames(c("#3776B6","#C44B44","#208647"),direction_levels),name=NULL)+
  scale_shape_manual(values=setNames(c(16,17,15),direction_levels),name=NULL)+
  coord_equal(xlim=c(-maxlim,maxlim),ylim=c(-maxlim,maxlim))+
  labs(title="Cross-platform redox gene comparison",
     subtitle=sprintf("%d of %d estimates have the same direction",sum(rx$same_direction),nrow(rx)),
     x=expression("GPL570: "*log[2]*" fold change"),
     y=expression("GPL6244: "*log[2]*" fold change"))+
  tt+theme(legend.text=element_text(size=8),legend.key.width=grid::unit(.35,"cm"))
dd <- ggplot(dplot,aes(x=logFC,y=y,shape=platform))+
  geom_vline(xintercept=0,linetype="dashed",colour="#888888")+
  geom_segment(aes(x=CI.L,xend=CI.R,yend=y,linetype=platform),linewidth=.75,colour="#252525")+
  geom_point(size=2.6,colour="#252525")+
  scale_shape_manual(values=c(GPL570=16,GPL6244=17),name=NULL)+
  scale_linetype_manual(values=c(GPL570="solid",GPL6244="dotted"),name=NULL)+
  scale_y_continuous(breaks=seq_along(focus),labels=rev(focus),limits=c(.55,3.45))+
  labs(title="Selected redox genes",subtitle="Primary limma models; estimates with 95% CIs",
       x=expression("ASD minus control: "*log[2]*" fold change"),y=NULL)+tt
combined <- patchwork::wrap_plots(list(a,b,cc,dd),ncol=2)+
  patchwork::plot_annotation(tag_levels="A")

dir.create(file.path(out,"Individual panels"),recursive=TRUE,showWarnings=FALSE)
exports <- function(plot,stem,width,height) {
 for(ext in c("pdf","png","tiff")) {
  args <- list(filename=paste0(stem,".",ext),plot=plot,width=width,height=height,dpi=600,bg="white")
  if(ext=="tiff") args$compression <- "lzw"
  do.call(ggsave,args)
 }
}
exports(combined,file.path(out,"Figure3_A-D_Redox"),12,10)
panels <- list(GPL570_Redox_Score=a,GPL6244_Redox_Score=b,Cross_Platform_Redox_Genes=cc,Selected_Redox_Genes=dd)
for(nm in names(panels)) exports(panels[[nm]],file.path(out,"Individual panels",nm),6,5)
src <- c(r570$src,r6244$src,pilot_book)
inputs <- data.frame(role=c("GPL570 primary DE","GPL6244 primary DE","Verified redox-score pilot"),
                     file=basename(src),md5=unname(tools::md5sum(src)))
notes <- data.frame(notes=c(
 "Figure 3A-B: observed sample scores in the plots; lines of text report the specified age or age/sex model.",
 "The score is the unweighted mean of log-scale expression for the 36 frozen genes; not measured redox activity.",
 "Figure 3C: all 36 curated genes are shown without individual labels; all 17,186 matched genes are in Shared_genes.",
 "Panel C uses blue circles for positive in both, red triangles for negative in both, and green squares for opposite directions; not FDR categories.",
 "Both-platform FDR flags are intersections of separately adjusted platforms, not a formal replication FDR.",
 "The composition-adjusted estimates remain in the separate supplementary pilot.",
 "This script does not run the genome-wide composition sensitivity or any correlation analysis."))
openxlsx::write.xlsx(list(Score_models=primary,Sample_scores=scores,Redox_36=rx,
  Focus_genes=dplot,Shared_genes=cross,Agreement=agreement,Inputs=inputs,Notes=notes,
  Session=data.frame(info=capture.output(sessionInfo()))),file.path(out,"Figure3_Results.xlsx"),overwrite=TRUE)
capture.output(sessionInfo(),file=file.path(out,"Figure3_sessionInfo.txt"))
print(primary,row.names=FALSE); print(agreement,row.names=FALSE)
message("Finished Figure 3: ",normalizePath(out))
