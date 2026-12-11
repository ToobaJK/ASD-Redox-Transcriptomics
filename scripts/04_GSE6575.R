# 04 GSE6575
source("scripts/paths.R")

run_figure4 <- function() {
data_dir <- geo_root
final_out <- file.path(output_root, "Revised_Figure4")
script_version <- "GSE6575 Figure 4 v3"
# GEO documents per-gene median division. Detect its characteristic median of 1;
# explicitly choose "log2" only for a verified already log2-transformed matrix.
input_scale <- "auto"
# Optional GSE6575-specific CSV: sample, neutrophils, monocytes (fractions 0-1).
# These must be independently derived for this cohort from appropriate inputs.
fraction_file <- Sys.getenv("GSE6575_FRACTIONS", unset = "")
Bperm <- 19999L
Bboot <- 2000L
seed <- 6575L
needed <- c("GEOquery","Biobase","limma","AnnotationDbi","hgu133plus2.db",
            "org.Hs.eg.db","ggplot2","patchwork","openxlsx")
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing)) stop("Install missing packages: ",paste(missing,collapse=", "))
library(ggplot2)
panel <- scan(text="G6PD PGD PGLS TKT TALDO1 TXN TXNRD1 TXNRD2 PRDX1 PRDX2 PRDX3 PRDX4 PRDX5 PRDX6 GPX1 GPX2 GPX3 GPX4 SOD1 SOD2 SOD3 CAT GSR GSS GCLC GCLM HMOX1 NQO1 KEAP1 NFE2L2 NOX1 NOX4 CYBB GLRX GLRX2 SRXN1",what="",quiet=TRUE)
focus <- c("G6PD","GPX1","HMOX1")
dir.create(final_out, recursive=TRUE, showWarnings=FALSE)
if (!dir.exists(final_out)) stop("Cannot create output folder: ", final_out)
out <- tempfile(".figure4_stage_", tmpdir=final_out)
if (!dir.create(out)) stop("Cannot stage Figure 4 outputs.")
on.exit(unlink(out, recursive=TRUE), add=TRUE)
csv <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE)
paths <- file.path(data_dir,c("GSE6575_series_matrix.txt","GSE6575_series_matrix.txt.gz"))
src <- paths[file.exists(paths)][1]
if (is.na(src)) stop("Place the original GSE6575_series_matrix.txt or .txt.gz in ",data_dir)
geo_args <- list(filename=src, getGPL=FALSE)
if ("returnType" %in% names(formals(GEOquery::getGEO))) {
  geo_args$returnType <- "ExpressionSet"
}
es <- do.call(GEOquery::getGEO, geo_args)
if (!inherits(es, "ExpressionSet")) stop("GEOquery did not return an ExpressionSet.")
X <- Biobase::exprs(es)
ph <- Biobase::pData(es)
ids <- colnames(X)
stopifnot(!anyDuplicated(ids),!anyDuplicated(ph$geo_accession),setequal(ids,ph$geo_accession))
ph <- ph[match(ids,ph$geo_accession),,drop=FALSE]
stopifnot(all(ph$platform_id=="GPL570"),all(grepl("GSE6575",basename(src))))
fields <- grep("^characteristics_ch1|^source_name_ch1$",names(ph),value=TRUE)
txt <- tolower(apply(ph[,fields,drop=FALSE],1,paste,collapse=" | "))
hit <- function(pattern) grepl(pattern,txt,perl=TRUE)
asd <- hit("\\bautism\\b")
control <- hit("general population")
male <- hit("\\bmale\\b")
female <- hit("\\bfemale\\b")
reg <- hit("autism with regression")
noreg <- hit("autism (without|no) regression")
m <- data.frame(sample=ids,annotation=txt,
  group=ifelse(asd & !control,"ASD",ifelse(control & !asd,"Control",NA)),
  sex=ifelse(male & !female,"Male",ifelse(female & !male,"Female",NA)),
  subgroup=ifelse(control,"Control",ifelse(reg & !noreg,"Regression",ifelse(noreg & !reg,"No_regression",NA))))
m$reason <- ifelse(is.na(m$group),"Outside comparison or ambiguous diagnosis",
                   ifelse(is.na(m$sex),"Sex missing or ambiguous","Included"))
csv(m,"Sample_manifest")
# Check scale on ALL deposited samples before selecting diagnoses.
med <- median(apply(X,1,median,na.rm=TRUE),na.rm=TRUE)
if(input_scale=="auto") {
  if(is.finite(med) && abs(med-1)<0.1 && min(X,na.rm=TRUE)>=0) input_scale <- "ratio" else
    stop("Input does not match the documented ratio-scale signature (median ",signif(med,4),
         "). Verify the matrix units, then set input_scale to 'ratio' or 'log2'.")
}
stopifnot(input_scale %in% c("ratio","log2"))
m <- subset(m,reason=="Included")
m$group <- factor(m$group,c("Control","ASD"))
m$sex <- droplevels(factor(m$sex))
if (!identical(as.integer(table(m$group)), c(12L,35L)) ||
    sum(m$subgroup=="Regression", na.rm=TRUE)!=18L ||
    sum(m$subgroup=="No_regression", na.rm=TRUE)!=17L ||
    nlevels(m$sex)!=2L) {
  stop("Expected 35 ASD (18 regression, 17 no regression) and 12 controls; check source metadata and selection.")
}
X <- X[,m$sample,drop=FALSE]
db <- hgu133plus2.db::hgu133plus2.db
feature <- rownames(X)
keys <- intersect(feature,AnnotationDbi::keys(db,keytype="PROBEID"))
ent <- AnnotationDbi::mapIds(db,keys,"ENTREZID","PROBEID",multiVals="asNA")[feature]
ek <- intersect(unique(na.omit(unname(ent))),AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db,keytype="ENTREZID"))
sym <- unname(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,ek,"SYMBOL","ENTREZID",multiVals="asNA")[ent])
pairs <- unique(na.omit(data.frame(entrez=unname(ent),symbol=sym)))
amb <- pairs$symbol[duplicated(pairs$symbol)]
ok <- !is.na(sym) & !(sym %in% amb) & rowSums(!is.finite(X))==0
if(input_scale=="ratio") ok <- ok & rowSums(X<=0,na.rm=TRUE)==0
csv(data.frame(feature,entrez=unname(ent),symbol=sym,retained_for_averaging=ok),"Feature_mapping")
X <- X[ok,,drop=FALSE]
if(input_scale=="ratio") X <- log2(X)
X <- limma::avereps(X,ID=sym[ok])
X <- X[apply(X,1,sd)>0,,drop=FALSE]
present <- intersect(panel,rownames(X))
csv(data.frame(gene=panel,available=panel %in% present),"Panel_coverage")
if(!all(focus %in% present) || length(present)<4) stop("Insufficient panel coverage; inspect Panel_coverage.csv")
Y <- t(X[present,,drop=FALSE])
m$score <- rowMeans(Y)
Z <- scale(Y)
m$standardized_score <- rowMeans(Z)
form <- ~ sex + group
covars <- "sex"
if(nzchar(fraction_file)){
  f <- read.csv(fraction_file)
  stopifnot(all(c("sample","neutrophils","monocytes") %in% names(f)),!anyDuplicated(f$sample),
            all(m$sample %in% f$sample))
  f <- f[match(m$sample,f$sample),c("neutrophils","monocytes"),drop=FALSE]
  stopifnot(all(is.finite(as.matrix(f))),all(f>=0),all(rowSums(f)<=1+1e-6))
  m <- cbind(m,f)
}
message("Fitting differential-expression and redox-score models.")
fit_de <- function(design){
  if(qr(design)$rank!=ncol(design)) stop("Covariates are confounded; model is not estimable.")
  fit <- limma::eBayes(limma::lmFit(X,design))
  d <- limma::topTable(fit,coef="groupASD",number=Inf,sort.by="none",confint=TRUE,adjust.method="BH")
  data.frame(gene=rownames(d),d,row.names=NULL)
}
fit_score <- function(data,terms,outcome,label){
  des <- model.matrix(reformulate(c(terms,"group")),data)
  if(qr(des)$rank<ncol(des) || nrow(des)<=ncol(des)+1) return(NULL)
  fit <- lm(reformulate(c(terms,"group"),response=outcome),data=data)
  ci <- confint(fit,"groupASD")
  data.frame(model=label,outcome=outcome,n=nrow(data),estimate=coef(fit)[["groupASD"]],
    low=ci[1],high=ci[2],P=coef(summary(fit))["groupASD","Pr(>|t|)"])
}
de <- fit_de(model.matrix(form,m))
csv(de,"Genome_wide_DE")
df <- de[match(focus,de$gene),]
dr <- de[match(present,de$gene),]
scores <- rbind(fit_score(m,covars,"score","Primary"),fit_score(m,covars,"standardized_score","Gene-standardized sensitivity"))
for (sub in c("Regression","No_regression")){
  subm <- droplevels(m[m$group=="Control" | (!is.na(m$subgroup) & m$subgroup==sub),])
  if(length(unique(subm$group))==2 && min(table(subm$group))>=3 && nlevels(subm$sex)==2){
    scores <- rbind(scores,fit_score(subm,covars,"score",paste(sub,"vs controls")))
  }
}
# Rank within diagnosis, then remove within-group nuisance effects from ranks.
# Correlations of residual ranks are partial Spearman estimates. The resampling
# unit is a whole sample (all genes together). Compare the same estimand in D/E.
edge_idx <- which(lower.tri(matrix(0,length(present),length(present))),arr.ind=TRUE)
edge_vec <- function(x) x[edge_idx]
group_resid <- function(y,design){
  ranks <- apply(y,2,rank,ties.method="average")
  r <- qr.resid(qr(design),ranks)
  scale(r)
}
network <- function(terms,label){
  design <- model.matrix(reformulate(terms),m)
  idx <- split(seq_len(nrow(m)),m$group)
  for(ii in idx) if(nrow(design[ii,,drop=FALSE])-qr(design[ii,,drop=FALSE])$rank<3)
    stop("Insufficient within-group residual degrees of freedom")
  residual <- function(ii) group_resid(Y[ii,,drop=FALSE],design[ii,,drop=FALSE])
  rr <- lapply(idx,residual)
  corr <- lapply(rr,cor)
  delta <- edge_vec(corr$ASD-corr$Control)
  if(any(!is.finite(delta))) stop("Undefined correlation in original sample: ",label)
  # Approximate permutation calibration: pool centered, scaled residual rank
  # profiles, exchange within sex, preserving group sizes and sex margins.
  # Assumes residual profiles are exchangeable within sex under the null.
  pooled <- Y
  for(g in names(idx)) pooled[idx[[g]],] <- rr[[g]]
  strata <- split(seq_len(nrow(m)),m$sex)
  boots <- split(seq_len(nrow(m)),interaction(m$group,m$sex,drop=TRUE))
  bootmat <- matrix(NA_real_,length(delta),Bboot)
  set.seed(seed)
  nvalid <- integer(length(delta)); extreme <- integer(length(delta))
  global <- 0L; valid_global <- 0L
  for(b in seq_len(Bperm)){
    group <- m$group
    for(ii in strata) group[ii] <- m$group[ii[sample.int(length(ii))]]
    sim <- edge_vec(cor(pooled[group=="ASD",,drop=FALSE])-cor(pooled[group=="Control",,drop=FALSE]))
    ok <- is.finite(sim)
    nvalid <- nvalid+ok
    extreme[ok] <- extreme[ok]+(abs(sim[ok])>=abs(delta[ok]))
    if(all(ok)){
      valid_global <- valid_global+1L
      global <- global+(mean(sim^2)>=mean(delta^2))
    }
  }
  for(b in seq_len(Bboot)){
    ii <- unlist(lapply(boots,function(v) v[sample.int(length(v),length(v),replace=TRUE)]),use.names=FALSE)
    cmat <- lapply(split(ii,m$group[ii]),function(j) suppressWarnings(cor(residual(j))))
    bootmat[,b] <- edge_vec(cmat$ASD-cmat$Control)
  }
  ci <- t(apply(bootmat,1,function(v){
    v <- v[is.finite(v)]
    if(length(v)<0.9*Bboot) return(c(NA_real_,NA_real_))
    quantile(v,c(.025,.975),names=FALSE)
  }))
  p <- ifelse(nvalid>=0.9*Bperm,(extreme+1)/(nvalid+1),NA_real_)
  edges <- data.frame(gene1=present[edge_idx[,1]],gene2=present[edge_idx[,2]],
    rho_control=edge_vec(corr$Control),rho_ASD=edge_vec(corr$ASD),delta,
    low=ci[,1],high=ci[,2],valid_boot=rowSums(is.finite(bootmat)),valid_perm=nvalid,
    P=p,FDR=p.adjust(p,"BH"))
  list(edges=edges,global=data.frame(model=label,mean_squared_delta=mean(delta^2),
    valid_perm=valid_global,P=if(valid_global) (global+1)/(valid_global+1) else NA_real_,
    tested=nrow(edges),FDR_hits=sum(edges$FDR<.05,na.rm=TRUE)))
}
message("Running sex-adjusted network permutations and bootstrap intervals.")
net <- network(covars,"Sex-adjusted")
# Descriptive unadjusted estimates on exactly the same samples as D/E.
raw_control <- edge_vec(cor(Y[m$group=="Control",,drop=FALSE],method="spearman"))
raw_asd <- edge_vec(cor(Y[m$group=="ASD",,drop=FALSE],method="spearman"))
net$edges$raw_rho_control <- raw_control
net$edges$raw_rho_ASD <- raw_asd
net$edges$raw_delta <- raw_asd-raw_control
tabs <- list(Samples=m,Subgroup_counts=as.data.frame(table(m$subgroup,m$sex,useNA="ifany")),
             Focus_genes=df,Panel_DE=dr,Network_pairs=net$edges,Global_test=net$global)
if(nzchar(fraction_file)){
  terms <- c("sex","neutrophils","monocytes")
  cell <- fit_de(model.matrix(reformulate(c(terms,"group")),m))
  csv(cell,"Cell_adjusted_genome_wide_DE")
  scores <- rbind(scores,fit_score(m,terms,"score","Cell sensitivity"))
  net_cell <- network(terms,"Sex and estimated fractions")
  tabs$Cell_network_pairs <- net_cell$edges
  tabs$Global_test <- rbind(tabs$Global_test,net_cell$global)
}
tabs$Score_models <- scores
# Historical effect-size screen from the supplied original 630-pair GSE6575 table.
# Keep the selection fixed when estimating these pairs with the revised model.
historical <- read.csv(text="Gene1,Gene2,Delta
PRDX2,NQO1,-1.047089295
GPX3,NOX4,0.945990386
SOD2,GCLC,0.852281052
GSS,NFE2L2,-0.914122016
PGLS,GSS,-0.693185307
PRDX3,GCLC,0.848057825
TXNRD1,CAT,0.726330532
PRDX3,GCLM,0.833182504
NOX1,GLRX,-0.824690865
GPX3,NQO1,-0.732546015
G6PD,PRDX3,-0.66847858
PRDX3,GLRX,0.716463663
PGD,KEAP1,-0.693636055
SOD3,GCLC,-0.758598487
PRDX5,GLRX,-0.746937192
GPX3,KEAP1,-0.740773868
GPX2,NOX4,0.687374166
PGD,PGLS,-0.678059668
TXNRD2,NQO1,-0.675107556
G6PD,GPX1,0.673587197
G6PD,PRDX5,0.665484596")
key <- function(a,b) paste(pmin(a,b),pmax(a,b),sep=" / ")
edges <- net$edges
edges$pair <- key(edges$gene1,edges$gene2)
historical$pair <- key(historical$Gene1,historical$Gene2)
sel <- edges[match(historical$pair,edges$pair),]
if(nrow(sel)!=21L || anyDuplicated(historical$pair) || any(abs(historical$Delta)<0.65) || anyNA(sel$pair))
  stop("Expected 21 unique historical GSE6575 pairs from the original absolute-difference screen.")
sel$original_delta <- historical$Delta
sel$in_previous_four_pair_table <- sel$pair %in% key(c("PRDX2","GPX3","SOD2","GSS"),c("NQO1","NOX4","GCLC","NFE2L2"))
edges$absolute_strength_change <- abs(edges$rho_ASD)-abs(edges$rho_control)
edges$sign_reversal <- edges$rho_ASD*edges$rho_control < 0
tabs$Network_pairs <- edges
tabs$Historical_pairs <- sel
tabs$Design <- data.frame(sample=m$sample,model.matrix(form,m),check.names=FALSE)

# Descriptive sensitivities use the same signed, sex-adjusted partial correlation.
# Re-rank and refit after every omission or subsample.
message("Running sample-influence, sex-stratified subsampling and matched-panel checks.")
sex_design <- model.matrix(~sex,m)
delta_for <- function(values, rows){
  correlations <- lapply(split(rows,m$group[rows]),function(i){
    suppressWarnings(cor(group_resid(values[i,,drop=FALSE],sex_design[i,,drop=FALSE])))
  })
  edge_vec(correlations$ASD-correlations$Control)
}
all_rows <- seq_len(nrow(m))
leave_one <- vapply(all_rows,function(i) delta_for(Y,all_rows[-i]),numeric(nrow(edges)))
set.seed(seed+1L)
strata_rows <- split(all_rows,m$sex)
balanced <- replicate(500,{
  rows <- unlist(lapply(strata_rows,function(ii){
    by_group <- split(ii,m$group[ii])
    n <- min(lengths(by_group))
    unlist(lapply(by_group,function(j) j[sample.int(length(j),n)]))
  }),use.names=FALSE)
  delta_for(Y,rows)
})
finite_summary <- function(v){
  v <- v[is.finite(v)]
  if(!length(v)) return(rep(NA_real_,3))
  unname(quantile(v,c(.025,.5,.975)))
}
qs <- t(apply(balanced,1,finite_summary))
influence <- abs(sweep(leave_one,1,edges$delta))
max_shift <- apply(influence,1,function(v) if(all(!is.finite(v))) NA_integer_ else which.max(v))
tabs$Edge_stability <- data.frame(pair=edges$pair,primary=edges$delta,
  max_shift_sample=m$sample[max_shift],max_abs_shift=influence[cbind(seq_len(nrow(edges)),max_shift)],
  valid_omissions=rowSums(is.finite(leave_one)),valid_balanced=rowSums(is.finite(balanced)),
  balanced_q025=qs[,1],balanced_median=qs[,2],balanced_q975=qs[,3])
# Empirical reference panels matched to each redox gene's pooled mean and SD.
# Draw without replacement within each panel from its 50 nearest eligible genes
# in standardized (mean, log SD) space. Record the draws for reproducibility.
metrics <- scale(cbind(mean=rowMeans(X),log_sd=log(apply(X,1,sd))))
background <- setdiff(rownames(X),panel)
nearest <- lapply(present,function(g){
  d <- sweep(metrics[background,,drop=FALSE],2,metrics[g,])
  background[order(rowSums(d^2))]
})
set.seed(seed+2L)
draws <- matrix("",nrow=500,ncol=length(present),dimnames=list(NULL,present))
ref <- numeric(nrow(draws))
for(b in seq_len(nrow(draws))){
  chosen <- character(length(present))
  for(j in sample.int(length(present))){
    pool <- head(nearest[[j]][!nearest[[j]] %in% chosen],50)
    chosen[j] <- sample(pool,1)
  }
  draws[b,] <- chosen
  ref[b] <- mean(delta_for(t(X[chosen,,drop=FALSE]),all_rows)^2)
}
valid <- is.finite(ref)
tabs$Matched_panels <- data.frame(draw=seq_along(ref),mean_squared_delta=ref,draws,check.names=FALSE)
tabs$Panel_specificity <- data.frame(observed=net$global$mean_squared_delta,
  valid_panels=sum(valid), empirical_upper_tail=if(any(valid))
    (1+sum(ref[valid]>=net$global$mean_squared_delta))/(1+sum(valid)) else NA_real_)
cols <- c(Control="#171717",ASD="#c44b44")
theme_set(theme_bw(base_size=12))
Adata <- do.call(rbind,lapply(focus,function(g){
  r <- df[df$gene==g,]
  data.frame(m[,c("group","sample")],value=as.numeric(X[g,]),
    label=sprintf("%s\nlog2FC %.2f [%.2f, %.2f]\nBH FDR %.3g",g,r$logFC,r$CI.L,r$CI.R,r$adj.P.Val))
}))
box <- function(data,y) ggplot(data,aes(group,.data[[y]],colour=group))+
  geom_boxplot(outlier.shape=NA,width=.54)+
  geom_point(position=position_jitter(width=.12,height=0,seed=seed),alpha=.65,size=1.6)+
  scale_x_discrete(labels=function(g) paste0(g,"\n(n = ",as.integer(table(m$group)[g]),")"))+
  scale_colour_manual(values=cols)+theme(legend.position="none")+labs(x=NULL)
A <- box(Adata,"value")+facet_wrap(~label,scales="free_y",nrow=1)+
  labs(title="Selected redox genes",y=expression("Observed "*log[2]*" expression"))
s <- scores[1,]
B <- box(m,"score")+labs(title="Redox-associated expression score",
  subtitle=sprintf("Sex-adjusted ASD - control: %.3f [%.3f, %.3f]\nNominal P = %.3g; %d genes",s$estimate,s$low,s$high,s$P,length(present)),
  y=expression("Mean "*log[2]*" expression"))
C <- ggplot(dr,aes(logFC,reorder(gene,logFC)))+
  geom_vline(xintercept=0,linetype=2,colour="grey65")+
  geom_segment(aes(x=CI.L,xend=CI.R,yend=reorder(gene,logFC)))+
  geom_point(aes(colour=adj.P.Val<.05),show.legend=FALSE)+
  scale_colour_manual(values=c("TRUE"="#2166ac","FALSE"="#555555"),name="Genome-wide FDR < 0.05")+
  theme(axis.text.y=element_text(size=8),legend.position="bottom")+
  labs(title="Sex-adjusted gene effects",subtitle=if (!any(dr$adj.P.Val<.05)) {
    sprintf("None of the %d panel genes met genome-wide BH FDR < 0.05",nrow(dr))
  } else sprintf("%d of %d panel genes met genome-wide BH FDR < 0.05",sum(dr$adj.P.Val<.05),nrow(dr)),
  x=expression("ASD minus control: "*log[2]*" fold change (95% CI)"),y=NULL)
h <- matrix(NA_real_,length(present),length(present),dimnames=list(present,present))
h[edge_idx] <- edges$delta
h[edge_idx[,2:1,drop=FALSE]] <- edges$delta
hd <- as.data.frame(as.table(h)); names(hd) <- c("gene1","gene2","delta")
D <- ggplot(hd,aes(gene1,gene2,fill=delta))+geom_tile()+coord_equal()+
  scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b",midpoint=0,limits=c(-2,2),na.value="grey90",name="Delta rho")+
  theme(axis.text.x=element_text(angle=90,hjust=1,size=6),axis.text.y=element_text(size=6),legend.position="bottom")+
  labs(title="Difference in partial Spearman correlations",
    subtitle=sprintf("Global permutation P = %.3g; %d/%d pairs at BH FDR < 0.05",net$global$P,net$global$FDR_hits,nrow(edges)),x=NULL,y=NULL)
E <- ggplot(sel,aes(delta,reorder(pair,delta)))+
  geom_vline(xintercept=0,linetype=2,colour="grey65")+
  geom_segment(aes(x=low,xend=high,yend=reorder(pair,delta)))+geom_point()+
  labs(title="Historical GSE6575 gene pairs",
       subtitle=sprintf("%d pairs selected by original |correlation difference| >= 0.65\nPointwise bootstrap intervals; edge FDR based on all tested pairs",nrow(sel)),
       y=NULL,x="ASD - control difference in partial rho (95% CI)")
plots <- list(A=A,B=B,C=C,D=D,E=E)
fig <- patchwork::wrap_plots(plots,design="AABB\nCCDD\nEEEE",heights=c(1,1.7,1.65))+
  patchwork::plot_annotation(tag_levels="A")
single <- file.path(out,"Individual panels")
dir.create(single,showWarnings=FALSE)
save_plot <- function(p,path,w,h){
  for(ext in c("pdf","png","tiff")){
    opts <- list(filename=paste0(path,".",ext),plot=p,width=w,height=h,units="in",dpi=300,bg="white")
    if(ext=="pdf") opts$device <- grDevices::cairo_pdf
    if(ext=="tiff") opts$compression <- "lzw"
    do.call(ggsave,opts)
  }
}
message("Writing combined and individual figure panels.")
save_plot(fig,file.path(out,"Figure4_A-E"),15,22)
for(i in names(plots)) save_plot(plots[[i]],file.path(single,paste0("Figure4",i)),
                                if(i=="E") 11 else if(i=="D") 9 else 8,if(i %in% c("C","D","E")) 9 else 5)
tabs$Run <- data.frame(script_version=script_version, run_utc=format(Sys.time(), tz="UTC", usetz=TRUE),
  input=basename(src),md5=unname(tools::md5sum(src)),scale=input_scale,
  median_probe_median=med,ASD=sum(m$group=="ASD"),controls=sum(m$group=="Control"),
  panel_genes=length(present),genome_wide_tests=nrow(X),seed=seed,
  permutations=Bperm,bootstraps=Bboot,cell_adjusted=nzchar(fraction_file),
  supplied_fraction_file=if(nzchar(fraction_file)) basename(fraction_file) else "",
  fraction_file_md5=if(nzchar(fraction_file)) unname(tools::md5sum(fraction_file)) else "")
writeLines(c(
  sprintf("GSE6575 whole blood: %d ASD and %d general-population controls. ASD includes both regression subgroups.",sum(m$group=="ASD"),sum(m$group=="Control")),
  "A. Points show observed log2 expression. Labels report sex-adjusted limma differences, pointwise 95% confidence intervals and genome-wide BH-adjusted P values. Group sample sizes are shown on the x-axis.",
  "B. The score is the unweighted sample mean of the available panel genes on the log2 scale. The difference and 95% confidence interval are from a sex-adjusted linear model; the P value is nominal. This score summarizes transcript abundance.",
  "C. Estimates and pointwise 95% intervals for all covered panel genes. Multiple-testing correction uses all tested genes.",
  "D. Tiles show ASD minus control partial Spearman correlations after within-group sex adjustment. The diagonal is omitted. A positive difference indicates a more positive correlation in ASD. The global statistic is the mean squared difference across unique pairs; permutation calibration is approximate and assumes exchangeability of residual profiles within sex under the null.",
  "E. The 21 GSE6575 pairs selected by the original absolute correlation-difference cutoff of 0.65. The pointwise bootstrap intervals are exploratory because selection and re-estimation used the same cohort. Pairwise BH-adjusted P values across all tested pairs are reported in the workbook; selection is not evidence of a significant edge.",
  "Sensitivity tables summarize leave-one-sample-out influence, 500 subsamples balancing diagnosis within each sex stratum and 500 reference panels matched for expression and variability. Subsample quantiles describe stability; matched panels give an empirical benchmark.",
  if(nzchar(fraction_file)) "Additional models include supplied neutrophil and monocyte fractions." else "Cell-composition sensitivity was unavailable for this run."
),file.path(out,"Figure4_legend.txt"))
tabs$Session <- data.frame(details=capture.output(sessionInfo()))
book_path <- file.path(out, "Figure4_GSE6575_results.xlsx")
openxlsx::write.xlsx(tabs, book_path, overwrite=TRUE)
book_sheets <- openxlsx::getSheetNames(book_path)
back <- openxlsx::read.xlsx(book_path, sheet="Historical_pairs")
if (!all(c("Global_test","Network_pairs","Historical_pairs","Edge_stability",
           "Matched_panels","Panel_specificity","Run") %in% book_sheets) ||
    nrow(back)!=nrow(sel) || !setequal(back$pair, sel$pair)) {
  stop("Staged workbook does not match the plotted historical pairs.")
}
generated <- list.files(out, full.names=FALSE, recursive=TRUE)
if (!all(c("Figure4_A-E.png", "Figure4_A-E.pdf", "Figure4_A-E.tiff",
           "Figure4_GSE6575_results.xlsx") %in% generated))
  stop("Figure 4 outputs are incomplete.")
csv(data.frame(file=generated, md5=unname(tools::md5sum(file.path(out,generated)))),
    "Figure4_Run_manifest")
generated <- c(generated, "Figure4_Run_manifest.csv")

# Publish completed files together, keeping a temporary backup for rollback.
backup <- tempfile(".figure4_backup_", tmpdir=final_out)
if (!dir.create(backup)) stop("Cannot create backup folder.")
moved <- installed <- character()
publish_ok <- tryCatch({
  for (rel in generated) {
    target <- file.path(final_out, rel)
    dir.create(dirname(target), recursive=TRUE, showWarnings=FALSE)
    if (file.exists(target)) {
      previous <- file.path(backup, rel)
      dir.create(dirname(previous), recursive=TRUE, showWarnings=FALSE)
      if (!file.rename(target, previous)) stop("Cannot replace ", target)
      moved <- c(moved, rel)
    }
    if (!file.rename(file.path(out,rel), target)) stop("Cannot install ", target)
    installed <- c(installed, rel)
  }
  TRUE
}, error=function(e) {message(conditionMessage(e)); FALSE})
if (!publish_ok) {
  unlink(file.path(final_out, installed))
  restored <- vapply(moved, function(rel) {
    file.rename(file.path(backup,rel), file.path(final_out,rel))
  }, logical(1))
  if (all(restored)) unlink(backup, recursive=TRUE)
  else message("Some previous files could not be restored; backup: ", backup)
  stop("Figure 4 publication failed. Close open output files and run again.")
}
unlink(backup, recursive=TRUE)
message("Figure 4 complete: ", normalizePath(final_out))
}
run_figure4()
