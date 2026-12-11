# S4 LD prefix
source("scripts/paths.R")

run_figure5 <- function() {
data_dir <- geo_root
revision <- output_root
final_out <- file.path(revision,"Revised_Figure5","LD_Prefix_Sensitivity")
qc_file <- Sys.getenv("GSE42133_QC_EXCLUSIONS")
cov_file <- Sys.getenv("GSE42133_VERIFIED_COVARIATES")
fraction_file <- Sys.getenv("GSE42133_FRACTIONS")
Btest <- 19999L  # Number of centered bootstrap draws; not permutations.
Bboot <- 2000L
seed <- 42133L
script_version <- "GSE42133 Figure 5 v1: LD-prefix sensitivity"
packages <- c("limma","AnnotationDbi","illuminaHumanv4.db","org.Hs.eg.db","ggplot2","patchwork","openxlsx")
missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install packages: ",paste(missing,collapse=", "))
library(ggplot2)
panel <- scan(text="G6PD PGD PGLS TKT TALDO1 TXN TXNRD1 TXNRD2 PRDX1 PRDX2 PRDX3 PRDX4 PRDX5 PRDX6 GPX1 GPX2 GPX3 GPX4 SOD1 SOD2 SOD3 CAT GSR GSS GCLC GCLM HMOX1 NQO1 KEAP1 NFE2L2 NOX1 NOX4 CYBB GLRX GLRX2 SRXN1",what="",quiet=TRUE)
focus <- c("G6PD","GPX1","HMOX1")
dir.create(final_out,recursive=TRUE,showWarnings=FALSE)
if(!dir.exists(final_out)) stop("Cannot create ",final_out)
out <- tempfile(".figure5_stage_",tmpdir=final_out)
if(!dir.create(out)) stop("Cannot stage outputs.")
on.exit(unlink(out,recursive=TRUE),add=TRUE)
csv <- function(x,n) write.csv(x,file.path(out,paste0(n,".csv")),row.names=FALSE,na="")
paths <- file.path(data_dir,c("GSE42133_series_matrix.txt","GSE42133_series_matrix.txt.gz"))
src <- paths[file.exists(paths)][1L]
if(is.na(src)) {
  dir.create(data_dir,recursive=TRUE,showWarnings=FALSE)
  url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42133/matrix/GSE42133_series_matrix.txt.gz"
  temp <- tempfile(".GSE42133_",tmpdir=data_dir,fileext=".gz")
  status <- tryCatch(utils::download.file(url,temp,mode="wb"),error=function(e) 1L)
  if(!identical(as.integer(status),0L) || !file.rename(temp,paths[2L])) {
    unlink(temp);stop("Download failed. Save the original GSE42133 Series Matrix in ",data_dir)
  }
  src <- paths[2L]
}

# Read all original metadata rows, before any probe mapping or diagnosis filtering.
read_matrix <- function(src) {
  con <- if(grepl("[.]gz$",src,ignore.case=TRUE)) gzfile(src,"rt") else file(src,"rt")
  on.exit(close(con),add=TRUE)
  hdr <- character()
  repeat {
    line <- readLines(con,n=1L,warn=FALSE)
    if(!length(line)) stop("Missing GEO Series Matrix table.")
    if(grepl("^!series_matrix_table_begin",line,ignore.case=TRUE)) break
    if(startsWith(line,"!Sample_")) hdr <- c(hdr,line)
  }
  tab <- read.delim(con,header=TRUE,sep="\t",quote="\"",comment.char="!",
                    check.names=FALSE,stringsAsFactors=FALSE)
  list(header=hdr,table=tab)
}
dat <- read_matrix(src)
tab <- dat$table
if(names(tab)[1L]!="ID_REF" || ncol(tab)!=148L || anyDuplicated(names(tab)) ||
   anyDuplicated(tab[[1]]) || !all(grepl("^ILMN_[0-9]+$",tab[[1]])))
  stop("Expected original GSE42133 GPL10558 Series Matrix with 147 GEO samples.")
hrows <- lapply(dat$header,function(x) scan(text=x,what=character(),sep="\t",quote="\"",
   comment.char="",blank.lines.skip=FALSE,quiet=TRUE))
keys <- vapply(hrows,function(x)x[1],character(1))
field <- function(name) {
   i <- which(keys==name)
   if(length(i)!=1L || length(hrows[[i]])!=ncol(tab)) stop("Unexpected metadata field: ",name)
   hrows[[i]][-1L]
}
ids <- field("!Sample_geo_accession")
if(anyDuplicated(ids) || !setequal(ids,names(tab)[-1L]) ||
   !all(field("!Sample_platform_id")=="GPL10558" )) stop("GEO sample IDs or platform do not match.")
char_i <- grep("^!Sample_characteristics_ch1",keys)
if(!length(char_i) || any(lengths(hrows[char_i])!=ncol(tab))) stop("Malformed GEO characteristics rows.")
chars <- vapply(hrows[char_i],function(x)x[-1L],character(length(ids)))
get_char <- function(pattern) apply(chars,1,function(x) {
  x <- trimws(x)
  sel <- x[grepl(pattern,x,ignore.case=TRUE,perl=TRUE)]
  val <- unique(trimws(sub(pattern,"",sel,ignore.case=TRUE,perl=TRUE)))
  val <- val[nzchar(val)]
  if(!length(val)) NA_character_ else paste(val,collapse=" | ")
})
diag_raw <- get_char("^(?:dx\\s*\\(diagnosis\\)|diagnosis|diagnostic group)\\s*:\\s*")
sex_raw <- get_char("^(?:gender|sex)\\s*:\\s*")
age_raw <- get_char("^(?:age[^:]*|age at blood draw[^:]*)\\s*:\\s*")
batch_raw <- get_char("^(?:batch[^:]*|array batch|chip batch)\\s*:\\s*")
cell <- get_char("^(?:cell type|tissue)\\s*:\\s*")
grp <- ifelse(tolower(diag_raw)=="asd","ASD",ifelse(tolower(diag_raw)=="control","Control",NA))
m <- data.frame(sample=ids,title=field("!Sample_title"),source=field("!Sample_source_name_ch1"),
   diagnosis_source=diag_raw,group=grp,sex_source=sex_raw,age_source=age_raw,
   batch_source=batch_raw,cell_type_source=cell,include=TRUE,exclusion_reason="",
   all_characteristics=apply(chars,1,paste,collapse=" | "))
csv(m,"Sample_manifest")
write.csv(m,file.path(final_out,"Figure5_GEO_manifest_audit.csv"),row.names=FALSE,na="")
if(anyNA(m$group) || sum(m$group=="ASD")!=91L || sum(m$group=="Control")!=56L)
  stop("Expected the 91 ASD / 56 study-defined controls in the full deposit; inspect the GEO manifest.")
if(anyNA(sex_raw) || !all(tolower(sex_raw) %in% c("male","m")))
  stop("The source should contain male-only profiles. A sex field was missing or discordant; inspect the manifest.")
if(anyDuplicated(m$title)) stop("Duplicate sample titles require explicit review before analysis.")
# Use the full published deposit as the starting set, as in the primary analysis.
if(any(nzchar(c(qc_file,cov_file,fraction_file))))
  stop("Clear GSE42133_QC_EXCLUSIONS, GSE42133_VERIFIED_COVARIATES and GSE42133_FRACTIONS to match the diagnosis-only primary.")
title_pattern <- "^blood sample_(LD[0-9]+)(-[0-9]+[A-Za-z]*)?$"
if(!all(grepl(title_pattern,m$title,ignore.case=TRUE)) ||
   !all(grepl("^GSM[0-9]+$",m$sample)))
  stop("Unexpected GEO titles or accessions; inspect the manifest.")
prefix <- toupper(sub(title_pattern,"\\1",m$title,ignore.case=TRUE))
indices <- split(seq_len(nrow(m)),prefix)
if(length(indices)!=139L || sum(lengths(indices)==2L)!=8L ||
   any(lengths(indices)>2L) ||
   any(vapply(indices,function(i) length(unique(m$group[i]))!=1L,logical(1))))
  stop("Unexpected prefix structure or diagnostic discordance; inspect the manifest.")
accession <- as.integer(sub("^GSM","",m$sample))
first <- vapply(indices,function(i) i[which.min(accession[i])],integer(1))
m$LD_prefix <- prefix
m$include <- seq_len(nrow(m)) %in% first
m$exclusion_reason[!m$include] <- "LD-prefix sensitivity: not the lowest GSM accession; not a QC exclusion"
if(sum(m$include & m$group=="ASD")!=85L || sum(m$include & m$group=="Control")!=54L)
  stop("Unexpected sensitivity counts.")
csv(m,"LD_prefix_selection")
csv(m,"Sample_manifest")
m <- m[m$include,,drop=FALSE]
m$group <- factor(m$group,levels=c("Control","ASD"))
if(any(table(m$group)<10L)) stop("Too few retained profiles in a study group.")
covars <- character()
if(nzchar(cov_file)) {
 cv <- read.csv(cov_file,stringsAsFactors=FALSE)
 extra <- intersect(c("age_months","batch"),names(cv))
 if(!"sample" %in% names(cv) || !length(extra) || anyDuplicated(cv$sample) || !all(m$sample %in% cv$sample))
   stop("Covariate CSV needs unique sample IDs plus verified age_months or batch.")
 cv <- cv[match(m$sample,cv$sample),extra,drop=FALSE]
 if(anyNA(cv) || ("age_months" %in% extra && (!is.numeric(cv$age_months) || any(!is.finite(cv$age_months) | cv$age_months<=0))) ||
    ("batch" %in% extra && any(!nzchar(trimws(cv$batch))))) stop("Invalid or incomplete verified covariates.")
 if("batch" %in% extra) cv$batch <- factor(cv$batch)
 if(any(vapply(cv,function(x)length(unique(x))<2L,logical(1)))) stop("A verified covariate is invariant; omit it.")
 m <- cbind(m,cv);covars <- extra
}
if(nzchar(fraction_file)) {
 f <- read.csv(fraction_file,stringsAsFactors=FALSE)
 cs <- c("neutrophils","monocytes")
 if(!all(c("sample",cs) %in% names(f)) || anyDuplicated(f$sample) || !all(m$sample %in% f$sample))
   stop("Fraction file must cover every retained GSE42133 sample.")
 f <- f[match(m$sample,f$sample),cs,drop=FALSE]
 if(!all(vapply(f,is.numeric,logical(1))) || any(!is.finite(as.matrix(f))) ||
    any(as.matrix(f)<0) || any(rowSums(f)>1+1e-8)) stop("Fraction values must be valid relative fractions.")
 m <- cbind(m,f)
}
X <- as.matrix(tab[,ids,drop=FALSE])
rownames(X) <- tab[[1L]]
if(!is.numeric(X) || median(X,na.rm=TRUE)<3 || median(X,na.rm=TRUE)>16)
  stop("Unexpected expression scale. Use the original deposited log2 quantile-normalized matrix.")
# Do not log-transform or normalize these deposited signal values again.
db <- illuminaHumanv4.db::illuminaHumanv4.db
feature <- rownames(X)
k <- intersect(feature,AnnotationDbi::keys(db,keytype="PROBEID"))
if(length(k)<10000L) stop("Insufficient overlap with GPL10558 annotation.")
ent <- AnnotationDbi::mapIds(db,k,"ENTREZID","PROBEID",multiVals="asNA")[feature]
odb <- org.Hs.eg.db::org.Hs.eg.db
ek <- intersect(unique(na.omit(unname(ent))),AnnotationDbi::keys(odb,keytype="ENTREZID"))
sym <- unname(AnnotationDbi::mapIds(odb,ek,"SYMBOL","ENTREZID",multiVals="asNA")[ent])
pairs <- unique(na.omit(data.frame(entrez=unname(ent),symbol=sym)))
amb <- pairs$symbol[duplicated(pairs$symbol)]
finite <- rowSums(!is.finite(X))==0L
ok <- !is.na(ent) & !is.na(sym) & !(sym %in% amb) & finite
csv(data.frame(feature,entrez=unname(ent),symbol=sym,finite,retained_for_averaging=ok),"Feature_mapping")
X <- limma::avereps(X[ok,,drop=FALSE],ID=sym[ok])
X <- X[apply(X,1,sd)>0,m$sample,drop=FALSE]
if(any(apply(X,1,sd)==0))
  stop("At least one primary-universe gene has no variance in the sensitivity subset.")
present <- intersect(panel,rownames(X))
coverage <- data.frame(gene=panel,available=panel %in% present)
csv(coverage,"Panel_coverage")
if(!all(focus %in% present) || length(present)<4) stop("Insufficient redox-panel coverage.")
Y <- t(X[present,,drop=FALSE])
m$score <- rowMeans(Y)
m$standardized_score <- rowMeans(scale(Y))
form <- reformulate(c(covars,"group"))
cov_label <- if(length(covars)) paste(covars,collapse=" and ") else "diagnosis only"
rhs <- function(terms) if(length(terms)) reformulate(terms) else ~1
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
# Rank within diagnosis, then remove within-group nuisance effects from ranks.
# Correlations of residual ranks are partial Spearman estimates. The resampling
# unit is a whole sample (all genes together). Compare the same estimand in D/E.
edge_idx <- which(lower.tri(matrix(0,length(present),length(present))),arr.ind=TRUE)
edge_vec <- function(x) x[edge_idx]
group_resid <- function(y,design){
  ranks <- apply(y,2,rank,ties.method="average")
  q <- qr(design)
  if(q$rank!=ncol(design) || nrow(design)-q$rank<3L)
    return(matrix(NA_real_,nrow(y),ncol(y)))
  r <- qr.resid(q,ranks)
  scale(r)
}
network <- function(terms,label){
  design <- model.matrix(rhs(terms),m)
  idx <- split(seq_len(nrow(m)),m$group)
  for(ii in idx) if(nrow(design[ii,,drop=FALSE])-qr(design[ii,,drop=FALSE])$rank<3)
    stop("Insufficient within-group residual degrees of freedom")
  residual <- function(ii) group_resid(Y[ii,,drop=FALSE],design[ii,,drop=FALSE])
  rr <- lapply(idx,residual)
  corr <- lapply(rr,cor)
  delta <- edge_vec(corr$ASD-corr$Control)
  if(any(!is.finite(delta))) stop("Undefined correlation in original sample: ",label)
  strata <- split(seq_len(nrow(m)),m$group)
  bootmat <- matrix(NA_real_,length(delta),Bboot)
  set.seed(seed)
  nvalid <- extreme <- integer(length(delta))
  global <- valid_global <- 0L
  for(b in seq_len(Btest)) {
    ii <- unlist(lapply(strata,function(v) v[sample.int(length(v),length(v),replace=TRUE)]),
                 use.names=FALSE)
    cc <- lapply(split(ii,m$group[ii]),function(j) suppressWarnings(cor(residual(j))))
    dd <- edge_vec(cc$ASD-cc$Control)
    if(b<=Bboot) bootmat[,b] <- dd
    centered <- dd-delta
    ok <- is.finite(centered)
    nvalid <- nvalid+ok
    extreme[ok] <- extreme[ok]+(abs(centered[ok])>=abs(delta[ok]))
    if(all(ok)) {
      valid_global <- valid_global+1L
      global <- global+(mean(centered^2)>=mean(delta^2))
    }
    if(b%%2000L==0L) message(label,": ",b," / ",Btest," bootstrap draws")
  }
  ci <- t(apply(bootmat,1,function(v){
    v <- v[is.finite(v)]
    if(length(v)<0.9*Bboot) return(c(NA_real_,NA_real_))
    quantile(v,c(.025,.975),names=FALSE)
  }))
  p <- ifelse(nvalid>=0.9*Btest,(extreme+1)/(nvalid+1),NA_real_)
  edges <- data.frame(gene1=present[edge_idx[,1]],gene2=present[edge_idx[,2]],
    rho_control=edge_vec(corr$Control),rho_ASD=edge_vec(corr$ASD),delta,
    low=ci[,1],high=ci[,2],valid_boot=rowSums(is.finite(bootmat)),valid_test_bootstrap=nvalid,
    P=p,FDR=p.adjust(p,"BH",n=length(p)))
  list(edges=edges,global=data.frame(model=label,mean_squared_delta=mean(delta^2),
    valid_test_bootstrap=valid_global,P=if(valid_global>=0.9*Btest) (global+1)/(valid_global+1) else NA_real_,
    tested=nrow(edges),FDR_hits=sum(edges$FDR<.05,na.rm=TRUE)))
}
message("Running centered network bootstrap tests and pointwise intervals.")
net <- network(covars,"Primary")
# Descriptive unadjusted estimates on exactly the same samples as D/E.
raw_control <- edge_vec(cor(Y[m$group=="Control",,drop=FALSE],method="spearman"))
raw_asd <- edge_vec(cor(Y[m$group=="ASD",,drop=FALSE],method="spearman"))
net$edges$raw_rho_control <- raw_control
net$edges$raw_rho_ASD <- raw_asd
net$edges$raw_delta <- raw_asd-raw_control
tabs <- list(Samples=m,Group_counts=as.data.frame(table(m$group)),
             Panel_coverage=coverage,
             Focus_genes=df,Panel_DE=dr,Network_pairs=net$edges,Global_test=net$global)
if(nzchar(fraction_file)){
  terms <- c(covars,"neutrophils","monocytes")
  cell <- fit_de(model.matrix(reformulate(c(terms,"group")),m))
  csv(cell,"Cell_adjusted_genome_wide_DE")
  scores <- rbind(scores,fit_score(m,terms,"score","Cell sensitivity"))
  net_cell <- network(terms,"With estimated cell fractions")
  tabs$Cell_network_pairs <- net_cell$edges
  tabs$Global_test <- rbind(tabs$Global_test,net_cell$global)
}
tabs$Score_models <- scores
# Fixed legacy Figure 5E list, verified against the original 630-pair workbook.
historical <- read.csv(text="Gene1,Gene2,Delta,Original_FDR
NFE2L2,G6PD,-0.618038551018647,0.0198878146211217
PRDX3,PGD,-0.564938773261022,0.101797675790535
NFE2L2,PGD,-0.461398151992366,0.161522845578628
GSR,PGLS,-0.511706613641464,0.150336085737298
KEAP1,TKT,0.465570654703112,0.209726798846469
SRXN1,TXN,-0.484171156899205,0.0731673204457972
PRDX5,PRDX3,-0.553160569407709,0.101914084140247
GPX1,PRDX3,-0.49034398096183,0.169797630950905
GSS,PRDX3,-0.469782997834036,0.194020444353266
HMOX1,PRDX3,-0.478017442341618,0.194020444353266
GSS,PRDX4,-0.455399080341009,0.209726798846469
NFE2L2,GPX3,-0.481737877066618,0.194020444353266
GLRX2,GPX4,-0.469851353833047,0.197400682062102
GLRX2,GSS,-0.600112891846644,0.0731673204457972
GLRX2,KEAP1,-0.516082315853483,0.150336085737298
SRXN1,NFE2L2,-0.540553753007596,0.0731673204457972")
key <- function(a,b) paste(pmin(a,b),pmax(a,b),sep=" / ")
edges <- net$edges
edges$pair <- key(edges$gene1,edges$gene2)
historical$pair <- key(historical$Gene1,historical$Gene2)
sel <- cbind(historical,edges[match(historical$pair,edges$pair),
                 setdiff(names(edges),"pair"),drop=FALSE])
sel$estimable <- !is.na(sel$delta)
if(nrow(sel)!=16L || anyDuplicated(historical$pair) || any(abs(historical$Delta)<0.45))
  stop("Historical Figure 5E list failed validation.")
edges$absolute_strength_change <- abs(edges$rho_ASD)-abs(edges$rho_control)
edges$sign_reversal <- edges$rho_ASD*edges$rho_control < 0
tabs$Network_pairs <- edges
tabs$Historical_pairs <- sel
tabs$Design <- data.frame(sample=m$sample,model.matrix(form,m),check.names=FALSE)

# Descriptive sensitivities use the primary correlation estimand.
# Re-rank and refit after every omission or subsample.
message("Running sample-influence, diagnosis-balanced subsampling and matched-panel checks.")
primary_design <- model.matrix(rhs(covars),m)
delta_for <- function(values, rows){
  correlations <- lapply(split(rows,m$group[rows]),function(i){
    suppressWarnings(cor(group_resid(values[i,,drop=FALSE],primary_design[i,,drop=FALSE])))
  })
  edge_vec(correlations$ASD-correlations$Control)
}
all_rows <- seq_len(nrow(m))
leave_one <- vapply(all_rows,function(i) delta_for(Y,all_rows[-i]),numeric(nrow(edges)))
set.seed(seed+1L)
strata_rows <- list(all_rows)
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
  subtitle=sprintf("ASD - control (%s): %.3f [%.3f, %.3f]\nNominal P = %.3g; %d genes",
    cov_label,s$estimate,s$low,s$high,s$P,length(present)),
  y=expression("Mean "*log[2]*" expression"))
C <- ggplot(dr,aes(logFC,reorder(gene,logFC)))+
  geom_vline(xintercept=0,linetype=2,colour="grey65")+
  geom_segment(aes(x=CI.L,xend=CI.R,yend=reorder(gene,logFC)))+
  geom_point(aes(colour=adj.P.Val<.05),show.legend=FALSE)+
  scale_colour_manual(values=c("TRUE"="#2166ac","FALSE"="#555555"),name="Genome-wide FDR < 0.05")+
  theme(axis.text.y=element_text(size=8),legend.position="bottom")+
  labs(title="Redox gene expression estimates",subtitle=if (!any(dr$adj.P.Val<.05)) {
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
  labs(title=if(length(covars)) "Rank-based partial correlation differences" else "Spearman correlation differences",
    subtitle=sprintf("Global bootstrap P = %.3g; %d/%d pairs at BH FDR < 0.05",net$global$P,net$global$FDR_hits,nrow(edges)),x=NULL,y=NULL)
sel$plot_pair <- paste0(sel$pair,ifelse(!is.na(sel$FDR)&sel$FDR<.05," *",""))
E <- ggplot(sel,aes(delta,reorder(plot_pair,delta,na.rm=TRUE)))+
  geom_vline(xintercept=0,linetype=2,colour="grey65")+
  geom_segment(aes(x=low,xend=high,yend=reorder(plot_pair,delta,na.rm=TRUE)),na.rm=TRUE)+geom_point(na.rm=TRUE)+
  labs(title="Historically selected GSE42133 gene pairs",
       subtitle=sprintf("%d/%d historical pairs estimable; original display cutoff |delta rho| >= 0.45\nPointwise bootstrap CIs; * BH FDR < 0.05 across all eligible pairs",sum(sel$estimable),nrow(sel)),
       y=NULL,x="ASD minus control: correlation difference (95% CI)")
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
save_plot(fig,file.path(out,"Figure5_A-E"),15,22)
for(i in names(plots)) save_plot(plots[[i]],file.path(single,paste0("Figure5",i)),
                                if(i=="E") 11 else if(i=="D") 9 else 8,if(i %in% c("C","D","E")) 9 else 5)

# Historical pair comparison with discovery results, when a verified S9 is available.
pair_id <- key("G6PD","NFE2L2")
current <- edges[edges$pair==pair_id,,drop=FALSE]
compare <- data.frame(dataset="GSE42133",model=paste("LD-prefix sensitivity:",cov_label),
  rho_control=if(nrow(current)) current$rho_control else NA_real_,
  rho_ASD=if(nrow(current)) current$rho_ASD else NA_real_,
  delta_rho=if(nrow(current)) current$delta else NA_real_,
  lower_95=if(nrow(current)) current$low else NA_real_,
  upper_95=if(nrow(current)) current$high else NA_real_,
  FDR_BH=if(nrow(current)) current$FDR else NA_real_)
legacy <- historical[historical$pair==pair_id,,drop=FALSE]
if(nrow(legacy)!=1L) stop("Missing historical G6PD–NFE2L2.")
compare <- rbind(compare,data.frame(dataset="GSE42133",model="Historical all-pair analysis",
  rho_control=0.620937147907004,rho_ASD=0.00289859688835755,delta_rho=legacy$Delta,
  lower_95=NA_real_,upper_95=NA_real_,FDR_BH=legacy$Original_FDR))
s9 <- Sys.getenv("GSE18123_S9_WORKBOOK")
if(!nzchar(s9)) {
  options <- c(file.path(revision,"Supplementary Tables",
             "Supplementary_table_S9_GSE18123_Cell_Composition_Correlation_Sensitivity.xlsx"),
               file.path(revision,"Supplementary Figure S3","GSE18123_Cell_Composition_Correlation_Sensitivity.xlsx"))
  s9 <- options[file.exists(options)][1L]
}
if(!is.na(s9) && nzchar(s9)) {
  z <- openxlsx::read.xlsx(s9,sheet="All_edge_results",check.names=FALSE)
  needed <- c("platform","model","gene1","gene2","rho_control","rho_ASD","delta_rho","lower_95","upper_95","FDR_BH")
  if(!all(needed %in% names(z))) stop("S9 does not contain the verified discovery edge fields.")
  z <- z[key(z$gene1,z$gene2)==pair_id,needed,drop=FALSE]
  if(nrow(z)!=4L || anyDuplicated(z[c("platform","model")]) ||
     !setequal(z$platform,c("GPL570","GPL6244"))) stop("Expected four G6PD–NFE2L2 rows from S9.")
  compare <- rbind(compare,data.frame(dataset=paste("GSE18123",z$platform),
    model=z$model,z[,c("rho_control","rho_ASD","delta_rho","lower_95","upper_95","FDR_BH")]))
} else message("No discovery S9 workbook found. Figure 5 runs; cross-cohort pair rows are omitted.")
tabs$G6PD_NFE2L2 <- compare
tabs$Run <- data.frame(script_version,source_GEO="GSE42133",array="GPL10558",
  source_file=basename(src),source_md5=unname(tools::md5sum(src)),
  scale="Deposited log2 quantile-normalized signal",ASD=sum(m$group=="ASD"),
  controls=sum(m$group=="Control"),qc_excluded=0L,LD_prefix_sensitivity_excluded=147L-nrow(m),
  study_published_post_QC=142L,verified_age_batch_csv=nzchar(cov_file),
  sex="Male only; invariant",primary_covariates=cov_label,cell_adjusted_sensitivity=nzchar(fraction_file),
  panel_genes=length(present),genome_wide_tests=nrow(X),seed=seed,bootstrap_for_P=Btest,
  bootstrap_for_CI=Bboot,S9_available=!is.na(s9)&&nzchar(s9))
inputs <- c(src,qc_file,cov_file,fraction_file,if(!is.na(s9)) s9)
inputs <- inputs[nzchar(inputs)]
tabs$Inputs <- data.frame(file=basename(inputs),md5=unname(tools::md5sum(inputs)))
tabs$Notes <- data.frame(note=c(
 "GSE42133 contains deposited leukocyte expression profiles, not unfractionated whole-blood expression. Control is the study-defined group.",
 "For this sensitivity analysis, keep the lowest numeric GSM accession per title-derived LD prefix (85 ASD, 54 controls). LD prefixes are not verified participant IDs; this is not the publication's 142-profile post-QC set.",
 "Treat age/batch as unavailable for model adjustment unless a verified sample-linked covariate file is supplied. Sex is omitted because it is invariant.",
 "The same primary group coefficient supplies panel A and panel C. P values are BH-adjusted across all tested genes.",
 "The score is the mean of the covered genes' log2-scale expression. The alternate score averages gene-wise z scores calculated within the retained cohort.",
 "The network uses ordinary Spearman correlations for the diagnosis-only model, or Pearson correlations of gene ranks after covariate residualization within each group.",
 "Approximate centered bootstrap: resample whole profiles within each diagnosis, re-rank and re-fit per draw. Edge P values compare absolute centered errors with observed absolute differences. The global test uses mean squared differences across all eligible pairs.",
 "Pairwise BH correction uses all eligible pairs. Pointwise percentile bootstrap intervals are not multiplicity-adjusted. Panel E was selected and re-estimated in this same cohort.",
 "The 0.45 cutoff is the historical display rule, not a significance threshold. It should not be used to compare this cohort with GSE6575.",
 "Subsampling balances diagnosis counts. Matched reference panels are an empirical comparison, not evidence of redox specificity.",
 "Discovery rows in the historical-pair table compare effect estimates; the analysis of the historical pair is exploratory and does not by itself establish replication.",
 "Estimated fractions are included only when independently derived and supplied for GSE42133. Their estimation error is not propagated."))
tabs$Session <- data.frame(details=capture.output(sessionInfo()))
book <- file.path(out,"Figure5_GSE42133_results.xlsx")
openxlsx::write.xlsx(tabs,book,overwrite=TRUE)
writeLines(c(
 sprintf("Figure 5 sensitivity analysis. One leukocyte profile per LD title prefix (%d ASD, %d study-defined controls).",sum(m$group=="ASD"),sum(m$group=="Control")),
 "A. Observed expression of G6PD, GPX1, and HMOX1; annotations report model-estimated log2 fold changes, pointwise 95% CIs, and genome-wide BH-adjusted P values.",
 "B. Observed unweighted redox scores with the modeled difference, 95% CI, and nominal P value.",
 "C. Estimates and pointwise 95% CIs for the covered redox genes; BH correction uses all tested genes.",
 "D. Differences in within-group Spearman correlations (ASD minus control). The global test uses a centered bootstrap; BH correction for edges uses all eligible pairs.",
 "E. Revised estimates and exploratory pointwise 95% bootstrap CIs for the 16 historically selected pairs (original absolute difference >= 0.45). Same-cohort selection does not establish replication.",
 "All profiles were from males. The model used diagnosis alone; verified sample-linked age and batch were unavailable for the primary analysis. Leukocyte composition was not adjusted for. LD-prefix selection is a sensitivity check, not verified participant deduplication."
),file.path(out,"Figure5_legend.txt"))
check <- openxlsx::read.xlsx(book,sheet="Historical_pairs")
if(nrow(check)!=16L || !setequal(check$pair,historical$pair) ||
   !all(c("Global_test","Network_pairs","G6PD_NFE2L2","Edge_stability","Matched_panels") %in%
        openxlsx::getSheetNames(book))) stop("Staged output workbook failed validation.")
generated <- list.files(out,full.names=FALSE,recursive=TRUE)
if(!all(c("Figure5_A-E.png","Figure5_A-E.pdf","Figure5_A-E.tiff",
          "Figure5_GSE42133_results.xlsx") %in% generated)) stop("Incomplete outputs.")
csv(data.frame(file=generated,md5=unname(tools::md5sum(file.path(out,generated)))),"Figure5_Run_manifest")
generated <- c(generated,"Figure5_Run_manifest.csv")
# Publish completed files together, keeping a temporary backup for rollback.
backup <- tempfile(".figure5_backup_", tmpdir=final_out)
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
  stop("Figure 5 publication failed. Close open output files and run again.")
}
unlink(backup, recursive=TRUE)
message("Figure 5 complete: ", normalizePath(final_out))
}
run_figure5()
