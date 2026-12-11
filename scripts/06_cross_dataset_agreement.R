# 06 cross dataset agreement
source("scripts/paths.R")

run_figure6 <- function() {
  packages <- c("openxlsx", "ggplot2", "patchwork")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages(library(ggplot2))
  root <- Sys.getenv("ASD_REVISION_DIR",
      unset = output_root)
  if (!dir.exists(root)) stop("Set ASD_REVISION_DIR to your Revision folder.")
  out <- file.path(root, "Revised Figure 6")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  panel_dir <- file.path(out, "Individual panels")
  dir.create(panel_dir, showWarnings = FALSE)
  alpha <- 0.05
  thresholds <- c(0.45, 0.65)
  B <- 9999L
  seed <- 421360L
  set.seed(seed)

  s8 <- file.path(root, "Revised_Figure4", "Figure4_GSE6575_results.xlsx")
  s9 <- file.path(root, "Supplementary Figure S3", "GSE18123_Cell_Composition_Correlation_Sensitivity.xlsx")
  s10 <- file.path(root, "Revised_Figure5", "Figure5_GSE42133_results.xlsx")
  sensitivity <- file.path(dirname(s10), "LD_Prefix_Sensitivity", basename(s10))
  paths <- c(s8, s9, s10, sensitivity)
  if (!all(file.exists(paths))) stop("Missing analysis workbooks: ", paste(paths[!file.exists(paths)], collapse=", "))
  rd <- function(path, sheet) openxlsx::read.xlsx(path, sheet = sheet, check.names = FALSE)
  get <- function(x, fields, label) {
    if (!all(fields %in% names(x))) stop("Missing columns in ", label, ": ",
       paste(setdiff(fields, names(x)), collapse = ", "))
    x[, fields, drop = FALSE]
  }
  pairkey <- function(x, y) paste(pmin(x, y), pmax(x, y), sep = " / ")
  norm <- function(d, disc = FALSE) {
    fields <- c("gene1", "gene2", "rho_control", "rho_ASD",
      if (disc) c("delta_rho","lower_95","upper_95","P_bootstrap","FDR_BH")
      else c("delta","low","high","P","FDR"))
    z <- get(d, fields, "all-pair results")
    names(z) <- c("gene1","gene2","rho_control","rho_ASD","delta","low","high","P","q")
    z$pair <- pairkey(z$gene1,z$gene2)
    if (nrow(z) != 630L || anyNA(z) || anyDuplicated(z$pair) ||
        any(z$gene1 == z$gene2) || any(abs(z$delta-(z$rho_ASD-z$rho_control))>1e-8) ||
        any(abs(z$q-p.adjust(z$P,"BH"))>1e-8))
      stop("Expected a complete and coherent 630-pair result with BH across all pairs.")
    z[order(z$pair), , drop = FALSE]
  }

  disc <- rd(s9,"All_edge_results")
  dg <- rd(s9,"Global_tests")
  ds_keep <- function(x, p, m) x[x$platform == p & x$model == m, , drop = FALSE]
  dat <- list(
    GPL570 = norm(ds_keep(disc, "GPL570","Primary covariates"), TRUE),
    GPL6244 = norm(ds_keep(disc, "GPL6244","Primary covariates"), TRUE),
    GSE6575 = norm(rd(s8,"Network_pairs")),
    GSE42133 = norm(rd(s10,"Network_pairs")),
    GSE42133_LD = norm(rd(sensitivity,"Network_pairs")))
  datasets <- names(dat)[1:4]
  genes <- sort(unique(c(dat[[1]]$gene1, dat[[1]]$gene2)))
  possible <- combn(genes, 2)
  expected <- sort(pairkey(possible[1,], possible[2,]))
  stopifnot(length(genes)==36L, all(vapply(dat, function(z) identical(z$pair, expected), logical(1))))

  n_by_group <- function(x) {
    if ("include" %in% names(x)) x <- x[as.logical(x$include),,drop=FALSE]
    if (!all(x$group %in% c("ASD","Control"))) stop("Unexpected diagnosis label.")
    c(ASD=sum(x$group=="ASD"), Control=sum(x$group=="Control"))
  }
  global <- function(id,g,n,test,covariates,disc=FALSE) {
    stopifnot(nrow(g)==1L)
    hits <- if(disc) g$edges_FDR_below_05 else g$FDR_hits
    tested <- if(disc) g$edges_with_P else g$tested
    stopifnot(tested==630L, hits==sum(dat[[id]]$q<alpha))
    data.frame(dataset=id, ASD=unname(n[1]), Control=unname(n[2]),
               test=test, covariates=covariates, mean_squared_delta=g$mean_squared_delta,
               P=if(disc) g$P_bootstrap else g$P, tested=tested, FDR_hits=hits)
  }
  dg1 <- ds_keep(dg,"GPL570","Primary covariates")
  dg2 <- ds_keep(dg,"GPL6244","Primary covariates")
  gl <- rbind(
    global("GPL570",dg1,c(dg1$n_ASD,dg1$n_control),"Centered bootstrap","Age",TRUE),
    global("GPL6244",dg2,c(dg2$n_ASD,dg2$n_control),"Centered bootstrap","Age and sex",TRUE),
    global("GSE6575", rd(s8,"Global_test"), n_by_group(rd(s8,"Samples")),
           "Sex-stratified permutation","Sex"),
    global("GSE42133", rd(s10,"Global_test"), n_by_group(rd(s10,"Samples")),
           "Centered bootstrap","None"),
    global("GSE42133_LD", rd(sensitivity,"Global_test"), n_by_group(rd(sensitivity,"Samples")),
           "Centered bootstrap","None"))
  if (!all(gl$ASD==c(66,104,35,91,85)) || !all(gl$Control==c(33,82,12,56,54)))
    stop("Cohort counts do not match the verified runs; inspect source workbooks.")

  comparisons <- function(ids) combn(ids,2,simplify=FALSE)
  primary <- comparisons(datasets)
  ld <- lapply(datasets[1:3], function(x) c(x,"GSE42133_LD"))
  sensitivity <- c(ld, list(c("GSE42133","GSE42133_LD")))
  label <- function(id) ifelse(id=="GSE42133_LD","GSE42133 (LD)",id)
  comparison <- function(ids) paste(label(ids), collapse=" vs ")
  concordance <- function(ids) {
    a <- dat[[ids[1]]]; b <- dat[[ids[2]]]
    agree <- sum(a$delta*b$delta>0)
    both <- a$q<alpha & b$q<alpha
    data.frame(a=ids[1], b=ids[2], comparison=comparison(ids), pairs=nrow(a),
      pearson=cor(a$delta,b$delta), spearman=cor(a$delta,b$delta,method="spearman"),
      same_direction=agree, same_direction_pct=100*agree/nrow(a),
      zero_in_either=sum(a$delta==0 | b$delta==0),
      FDR_shared=sum(both), FDR_shared_same_direction=sum(both & a$delta*b$delta>0))
  }
  con <- do.call(rbind,lapply(primary,concordance))
  con_ld <- do.call(rbind,lapply(sensitivity,concordance))

  discovery <- dat$GPL6244
  chosen <- discovery$pair[discovery$q<alpha]
  if (length(chosen)!=5L) stop("Expected five GPL6244 primary-model hits. Check S9.")
  take <- function(id, keys) {
    x <- dat[[id]][match(keys,dat[[id]]$pair),,drop=FALSE]
    stopifnot(!anyNA(x$pair))
    cbind(data.frame(dataset=id), x)
  }
  targeted <- function(id) {
    z <- take(id,chosen)
    z$same_direction <- z$delta*discovery$delta[match(z$pair,discovery$pair)]>0
    z$validation_Holm_P <- if (id %in% c("GSE6575","GSE42133","GSE42133_LD"))
      p.adjust(z$P,"holm") else rep(NA_real_,nrow(z))
    z$validation_supported <- ifelse(is.na(z$validation_Holm_P),NA,
        z$same_direction & z$validation_Holm_P<alpha)
    z
  }
  targets <- do.call(rbind,lapply(names(dat),targeted))
  g6 <- do.call(rbind,lapply(names(dat),take,keys=pairkey("G6PD","NFE2L2")))
  joined <- data.frame(pair=expected, gene1=sub(" / .*","",expected),
                       gene2=sub(".* / ","",expected))
  for (id in names(dat)) for (col in c("rho_control","rho_ASD","delta","low","high","P","q"))
    joined[[paste(id,col,sep="_")]] <- dat[[id]][[col]]

  # Label permutations preserve the second graph's topology, density, degree
  # sequence and signed edge pattern. They test label alignment under an
  # exchangeable-label reference, not patient-level replication.
  network <- function(z,t) {
    sel <- which(abs(z$delta)>=t)
    A <- matrix(0L,length(genes),length(genes),dimnames=list(genes,genes))
    x <- match(z$gene1[sel],genes); y <- match(z$gene2[sel],genes)
    A[cbind(x,y)] <- sign(z$delta[sel])
    A[cbind(y,x)] <- sign(z$delta[sel])
    degree <- rowSums(A!=0L)
    # Include all ties at the fifth-highest positive degree.
    active <- sort(degree[degree>0],decreasing=TRUE)
    hubs <- if(length(active)) degree>=active[min(5L,length(active))] & degree>0 else degree>0
    list(A=A, degree=degree, hubs=hubs, n=length(sel))
  }
  lower <- lower.tri(matrix(FALSE,36,36))
  compare_networks <- function(ids,t,run_null) {
    run_null <- run_null && !setequal(ids,c("GSE42133","GSE42133_LD"))
    a <- network(dat[[ids[1]]],t); b <- network(dat[[ids[2]]],t)
    av <- a$A[lower]; bv <- b$A[lower]
    common <- sum(av!=0 & bv!=0); signed <- sum(av*bv>0)
    union <- a$n + b$n - common
    hubs <- sum(a$hubs & b$hubs)
    h_union <- sum(a$hubs | b$hubs)
    ok_edge <- run_null && a$n>0 && b$n>0
    ok_hub <- run_null && any(a$hubs) && any(b$hubs)
    draws <- if(ok_edge || ok_hub) {
      replicate(B,{
        i <- sample.int(length(genes))
        perm <- b$A[i,i][lower]
        c(shared=sum(av!=0 & perm!=0), signed=sum(av*perm>0),
          hubs=sum(a$hubs & b$hubs[i]))
      })
    } else NULL
    p <- function(i, value, ok) if(ok) (1+sum(draws[i,]>=value))/(B+1) else NA_real_
    data.frame(a=ids[1],b=ids[2],comparison=comparison(ids),threshold=t,
      edges_a=a$n,edges_b=b$n,shared=common,same_direction_shared=signed,
      union=union,jaccard=if(union) common/union else NA_real_,
      hubs_a=sum(a$hubs),hubs_b=sum(b$hubs),shared_hubs=hubs,
      hub_jaccard=if(h_union) hubs/h_union else NA_real_,
      shared_P=p(1,common,ok_edge),signed_P=p(2,signed,ok_edge),hub_P=p(3,hubs,ok_hub),
      permutations=if(is.null(draws)) 0L else B)
  }
  threshold_grid <- function(pairs, run_null=TRUE) do.call(rbind,lapply(thresholds,function(t)
    do.call(rbind,lapply(pairs,compare_networks,t=t,run_null=run_null))))
  overlap <- threshold_grid(primary)
  overlap_ld <- threshold_grid(sensitivity)
  hub_table <- do.call(rbind,lapply(thresholds,function(t) do.call(rbind,lapply(names(dat),function(id) {
    g <- network(dat[[id]],t)
    data.frame(dataset=id, threshold=t, gene=genes, degree=unname(g$degree),
               top_degree=unname(g$hubs))
  }))))

  style <- theme_bw(base_size=11) + theme(
    panel.grid.minor=element_blank(), plot.title=element_text(face="bold",size=13),
    plot.subtitle=element_text(size=9,lineheight=1.15), plot.caption=element_text(hjust=0))
  navy <- "#365E73"; ink <- "#171717"

  a <- gl[match(datasets,gl$dataset),]
  a_text <- cbind(data.frame(dataset=a$dataset),data.frame(
    profiles=sprintf("%d / %d",a$ASD,a$Control), method=a$test,
    P=formatC(a$P,digits=4,format="f"), pairs=sprintf("%d / %d",a$FDR_hits,a$tested)))
  a_cols <- c(profiles="ASD / Control",method="Global test",P="Global P",pairs="BH FDR < 0.05")
  a_long <- do.call(rbind,lapply(names(a_cols),function(nm)
    data.frame(dataset=a_text$dataset, column=nm, value=a_text[[nm]])))
  a_long$x <- c(profiles=1,method=2.45,P=3.85,pairs=5.0)[a_long$column]
  A <- ggplot(a_long,aes(x,factor(dataset,levels=rev(datasets)),label=value)) +
    geom_text(size=3.05,colour=ink) +
    scale_x_continuous(position="top",breaks=c(1,2.45,3.85,5), labels=unname(a_cols),
       limits=c(0.52,5.48), expand=c(0,0)) +
    labs(title="Within-cohort correlation tests",x=NULL,y=NULL) + style +
    theme(axis.ticks=element_blank(),panel.grid.major.x=element_blank(),
          axis.text.x=element_text(face="bold",size=9))

  b <- con
  b$estimate <- sprintf("%.3f\n%.1f%%",b$pearson,b$same_direction_pct)
  b$aa <- factor(b$a,levels=datasets)
  b$bb <- factor(b$b,levels=rev(datasets))
  Bp <- ggplot(b,aes(aa,bb,fill=pearson)) + geom_tile(colour="white") +
    geom_text(aes(label=estimate),size=3.0,colour=ink) +
    scale_fill_gradient2(low="#c5726a",mid="#f6f6f6",high="#6498b3",limits=c(-1,1),guide="none") +
    scale_x_discrete(drop=FALSE) + scale_y_discrete(drop=FALSE) +
    labs(title="Agreement across the same 630 gene pairs",
      subtitle="Pearson r for signed correlation differences; same-direction percentage below.",
      x=NULL,y=NULL) + style + theme(panel.grid=element_blank(),axis.ticks=element_blank())

  d <- targets[targets$dataset %in% datasets,]
  d$dataset <- factor(d$dataset,levels=rev(datasets))
  d$FDR_flag <- factor(ifelse(d$q<alpha,"Yes","No"),levels=c("No","Yes"))
  C <- ggplot(d,aes(delta,dataset)) +
    geom_vline(xintercept=0,linetype="dashed",colour="grey55") +
    geom_segment(aes(x=low,xend=high,yend=dataset),linewidth=0.45,colour=navy) +
    geom_point(aes(shape=FDR_flag),size=2.1,colour=navy) +
    scale_shape_manual(values=c("No"=1,"Yes"=16),name="Cohort-wide BH FDR < 0.05") +
    facet_wrap(~pair,nrow=2) +
    labs(title = "GPL6244 discovery pairs across cohorts", x = "Difference in within-group correlations, Δρ (pointwise 95% CI)", y = NULL) +
    style + theme(legend.position="bottom",strip.text=element_text(size=8))

  e <- overlap
  e$comparison <- factor(e$comparison,levels=rev(con$comparison))
  e$cut <- paste0("|Delta rho| >= ",format(e$threshold,nsmall=2))
  e$annotation <- ifelse(e$union==0,"No edges",
                        paste0(e$same_direction_shared," / ",e$union))
  D <- ggplot(e,aes(cut,comparison)) + geom_tile(fill="#EDF2F5",colour="white") +
    geom_text(aes(label=annotation),size=3.3,colour=ink) +
    labs(title="Overlap at common effect-size cutoffs",
         subtitle="Shared edges with the same direction / all edges selected in either cohort.",
         x=NULL,y=NULL) + style + theme(panel.grid=element_blank(),axis.ticks=element_blank())

  # The manuscript panel tags are applied only to the combined figure.
  combined <- patchwork::wrap_plots(list(A,Bp,C,D), ncol=2, heights=c(0.80,1.20)) +
    patchwork::plot_annotation(tag_levels="A")
  save_plot <- function(p,stem,w,h) {
    ggsave(paste0(stem,".pdf"),p,width=w,height=h,bg="white")
    ggsave(paste0(stem,".png"),p,width=w,height=h,dpi=600,bg="white")
    ggsave(paste0(stem,".tiff"),p,width=w,height=h,dpi=600,bg="white",compression="lzw")
  }

  notes <- c(
    "Delta = ASD minus control within-group correlation. Discovery and GSE6575 estimates adjust for the covariates recorded in Global_tests; GSE42133 estimates are unadjusted Spearman correlations.",
    "All 630 unordered pairs are matched by gene symbol; Pearson, Spearman and directional summaries are descriptive because gene pairs share genes. Zero differences in either analysis are not counted as directional agreement.",
    "Discovery is defined by the five BH FDR < 0.05 pairs in the GPL6244 primary model; cell-fraction-adjusted discoveries are not used to select pairs.",
    "Validation P values are the original two-sided edge P values corrected by Holm across the five fixed discovery pairs within each validation run. Support requires Holm P < 0.05 and the same sign. GPL570 is shown as a discovery-platform comparison, not a validation test.",
    "The GSE42133 LD sensitivity rerun retains one profile per title prefix and is not independent of the 147-profile run. Direct full vs LD label-permutation results are suppressed; agreement/overlap are descriptive.",
    "Threshold networks use |delta| >= 0.45 and 0.65 in every cohort; selected edges are exploratory, not declared significant by magnitude.",
    "Unweighted degree counts incident selected edges. Candidate hubs include up to five highest positive degrees plus all ties at the boundary. Empty graphs have no hubs; hub overlap from sparse or tied graphs is not biological evidence.",
    "One-sided overlap references permute the gene labels of the second graph uniformly, preserving its topology, density, degree sequence and sign pattern. These descriptive, exploratory permutation P values are not adjusted across thresholds or overlap summaries.",
    "No pooled meta-analysis or module-preservation test was performed: covariate models and specimen types differ and no independently defined module was tested. The harmonized pair list does not establish comparable estimands or independent participant sets.")
  inputs <- paths
  tabs <- list(Global_tests=gl, Agreement=con, Agreement_LD=con_ld, Matched_630_pairs=joined,
               GPL6244_discovery_pairs=targets, G6PD_NFE2L2=g6,
               Threshold_overlap=overlap, Threshold_overlap_LD=overlap_ld, Node_degrees=hub_table,
               Parameters=data.frame(seed=seed, permutations=B, alpha=alpha,
                                     thresholds=paste(thresholds,collapse=", ")),
               Inputs=data.frame(file=basename(inputs),md5=unname(tools::md5sum(inputs))),
               Notes=data.frame(note=notes), Session=data.frame(line=capture.output(sessionInfo())))
  wb <- openxlsx::createWorkbook()
  header <- openxlsx::createStyle(fgFill="#243D56",fontColour="#FFFFFF",textDecoration="bold")
  for(nm in names(tabs)) {
    openxlsx::addWorksheet(wb,nm)
    openxlsx::writeData(wb,nm,tabs[[nm]],headerStyle=header,withFilter=nrow(tabs[[nm]])>1L,
                        keepNA=FALSE)
    openxlsx::freezePane(wb,nm,firstRow=TRUE)
    if(nm=="Notes") openxlsx::setColWidths(wb,nm,1,widths=110)
    else openxlsx::setColWidths(wb,nm,seq_len(ncol(tabs[[nm]])),widths="auto")
  }
  s11 <- file.path(out,"Supplementary_Table_S11_Cross_Cohort_Agreement.xlsx")
  openxlsx::saveWorkbook(wb,s11,overwrite=TRUE)
  stopifnot(nrow(rd(s11,"Matched_630_pairs"))==630L,nrow(rd(s11,"Agreement"))==6L)
  save_plot(combined,file.path(out,"Figure6_A-D"),14,10)
  plist <- list(A_Within_cohort_tests=A,B_Pair_agreement=Bp,
                C_GPL6244_discovery_pairs=C,D_Threshold_overlap=D)
  for(nm in names(plist)) save_plot(plist[[nm]],file.path(panel_dir,nm),
                                   if(startsWith(nm,"C")) 8 else 7,
                                   if(startsWith(nm,"C")) 5.4 else 4.3)
  writeLines(notes,file.path(out,"Figure6_Analysis_Notes.txt"))
  print(con,row.names=FALSE)
  print(targets[!is.na(targets$validation_Holm_P),
                c("dataset","pair","delta","same_direction","validation_Holm_P","validation_supported")],
        row.names=FALSE)
  message("Figure 6 and Supplementary Table S11 saved to: ",normalizePath(out))
}
run_figure6()
