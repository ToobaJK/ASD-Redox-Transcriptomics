# S1B pathway sensitivity
source("scripts/paths.R")

targets <- c(GOBP_RNA_SPLICING="RNA splicing",KEGG_MEDICUS_REFERENCE_TRANSLATION_INITIATION="Translation initiation",
    HALLMARK_OXIDATIVE_PHOSPHORYLATION="Oxidative phosphorylation",
    HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY="Reactive oxygen species",
    HALLMARK_INTERFERON_GAMMA_RESPONSE="Interferon-gamma response",
    HALLMARK_COMPLEMENT="Complement",HALLMARK_TNFA_SIGNALING_VIA_NFKB="TNF-alpha signaling via NF-kappa B",
    GOBP_GLUTATHIONE_METABOLIC_PROCESS="Glutathione metabolic process")

draw_panel <- function(focus, out) {
  x <- focus[focus$universe=="Full",]
  pd <- rbind(data.frame(x[,c("platform","pathway")],model="Primary",NES=x$NES_primary,FDR=x$FDR_primary),
              data.frame(x[,c("platform","pathway")],model="Cell-adjusted",NES=x$NES_cell_adjusted,FDR=x$FDR_cell_adjusted))
  pd$term <- factor(unname(targets[pd$pathway]),levels=rev(unname(targets)))
  pd$model <- factor(pd$model,levels=c("Primary","Cell-adjusted"))
  pd$significance <- factor(ifelse(!is.finite(pd$FDR),"FDR not estimable",ifelse(pd$FDR<.05,"FDR < 0.05","FDR >= 0.05")),
    levels=c("FDR < 0.05","FDR >= 0.05","FDR not estimable"))
  pd$term_y <- as.integer(pd$term)+ifelse(pd$model=="Primary",.14,-.14)
  p <- ggplot2::ggplot(pd,ggplot2::aes(NES,term_y,colour=model,shape=significance))+
   ggplot2::geom_vline(xintercept=0,linetype="dashed",colour="#888888")+
   ggplot2::geom_point(size=2.7,na.rm=TRUE)+
   ggplot2::scale_y_continuous(breaks=seq_along(targets),labels=rev(unname(targets)))+
   ggplot2::facet_wrap(~platform,nrow=1)+
   ggplot2::scale_colour_manual(values=c(Primary="#171717","Cell-adjusted"="#497E8D"))+
   ggplot2::scale_shape_manual(
     labels=function(keys) as.expression(lapply(keys, function(key) switch(key,
       "FDR < 0.05" = quote(plain(FDR) < 0.05),
       "FDR >= 0.05" = quote(plain(FDR) >= 0.05),
       key))),
     values=c("FDR < 0.05"=16,"FDR >= 0.05"=1,"FDR not estimable"=4))+
   ggplot2::labs(title="Pathway enrichment sensitivity to estimated cell composition",
     subtitle="Selected Figure 2 and redox-related gene sets; full ranked lists",
     x="Normalized enrichment score (NES)",y=NULL,colour=NULL,shape=NULL)+
   ggplot2::theme_bw(base_size=11)+ggplot2::theme(legend.position="bottom",
     plot.title=ggplot2::element_text(face="bold"))
  for(ext in c("pdf","png","tiff")) {
   args <- list(filename=file.path(out,paste0("Figure2_Cell_Composition_GSEA.",ext)),
                plot=p,width=10,height=6,dpi=600,bg="white")
   if(ext=="tiff") args$compression <- "lzw"
   do.call(ggplot2::ggsave,args)
  }
}

# Run after the Figure 1 sensitivity add-on. Uses the original Figure 2 cache.
# No primary figures or workbooks are written.
main <- function(replot_existing = TRUE) {
  revision <- output_root
  if (!interactive()) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args)) revision <- args[1]
  }
  if (!dir.exists(revision)) stop("Set revision to the existing CSBJ/Revision folder.")
  original <- file.path(revision, "Revised Figure 2")
  out <- file.path(revision,"Cell Composition Sensitivity","Figure 2")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  workbook <- file.path(out, "Figure2_Cell_Composition_GSEA.xlsx")
  if (replot_existing && file.exists(workbook)) {
    focus <- openxlsx::read.xlsx(workbook, sheet = "Focus_pathways")
    draw_panel(focus, out)
    message("Panel S1B updated in ", out)
    return(invisible(NULL))
  }
  pkgs <- c("fgsea","BiocParallel","openxlsx","readxl","ggplot2")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install missing packages using the commands at the top: ",
                            paste(missing, collapse = ", "))
  gpls <- c("GPL570","GPL6244")
  collections <- c("GO_BP","Hallmark","KEGG_Medicus")
  titles <- c(GO_BP = "GO Biological Process", Hallmark = "Hallmark", KEGG_Medicus = "KEGG MEDICUS")
  csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")
  inputs <- file.path(revision,"Cell Composition Sensitivity","Figure 1")
  sources <- file.path(inputs,paste0(gpls,"_DE_Cell_Adjusted.csv"))
  pri <- file.path(revision,"Revised Figure 1","Figure1_revised_fit",paste0("GSE18123_",gpls,"_DE_results.csv"))
  if (!all(file.exists(sources))) stop("First run the Figure 1 sensitivity add-on. Missing: ",
                                      paste(sources[!file.exists(sources)], collapse = ", "))
  tables <- lapply(sources, utils::read.csv, check.names = FALSE, stringsAsFactors = FALSE)
  names(tables) <- gpls
  ranks <- lapply(gpls, function(g) {
    x <- tables[[g]]
    required <- c("dataset","gene_symbol","entrez_id","t","logFC")
    if (!all(required %in% names(x))) stop(g, ": missing required gene-level columns.")
    id <- trimws(as.character(x$entrez_id))
    expected <- c(GPL570 = 20823L,GPL6244 = 18865L)
    if (nrow(x) != expected[[g]] || anyNA(x[required]) ||
        !all(x$dataset == paste0("GSE18123_",g)) || anyDuplicated(id) ||
        any(!grepl("^[0-9]+$",id)) || anyDuplicated(x$gene_symbol) ||
        any(!nzchar(trimws(x$gene_symbol))) || !all(is.finite(x$t)) || !all(is.finite(x$logFC)))
      stop(g, ": input does not match the complete corrected Figure 1 gene-level analysis.")
    d <- data.frame(entrez_id=id, symbol=x$gene_symbol, moderated_t=x$t, logFC=x$logFC)
    d[order(-d$moderated_t, d$entrez_id, method="radix"), ]
  })
  names(ranks) <- gpls
  # Read the exact locked Figure 2 cache, with no network download.
  cache <- file.path(original,"Figure2_MSigDB_membership.rds")
  book <- file.path(original,"Supplementary_Table_S6_Enrichment.xlsx")
  if(!file.exists(cache)) stop("Missing original Figure 2 membership cache: ",cache)
  if(!file.exists(book)) stop("Missing original S6 workbook: ",book)
  if(!all(file.exists(pri))) stop("Missing the original Figure 1 DE CSVs.")
  sheet <- function(n) as.data.frame(readxl::read_excel(book,sheet=n))
  oldcov <- sheet("Coverage")
  oldinput <- sheet("Inputs")
  cache_hash <- unname(tools::md5sum(cache))
  if(!all(c("platform","md5","gene_set_cache_md5") %in% names(oldinput)) ||
     !identical(sort(as.character(oldinput$platform)),sort(gpls)) ||
     anyNA(oldinput[,c("md5","gene_set_cache_md5")]) ||
     !all(as.character(oldinput$gene_set_cache_md5)==cache_hash) ||
     !all(as.character(oldinput$md5[match(gpls,oldinput$platform)])==unname(tools::md5sum(pri))))
    stop("Original S6 provenance does not match the primary DE files and membership cache.")
  sets <- readRDS(cache)
  for(i in seq_along(gpls)) {
    g <- gpls[i]
    d <- read.csv(pri[i],check.names=FALSE,stringsAsFactors=FALSE)
    ids <- trimws(as.character(d$entrez_id))
    if(anyDuplicated(ids) || !setequal(ids,ranks[[g]]$entrez_id))
      stop(g,": adjusted and primary Entrez universes differ.")
  }
  if (!identical(names(sets),collections)) stop("Unexpected membership cache at ",cache)
  version <- unique(unlist(lapply(sets, function(x) unique(as.character(x$db_version)))))
  if (!identical(unname(version),"2026.1.Hs")) stop("Expected the original MSigDB 2026.1.Hs release.")
  shared_ids <- intersect(ranks$GPL570$entrez_id, ranks$GPL6244$entrez_id)
  if (length(shared_ids) != 17186L) stop("Expected 17,186 shared Entrez IDs; check the Figure 1 inputs.")
  universes <- c("Full", "Shared")
  seeds <- 181230L + seq_len(length(universes) * length(gpls) * length(collections))
  all_results <- list(); coverage <- list(); plots <- list()
  for (universe in universes) for (g in gpls) for (lib in collections) {
    key <- paste(universe,g,lib,sep="_")
    message("Running ",key," ...")
    d <- ranks[[g]]
    if (universe == "Shared") d <- d[d$entrez_id %in% shared_ids, , drop=FALSE]
    scores <- stats::setNames(d$moderated_t, d$entrez_id)
    symbols <- stats::setNames(as.character(d$symbol),d$entrez_id)
    db <- sets[[lib]]
    paths <- lapply(split(db$ncbi_gene,db$gs_id),unique)
    matched <- lapply(paths, intersect, y=names(scores))
    sizes <- lengths(matched)
    eligible <- names(matched)[sizes>=10 & sizes<=500]
    if (!length(eligible)) stop(key, ": no gene sets passed the size filters; inspect mapping.")
    seed <- seeds[length(all_results)+1L]
    set.seed(seed)
    ans <- as.data.frame(fgsea::fgseaMultilevel(pathways=matched[eligible],stats=scores,
          minSize=10,maxSize=500,gseaParam=1,scoreType="std",sampleSize=101,
          nPermSimple=10000,eps=0,BPPARAM=BiocParallel::SerialParam(RNGseed=seed)))
    if (!setequal(ans$pathway, eligible)) stop(key, ": unexpected pathway IDs returned.")
    meta <- db[match(ans$pathway, db$gs_id),]
    # Adjust within each platform and collection using the full eligible family.
    q <- stats::p.adjust(ans$pval,method="BH",n=length(eligible))
    join_symbols <- function(ids) paste(unname(symbols[ids]), collapse=";")
    tab <- data.frame(universe=universe, platform=g, collection=lib, msigdb_id=ans$pathway,
      pathway=meta$gs_name, source_id=meta$gs_exact_source, ES=ans$ES,NES=ans$NES,
      P=ans$pval,FDR=q,log2err=ans$log2err, matched_size=ans$size,
      leading_edge_n=lengths(ans$leadingEdge),
      leading_edge_genes=vapply(ans$leadingEdge,join_symbols,character(1)),
      overlapping_genes=vapply(matched[ans$pathway],join_symbols,character(1)),
      stringsAsFactors=FALSE,row.names=NULL)
    all_results[[key]] <- tab[order(tab$FDR,-abs(tab$NES),tab$msigdb_id,na.last=TRUE),]
    coverage[[key]] <- data.frame(universe=universe, platform=g, collection=lib, MSigDB_version=version,
      ranked_genes=nrow(d), tied_stat_entries=sum(duplicated(d$moderated_t)),
      ranked_genes_in_collection=length(intersect(names(scores),unique(db$ncbi_gene))),
      source_sets=length(paths),below_min=sum(sizes<10),above_max=sum(sizes>500),
      tested_sets=length(eligible),finite_P=sum(is.finite(tab$P)),
      significant=sum(tab$FDR<.05,na.rm=TRUE),seed=seed)
  }
  audit <- do.call(rbind,coverage)
  stats_table <- do.call(rbind, lapply(all_results, function(tab)
    tab[, c("universe","platform","collection","msigdb_id","pathway","NES","P","FDR","matched_size")]))
  keys <- c("universe","platform","collection","msigdb_id","pathway")
  oldtabs <- lapply(names(all_results), function(nm) {
    d <- sheet(nm)
    d[,c(keys,"NES","P","FDR","matched_size")]
  })
  before <- do.call(rbind,oldtabs)
  pair <- merge(before,stats_table,by=keys,all=TRUE,suffixes=c("_primary","_cell_adjusted"))
  if(nrow(pair)!=nrow(before) || nrow(pair)!=nrow(stats_table) ||
     anyNA(pair[,c("matched_size_primary","matched_size_cell_adjusted")]) ||
     any(pair$matched_size_primary!=pair$matched_size_cell_adjusted))
    stop("Tested pathways or matched sizes differ from the primary analysis.")
  z <- merge(oldcov,audit,by=c("universe","platform","collection"),all=TRUE,suffixes=c("_primary","_cell_adjusted"))
  if(nrow(z)!=12L || anyNA(z[,c("tested_sets_primary","tested_sets_cell_adjusted","seed_primary","seed_cell_adjusted")]) ||
     any(z$tested_sets_primary!=z$tested_sets_cell_adjusted | z$seed_primary!=z$seed_cell_adjusted))
    stop("Coverage or seeds do not match archived S6.")
  pair$delta_NES <- pair$NES_cell_adjusted-pair$NES_primary
  pair$same_NES_direction <- pair$NES_primary*pair$NES_cell_adjusted>0
  pair$FDR_status <- with(pair, ifelse(!is.finite(FDR_primary) | !is.finite(FDR_cell_adjusted),"Not estimable",
    ifelse(FDR_primary<.05 & FDR_cell_adjusted<.05,"Both",
      ifelse(FDR_primary<.05,"Primary only",ifelse(FDR_cell_adjusted<.05,"Cell-adjusted only","Neither")))))
  crosskeys <- setdiff(keys,"platform")
  cross <- merge(pair[pair$platform=="GPL570",setdiff(names(pair),"platform")],
                 pair[pair$platform=="GPL6244",setdiff(names(pair),"platform")],
                 by=crosskeys,all=TRUE,suffixes=c("_GPL570","_GPL6244"))
  for(mult in c("primary","cell_adjusted")) {
    q1 <- cross[[paste0("FDR_",mult,"_GPL570")]]
    q2 <- cross[[paste0("FDR_",mult,"_GPL6244")]]
    n1 <- cross[[paste0("NES_",mult,"_GPL570")]]
    n2 <- cross[[paste0("NES_",mult,"_GPL6244")]]
    cross[[paste0("concordant_",mult)]] <- ifelse(is.finite(q1)&is.finite(q2)&is.finite(n1)&is.finite(n2),
        q1<.05 & q2<.05 & n1*n2>0,NA)
  }
  counts <- do.call(rbind,lapply(split(cross,interaction(cross$universe,cross$collection,drop=TRUE)),function(x)
    data.frame(universe=x$universe[1],collection=x$collection[1],
      concordant_primary=sum(x$concordant_primary,na.rm=TRUE),
      concordant_cell_adjusted=sum(x$concordant_cell_adjusted,na.rm=TRUE),
      concordant_in_both_models=sum(x$concordant_primary & x$concordant_cell_adjusted,na.rm=TRUE))))
  focus <- pair[pair$pathway %in% names(targets),]
  if(!setequal(focus$pathway,names(targets))) stop("A prespecified pathway name does not match archived S6.")
  inputs_out <- data.frame(platform=gpls,primary_file=basename(pri),primary_md5=unname(tools::md5sum(pri)),
    adjusted_file=basename(sources),adjusted_md5=unname(tools::md5sum(sources)),
    primary_S6_md5=unname(tools::md5sum(book)),cache_md5=cache_hash,
    fgsea_version=as.character(utils::packageVersion("fgsea")))
  notes <- data.frame(notes=c("Secondary enrichment only; Figures 1 and 2 and the original S6 workbook were not changed.",
     "Cell-adjusted ranks: signed limma moderated t, retaining the original age/sex terms and adding estimated neutrophil and monocyte fractions.",
     "Primary memberships, eligible set sizes, model-wide rank universes, random seeds, and fgsea settings were held fixed.",
     "BH calculated separately per platform, collection and universe; missing results are not tested or not estimable, not evidence of no effect.",
     "An FDR threshold crossing or NES shift is not a formal statistical test for a change in enrichment.",
     "Estimates are exploratory and do not by themselves establish pathway activity or cell-intrinsic effects."))
  openxlsx::write.xlsx(c(list(Coverage=audit,Primary_vs_Adjusted=pair,Focus_pathways=focus,Cross_platform=cross,
    Concordance_counts=counts,Inputs=inputs_out,Notes=notes,Session=data.frame(info=capture.output(sessionInfo()))),
    all_results),file.path(out,"Figure2_Cell_Composition_GSEA.xlsx"),overwrite=TRUE)
  draw_panel(focus, out)
  print(counts,row.names=FALSE)
  message("Finished Figure 2 cell-composition sensitivity: ",normalizePath(out))
}
main()
