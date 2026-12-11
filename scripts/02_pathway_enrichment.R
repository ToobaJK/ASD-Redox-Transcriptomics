# 02 pathway enrichment
source("scripts/paths.R")

main <- function() {
  revision <- output_root

  if (!dir.exists(revision)) stop("Set revision to the existing CSBJ/Revision folder.")
  out <- file.path(revision, "Revised Figure 2")
  if (!dir.exists(out) && !dir.create(out)) stop("Cannot create ", out)
  pkgs <- c("fgsea","BiocParallel","msigdbr","openxlsx","ggplot2","patchwork")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install missing packages using the commands at the top: ",
                            paste(missing, collapse = ", "))
  if (!"collection" %in% names(formals(msigdbr::msigdbr)))
    stop("Update msigdbr with install.packages('msigdbr') and restart R.")
  gpls <- c("GPL570","GPL6244")
  collections <- c("GO_BP","Hallmark","KEGG_Medicus")
  titles <- c(GO_BP = "GO Biological Process", Hallmark = "Hallmark", KEGG_Medicus = "KEGG MEDICUS")
  csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")
  inputs <- file.path(revision, "Revised Figure 1", "Figure1_revised_fit")
  sources <- file.path(inputs, paste0("GSE18123_", gpls, "_DE_results.csv"))
  if (!all(file.exists(sources))) stop("Missing Figure 1 input: ",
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
  # Retain the exact human MSigDB memberships for offline reruns of this analysis.
  cache <- file.path(out, "Figure2_MSigDB_membership.rds")
  if (file.exists(cache)) {
    sets <- readRDS(cache)
  } else {
    get_sets <- function(collection, subcollection = NULL) {
      db <- msigdbr::msigdbr(db_species="HS", species="Homo sapiens",
                              collection=collection, subcollection=subcollection)
      fields <- c("gs_id","gs_name","gs_exact_source","ncbi_gene","db_version")
      if (!all(fields %in% names(db)) || !nrow(db)) stop("Missing human gene sets: ", collection, " ",subcollection)
      db <- unique(as.data.frame(db[, fields]))
      db$ncbi_gene <- as.character(db$ncbi_gene)
      db[!is.na(db$ncbi_gene) & nzchar(db$ncbi_gene), , drop=FALSE]
    }
    sets <- list(GO_BP=get_sets("C5","GO:BP"), Hallmark=get_sets("H"),
                 KEGG_Medicus=get_sets("C2","CP:KEGG_MEDICUS"))
    tmp <- tempfile(tmpdir=out); saveRDS(sets,tmp)
    if (!file.rename(tmp,cache)) stop("Could not save gene set snapshot.")
  }
  if (!identical(names(sets),collections)) stop("Unexpected membership cache at ",cache)
  version <- unique(unlist(lapply(sets, function(x) unique(as.character(x$db_version)))))
  if (!identical(unname(as.character(version)), "2026.1.Hs")) stop("Use the manuscript MSigDB release 2026.1.Hs or its archived membership cache.")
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
  # Outer joins preserve pathways eligible in only one platform or universe.
  paired <- function(by_field, levels) {
    a <- stats_table[stats_table[[by_field]] == levels[1], ]
    b <- stats_table[stats_table[[by_field]] == levels[2], ]
    keys <- setdiff(c("platform","universe","collection","msigdb_id","pathway"), by_field)
    a[[by_field]] <- NULL
    b[[by_field]] <- NULL
    ans <- merge(a,b,by=keys,all=TRUE,suffixes=paste0("_",levels))
    q1 <- ans[[paste0("FDR_",levels[1])]]
    q2 <- ans[[paste0("FDR_",levels[2])]]
    n1 <- ans[[paste0("NES_",levels[1])]]
    n2 <- ans[[paste0("NES_",levels[2])]]
    ans$both_significant <- ifelse(is.finite(q1) & is.finite(q2), q1<0.05 & q2<0.05, NA)
    ans$same_direction <- ifelse(is.finite(n1) & is.finite(n2), n1*n2>0, NA)
    ans$concordant_significant <- ans$both_significant & ans$same_direction
    ans
  }
  compare <- paired("platform", gpls)
  sensitivity <- paired("universe", universes)
  draw <- function(tab, letter) {
    g <- tab$platform[1]; lib <- tab$collection[1]
    finite <- is.finite(tab$FDR) & is.finite(tab$NES)
    keep <- head(which(finite & tab$FDR<.05),6)
    title <- paste0(letter,"   ",g,"  |  ",titles[[lib]])
    if (!length(keep)) {
      msg <- if (!any(finite)) "No estimable pathway results" else "No gene sets met BH-adjusted P < 0.05"
      return(ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,label=msg,size=3.6)+
        ggplot2::labs(title=title)+ggplot2::theme_void()+ggplot2::theme(plot.title=ggplot2::element_text(size=12,face="bold")))
    }
    x <- tab[keep,];x <- x[order(x$NES),]
    labels <- gsub("_"," ",sub("^(GOBP_|HALLMARK_|KEGG_MEDICUS_)","",x$pathway))
    labels <- vapply(labels,function(v) paste(strwrap(tolower(v),width=36),collapse="\n"),character(1))
    x$id <- factor(x$msigdb_id,levels=x$msigdb_id)
    ggplot2::ggplot(x,ggplot2::aes(NES,id))+
      ggplot2::geom_vline(xintercept=0,colour="grey65")+
      ggplot2::geom_point(ggplot2::aes(size=leading_edge_n,colour=-log10(pmax(FDR,1e-300))))+
      ggplot2::scale_y_discrete(labels=stats::setNames(labels,x$msigdb_id))+
      ggplot2::expand_limits(x=0)+ggplot2::scale_colour_gradient(low="#367a89",high="#902454")+
      ggplot2::scale_size_continuous(range=c(2.5,6))+
      ggplot2::labs(title=title,x="Normalized enrichment score",y=NULL,size="Leading-edge genes",colour="-log10(FDR)")+
      ggplot2::theme_bw(base_size=9)+ggplot2::theme(plot.title=ggplot2::element_text(size=12,face="bold"),
        legend.position="bottom",legend.text=ggplot2::element_text(size=7))
  }
  primary <- all_results[startsWith(names(all_results), "Full_")]
  stopifnot(length(primary)==6L, length(all_results)==12L)
  for (i in seq_along(primary)) plots[[i]] <- draw(primary[[i]],LETTERS[i])
  fig <- patchwork::wrap_plots(plots,ncol=3,byrow=TRUE)
  # Stage files before replacing completed results.
  stage <- tempfile("Figure2_work_",tmpdir=out)
  if (!dir.create(stage)) stop("Cannot stage results.")
  for (ext in c("pdf","png","tiff")) {
    file <- file.path(stage,paste0("Figure2_A-F.",ext))
    ggplot2::ggsave(file,fig,width=22,height=13,units="in",dpi=300,bg="white")
  }
  source_files <- data.frame(platform=gpls,input=normalizePath(sources),md5=unname(tools::md5sum(sources)),
                            gene_set_cache_md5=unname(tools::md5sum(cache)))
  sheets <- c(list(Coverage=audit, Cross_platform=compare, Full_vs_shared=sensitivity, Inputs=source_files),all_results)
  openxlsx::write.xlsx(sheets,file.path(stage,"Supplementary_Table_S6_Enrichment.xlsx"),
                       asTable=FALSE,overwrite=TRUE,keepNA=FALSE)
  csv(data.frame(entrez_id=shared_ids),file.path(stage,"Shared_rank_universe.csv"))
  for (g in gpls) csv(ranks[[g]],file.path(stage,paste0(g,"_genome_wide_ranks.csv")))
  saveRDS(fig,file.path(stage,"Figure2_source_plot.rds"))
  capture.output(utils::sessionInfo(),file=file.path(stage,"sessionInfo.txt"))
  writeLines(c(
    "Figure 2. Preranked gene set enrichment in GSE18123 blood samples.",
    "A, GPL570 GO Biological Process. B, GPL570 Hallmark. C, GPL570 KEGG MEDICUS.",
    "D, GPL6244 GO Biological Process. E, GPL6244 Hallmark. F, GPL6244 KEGG MEDICUS.",
    "All tested genes were ranked by the signed moderated t statistic for ASD minus control. Positive NES indicates enrichment toward higher expression in ASD; negative NES indicates enrichment toward lower expression.",
    "Each panel shows up to six gene sets with the lowest BH-adjusted P < 0.05. Ties are resolved by absolute NES, then set ID. Point size indicates leading-edge gene count and color indicates -log10(BH-adjusted P). Scales are panel-specific. Complete results are in Supplementary Table S6."
  ),file.path(stage,"Figure2_legend.txt"))
  writeLines(c(paste("Human MSigDB release",version,"via msigdbr; C5 GO:BP, H, C2 CP:KEGG_MEDICUS."),
    "Figure 1 primary models: GPL570 age and diagnosis; GPL6244 age, sex and diagnosis. The enrichment universe is the full ranked Entrez ID list from each model, with no gene-level FDR or fold-change filter.",
    "Sensitivity analysis repeated the complete enrichment separately for each platform after restricting both ranked lists to the same 17,186 Entrez IDs. The original moderated t statistics were retained and gene-set eligibility, enrichment scores and BH correction were recomputed. Only full-universe results are plotted.",
    "Ranked by decreasing limma moderated t (ASD minus control); ties ordered by Entrez ID. Duplicate IDs rejected. Sets retained at 10-500 unique genes after intersection.",
    "fgseaMultilevel: standard two-sided ranking score, weight 1, sampleSize 101, nPermSimple 10000, eps 0, serial backend. Seed per run recorded in Coverage.",
    "BH correction separately within each platform, collection and universe, using all eligible sets. Missing P or NES values are unestimated. Cross_platform is a full join; empty cells indicate unavailable results. Concordance requires FDR < 0.05 in both and the same NES sign.",
    "KEGG source: KEGG MEDICUS membership as distributed by human MSigDB. Overlapping genes and leading-edge genes are reported by symbol in S6."
  ),file.path(stage,"Figure2_methods.txt"))
  outputs <- list.files(stage,full.names=TRUE)
  if (!all(file.copy(outputs,out,overwrite=TRUE))) stop("Close open output files and rerun. Staged results: ",stage)
  unlink(stage,recursive=TRUE)
  print(audit,row.names=FALSE)
  message("Figure 2 outputs: ",normalizePath(out))
}
main()



out <- file.path(output_root, "Revised Figure 2")
book <- file.path(out, "Supplementary_Table_S6_Enrichment.xlsx")
stopifnot(file.exists(book))
if (utils::packageVersion("ggplot2") < "3.5.0") {
  stop("Update ggplot2 with install.packages('ggplot2') for per-guide positioning.")
}
labels <- c(
  "GOBP_RNA_SPLICING" = "RNA splicing",
  "GOBP_MRNA_PROCESSING" = "mRNA processing",
  "GOBP_REGULATION_OF_INNATE_IMMUNE_RESPONSE" = "Regulation of innate immune response",
  "GOBP_RNA_SPLICING_VIA_TRANSESTERIFICATION_REACTIONS" = "RNA splicing via transesterification",
  "GOBP_POSITIVE_REGULATION_OF_RESPONSE_TO_BIOTIC_STIMULUS" = "Positive regulation of response to biotic stimulus",
  "GOBP_ACTIVATION_OF_INNATE_IMMUNE_RESPONSE" = "Activation of innate immune response",
  "GOBP_MACROAUTOPHAGY" = "Macroautophagy",
  "GOBP_CANONICAL_NF_KAPPAB_SIGNAL_TRANSDUCTION" = "Canonical NF-κB signal transduction",
  "GOBP_NUCLEAR_TRANSPORT" = "Nuclear transport",
  "GOBP_REGULATION_OF_MRNA_METABOLIC_PROCESS" = "Regulation of mRNA metabolic process",
  "HALLMARK_PROTEIN_SECRETION" = "Protein secretion",
  "HALLMARK_MYC_TARGETS_V1" = "MYC targets V1",
  "HALLMARK_ANDROGEN_RESPONSE" = "Androgen response",
  "HALLMARK_APOPTOSIS" = "Apoptosis",
  "HALLMARK_MITOTIC_SPINDLE" = "Mitotic spindle",
  "HALLMARK_COMPLEMENT" = "Complement",
  "HALLMARK_MTORC1_SIGNALING" = "mTORC1 signaling",
  "HALLMARK_ALLOGRAFT_REJECTION" = "Allograft rejection",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION" = "Oxidative phosphorylation",
  "HALLMARK_IL2_STAT5_SIGNALING" = "IL-2–STAT5 signaling",
  "KEGG_MEDICUS_PATHOGEN_SHIGELLA_IPGD_TO_ARNO_ARF_ACTB_G_SIGNALING_PATHWAY" = "Shigella IpgD–ARNO–ARF–actin signaling",
  "KEGG_MEDICUS_REFERENCE_TRANSLATION_INITIATION" = "Translation initiation",
  "KEGG_MEDICUS_PATHOGEN_SALMONELLA_SOPB_TO_ARNO_ARF_ACTB_G_SIGNALING_PATHWAY" = "Salmonella SopB–ARNO–ARF–actin signaling",
  "KEGG_MEDICUS_REFERENCE_FLT3LG_FLT3_RAS_ERK_SIGNALING_PATHWAY" = "FLT3LG–FLT3–RAS–ERK signaling",
  "KEGG_MEDICUS_VARIANT_MUTATION_ACTIVATED_KIT_TO_RAS_ERK_SIGNALING_PATHWAY" = "Activated KIT–RAS–ERK signaling",
  "KEGG_MEDICUS_REFERENCE_IGF_IGF1R_RAS_ERK_SIGNALING_PATHWAY" = "IGF–IGF1R–RAS–ERK signaling",
  "KEGG_MEDICUS_REFERENCE_TGFA_EGFR_RAS_ERK_SIGNALING_PATHWAY" = "TGFA–EGFR–RAS–ERK signaling",
  "KEGG_MEDICUS_VARIANT_DUPLICATION_OR_MUTATION_ACTIVATED_FLT3_TO_RAS_ERK_SIGNALING_PATHWAY" = "FLT3 duplication or activating mutation and RAS–ERK signaling",
  "KEGG_MEDICUS_VARIANT_IGF2_OVEREXPRESSION_TO_RAS_ERK_SIGNALING_PATHWAY" = "IGF2 overexpression and RAS–ERK signaling",
  "KEGG_MEDICUS_REFERENCE_E2_ER_RAS_ERK_SIGNALING_PATHWAY" = "E2–ER–RAS–ERK signaling",
  "GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS" = "Ribonucleoprotein complex biogenesis",
  "GOBP_RIBOSOME_BIOGENESIS" = "Ribosome biogenesis",
  "GOBP_PROTEIN_RNA_COMPLEX_ORGANIZATION" = "Protein–RNA complex organization",
  "GOBP_RRNA_PROCESSING" = "rRNA processing",
  "GOBP_RRNA_METABOLIC_PROCESS" = "rRNA metabolic process",
  "GOBP_SENSORY_PERCEPTION_OF_CHEMICAL_STIMULUS" = "Sensory perception of chemical stimulus",
  "GOBP_DETECTION_OF_STIMULUS_INVOLVED_IN_SENSORY_PERCEPTION" = "Stimulus detection in sensory perception",
  "HALLMARK_E2F_TARGETS" = "E2F targets",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE" = "Unfolded protein response",
  "HALLMARK_FATTY_ACID_METABOLISM" = "Fatty acid metabolism",
  "HALLMARK_KRAS_SIGNALING_DN" = "KRAS signaling DN gene set",
  "HALLMARK_DNA_REPAIR" = "DNA repair",
  "KEGG_MEDICUS_REFERENCE_MITOCHONDRIAL_COMPLEX_UCP1_IN_THERMOGENESIS" = "Mitochondrial complex UCP1 in thermogenesis",
  "KEGG_MEDICUS_VARIANT_MUTATION_INACTIVATED_VCP_TO_26S_PROTEASOME_MEDIATED_PROTEIN_DEGRADATION" = "VCP inactivation and proteasomal degradation",
  "KEGG_MEDICUS_VARIANT_MUTATION_CAUSED_ABERRANT_SOD1_TO_26S_PROTEASOME_MEDIATED_PROTEIN_DEGRADATION" = "Aberrant SOD1 and proteasomal degradation",
  "KEGG_MEDICUS_VARIANT_MUTATION_CAUSED_ABERRANT_TDP43_TO_ELECTRON_TRANSFER_IN_COMPLEX_I" = "Aberrant TDP-43 and complex I electron transfer",
  "KEGG_MEDICUS_VARIANT_MUTATION_INACTIVATED_UBQLN2_TO_26S_PROTEASOME_MEDIATED_PROTEIN_DEGRADATION" = "UBQLN2 inactivation and proteasomal degradation",
  "KEGG_MEDICUS_REFERENCE_ELECTRON_TRANSFER_IN_COMPLEX_I" = "Complex I electron transfer",
  "KEGG_MEDICUS_VARIANT_MUTATION_INACTIVATED_PINK1_TO_ELECTRON_TRANSFER_IN_COMPLEX_I" = "PINK1 inactivation and complex I electron transfer",
  "KEGG_MEDICUS_VARIANT_MUTATION_CAUSED_ABERRANT_ABETA_TO_26S_PROTEASOME_MEDIATED_PROTEIN_DEGRADATION" = "Aberrant amyloid-β and 26S proteasomal degradation",
  "KEGG_MEDICUS_REFERENCE_26S_PROTEASOME_MEDIATED_PROTEIN_DEGRADATION" = "26S proteasome-mediated protein degradation"
)
collections <- c(GO_BP="GO Biological Process", Hallmark="Hallmark", KEGG_Medicus="KEGG MEDICUS")
coverage <- openxlsx::read.xlsx(book, sheet="Coverage")
panels <- list()
for (g in c("GPL570","GPL6244")) for (lib in names(collections)) {
  d <- openxlsx::read.xlsx(book, sheet=paste("Full",g,lib,sep="_"), check.names=FALSE)
  d <- d[is.finite(d$FDR) & is.finite(d$NES) & d$FDR < 0.05, , drop=FALSE]
  n_significant <- nrow(d)
  coverage_row <- subset(coverage, universe == "Full" & platform == g & collection == lib)
  stopifnot(nrow(coverage_row) == 1L, coverage_row$significant == n_significant)
  subtitle <- sprintf("Top %d shown  |  %s of %s sets at FDR < 0.05",
                      min(10L, n_significant), format(n_significant, big.mark=","),
                      format(coverage_row$tested_sets, big.mark=","))
  d <- head(d[order(d$FDR,-abs(d$NES),d$msigdb_id), ,drop=FALSE],10)
  title <- paste(g, "|", collections[[lib]])
  if (!nrow(d)) {
    p <- ggplot2::ggplot() + ggplot2::annotate("text",x=0,y=0,label="No sets at FDR < 0.05") + ggplot2::theme_void()
  } else {
    short <- unname(labels[d$pathway])
    short[is.na(short)] <- gsub("_"," ",d$pathway[is.na(short)],fixed=TRUE)
    wrapped <- vapply(short,function(x) paste(strwrap(x,width=31),collapse="\n"),character(1))
    d$id <- factor(d$msigdb_id,levels=d$msigdb_id[order(d$NES)])
    p <- ggplot2::ggplot(d,ggplot2::aes(NES,id)) +
      ggplot2::geom_point(ggplot2::aes(size=leading_edge_n, colour=-log10(pmax(FDR,1e-300)))) +
      ggplot2::scale_y_discrete(labels=stats::setNames(wrapped,d$msigdb_id)) +
      ggplot2::expand_limits(x=0) +
      ggplot2::scale_colour_gradient(low="#367a89", high="#902454") +
      ggplot2::scale_size_continuous(range=c(2.5,6)) +
      ggplot2::labs(x="Normalized enrichment score",y=NULL,size="Leading-edge genes",colour=expression(-log[10](FDR))) +
      ggplot2::guides(
        colour = ggplot2::guide_colourbar(
          position = "right", direction = "vertical",
          theme = ggplot2::theme(
            legend.key.height = grid::unit(52, "mm"),
            legend.key.width = grid::unit(3, "mm"),
            legend.title.position = "right",
            legend.title = ggplot2::element_text(angle = 90, hjust = 0.5)
          )
        ),
        size = ggplot2::guide_legend(position = "bottom", nrow = 1)
      ) +
      ggplot2::theme_bw(base_size=12) +
      ggplot2::theme(axis.text.y=ggplot2::element_text(size=12,colour="black"),
                     legend.position="bottom",legend.box="vertical",legend.title=ggplot2::element_text(size=10))
  }
  panels[[length(panels)+1]] <- p + ggplot2::labs(title=title, subtitle=subtitle) +
    ggplot2::theme(plot.title=ggplot2::element_text(size=14,face="bold"))
}
combined_panels <- lapply(seq_along(panels), function(i) {
  p <- panels[[i]]
  p + ggplot2::labs(title = paste(LETTERS[i], " ", p$labels$title))
})
fig <- patchwork::wrap_plots(combined_panels, ncol = 2, byrow = TRUE, guides = "keep")
for (ext in c("pdf","png","tiff")) {
  ggplot2::ggsave(file.path(out,paste0("Figure2_A-F.",ext)),plot=fig,width=18,height=24,
                  units="in",dpi=300,bg="white",device=switch(ext,pdf=grDevices::cairo_pdf,ext))
}
panel_dir <- file.path(out,"Individual panels")
dir.create(panel_dir,showWarnings=FALSE)
for (i in seq_along(panels)) {
  prefix <- paste0("Figure2", LETTERS[i], "_", rep(c("GPL570","GPL6244"),each=3)[i],
                   "_", rep(names(collections),2)[i])
  for (ext in c("pdf","png","tiff")) {
    extra <- switch(ext, tiff=list(compression="lzw"),pdf=list(device=grDevices::cairo_pdf),list())
    do.call(ggplot2::ggsave,c(list(filename=file.path(panel_dir,paste0(prefix,".",ext)),
                                   plot=panels[[i]],width=9,height=7.6,units="in",dpi=300,bg="white"),extra))
  }
}
saveRDS(fig,file.path(out,"Figure2_source_plot.rds"))
message("Updated Figure 2 in ",out)
