# 01b differential expression
source("scripts/paths.R")

base_dir <- geo_root
stage <- "fit"
# Optional output override.
output_folder <- ""
# The original deposited measurements are PLIER signal intensities.
# Use "log2" ONLY for a documented, already log2-transformed input.
input_scale <- c(GPL570 = "linear_plier", GPL6244 = "linear_plier")
# Leave empty for the primary run. Optional named GSM IDs, values = reasons.
# Example syntax (do not use an ID unless you have documented a QC failure):
# exclusions <- c("GSM123456" = "independent technical QC failure")
exclusions <- setNames(character(0), character(0))
# Published counts are a cross-check, not labels. Only turn this on if
# discrepancies have been checked against source metadata and documented.
allow_reviewed_count_mismatch <- FALSE
count_mismatch_reason <- ""
fdr_cutoff <- 0.05
lfc_cutoff <- 1
min_probe_key_fraction <- 0.80

redox_genes <- c(
  "G6PD","PGD","PGLS","TKT","TALDO1","TXN","TXNRD1","TXNRD2",
  "PRDX1","PRDX2","PRDX3","PRDX4","PRDX5","PRDX6","GPX1","GPX2",
  "GPX3","GPX4","SOD1","SOD2","SOD3","CAT","GSR","GSS","GCLC","GCLM",
  "HMOX1","NQO1","KEAP1","NFE2L2","NOX1","NOX4","CYBB","GLRX","GLRX2","SRXN1"
)

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 1L) base_dir <- args[1]
  if (length(args) >= 2L) stage <- args[2]
  if (length(args) >= 3L) output_folder <- args[3]
}
stage <- match.arg(stage, c("audit", "fit"))
dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(base_dir)) stop("Set base_dir to an existing data folder.")
if (length(exclusions) && (is.null(names(exclusions)) ||
    anyNA(names(exclusions)) || any(!nzchar(names(exclusions))) ||
    anyDuplicated(names(exclusions)) || anyNA(exclusions) ||
    any(!nzchar(trimws(exclusions))))) stop("Name each exclusion by GSM and supply one reason.")
if (allow_reviewed_count_mismatch && !nzchar(trimws(count_mismatch_reason)))
  stop("Document the verified reason for each source-count discrepancy.")

pkgs <- c("GEOquery","Biobase","limma","AnnotationDbi","hgu133plus2.db",
          "hugene10sttranscriptcluster.db","org.Hs.eg.db","ggplot2","pheatmap")
needed <- if (stage == "audit") setdiff(pkgs, c("limma","ggplot2","pheatmap")) else pkgs
missing_pkg <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg)) stop("Install required packages: ", paste(missing_pkg, collapse = ", "))

if (!nzchar(output_folder)) {
  output_folder <- file.path(output_root, "Revised Figure 1", paste0("Figure1_revised_", stage))
}
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
output_folder <- normalizePath(output_folder, mustWork = TRUE)
# Generate everything before publishing, so a failed fit never overwrites previous results.
out <- tempfile("figure1_work_")
if (!dir.create(out)) stop("Could not prepare working folder.")
message("Updating Figure 1 in: ", output_folder)
geo_cache <- file.path(base_dir, "Figure1_GEO_cache")
dir.create(geo_cache, showWarnings = FALSE)
write.csv0 <- function(x, file) utils::write.csv(x, file, row.names = FALSE, na = "")
norm <- function(x) {
  x <- trimws(tolower(as.character(x)))
  trimws(gsub("[[:space:][:punct:]]+", " ", x))
}
one_structured <- function(pd, key) {
  # GEOquery may expose parsed 'diagnosis:ch1' columns, raw
  # 'characteristics_ch1.*' fields, or both. Never search the whole row.
  key2 <- tolower(key)
  field <- grep(paste0("^", key2, "(:ch1)?$"), tolower(names(pd)))
  char <- grep("^characteristics_ch1([._][0-9]+)?$", tolower(names(pd)))
  values <- lapply(seq_len(nrow(pd)), function(i) {
    a <- unlist(pd[i, field, drop = FALSE], use.names = FALSE)
    b <- as.character(unlist(pd[i, char, drop = FALSE], use.names = FALSE))
    rx <- paste0("^\\s*", key2, "\\s*:\\s*")
    b <- sub(rx, "", b[!is.na(b) & grepl(rx, b, ignore.case = TRUE, perl = TRUE)],
             ignore.case = TRUE, perl = TRUE)
    a <- sub(rx, "", as.character(a), ignore.case = TRUE, perl = TRUE)
    x <- trimws(c(a, b))
    x <- x[!is.na(x) & nzchar(x)]
    x[!duplicated(norm(x))]
  })
  data.frame(value = vapply(values, function(x) {
    if (!length(x)) NA_character_ else paste(x, collapse = " | ")
  }, character(1)), conflict = lengths(values) > 1L, stringsAsFactors = FALSE)
}

# GSE18123 GEO records label this covariate "age at blood drawing (months)".
# Read both GEOquery's parsed columns and raw characteristics. Only fields
# explicitly labelled in months qualify; never guess units or infer from titles.
read_age_months <- function(pd) {
  key <- norm("age at blood drawing (months)")
  field <- which(norm(sub(":ch1[[:space:]]*$", "", names(pd), ignore.case = TRUE)) == key)
  raw_cols <- grep("^characteristics_ch1([._][0-9]+)?$", names(pd), ignore.case = TRUE)
  parse_row <- function(i) {
    parsed <- as.character(unlist(pd[i, field, drop = FALSE], use.names = FALSE))
    raw <- as.character(unlist(pd[i, raw_cols, drop = FALSE], use.names = FALSE))
    keyed_values <- function(vals) {
      vals <- vals[!is.na(vals) & grepl(":", vals, fixed = TRUE)]
      vals <- vals[norm(sub(":.*$", "", vals)) == key]
      sub("^[^:]*:[[:space:]]*", "", vals)
    }
    # Parsed columns normally contain bare values, but accept a repeated key.
    parsed <- c(parsed[!is.na(parsed) & !grepl(":", parsed, fixed = TRUE)],
                keyed_values(parsed))
    vals <- trimws(c(parsed, keyed_values(raw)))
    vals <- unique(vals[!is.na(vals) & nzchar(vals)])
    vals <- vals[!tolower(vals) %in% c("-", "--", "na", "n/a", "n.a.", "not available",
                                      "unknown", "not reported", "missing", "null")]
    source <- if (length(vals)) paste(vals, collapse = " | ") else NA_character_
    number <- grepl("^[0-9]+([.][0-9]+)?([[:space:]]*(months?|mos?))?$", vals,
                    ignore.case = TRUE)
    numeric_vals <- unique(as.numeric(sub("[[:space:]]*(months?|mos?)$", "",
                                         vals[number], ignore.case = TRUE)))
    status <- if (!length(vals)) "missing" else if (length(numeric_vals) > 1L) "conflicting" else
      if (!all(number) || length(numeric_vals) != 1L || !is.finite(numeric_vals[1])) "unparseable" else "ok"
    data.frame(age_source = source,
               age_months = if (status == "ok") numeric_vals[1] else NA_real_,
               age_status = status, stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(seq_len(nrow(pd)), parse_row))
}

# GEOquery 2.82+ defaults to SummarizedExperiment; the Biobase calls
# below require ExpressionSet. Older versions already return it.
get_geo_eset <- function(...) {
  reader <- GEOquery::getGEO
  if ("returnType" %in% names(formals(reader))) {
    reader(..., returnType = "ExpressionSet")
  } else {
    reader(...)
  }
}

read_platform <- function(gpl) {
  n <- paste0("GSE18123-", gpl, "_series_matrix.txt")
  opts <- file.path(base_dir, c(n, paste0(n, ".gz")))
  if (any(file.exists(opts))) {
    path <- opts[file.exists(opts)][1]
    return(list(obj = get_geo_eset(filename = path, getGPL = FALSE),
                source = normalizePath(path), checksum = unname(tools::md5sum(path))))
  }
  if (!exists("geo_list", envir = cache, inherits = FALSE)) {
    cache$geo_list <- get_geo_eset("GSE18123", GSEMatrix = TRUE,
                                      getGPL = FALSE, destdir = geo_cache)
  }
  k <- which(vapply(cache$geo_list, function(x) Biobase::annotation(x) == gpl, logical(1)))
  if (length(k) != 1L) stop("Could not uniquely identify ", gpl, " in the GEO series.")
  downloaded <- file.path(geo_cache, c(n, paste0(n, ".gz")))
  p <- downloaded[file.exists(downloaded)][1]
  list(obj = cache$geo_list[[k]], source = if (is.na(p)) paste("GSE18123", gpl) else p,
       checksum = if (is.na(p)) NA_character_ else unname(tools::md5sum(p)))
}

cache <- new.env(parent = emptyenv())
spec <- list(GPL570 = list(db = "hgu133plus2.db", cases = 66L, controls = 33L),
             GPL6244 = list(db = "hugene10sttranscriptcluster.db", cases = 104L, controls = 82L))

map_genes <- function(features, db_name, file_prefix) {
  db <- getExportedValue(db_name, db_name)
  in_key <- features %in% AnnotationDbi::keys(db, keytype = "PROBEID")
  map <- data.frame(feature_id = features, platform_key = in_key,
                    entrez_id = NA_character_, gene_symbol = NA_character_,
                    status = ifelse(in_key, "no_Entrez", "not_platform_key"))
  if (any(in_key)) {
    hits <- suppressMessages(AnnotationDbi::select(db, keys = unique(features[in_key]),
                                                  keytype = "PROBEID", columns = "ENTREZID"))
    hits <- unique(hits[!is.na(hits$ENTREZID) & nzchar(hits$ENTREZID), , drop = FALSE])
    ambiguous <- unique(hits$PROBEID[duplicated(hits$PROBEID)])
    map$status[features %in% ambiguous] <- "multiple_Entrez"
    hits <- hits[!hits$PROBEID %in% ambiguous, , drop = FALSE]
    map$entrez_id <- as.character(hits$ENTREZID[match(features, hits$PROBEID)])
  }
  mappable <- !is.na(map$entrez_id)
  if (any(mappable)) {
    org <- org.Hs.eg.db::org.Hs.eg.db
    known <- intersect(unique(map$entrez_id[mappable]),
                       AnnotationDbi::keys(org, keytype = "ENTREZID"))
    if (length(known)) {
      sym <- suppressMessages(AnnotationDbi::mapIds(org, keys = known, column = "SYMBOL",
                                                   keytype = "ENTREZID", multiVals = "asNA"))
      map$gene_symbol <- unname(sym[map$entrez_id])
    }
    map$status[mappable] <- ifelse(is.na(map$gene_symbol[mappable]), "no_unique_symbol", "mapped")
    distinct <- unique(map[map$status == "mapped", c("entrez_id","gene_symbol")])
    collisions <- distinct$gene_symbol[duplicated(distinct$gene_symbol)]
    map$status[map$gene_symbol %in% collisions] <- "symbol_collision"
  }
  write.csv0(map, paste0(file_prefix, "_feature_map.csv"))
  if (mean(in_key) < min_probe_key_fraction)
    stop(db_name, ": low platform PROBEID coverage; check input IDs and array source.")
  map
}

prepare <- function(gpl) {
  s <- spec[[gpl]]
  prefix <- file.path(out, paste0("GSE18123_", gpl))
  a <- read_platform(gpl)
  if (!identical(as.character(Biobase::annotation(a$obj)), gpl))
    stop("Input file does not declare platform ", gpl)
  x <- Biobase::exprs(a$obj)
  pd <- Biobase::pData(a$obj)
  if (!is.numeric(x) || is.null(rownames(x)) || !nrow(x) || !ncol(x) ||
      anyNA(rownames(x)) || any(!nzchar(rownames(x))) || anyDuplicated(rownames(x)) ||
      is.null(colnames(x)) || anyDuplicated(colnames(x)) ||
      any(!grepl("^GSM[0-9]+$", colnames(x))) || anyDuplicated(rownames(pd)) ||
      !setequal(colnames(x), rownames(pd)))
    stop(gpl, ": expected unique feature and matching GEO GSM IDs.")
  pd <- pd[colnames(x), , drop = FALSE]

  diag <- one_structured(pd, "diagnosis")
  sex_a <- one_structured(pd, "gender")
  sex_b <- one_structured(pd, "sex")
  sx <- ifelse(!is.na(sex_a$value), sex_a$value, sex_b$value)
  sex_key <- function(x) {
    n <- norm(x)
    ifelse(n %in% c("male","m"), "Male", ifelse(n %in% c("female","f"),"Female",NA_character_))
  }
  sa <- sex_key(sex_a$value); sb <- sex_key(sex_b$value)
  sx_conflict <- sex_a$conflict | sex_b$conflict | (!is.na(sa) & !is.na(sb) & sa != sb)
  sex <- sex_key(sx)
  sex[sx_conflict] <- NA_character_
  dn <- norm(diag$value)
  case_values <- c("autism","autistic disorder","asd","autism spectrum disorder",
                   "pdd nos","pddnos","pervasive developmental disorder not otherwise specified",
                   "asperger","aspergers","asperger s","asperger syndrome","aspergers syndrome",
                   "asperger s syndrome","asperger disorder","aspergers disorder","asperger s disorder")
  group <- ifelse(dn == "control", "Control", ifelse(dn %in% case_values, "ASD", NA_character_))
  group[diag$conflict] <- NA_character_
  age <- read_age_months(pd)
  m <- data.frame(sample = colnames(x), diagnosis_source = diag$value, group = group,
                  age_source = age$age_source, age_months = age$age_months,
                  age_status = age$age_status,
                  sex_source = sx, sex = sex, diagnosis_conflict = diag$conflict,
                  sex_conflict = sx_conflict, stringsAsFactors = FALSE)
  m$exclusion_reason <- unname(exclusions[m$sample])
  m$included <- is.na(m$exclusion_reason) & !is.na(m$group)
  write.csv0(m, paste0(prefix, "_sample_manifest_all.csv"))
  counts <- data.frame(group = c("Control","ASD","Unmapped"),
    source_expected = c(s$controls,s$cases,0L),
    observed = c(sum(group == "Control", na.rm = TRUE),sum(group == "ASD", na.rm = TRUE),sum(is.na(group))),
    included = c(sum(m$included & group == "Control", na.rm = TRUE),
                 sum(m$included & group == "ASD", na.rm = TRUE),0L))
  write.csv0(counts, paste0(prefix, "_sample_counts.csv"))
  write.csv0(as.data.frame(table(diagnosis = diag$value, useNA = "ifany")),
             paste0(prefix, "_diagnosis_counts.csv"))
  write.csv0(as.data.frame(table(group = group, sex = sex, useNA = "ifany")),
             paste0(prefix, "_group_by_sex.csv"))
  if (anyNA(group)) stop(gpl, ": unresolved diagnosis labels; inspect sample manifest. No fit.")
  if (any(counts$observed != counts$source_expected) && !allow_reviewed_count_mismatch)
    stop(gpl, ": observed/source counts disagree. Inspect manifest; do not force totals.")
  if (min(counts$included[1:2]) < 3L) stop(gpl, ": too few included samples per group.")
  if (any(counts$observed != counts$source_expected))
    warning(gpl, ": source count mismatch allowed: ", count_mismatch_reason)

  m <- m[m$included, , drop = FALSE]
  x <- x[, m$sample, drop = FALSE]
  write.csv0(m, paste0(prefix, "_sample_manifest_used.csv"))
  age_summary <- do.call(rbind, lapply(c("Control", "ASD"), function(label) {
    rows <- m[m$group == label, , drop = FALSE]
    z <- rows$age_months[!is.na(rows$age_months)]
    q <- if (length(z)) as.numeric(stats::quantile(z, c(.25, .5, .75))) else rep(NA_real_, 3L)
    data.frame(group = label, n_included = nrow(rows), n_with_age = length(z),
               n_missing = sum(rows$age_status == "missing"),
               n_conflicting = sum(rows$age_status == "conflicting"),
               n_unparseable = sum(rows$age_status == "unparseable"),
               median_months = q[2], q1_months = q[1], q3_months = q[3],
               min_months = if (length(z)) min(z) else NA_real_,
               max_months = if (length(z)) max(z) else NA_real_)
  }))
  write.csv0(age_summary, paste0(prefix, "_age_summary.csv"))
  if (all(is.na(m$age_months)))
    warning(gpl, ": no usable ages found; inspect the local GEO metadata before final modeling.")
  stopifnot(identical(colnames(x), m$sample))

  map <- map_genes(rownames(x), s$db, prefix)
  scale_in <- match.arg(input_scale[[gpl]], c("linear_plier","log2"))
  finite <- rowSums(!is.finite(x)) == 0L
  ok <- map$status == "mapped" & finite
  if (!any(ok)) stop(gpl, ": no complete, unambiguously mapped features.")
  y <- x[ok, , drop = FALSE]
  if (scale_in == "linear_plier") {
    if (any(y < 0)) stop(gpl, ": negative values in linear PLIER input; verify scale.")
    y <- log2(y + 1)
  }
  # Average log-scale features by stable Entrez ID, before seeing any test P values.
  e <- map$entrez_id[ok]
  gene <- rowsum(y, group = e, reorder = FALSE)
  n <- as.integer(table(e)[rownames(gene)])
  stopifnot(length(n) == nrow(gene), !anyNA(n), all(n > 0L))
  gene <- gene / n
  info <- data.frame(entrez_id = rownames(gene),
                     gene_symbol = map$gene_symbol[match(rownames(gene), map$entrez_id)],
                     n_features = n, stringsAsFactors = FALSE)
  rownames(gene) <- info$gene_symbol
  stopifnot(!anyNA(rownames(gene)), !anyDuplicated(rownames(gene)))
  keep <- apply(gene, 1, stats::var) > 0
  info <- info[keep, , drop = FALSE]
  gene <- gene[keep, , drop = FALSE]
  if (nrow(gene) < 3L) stop(gpl, ": too few variable genes after preprocessing.")
  map$used_for_gene_average <- ok
  map$used_in_analysis <- ok & map$gene_symbol %in% rownames(gene)
  write.csv0(map, paste0(prefix, "_feature_map.csv"))
  write.csv0(info, paste0(prefix, "_gene_map.csv"))
  write.csv0(data.frame(dataset = gpl, source = a$source, input_md5 = a$checksum,
    source_scale = scale_in, input_features = nrow(x), platform_keys = sum(map$platform_key),
    platform_key_fraction = mean(map$platform_key), unambiguous_features = sum(map$status == "mapped"),
    features_retained = sum(map$used_in_analysis), nonfinite_features = sum(!finite),
    nonvariable_genes = sum(!keep), tested_genes = nrow(gene),
    redox_genes_present = sum(redox_genes %in% rownames(gene)), count_mismatch_reason),
    paste0(prefix, "_mapping_summary.csv"))
  write.csv0(data.frame(gene_symbol = rownames(gene), as.data.frame(gene, check.names = FALSE),
                         check.names = FALSE), paste0(prefix, "_expression_used.csv"))
  list(prefix = prefix, gpl = gpl, gene = gene, meta = m, info = info, counts = counts)
}

save_plot <- function(p, file, w = 7, h = 5) {
  ggplot2::ggsave(paste0(file, ".pdf"), p, width = w, height = h, bg = "white")
  ggplot2::ggsave(paste0(file, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
}

fit_one <- function(a) {
  m <- a$meta
  m$group <- factor(m$group, levels = c("Control","ASD"))
  m$sex <- factor(m$sex, levels = c("Male","Female"))
  g <- a$gene
  # P1 is all male. P2 includes both sexes. Require the same samples in both models.
  rhs <- if (a$gpl == "GPL6244") ~ age_months + sex + group else ~ age_months + group
  rhs_no_age <- if (a$gpl == "GPL6244") ~ sex + group else ~ group
  if (a$gpl == "GPL570" && (anyNA(m$sex) || any(m$sex != "Male")))
    stop("GPL570 does not match the all-male source cohort; inspect the manifest.")
  if (a$gpl == "GPL6244" && anyNA(m$sex))
    stop("GPL6244 has unknown/conflicting sex values; inspect manifest before fitting.")
  if (any(!is.finite(m$age_months)))
    stop(a$gpl, ": age is missing or unusable for an included sample. See the age summary ",
         "and manifest. No samples were silently dropped.")
  if (!identical(colnames(g), m$sample)) stop("Expression and metadata sample order differ.")
  design_for <- function(formula) {
    mm <- stats::model.matrix(formula, data = m)
    if (nrow(mm) != nrow(m) || qr(mm)$rank < ncol(mm) ||
        nrow(mm) <= ncol(mm) || !"groupASD" %in% colnames(mm))
      stop(a$gpl, ": design is not estimable: ", paste(deparse(formula), collapse = " "))
    mm
  }
  model <- design_for(rhs)
  model_no_age <- design_for(rhs_no_age)
  fit_table <- function(design) {
    fit <- limma::eBayes(limma::lmFit(g, design), trend = TRUE)
    r <- limma::topTable(fit, coef = "groupASD", number = Inf, adjust.method = "BH",
                        sort.by = "P", confint = TRUE)
    r$gene_symbol <- rownames(r)
    r$gene <- r$gene_symbol
    r$entrez_id <- a$info$entrez_id[match(r$gene_symbol, a$info$gene_symbol)]
    r$dataset <- paste0("GSE18123_", a$gpl)
    r$fdr_pass <- !is.na(r$adj.P.Val) & r$adj.P.Val < fdr_cutoff
    r$threshold_pass <- r$fdr_pass & abs(r$logFC) >= lfc_cutoff
    r$display_group <- ifelse(!r$fdr_pass, "Not significant",
                              ifelse(r$logFC > 0, "Higher in ASD", "Lower in ASD"))
    r
  }
  r <- fit_table(model)
  r_no_age <- fit_table(model_no_age)
  write.csv0(r, paste0(a$prefix, "_DE_results.csv"))
  write.csv0(r_no_age, paste0(a$prefix, "_DE_without_age.csv"))
  k <- match(r$gene_symbol, r_no_age$gene_symbol)
  if (anyNA(k) || nrow(r) != nrow(r_no_age) || anyDuplicated(r$gene_symbol) ||
      anyDuplicated(r_no_age$gene_symbol))
    stop(a$gpl, ": model results did not align uniquely by gene.")
  b <- r_no_age[k, , drop = FALSE]
  comparison <- data.frame(
    gene_symbol = r$gene_symbol, entrez_id = r$entrez_id,
    redox_panel = r$gene_symbol %in% redox_genes,
    logFC_age_adjusted = r$logFC, CI_low_age_adjusted = r$CI.L,
    CI_high_age_adjusted = r$CI.R, P_age_adjusted = r$P.Value,
    FDR_age_adjusted = r$adj.P.Val, display_pass_age_adjusted = r$threshold_pass,
    logFC_without_age = b$logFC, CI_low_without_age = b$CI.L,
    CI_high_without_age = b$CI.R, P_without_age = b$P.Value,
    FDR_without_age = b$adj.P.Val, display_pass_without_age = b$threshold_pass,
    logFC_difference_adjusted_minus_without_age = r$logFC - b$logFC)
  write.csv0(comparison, paste0(a$prefix, "_DE_model_comparison.csv"))
  write.csv0(comparison[comparison$redox_panel, , drop = FALSE],
             paste0(a$prefix, "_redox_model_comparison.csv"))
  summarize_de <- function(z, label) {
    data.frame(model = label, n_samples = nrow(m), tested = nrow(z),
               FDR_below_cutoff = sum(z$adj.P.Val < fdr_cutoff, na.rm = TRUE),
               FDR_higher_in_ASD = sum(z$fdr_pass & z$logFC > 0),
               FDR_lower_in_ASD = sum(z$fdr_pass & z$logFC < 0),
               higher_in_ASD = sum(z$threshold_pass & z$logFC > 0),
               lower_in_ASD = sum(z$threshold_pass & z$logFC < 0))
  }
  write.csv0(rbind(summarize_de(r, "age_adjusted"), summarize_de(r_no_age, "without_age")),
             paste0(a$prefix, "_DE_summary.csv"))
  write.csv0(data.frame(sample = m$sample, model), paste0(a$prefix, "_design_matrix.csv"))
  write.csv0(data.frame(sample = m$sample, model_no_age),
             paste0(a$prefix, "_design_matrix_without_age.csv"))
  writeLines(c(paste("Primary model:", deparse(rhs)),
    paste("Comparison model:", deparse(rhs_no_age)), "Contrast: ASD minus Control",
    "Same samples and genes in both fits; age in months modeled as a linear covariate.",
    "PCA: exploratory, using scaled gene expression; no age residualization.",
    "Volcano and heatmap gene selection use the primary model.",
    "Heatmap shows row-scaled expression, not age-adjusted residuals.",
    "limma eBayes trend = TRUE; Benjamini-Hochberg within platform and model",
    paste("Point colors: BH FDR <", fdr_cutoff, "and direction of log2 fold change."),
    paste("Twofold reference lines at +/-", lfc_cutoff, "; threshold_pass and display_pass columns record the combined criterion."),
    "No PCA-based exclusion; any exclusions are recorded in the sample manifest."),
    paste0(a$prefix, "_model.txt"))

  cols <- c(ASD = "#c44b44", Control = "#171717")
  pca <- stats::prcomp(t(g), center = TRUE, scale. = TRUE, rank. = 2L)
  pcvar <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  pcd <- data.frame(sample = m$sample, group = m$group, PC1 = pca$x[,1], PC2 = pca$x[,2])
  write.csv0(pcd, paste0(a$prefix, "_PCA_scores.csv"))
  title <- sprintf("%s (%d ASD, %d control)", a$gpl,
                   sum(m$group == "ASD"), sum(m$group == "Control"))
  p <- ggplot2::ggplot(pcd, ggplot2::aes(PC1, PC2, color = group)) +
    ggplot2::geom_point(size = 2) + ggplot2::scale_color_manual(values = cols, breaks = names(cols)) +
    ggplot2::labs(title = title, x = sprintf("PC1 (%.1f%%)", pcvar[1]),
                  y = sprintf("PC2 (%.1f%%)", pcvar[2]), color = NULL) +
    ggplot2::theme_bw(base_size = 11)
  r$minuslog10fdr <- -log10(pmax(r$adj.P.Val, .Machine$double.xmin))
  adjustment <- if (a$gpl == "GPL6244") "age- and sex-adjusted" else "age-adjusted"
  v <- ggplot2::ggplot(r[order(r$fdr_pass), ], ggplot2::aes(logFC, minuslog10fdr, color = display_group)) +
    ggplot2::geom_point(size = .65, show.legend = TRUE) +
    ggplot2::geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2) +
    ggplot2::geom_hline(yintercept = -log10(fdr_cutoff), linetype = 2) +
    ggplot2::scale_color_manual(
      values = c("Higher in ASD" = "#3853A4", "Lower in ASD" = "#228833",
                 "Not significant" = "#c0c0c0"),
      limits = c("Lower in ASD", "Not significant", "Higher in ASD"),
      labels = c("Downregulated", "Not significant", "Upregulated")) +
    ggplot2::labs(title = paste(a$gpl, "-", adjustment), subtitle = sprintf(
                    "BH FDR < %g: %s genes | Both thresholds: %s\nUpregulated: %s   Downregulated: %s",
                    fdr_cutoff, formatC(sum(r$fdr_pass), format = "d", big.mark = ","),
                    formatC(sum(r$threshold_pass), format = "d", big.mark = ","),
                    formatC(sum(r$fdr_pass & r$logFC > 0), format = "d", big.mark = ","),
                    formatC(sum(r$fdr_pass & r$logFC < 0), format = "d", big.mark = ",")),
                  x = "log2 fold change (ASD - control)",
                  y = "-log10 BH-adjusted P", color = NULL) + ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
  # Descriptive top-ranked heatmap, even if fewer than 50 genes pass FDR.
  # These same-sample, outcome-ranked displays do not validate a classifier.
  ranked <- r[order(r$adj.P.Val, r$P.Value, r$gene_symbol, na.last = NA), , drop = FALSE]
  top <- head(ranked, 50L)
  if (nrow(top) < 2L) stop("Fewer than two testable heatmap genes.")
  write.csv0(top, paste0(a$prefix, "_heatmap_genes.csv"))
  ann <- data.frame(Group = m$group, row.names = m$sample)
  h <- pheatmap::pheatmap(g[top$gene_symbol, , drop = FALSE], scale = "row",
     annotation_col = ann, annotation_colors = list(Group = cols),
     show_colnames = FALSE, border_color = NA, fontsize_row = 8, silent = TRUE,
     main = sprintf("%s: top %d genes\n%s model", a$gpl, nrow(top), adjustment))
  save_plot(p, paste0(a$prefix, "_PCA"))
  save_plot(v, paste0(a$prefix, "_volcano"))
  save_plot(h$gtable, paste0(a$prefix, "_heatmap"), 8, 9)
  list(ggplot2::ggplotGrob(p), ggplot2::ggplotGrob(v), h$gtable)
}

draw_combined <- function(plots) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(4, 3, heights = grid::unit(c(.30, 1, .30, 1), c("inches", "null", "inches", "null")))))
  for (i in seq_along(plots)) {
    row <- 2L * ((i - 1L) %/% 3L) + 1L
    col <- (i - 1L) %% 3L + 1L
    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = col))
    grid::grid.text(LETTERS[i], x = .015, y = .5, just = "left",
                    gp = grid::gpar(fontface = "bold", fontsize = 15))
    grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = row + 1L, layout.pos.col = col))
    grid::grid.draw(plots[[i]])
    grid::popViewport()
  }
  grid::popViewport()
}

# Audit both matrices before fitting either one; localized errors remain visible.
a <- lapply(names(spec), function(gpl) tryCatch(prepare(gpl),
  error = function(e) { message("BLOCKED ", gpl, ": ", conditionMessage(e)); e }))
names(a) <- names(spec)
capture.output(utils::sessionInfo(), file = file.path(out, "sessionInfo.txt"))
if (any(vapply(a, inherits, logical(1), what = "error")))
  stop("Input checks blocked the run. See messages and audit CSVs in ", out)
if (length(setdiff(names(exclusions), unlist(lapply(a, function(z) {
  # Include excluded IDs when testing the manifest against the configured list.
  utils::read.csv(paste0(z$prefix, "_sample_manifest_all.csv"),
                  stringsAsFactors = FALSE)$sample
}))))) stop("Some configured exclusion IDs were not found in either platform.")
g1 <- rownames(a$GPL570$gene); g2 <- rownames(a$GPL6244$gene)
write.csv0(data.frame(gene_symbol = redox_genes, GPL570 = redox_genes %in% g1,
                      GPL6244 = redox_genes %in% g2), file.path(out, "redox_coverage.csv"))
write.csv0(data.frame(shared_genes = length(intersect(g1, g2)),
                      shared_redox_genes = sum(redox_genes %in% intersect(g1, g2))),
           file.path(out, "cross_platform_coverage.csv"))
if (stage == "fit") {
  panels <- c(fit_one(a$GPL570), fit_one(a$GPL6244))
  grDevices::pdf(file.path(out,"Figure1_A-F.pdf"), width = 19, height = 15)
  tryCatch(draw_combined(panels), finally = grDevices::dev.off())
  grDevices::png(file.path(out,"Figure1_A-F.png"), width = 19, height = 15, units = "in", res = 300)
  tryCatch(draw_combined(panels), finally = grDevices::dev.off())
  saveRDS(panels, file.path(out, "Figure1_source_panels.rds"))
  writeLines(c("Figure 1. Blood gene expression in ASD and control samples from GSE18123.",
    "A and D: PCA of all retained genes, centered and scaled within platform. Axes give the percentage of total variance. Each point represents one sample (ASD, red; control, black).",
    "B and E: Differential expression was estimated by limma, adjusting for age in months on GPL570 (all male) and age and sex on GPL6244.",
    sprintf("Dashed lines mark BH-adjusted P = %g and log2 fold changes of +/- %g. Point colors use BH-adjusted P alone to determine significance; blue indicates higher expression in ASD, green indicates lower expression, and gray indicates genes outside the significance cutoff. Vertical lines serve as fold-change references.", fdr_cutoff, lfc_cutoff),
    "C and F: Exploratory heatmaps show row-standardized expression for the 50 highest-ranked genes in each primary model. Genes were selected in the displayed samples. Both axes use complete-linkage clustering with Euclidean distance."
  ), file.path(out, "Figure1_legend.txt"))
  writeLines(c(paste("Shared included GSM accessions:", length(intersect(a$GPL570$meta$sample, a$GPL6244$meta$sample))),
    "The GEO record describes subsequent recruitment for the second cohort. GSMs identify samples; participant identifiers would be needed for an independent linkage check.",
    "Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18123",
    "Primary models adjust for age and, on GPL6244, sex. Blood-cell composition, batch, medication and comorbidities could contribute to observed expression differences."
  ), file.path(out, "Figure1_cohort_notes.txt"))
  capture.output(utils::sessionInfo(), file = file.path(out, "sessionInfo.txt"))
} else {
  message("Audit only. Review the CSVs, then set stage = 'fit' to generate Figure 1.")
}
# Copy the exact generating code alongside the figure where the source path is available.
script_paths <- unlist(lapply(sys.frames(), function(f) f$ofile))
cli_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_paths <- c(script_paths, sub("^--file=", "", cli_file))
script_paths <- script_paths[basename(script_paths) == "01b_differential_expression.R" &
                             file.exists(script_paths)]
if (length(script_paths) && !file.copy(tail(script_paths, 1L),
    file.path(out, "01b_differential_expression.R"))) stop("Could not stage the executed script.")
publish <- function() {
  generated <- list.files(out, full.names = TRUE)
  # Prepare replacements on the same volume before renaming any existing output.
  work <- tempfile(".figure1_publish_", tmpdir = output_folder)
  if (!dir.create(work)) stop("Cannot write to ", output_folder)
  backup <- file.path(work, "previous")
  if (!dir.create(backup) || !all(file.copy(generated, work))) stop("Staging failed: ", work)
  installed <- moved <- character()
  for (name in basename(generated)) {
    target <- file.path(output_folder, name)
    if (file.exists(target)) {
      if (!file.rename(target, file.path(backup, name))) break
      moved <- c(moved, name)
    }
    if (!file.rename(file.path(work, name), target)) break
    installed <- c(installed, name)
  }
  if (length(installed) != length(generated)) {
    unlink(file.path(output_folder, installed))
    for (name in moved) file.rename(file.path(backup, name), file.path(output_folder, name))
    stop("Could not replace all files. Close any open outputs and check ", work)
  }
  unlink(work, recursive = TRUE)
}
publish()
unlink(out, recursive = TRUE)
message("Done: ", output_folder)
