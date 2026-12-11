# Reconstruct the cell-adjusted expression analysis from Figure 1 and the S2 estimates.
source("scripts/paths.R")
library(ggplot2)
fig1 <- file.path(output_root, "Revised Figure 1", "Figure1_revised_fit")
out <- file.path(output_root, "Cell Composition Sensitivity", "Figure 1")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
pilot <- file.path(output_root, "Supplementary Figure 2", "Cell_Composition_Pilot.xlsx")
fractions <- as.data.frame(readxl::read_excel(pilot, sheet = "Sample_estimates"))

fit_platform <- function(platform) {
  prefix <- file.path(fig1, paste0("GSE18123_", platform))
  expr <- read.csv(paste0(prefix, "_expression_used.csv"), check.names = FALSE)
  primary <- read.csv(paste0(prefix, "_DE_results.csv"), check.names = FALSE)
  m <- fractions[fractions$platform == platform, ]
  ids <- names(expr)[-1]
  stopifnot(!anyDuplicated(ids), !anyDuplicated(m$sample), setequal(m$sample, ids),
            !anyDuplicated(expr$gene_symbol), !anyDuplicated(primary$gene_symbol),
            setequal(expr$gene_symbol, primary$gene_symbol))
  m <- m[match(ids, m$sample), ]
  m$group <- factor(m$group, levels = c("Control", "ASD"))
  m$sex <- factor(m$sex, levels = c("Male", "Female"))
  formula <- if (platform == "GPL570") {
    ~ age_months + group + neutrophils + monocytes
  } else {
    ~ age_months + sex + group + neutrophils + monocytes
  }
  design <- model.matrix(formula, m)
  stopifnot(nrow(design) == length(ids), qr(design)$rank == ncol(design))
  y <- as.matrix(expr[, ids, drop = FALSE])
  rownames(y) <- expr$gene_symbol
  fit <- limma::eBayes(limma::lmFit(y, design), trend = TRUE)
  adj <- limma::topTable(fit, coef = "groupASD", number = Inf, sort.by = "P",
                         adjust.method = "BH", confint = TRUE)
  adj$gene_symbol <- rownames(adj)
  p <- primary[match(adj$gene_symbol, primary$gene_symbol), ]
  adj$entrez_id <- p$entrez_id
  adj$dataset <- paste0("GSE18123_", platform)
  write.csv(adj, file.path(out, paste0(platform, "_DE_Cell_Adjusted.csv")), row.names = FALSE)
  sig <- c("Neither", "Primary only", "Cell-adjusted only", "Both")
  index <- 1L + (p$adj.P.Val < 0.05) + 2L * (adj$adj.P.Val < 0.05)
  data.frame(platform, gene_symbol = adj$gene_symbol, primary = p$logFC, adjusted = adj$logFC,
             status = factor(sig[index], levels = sig))
}

points <- do.call(rbind, lapply(c("GPL570", "GPL6244"), fit_platform))
points <- points[order(points$status), ]
p <- ggplot(points, aes(primary, adjusted, colour = status)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 0.6, alpha = 0.65) + facet_wrap(~ platform) + coord_equal() +
  scale_colour_manual(values = c("grey75", "#B1A455", "#4293A3", "#683C83")) +
  labs(x = "Primary ASD-control log2 fold change", y = "Cell-adjusted ASD-control log2 fold change",
       colour = "FDR < 0.05") + theme_bw() + theme(legend.position = "bottom")
for (ext in c("pdf", "png", "tiff")) {
  ggsave(file.path(out, paste0("Figure1_Cell_Composition_DE.", ext)), p, width = 10, height = 5, dpi = 300)
}
write.csv(points, file.path(out, "paired_expression_estimates.csv"), row.names = FALSE)
