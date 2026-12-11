# Install missing dependencies. Run this once from R or RStudio.
cran <- c("BiocManager", "ggplot2", "pheatmap", "patchwork", "readxl", "openxlsx",
          "writexl", "httr", "igraph", "msigdbr", "nnls")
bioc <- c("GEOquery", "Biobase", "AnnotationDbi", "limma", "hgu133plus2.db",
          "hugene10sttranscriptcluster.db", "illuminaHumanv4.db", "org.Hs.eg.db",
          "BiocParallel", "fgsea")
missing <- function(packages) packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing(cran))) install.packages(missing(cran), repos = "https://cloud.r-project.org")
if (length(missing(bioc))) BiocManager::install(missing(bioc), ask = FALSE, update = FALSE)
if (packageVersion("ggplot2") < "3.5.0") stop("Figure 2 requires ggplot2 >= 3.5.0.")
