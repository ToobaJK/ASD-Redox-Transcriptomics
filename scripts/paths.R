# Run analysis scripts from the repository root.
project_root <- Sys.getenv("ASD_PROJECT_DIR", unset = getwd())
geo_root <- Sys.getenv("ASD_GEO_DIR", unset = file.path(project_root, "data", "geo"))
output_root <- Sys.getenv("ASD_REVISION_DIR", unset = file.path(project_root, "outputs"))
dir.create(geo_root, recursive = TRUE, showWarnings = FALSE)
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
