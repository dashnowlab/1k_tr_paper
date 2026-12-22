# From the repository root run Rscript src/R/run_figures.R
# For styling changes alone run Rscript src/R/plot_figures.R
packages <- c("data.table", "ggplot2", "patchwork", "scales", "ragg")
missing_pkgs <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_pkgs)) stop("Install ", paste(missing_pkgs, collapse=", "))
cache <- "data/1000g_output/figures/cache"
dir.create(cache, recursive=TRUE, showWarnings=FALSE)
options(timeout=max(1800, getOption("timeout")))
# Preserve cached references for reproducibility. Reactome's current release changes.
refs <- c(
  gencode49.gz="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV49.txt.gz",
  constraint.tsv="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
  ccre.bed="https://downloads.wenglab.org/Registry-V3/GRCh38-cCREs.bed",
  reactome.tsv="https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt"
)
for (name in names(refs)) {
  dest <- file.path(cache, name)
  if (file.exists(dest) && file.size(dest)>0) next
  tmp <- tempfile(tmpdir=cache)
  stopifnot(download.file(refs[[name]], tmp, mode="wb")==0, file.size(tmp)>0,
            file.rename(tmp, dest))
}
for (stage in c("prepare", "annotate", "summarize", "plot")) {
  script <- sprintf("src/R/%s_figures.R", stage)
  message(script)
  if (system2(file.path(R.home("bin"), "Rscript"), script)!=0) stop(script)
}
