# PDF step of cran-release.yaml: are the vignette PDFs in the tarball compacted?
#
# Extracts the tarball, lists the PDFs in inst/doc with their size and runs
# tools::compactPDF() (qpdf + ghostscript, quality "ebook", the same tools
# R CMD check --as-cran uses) on a copy. compactPDF() only replaces a file
# when it saves at least 10% and 10 KB, so any file it rewrites is one CRAN
# would flag: the step fails in that case. It also checks the tarball size
# (CRAN: error above 10 MB, warning above 5 MB).
#
# Usage: Rscript cran_pdf_check.R <tarball>

args <- commandArgs(trailingOnly = TRUE)
tarball <- args[1]
qpdf <- Sys.which("qpdf")
gs <- Sys.which(Sys.getenv("R_GSCMD", "gs"))
if (!nzchar(qpdf) || !nzchar(gs)) stop("qpdf and ghostscript are needed")

summary_file <- Sys.getenv("GITHUB_STEP_SUMMARY")
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", sep = "")
  if (nzchar(summary_file)) cat(txt, "\n", sep = "", file = summary_file, append = TRUE)
}
kb <- function(x) sprintf("%.0f KB", x / 1024)

failed <- FALSE
size <- file.size(tarball)
say("### Tarball and vignette PDFs\n")
say("- `", basename(tarball), "`: ", sprintf("%.2f MB", size / 1024^2))
if (size > 10 * 1024^2) {
  say("- ❌ larger than 10 MB, the CRAN limit")
  failed <- TRUE
} else if (size > 5 * 1024^2) {
  say("- ⚠️ larger than 5 MB: CRAN asks for a justification")
  cat("::warning::tarball larger than 5 MB\n")
}

exdir <- tempfile("tarball")
utils::untar(tarball, exdir = exdir)
pkg <- sub("_.*$", "", basename(tarball))
docdir <- file.path(exdir, pkg, "inst", "doc")
pdfs <- list.files(docdir, pattern = "\\.pdf$", full.names = TRUE)
if (!length(pdfs)) {
  say("- no PDF in inst/doc: nothing to compact")
} else {
  copy <- tempfile("pdf")
  dir.create(copy)
  file.copy(pdfs, copy)
  res <- tools::compactPDF(copy, qpdf = qpdf, gs_cmd = gs, gs_quality = "ebook")
  print(res)
  # compactPDF() rewrites only the files it reduces by >= 10% and >= 10 KB
  reducible <- pdfs[file.size(file.path(copy, basename(pdfs))) < file.size(pdfs)]
  say("\n| PDF | size in the tarball | after a further compaction |\n|---|---|---|")
  for (f in pdfs) {
    after <- file.size(file.path(copy, basename(f)))
    say("| ", basename(f), " | ", kb(file.size(f)), " | ", kb(after), " |")
  }
  if (length(reducible)) {
    say("\n❌ these PDFs can still be reduced by 10% or more: ",
        paste(basename(reducible), collapse = ", "))
    failed <- TRUE
  } else {
    say("\n✅ PDFs already compacted (no further 10% reduction)")
  }
}
say("")
if (failed) quit(status = 1)
