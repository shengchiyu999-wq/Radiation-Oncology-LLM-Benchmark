#!/usr/bin/env Rscript
# Usage: Rscript --vanilla run.R [--install | --check | 2 3 4 5 6]
# In RStudio, use source("run.R") to render all five figures.
local({
  src <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  cli <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  self <- if (length(src)) tail(src, 1L) else if (length(cli)) {
    sub("^--file=", "", cli[1L])
  } else "run.R"
  if (!file.exists(self)) self <- gsub("~+~", " ", self, fixed = TRUE)
  root <- dirname(normalizePath(self, mustWork = TRUE))
  args <- if (length(src) || interactive()) character() else commandArgs(trailingOnly = TRUE)
  usage <- "Usage: Rscript --vanilla run.R [--install | --check | 2 3 4 5 6]"
  all_ids <- as.character(2:6)
  if (getRversion() < "4.2.0") stop("Please use R 4.2 or later.", call. = FALSE)

  main <- function(args) {
    if (identical(args, "--help")) return(message(usage))
    install <- identical(args, "--install")
    check <- identical(args, "--check")
    ids <- if (!length(args) || install || check) all_ids else unique(args)
    if (!all(ids %in% all_ids)) stop(usage, call. = FALSE)
    packages <- "digest"
    if (!check) packages <- c(packages, "systemfonts", "ragg",
                              if ("4" %in% ids) "mgcv", if (any(ids %in% c("4", "5"))) "lme4")
    missing_packages <- function() {
      packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    }
    missing <- missing_packages()
    if (install && length(missing)) {
      utils::install.packages(missing, repos = "https://cloud.r-project.org")
      missing <- missing_packages()
    }
    if (length(missing))
      stop("Missing or unusable R packages: ", paste(missing, collapse = ", "),
           ". Run Rscript --vanilla run.R --install and check installation messages.", call. = FALSE)
    if (install) return(message("All required packages are available."))

    source(file.path(root, "R", "study.R"), local = TRUE, encoding = "UTF-8")
    study <- read_study(file.path(root, "data"))
    if (check) return(message("Data checks passed."))
    use_quartz <- Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
    if (!use_quartz && !isTRUE(capabilities("cairo")))
      stop("PDF output requires R with Quartz or Cairo support.", call. = FALSE)
    families <- unique(systemfonts::system_fonts()$family)
    choices <- c("Arial", "Liberation Sans")
    font <- c(choices[choices %in% families], "sans")[1L]
    message("Font: ", font, ". PDF device: ", if (use_quartz) "Quartz" else "Cairo", ".")
    for (id in ids) {
      stem <- paste0("Figure_", id)
      message("\nRendering ", stem, " ...")
      dest <- file.path(root, "results", stem)
      if (!dir.exists(dest) && !dir.create(dest, recursive = TRUE))
        stop("Cannot create ", dest, call. = FALSE)
      source(file.path(root, "R", paste0(stem, ".R")), local = TRUE, encoding = "UTF-8")
      render_figure(study, dest, font, use_quartz)
      expected <- file.path(dest, paste0(stem, c(".pdf", ".tiff")))
      stopifnot(all(file.exists(expected)), all(file.size(expected) > 0))
    }
    message("\nDone. See ", file.path(root, "results"))
  }
  main(args)
})
