#!/usr/bin/env Rscript

# exorcise-manifest: write exorcise.manifest.json for libraries that already
# exist, without re-running them.
#
# A library built by an earlier exorcise has no manifest, and cannot simply be
# re-run to gain one: validate_options() demands a readable --genome and
# --exome before any checkpoint is consulted, and none of the recorded paths
# resolve any more. This reconstructs the manifest from the checkpoints, the
# output table and the log, and writes nothing else.
#
# Read-only apart from the manifest itself. It will not touch exorcise.tsv.
#
# Author:  Dr Simon Lam, University of Cambridge <sl681@cam.ac.uk>
# Source:  https://github.com/SimonLammmm/exorcise
# Licence: Creative Commons Zero v1.0 Universal

suppressWarnings(suppressMessages({
  library(optparse)
  library(logger)
  library(data.table)
  library(dplyr)
  library(tibble)
}))


# The same bootstrap as the other entry points: it is what locates the version,
# so it cannot itself be shared from R/.
exorcise_home <- function() {
  candidates <- character()

  home <- Sys.getenv("EXORCISE_HOME", unset = "")
  if (nzchar(home)) {
    candidates <- c(candidates, home)
  }

  invocation <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(invocation) > 0) {
    script <- normalizePath(sub("^--file=", "", invocation[[1]]), mustWork = FALSE)
    here <- dirname(script)
    candidates <- c(candidates, dirname(here), here)
  }
  candidates <- c(candidates, "/exorcise", getwd(), dirname(getwd()))

  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "R", "version.R"))) {
      return(normalizePath(candidate))
    }
  }
  stop("Could not find the exorcise installation root, the directory holding ",
       "R/ and VERSION. Set EXORCISE_HOME to it.", call. = FALSE)
}

EXORCISE_ROOT <- exorcise_home()
for (module in c("version.R", "common.R", "options.R", "output.R",
                 "manifest.R", "backfill.R")) {
  source(file.path(EXORCISE_ROOT, "R", module))
}
EXORCISE_VERSION <- read_exorcise_version(EXORCISE_ROOT)


OPTIONS <- list(
  make_option(c("-l", "--lib-dir"), type = "character", default = NULL,
              help = "Directory holding one subdirectory per library."),
  make_option(c("-d", "--dir"), type = "character", default = NULL,
              help = "A single library directory, instead of --lib-dir."),
  make_option("--force", action = "store_true", default = FALSE,
              help = "Rewrite manifests that already exist."),
  make_option("--dry-run", action = "store_true", default = FALSE,
              help = "Report what would be written, write nothing."),
  make_option("--version", action = "store_true", default = FALSE,
              help = "Print the version and exit.")
)


main <- function(args = commandArgs(trailingOnly = TRUE)) {
  parsed <- parse_args(OptionParser(option_list = OPTIONS), args = args)

  if (isTRUE(parsed$version)) {
    cat(EXORCISE_VERSION, "\n", sep = "")
    return(invisible(0L))
  }

  lib_dir <- parsed[["lib-dir"]]
  one <- parsed[["dir"]]
  if (is.null(lib_dir) && is.null(one)) {
    stop("Give --lib-dir (a directory of libraries) or --dir (one library).",
         call. = FALSE)
  }
  if (!is.null(lib_dir) && !is.null(one)) {
    stop("Give --lib-dir or --dir, not both.", call. = FALSE)
  }

  log_info("exorcise-manifest ", EXORCISE_VERSION,
           if (isTRUE(parsed[["dry-run"]])) " (dry run)" else "", ".")

  if (!is.null(one)) {
    if (!dir.exists(one)) stop("--dir ", one, " is not a directory.", call. = FALSE)
    outcome <- backfill_library(one, force = isTRUE(parsed$force),
                                dry_run = isTRUE(parsed[["dry-run"]]))
    if (identical(outcome, "failed")) {
      stop("Could not back-fill ", one, ".", call. = FALSE)
    }
  } else {
    if (!dir.exists(lib_dir)) {
      stop("--lib-dir ", lib_dir, " is not a directory.", call. = FALSE)
    }
    backfill_libraries(lib_dir, force = isTRUE(parsed$force),
                       dry_run = isTRUE(parsed[["dry-run"]]))
  }
  invisible(0L)
}


if (!interactive()) {
  main()
}
