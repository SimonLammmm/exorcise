#### Reconstructing a manifest for a library that already exists ####
#
# The 207 libraries in the work area were built by exorcise 1.5.x and 1.6, and
# cannot simply be re-run to gain a manifest: validate_options() requires a
# readable --genome and --exome and none of the recorded paths resolve any
# more; the checkpoints were written under 1.x semantics; and a re-run would
# leave an uncompressed exorcise.tsv beside the .tsv.gz almost all of them hold.
#
# So this reconstructs the manifest from what is on disk and writes nothing
# else. It is the one place that still reads a log file, which is the point:
# after this, nothing does.


# Split a logged command line into flag -> value.
#
# A flag's value is every token up to the next --flag, not the single token
# after it. That distinction is load-bearing. Across the 207 libraries,
# --infile spans more than one token in 19 of them ("author/STable 02
# AvanaLibrary.tsv.gz"), --outdir in 10, and --control and --control_type in 36
# and 32 — so taking one token would silently truncate a path or a control
# pattern. It also fixes the case that defeats the current metadata script's
# regex: a --mode at the end of the line, where there is no following flag at
# all.
parse_command_tokens <- function(line) {
  tokens <- strsplit(trimws(line), "[[:space:]]+")[[1]]
  tokens <- tokens[nzchar(tokens)]

  flags <- list()
  i <- 1L
  while (i <= length(tokens)) {
    if (startsWith(tokens[[i]], "--")) {
      flag <- sub("^--", "", tokens[[i]])
      j <- i + 1L
      value <- character()
      while (j <= length(tokens) && !startsWith(tokens[[j]], "--")) {
        value <- c(value, tokens[[j]])
        j <- j + 1L
      }
      flags[[flag]] <- paste(value, collapse = " ")
      i <- j
    } else {
      i <- i + 1L
    }
  }
  flags
}


# 1.x logged R vectors as the deparsed expression: --control c("AAVS1",
# "empty-window", "Non-targeting"). Unwrap those back into a character vector
# rather than storing the source text as if it were a value.
unwrap_r_vector <- function(value) {
  if (length(value) == 0 || !nzchar(value)) return(character())
  if (!grepl('^c\\(.*\\)$', value)) {
    return(trimws(value))
  }
  inner <- sub('^c\\((.*)\\)$', "\\1", value)
  parts <- strsplit(inner, ",")[[1]]
  parts <- trimws(parts)
  parts <- gsub('^"|"$', "", parts)
  parts[nzchar(parts)]
}


# The checkpoint filenames name the files the run actually read, which the
# recorded --genome and --exome paths no longer do. exorcise_paths() builds
# them as basename(opt$genome) and basename(opt$exome), so they are recoverable
# exactly. Stage 2 is preferred and stage 3 is the fallback, because one
# library (Brunello) has lost its .psl.
checkpoint_token <- function(dir, prefix, suffix) {
  pattern <- paste0("^", prefix, "(.+)", suffix)
  hits <- list.files(dir, pattern = paste0(pattern, "(\\.gz)?$"))
  if (length(hits) == 0) return(NA_character_)
  sub(paste0(pattern, "(\\.gz)?$"), "\\1", hits[[1]])
}

checkpoint_genome <- function(dir) {
  for (p in list(c("exorcise\\.2-", "_BLAT\\.psl"),
                 c("exorcise\\.3-", "_genomicRanges\\.tsv"))) {
    token <- checkpoint_token(dir, p[[1]], p[[2]])
    if (!is.na(token)) return(token)
  }
  NA_character_
}

checkpoint_exome <- function(dir) {
  checkpoint_token(dir, "exorcise\\.4-", "_exonHits\\.tsv")
}


# The newest log file holding a Command: line. Newest because a library may have
# been re-run, and the last run is the one the files on disk came from.
read_run_log <- function(dir) {
  logs <- sort(list.files(dir, pattern = "^logfile", full.names = TRUE))
  for (path in rev(logs)) {
    lines <- try(readLines(resolve_path(path), warn = FALSE), silent = TRUE)
    if (inherits(lines, "try-error")) next
    command <- grep("Command: exorcise ", lines, value = TRUE)
    if (length(command) == 0) next
    version <- sub("^.*version ([0-9][0-9.]*)\\.?\\s*$", "\\1",
                   grep("version [0-9]", lines, value = TRUE)[1])
    return(list(
      command = sub("^.*Command: exorcise ", "", command[[length(command)]]),
      version = if (length(version) == 0 || is.na(version)) "unknown" else sub("\\.$", "", version),
      path = path
    ))
  }
  NULL
}


backfill_library <- function(dir, force = FALSE, dry_run = FALSE) {
  library_name <- basename(normalizePath(dir, mustWork = FALSE))
  out <- file.path(dir, MANIFEST_FILENAME)

  if (file.exists(out) && !force) {
    log_info("Manifest exists, skipping: ", library_name,
             " (use --force to rewrite).")
    return(invisible("skipped"))
  }

  log <- read_run_log(dir)
  if (is.null(log)) {
    log_error(library_name, ": no log file with a Command: line. Not writing a manifest.")
    return(invisible("failed"))
  }
  flags <- parse_command_tokens(log$command)

  # Refuse rather than invent. Every one of the 207 records all of these, so a
  # missing one means something unexpected, not a case needing a default.
  missing <- setdiff(c("pam", "mode", "seq"), names(flags))
  genome <- checkpoint_genome(dir)
  exome <- checkpoint_exome(dir)
  if (is.na(genome)) missing <- c(missing, "assembly (no stage 2 or 3 checkpoint)")
  if (is.na(exome)) missing <- c(missing, "exome (no stage 4 checkpoint)")
  if (length(missing) > 0) {
    log_error(library_name, ": could not recover ", paste(missing, collapse = ", "),
              ". Not writing a manifest.")
    return(invisible("failed"))
  }

  # The filename names what was read; the command line names a path that may no
  # longer exist. Disagreement is worth knowing about, not worth stopping for.
  for (pair in list(list("genome", genome), list("exome", exome))) {
    recorded <- flags[[pair[[1]]]]
    if (!is.null(recorded) && nzchar(recorded) && basename(recorded) != pair[[2]]) {
      log_warn(library_name, ": --", pair[[1]], " records ", basename(recorded),
               " but the checkpoint was written from ", pair[[2]],
               ". Using the checkpoint.")
    }
  }

  table_path <- resolve_path(file.path(dir, "exorcise.tsv"))
  master <- if (file.exists(table_path)) {
    try(tibble::as_tibble(read_table(table_path)), silent = TRUE)
  } else {
    NULL
  }
  if (inherits(master, "try-error")) {
    log_warn(library_name, ": could not read ", table_path, "; counts will be empty.")
    master <- NULL
  }

  resolved <- resolve_mode(flags$mode, function(...) log_warn(library_name, ": ", ...))

  opt <- list(
    outdir = dir,
    pam = flags$pam,
    mode = resolved$mode,
    genome = genome,
    exome = exome,
    infile = flags$infile,
    seq = flags$seq,
    harm = flags$harm,
    control = unwrap_r_vector(flags$control),
    control_type = unwrap_r_vector(flags$control_type),
    expression = flags$expression,
    exprcutoff = flags$exprcutoff
  )

  manifest <- build_manifest(opt, master, existing = read_manifest(out),
                             source = "backfill", version = log$version)

  if (dry_run) {
    log_info(library_name, ": would write ", manifest$chemistry, " / ",
             manifest$assembly, " / ", manifest$n_guides, " guides.")
    return(invisible("dry-run"))
  }

  jsonlite::write_json(manifest, out, auto_unbox = TRUE, pretty = TRUE,
                       null = "null", digits = NA)
  log_info(library_name, ": ", manifest$chemistry, ", ", manifest$assembly,
           ", ", manifest$n_guides, " guides, built by ", manifest$exorcise_version, ".")
  invisible("written")
}


backfill_libraries <- function(lib_dir, force = FALSE, dry_run = FALSE) {
  dirs <- list.dirs(lib_dir, recursive = FALSE)
  if (length(dirs) == 0) {
    stop("No library directories under ", lib_dir, ".", call. = FALSE)
  }
  log_info("Back-filling manifests for ", length(dirs), " libraries under ", lib_dir, ".")

  outcomes <- vapply(dirs, backfill_library, character(1),
                     force = force, dry_run = dry_run, USE.NAMES = FALSE)
  counts <- table(outcomes)
  for (name in names(counts)) log_info("  ", name, ": ", counts[[name]])

  if (any(outcomes == "failed")) {
    stop(sum(outcomes == "failed"), " librar(ies) could not be back-filled.", call. = FALSE)
  }
  invisible(outcomes)
}
