#### The run manifest ####
#
# exorcise.manifest.json records what a run actually did, beside the table that
# run produced. It exists so that nothing downstream has to read a log file.
#
# bin/exorcise.R logs `Command: exorcise <raw args>` before validate_options()
# runs, so the log records what the user typed rather than what exorcise did. A
# --mode it did not recognise falls back to ko, a malformed base editor spec
# falls back to cbe, and the log line still shows the original either way. The
# manifest is built from the same opt that drove the run, after validation, so
# it records the resolved values.
#
# Treat it as a stable interface: manifest_version exists so a reader can tell
# when it is not.


MANIFEST_VERSION <- 1L
MANIFEST_FILENAME <- "exorcise.manifest.json"


# The assembly is the basename of --genome with its extensions removed:
# .../hg38.2bit -> hg38. createGuideDb.R derived this by regex over the log
# line; doing it here means doing it once, where the path is known to resolve.
genome_assembly <- function(genome) {
  if (length(genome) == 0 || !nzchar(genome[[1]])) {
    return(NA_character_)
  }
  sub("\\..*$", "", basename(genome[[1]]))
}


# Only the two organisms the project actually holds assemblies for are named.
# Anything else keeps the assembly as its own answer rather than being guessed
# at, which is what createGuideDb.R did and is the right behaviour to preserve.
assembly_organism <- function(assembly) {
  if (length(assembly) == 0 || is.na(assembly)) {
    return(NA_character_)
  }
  if (grepl("^(hg|hs|hsa|grch)", assembly, ignore.case = TRUE)) return("Human")
  if (grepl("^(mm|mmu|grcm)", assembly, ignore.case = TRUE)) return("Mouse")
  assembly
}


# The chemistry as one canonical token. A numeric --mode is a proximity
# distance, not a chemistry, so it is spelled as one: createGuideDb.R called it
# "Interference" and createLibraryMetadata.R called it NA, and neither is what
# resolve_mode() did with it.
manifest_chemistry <- function(opt) {
  if (is.numeric(opt$mode)) {
    return(paste0("proximity:", format(opt$mode, scientific = FALSE)))
  }
  as.character(opt$mode)
}


# Counts as the library metadata means them: guides are distinct sequences,
# targets are distinct symbols that are not exorcise's own non-targeting
# labels. The sequence test is anchored, unlike createLibraryMetadata.R's
# grepl("[ATCG]+", ...), which passes any string containing one of those
# letters anywhere.
manifest_counts <- function(master) {
  empty <- list(n_guides = 0L, n_targets = 0L,
                guide_length_min = NA_integer_, guide_length_max = NA_integer_)
  if (is.null(master) || !"exo_seq" %in% names(master) || nrow(master) == 0) {
    return(empty)
  }

  sequences <- as.character(master$exo_seq)
  sequences <- sequences[!is.na(sequences) & grepl("^[ACGTacgt]+$", sequences)]
  if (length(sequences) == 0) {
    return(empty)
  }

  symbols <- if ("exo_symbol" %in% names(master)) as.character(master$exo_symbol) else character()
  symbols <- symbols[!is.na(symbols) & !startsWith(symbols, NON_TARGETING_PREFIX)]

  lengths <- nchar(sequences)
  list(
    n_guides = length(unique(sequences)),
    n_targets = length(unique(symbols)),
    guide_length_min = min(lengths),
    guide_length_max = max(lengths)
  )
}


# A scalar for JSON, or null. optparse leaves absent flags as NULL and
# validate_options() empties some of them, so both have to mean the same thing.
manifest_scalar <- function(value) {
  if (length(value) == 0) return(NULL)
  if (is.na(value[[1]])) return(NULL)
  value[[1]]
}


# A JSON array, even of one element. I() stops auto_unbox turning a single
# --control into a bare string, so a reader can treat these as lists always.
manifest_array <- function(value) {
  if (length(value) == 0) return(I(character()))
  I(as.character(value))
}


# version is a parameter rather than EXORCISE_VERSION read directly, because
# the back-fill records the version that built a library years ago, not the one
# doing the reading. A manifest saying 3.1.10 for a library built by 1.5.3 would
# be a lie of exactly the kind this file exists to stop.
build_manifest <- function(opt, master, existing = NULL, source = "run",
                           version = EXORCISE_VERSION) {
  assembly <- genome_assembly(opt$genome)
  counts <- manifest_counts(master)
  now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")

  # first_run_at survives a re-run so that two manifests can be diffed to answer
  # "has anything changed?" without the timestamp being the answer every time.
  first_run_at <- if (!is.null(existing) && !is.null(existing$first_run_at)) {
    existing$first_run_at
  } else {
    now
  }

  list(
    manifest_version = MANIFEST_VERSION,
    manifest_source = source,
    exorcise_version = version,
    first_run_at = first_run_at,
    run_at = now,
    library = basename(normalizePath(opt$outdir, mustWork = FALSE)),
    pam = manifest_scalar(opt$pam),
    mode = manifest_scalar(as.character(opt$mode)),
    chemistry = manifest_chemistry(opt),
    assembly = manifest_scalar(assembly),
    organism = manifest_scalar(assembly_organism(assembly)),
    genome = manifest_scalar(opt$genome),
    exome = manifest_scalar(opt$exome),
    infile = manifest_scalar(opt$infile),
    seq = manifest_scalar(opt$seq),
    harm = manifest_scalar(opt$harm),
    control = manifest_array(opt$control),
    control_type = manifest_array(opt$control_type),
    expression = manifest_scalar(opt$expression),
    exprcutoff = manifest_scalar(opt$exprcutoff),
    n_guides = counts$n_guides,
    n_targets = counts$n_targets,
    guide_length_min = counts$guide_length_min,
    guide_length_max = counts$guide_length_max
  )
}


read_manifest <- function(path) {
  if (!file.exists(path)) return(NULL)
  parsed <- try(jsonlite::read_json(path, simplifyVector = TRUE), silent = TRUE)
  if (inherits(parsed, "try-error")) {
    log_warn("Could not read the existing manifest at ", path,
             "; it will be replaced.")
    return(NULL)
  }
  parsed
}


write_manifest <- function(opt, master, paths, source = "run",
                           version = EXORCISE_VERSION) {
  path <- file.path(opt$outdir, MANIFEST_FILENAME)
  manifest <- build_manifest(opt, master, existing = read_manifest(path),
                             source = source, version = version)

  jsonlite::write_json(manifest, path, auto_unbox = TRUE, pretty = TRUE,
                       null = "null", digits = NA)
  log_info("Wrote the run manifest to ", path, ".")
  invisible(path)
}
