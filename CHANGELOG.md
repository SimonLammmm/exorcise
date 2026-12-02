# Changelog

## 3.1.10

### Added

- **`exorcise` writes a run manifest.** `exorcise.manifest.json` lands in
  `--outdir` beside `exorcise.tsv`, recording what the run actually did: the
  resolved chemistry, the assembly and organism, the PAM, the controls, and the
  guide and target counts.

  It exists because the only previous record of any of this was the log line
  `Command: exorcise <raw args>`, which `bin/exorcise.R` writes *before*
  `validate_options()` runs. That line records what was typed, not what ran: a
  `--mode` exorcise did not recognise falls back to `ko` and a malformed base
  editor spec falls back to `cbe`, and the log shows the original either way.
  The manifest is built from the same `opt` that drove the run, after
  validation. Nothing downstream needs to read a log file again.

  Writing it carries `first_run_at` forward from any manifest already there and
  refreshes only `run_at`, so two manifests can be diffed to answer whether
  anything has changed.

- **`exorcise-manifest` back-fills a manifest for a library that already
  exists**, read-only apart from the manifest itself, reconstructing the run
  from the checkpoint filenames, the output table and the log.

  Its command line is parsed by taking every token up to the next `--flag`
  rather than the single token after it. That matters: across the libraries
  here `--infile` spans more than one token in 19 of them, `--control` in 36 and
  `--outdir` in 10, so a single-token rule silently truncates a path or a
  control pattern. It also recovers a `--mode` that is the last argument on the
  line, which the old metadata script's regex could not.

  Assembly and exome come from the checkpoint filenames rather than from
  `--genome` and `--exome`, because the filenames name the files the run read
  while the recorded paths may no longer resolve. It refuses rather than
  invents: a library missing a flag is reported, not defaulted.

### Changed

- **Outputs are written gzipped.** `write_table()` and `write_fasta()` now write
  `<name>.gz`, and the PSL BLAT produces is compressed once BLAT returns.
  Compressing was a manual step after a run until now, which is how one library
  came to hold a 100 MB uncompressed `exorcise.tsv` that the step had simply
  been forgotten for. Where an uncompressed file of that exact name is already
  present it is overwritten in place rather than a second file being left beside
  it, and `resolve_path()` globs, so every reader finds either form.

- **A re-run over a finished library is a no-op.** The exorcised library is now
  checkpointed like every other stage: present and non-empty means it is left
  alone unless `--force` is given. It used to be overwritten unconditionally and
  uncompressed, so a re-run left `exorcise.tsv` beside the `exorcise.tsv.gz`
  nearly every library holds -- and anything matching `exorcise.tsv*` then read
  that library twice, from two files that need not agree. The alignment and
  exome checkpoints are reused either way; delete the output directory to redo
  those.


- **Building an image and publishing it are now separate steps.**
  `build-and-push.sh native ARCH` built with `--push`, so the only way to see
  whether an image was any good was to publish it first. A tag that has been
  pushed cannot be taken back; an image in the local store can be tested,
  rejected and rebuilt as often as you like.

  `build ARCH` now builds with `--load` and leaves the result in the local image
  store, publishing nothing. `push ARCH` publishes a tag already built, and
  refuses with the build command to run if it is not there. `native ARCH` is
  both in one step, unchanged, for when the build is already known to be good.
  A release is `build` then `push` for each architecture, then `manifest`.

  `build` switches to the `docker-container` builder when the target is not the
  host architecture, because the default builder cannot export a foreign image
  into the local store.

  `save ARCH` no longer pulls unconditionally. It needs the image locally and
  `build` leaves it there, so it now pulls only when the image is absent --
  after an older push-only build, or when saving one built on another machine.

  `emulated` still builds and pushes in one step, which the help now says.

### Fixed

- **Chronos and manual analyses no longer invent significance statistics.**
  `stat` has five value columns -- `score`, `fdr`, `fdr10`, `pos_p`, `neg_p` --
  and the database build filled all five for every method. Chronos estimates no
  significance at all, so its gene effect was copied into the four significance
  columns; a supplied ("manual") table carries one p-value, which was copied
  into all four of them.

  Nothing in the database said so. `fdr <= 0.05` on a Chronos screen read as a
  significance threshold and selected every gene whose effect happened to be
  below 0.05, and `fdr10` was the gene effect rather than `-log10(fdr)`. In the
  two datasets built with this, `score`, `fdr`, `fdr10`, `pos_p` and `neg_p`
  were the identical value in 200,000 of 200,000 sampled Chronos rows.

  Each `AnalysisType` now declares the columns it produces, in `reports`, and
  `_select_stat_columns` writes NULL to the rest:

  | method | score | fdr | fdr10 | pos_p | neg_p |
  |---|---|---|---|---|---|
  | MAGeCK | Log2(FC) | FDR | -log10(FDR) | p | p |
  | DrugZ | NormZ | FDR | -log10(FDR) | p | p |
  | Chronos | gene effect | NULL | NULL | NULL | NULL |
  | Manual | supplied score | NULL | NULL | p, if score > 0 | p, if score < 0 |

  A supplied p-value is evidence about the effect its score describes, so it is
  written to the one-sided column for that direction and the other is left
  empty; a score of exactly zero names no direction and its p-value is written
  to neither. Nothing corrects a supplied p-value for multiplicity, so `fdr`
  and `fdr10` stay empty for it.

  Existing databases keep the broadcast values until they are rebuilt. CRAVE
  6.0.2 masks them by method on read, so it reports the same thing either way.

## 3.1.9

### Fixed

- **Chronos tables carried comparisons the workbook never declared.** 3.1.8
  removed the case where a control was compared against itself. That was one
  symptom of a wider fault, and this is the rest of it.

  Chronos reports one row per trajectory, so `tabulate_chronos` maps those rows
  back to sample names through the workbook's Trajectory column. A trajectory is
  one arm followed over time, so its value is shared by every sample on it, and
  the mapping is one-to-many: every sample sharing a trajectory with one Chronos
  modelled got a column, whatever the workbook asked for. Across the screens to
  hand that produced undeclared comparisons in 41 of them, in two shapes --
  samples named in no comparison at all appearing anyway, including ones whose
  names say they were not meant to be used, and samples that are perfectly valid
  but paired with a control they were never declared against.

  `ctrl_map`, the comparison map the pipeline assembles, has been passed to the
  tabulators since the crispr_tools merge. Every one of them accepted it and
  none read it. `tabulate_chronos` now does: where the map names the control,
  its declared treatment samples are the whole of what belongs in that model's
  columns, and anything else is dropped and logged. Where the map does not cover
  the control -- an older results directory, or a tabulation run without one --
  nothing is assumed beyond the case that is wrong on its own terms, a control
  compared against itself, so 3.1.8's behaviour remains the floor.

  Putting `Unused` in the Trajectory column also stops this, by breaking the
  match, and remains worth doing because a sample that should not be analysed
  should not carry a trajectory. It is no longer what stands between a stray
  Trajectory entry and a wrong comparison in the output.

  MAGeCK and DrugZ were never affected: they take their comparisons from result
  filenames, which name both sides.

- **MAGeCK and DrugZ tables now carry only the comparisons the workbook
  attests.** Results accumulate on disk. Edit a workbook and re-run without
  clearing the results directory and the files describing the previous shape of
  the screen are still there, named after comparisons the workbook no longer
  makes. All three tabulators find their inputs by globbing the results prefix,
  so those files were read and their comparisons tabulated, and from there they
  reached the database as statistics that no metadata describes: nothing names
  them in Experiment or Comparison details, because nothing in the workbook
  names them at all.

  The control map now decides for MAGeCK and DrugZ as it already did for
  Chronos. A comparison the map does not attest is named in a warning and left
  out of the table rather than carried forward quietly, so a re-run over an
  uncleared directory reports what it found instead of silently widening the
  database. Clearing the results directory before re-running is still the way to
  avoid this; the change makes failing to do so visible.

  The two tabulators do not spell a comparison the same way -- MAGeCK strips
  every dot out of the filename it parses, DrugZ strips only the separator -- so
  the attested labels are put through whatever the reading tabulator did before
  they are compared. Comparing them raw would make every comparison on a screen
  whose sample names contain dots look unattested.

  Where no control map is available, nothing is excluded: an absent map means
  nothing can be concluded, not that nothing is attested.

- **The control maps of several groups are no longer collapsed to the last
  one.** `run_analyses` recorded the map for tabulation with
  `ran[key] = control_map` inside the per-group loop, so where a method ran on
  more than one control group only the final group's map survived to be
  tabulated. Nothing read the map, so nothing noticed. It is now accumulated
  across groups, which it had to be before `tabulate_chronos` could restrict
  anything to it -- otherwise every earlier group's comparisons would have been
  dropped as undeclared. No screen here runs Chronos on more than one group, so
  this corrects a hazard rather than an observed fault.

## 3.1.8

### Fixed

- **Chronos tables carried a comparison of each control against itself.** One
  screen here produced 15 comparisons, of which 3 were
  `<control>-<control>`, one per control group. MAGeCK and DrugZ were
  unaffected and show no such column.

  Chronos identifies a trajectory by its Trajectory value rather than by sample
  name, so `tabulate_chronos` maps those values back to samples through the
  workbook. A trajectory is one arm followed over time, so its Trajectory value
  is shared by every sample on it -- the t0 included. Mapping back therefore
  returned the control as well as the later timepoints, and the control got a
  column of its own.

  Nothing in it was a comparison of the control with itself. `call_chronos_batch`
  sets the control's `cell_line_name` to `pDNA`, so Chronos never models it as
  an endpoint. What the column actually held was a duplicate of another
  comparison in the same table: on the screen here, each `<control>-<control>`
  column was identical to that control's untreated arm, carried over by the
  merge and relabelled. So this was not a harmless extra column but a second
  copy of a real result under a name nothing else would match, which a database
  built from these tables would have counted twice.

  Those columns are now dropped, and the remaining comparisons are unchanged:
  on the screen here the other 12 columns are identical before and after.
  MAGeCK and DrugZ take their comparisons from result filenames, which name
  both sides, which is why only Chronos could do this.

- **A gzipped Chronos model was invisible to the tabulator.** `tabulate_chronos`
  tested for `gene_effect.hdf5` with a bare `os.path.exists` and skipped the
  level when only `gene_effect.hdf5.gz` was there -- before `read_chronos`, which
  expands a gzipped model itself, was ever reached.

  A finished result is routinely gzipped afterwards, and the two halves of the
  pipeline then disagreed about whether it existed: `call_chronos_batch` looks
  through `maybe_its_gz`, so it reported the result as already present and
  skipped recomputing it, and the tabulation step that followed reported that no
  comparison had produced anything and wrote an empty table. Gunzipping the
  models by hand made the same run tabulate normally, which is the tell. The
  check now goes through `maybe_its_gz` as well.

  MAGeCK and DrugZ were unaffected because they are read with pandas, which
  decompresses by extension.

## 3.1.7

### Fixed

- **`exorcise-database` was killed outright when a collection contained a very
  large screen.** `insert_records` built one ORM object per row and handed the
  whole list to `session.add_all`. With `tabulate_statistics` returning a
  DataFrame, `to_dict(orient="records")` turning all of it into dicts, and then
  one ORM object per dict, an experiment existed three times over in memory
  before a single row reached SQLite.

  That is affordable for most screens and not for all of them. One screen here
  has 21,107,459 statistics rows -- about 420 comparisons across 27,000 genes,
  for two methods -- and processing it alone took the container from 14.5 GiB to
  the 22.94 GiB it was allowed, at which point the Linux OOM killer sent
  SIGKILL. A killed process does not raise, log, roll back or clean up, which is
  why this looked like the command quietly stopping: no traceback, nothing from
  Docker, and a part-written `database.db` left behind beside its rollback
  journal. `docker inspect` is where it shows up, as `OOMKilled=true` and exit
  code 137.

  Rows now go in through a SQLAlchemy Core bulk insert, in chunks of
  `INSERT_CHUNK_SIZE`, and `iter_frame_records` materialises the dicts a chunk
  at a time instead of all at once. No ORM object is built at any point. On the
  same 21-million-row screen, resident memory is flat at about 2.5 GiB for the
  whole insert rather than climbing until the process dies, and peak memory no
  longer depends on how large the biggest experiment is.

  Batching the workbooks across several invocations would not have helped, since
  the peak came from one experiment rather than from their accumulation; a batch
  containing that screen would have failed on its own.

  The single commit in `write_db_files` is deliberately unchanged, so a build is
  still all or nothing.

- **NaN values are now written as NULL rather than having their key dropped.** A
  bulk insert compiles one statement per chunk and binds every row to it, so the
  rows in a chunk have to agree on their columns; dropping a key per row gave a
  different set for each. Dropping it was there to let column defaults apply, and
  no column in the schema declares a default, so a missing key and an explicit
  None both reach the database as NULL. No stored value changes.

## 3.1.6

### Removed

- **The bundled exome is no longer copied into the Docker image.** `data/` was
  copied to `/exorcise/data/`, but no documented run ever read it: every example
  passes `--exome` as a path under the bind mount at `/data`, so the exome that
  got used was always the one in the user's own working directory. The copy in
  the image was a duplicate that nothing referenced and that could only drift
  from the repository.

  `data/` stays in the repository, and is still where the examples point. Users
  who work only from the image and have no exome of their own now download one;
  the Docker Hub README gives the URL alongside the genome.

  No code path is affected. Nothing in `R/`, `bin/`, `py/` or the entrypoint ever
  defaulted to `/exorcise/data`, and `--exome` has always been required.

### Fixed

- **Chronos was being given guides that target olfactory receptor genes as
  negative controls.** Both control patterns carried `.*_OR\d.*`, inherited
  from crispr_tools, for libraries that name their cutting controls after
  olfactory receptors. Exorcise writes the gene symbol into `exo_id`, so against
  an exorcised library that pattern matched every guide targeting a real
  olfactory receptor gene, of which the human genome has about 400.

  Negative controls are guides Chronos is told produce no phenotype. It
  normalises the readcounts so their medians line up against the pDNA samples
  and estimates excess variance from them, so a set full of targeting guides
  does not merely waste the estimate, it distorts the fit. In the screens to
  hand it matched 6247 guides in one, 2637 in another, 2615 in a third -- all of
  them OR4F3, OR51B5, OR2I1P and the like -- and in every case the pattern fired
  only as a false positive. Where a library also declared genuine non-targeting
  controls, those were diluted with the OR guides rather than used on their own.

  `.*_Cutting\d.*` stays. It matches declared controls, labelled `Cutting1_1`
  and so on in the gene column, and no gene symbol collides with it.

- **A negative control set Chronos rejected meant the fit continued with no
  controls at all.** The candidate sets are now tried in turn -- non-targeting
  controls declared by the library, then declared cutting controls, then
  Exorcise's own unmapped-guide labels -- and the first Chronos accepts is used.
  They are kept apart rather than merged because they are different claims about
  a guide and Chronos does not take them interchangeably. One screen here
  demonstrates it: Chronos rejects its 3790 declared non-targeting controls as
  something it cannot normalise with, and then fits perfectly well on the 5443
  guides Exorcise marked as unmapped. Under the old code that first rejection
  ended the matter and the screen produced nothing.

- **Control sets too small to fit with were used anyway.** Chronos raises
  "Fewer than 20 negative control sgRNAs remaining" rather than fit with fewer
  than 20, so a smaller set is worse than none: it costs the fit that would
  otherwise have run on Chronos's default excess variance. One screen here
  offered 5, took them, and lost Chronos entirely. Sets below
  `CHRONOS_MIN_NEGATIVE_CONTROLS` are now passed over, and the shortfall is
  reported.

- **Two of the three attempts to fit without negative controls could never have
  succeeded.** Excess variance has to be supplied explicitly on that path --
  Chronos estimates it from negative controls, and there are none -- so the two
  attempts that omitted it always failed with `excess_variance was passed as
  dict without key for 'default'`. They only added that message to every failure
  report. What remains is the attempt that supplies the value, and a retry
  without `initial_screen_delay` for a Chronos too old to accept it.

- **A failure to fit is now attributed to the right thing.** The advice printed
  after an unsuccessful fit always pointed at the negative controls. When
  Chronos raises "estimated efficacy outside bounds" it has rejected the
  screen's own fold changes -- in at least one replicate the guides that deplete
  most across the group do not deplete at all -- and relabelling controls cannot
  change that. The two cases now say different things.

- **Sparse negative controls are reported before Chronos chokes on them.** How
  well the control guides were actually sequenced is now checked against the
  counts file, before any pseudocount is added, and a set mostly missing from
  the samples is called out. This has to happen before the pseudocount: adding
  one turns an undetected guide into a guide reading exactly the pseudocount,
  indistinguishable from a real low count by the time Chronos sees it. One
  screen here offers 80 non-targeting controls of which 1 is detected in every
  sample; another offers 7049 of which none are. Chronos rejects both, with a
  paragraph about normalisation that never mentions the counts.

- **An empty results table is no longer silent.** When every comparison fails,
  the tabulation step still writes the table, and a method that produced nothing
  left behind a file that looked like a result: the database build reads an
  empty table as "this method contributed nothing" rather than as an error, and
  the pipeline exits 0. It now warns once, naming the file, at the point it is
  known.

- **The image's permission check no longer names a file the image does not
  have.** That check exists to fail the build rather than ship an image that
  only root can read, and it listed the bundled exome. With the exome no longer
  copied, `stat` on it failed, and because the check runs under `set -e` inside
  a bare assignment, the build aborted on a `stat: cannot statx` that said
  nothing about the real cause. The exome is off the list; the rest of it, which
  is what guards Singularity and `docker run --user`, is unchanged.

### Documentation

- A Docker Hub README, `docker/README.dockerhub.md`, trimmed to that audience
  and to Docker Hub's 25,000 byte limit. It drops the conda, source install,
  repository layout and versioning sections, says what the image does and does
  not contain, notes that `example/` is not copied, and gives the `curl` lines
  for the genome and the exome. `README.md` remains the full documentation.

## 3.1.5

### Fixed

- **Chronos raised `NameError: name '_mask_outgrowths' is not defined` on
  every screen.** 3.1.4 replaced the direct `chronos.nan_outgrowths(...)` call
  in `_fit_chronos` with a call to a new `_mask_outgrowths` helper, but the
  helper itself never made it into the file: the call site was added and the
  definition was not. Nothing caught it, because the name is only resolved when
  the line runs, and the line runs only once Chronos is already underway —
  past workbook parsing, past the counts read, past the sequence map, and
  after the log has reported the negative controls it found. `python -m
  py_compile` is happy with it.

  This affected **every** Chronos run in 3.1.4, not a particular library or
  workbook. MAGeCK and DrugZ were unaffected, as was the database build.

  The helper is now present, with the behaviour 3.1.4's changelog described:
  outgrowth masking is skipped only when the library has one guide per gene
  *and* every trajectory has a single late replicate, and a `ZeroDivisionError`
  out of `nan_outgrowths` is caught and downgraded to a warning so the fit
  continues on unmasked counts.

  Anyone who pulled the 3.1.4 image should replace it; 3.1.4 cannot have
  produced a wrong Chronos result, only no result at all.

## 3.1.4

> Superseded by 3.1.5, which fixes a crash that made this version's Chronos
> unusable. Use 3.1.5 or later.

### Added

- **`manual` is now a real method rather than something the pipeline tolerates
  by accident.** A manual screen's gene-level scores and p-values are produced
  outside this pipeline and supplied as a finished
  `tables/result.manual_table.csv`; the workbook exists to carry the metadata
  the database build needs. Previously the only way to get one through was to
  keep an empty dummy counts table next to it, and nothing checked that the
  supplied table had anything to do with the workbook describing it.

  Methods are now split into `COUNTS_ANALYSES` (mageck, drugz, chronos), which
  read a counts table, and `SUPPLIED_ANALYSES` (manual), which do not.

  - **No counts table is required when every method is supplied.** Both the
    pipeline and the database build skip the counts file entirely: the Counts
    file cell may be blank, and if it does name something, that name is
    ignored rather than resolved. The dummy file is no longer needed. Where a
    workbook mixes manual with a computed method, the counts table is still
    required, for the computed method's sake.
  - **Nothing is run, written or overwritten for a supplied method.** No
    `manual/files/` working directory is created, and the tabulation step
    leaves the supplied table alone instead of writing over it.
  - **The supplied table is validated instead.** Checked by both
    `exorcise-analyse` and `exorcise-database`, since either may be the only
    one the user runs, and all problems are reported together rather than one
    at a time:
    - the table exists where the method says it will, and parses as the
      double-headered CSV the tabulators write;
    - its comparisons match the workbook's Control groups **exactly**, in both
      directions — a comparison in the workbook but not the table, or in the
      table but not the workbook, is an error;
    - no comparison is defined twice in Control groups;
    - every comparison carries both `score` and `pval`, each exactly once
      (these are what `database.build._select_stat_columns` reads back out);
    - no column is missing its statistic on the second header row;
    - the gene index has no blanks, no duplicates and is not empty.

### Fixed

- **A `-` in a sample name was rejected for workbooks that could never be
  affected by one.** The restriction exists because the analysis functions join
  a comparison into a filename with `-`, and the tabulators rewrite that joiner
  with a plain `str.replace`, which would eat a hyphen inside a name. Neither
  happens for a supplied method: its table is matched by exact string and never
  rewritten. The check now applies to the samples a computed analysis could
  actually name. A manual-only workbook whose sample labels embed a range, in
  the style of `..._1-24h_DDR`, no longer has to be renamed to satisfy a rule
  that does not apply to it. Every workbook in a 262-workbook test collection
  gives the same accept/reject outcome as it did in 3.1.3.

- **An unknown method name passed validation whenever `--counts` named a
  file.** The check sat inside the branch of `_check_counts_files` taken only
  when no counts file was given on the command line, so `--counts
  some/file.tsv` skipped it. It is now `_check_methods`, called unconditionally.

- **Chronos crashed with `AttributeError: 'int' object has no attribute
  'encode'` on libraries whose guides are numbered rather than named**, that
  is, whose counts file identifies guides as `1, 2, 3, ...` rather than by a
  textual ID. Pandas types a column of bare numbers as
  `int64`, so the readcounts frame handed to Chronos had integer column labels,
  and `chronos.model.write_hdf5` calls `.encode("utf8")` on them. The model had
  already been fitted by that point, so the whole fit was lost at the save step.

  Counts tables are now read through a new `read_counts()` helper that forces
  the first two columns — the guide and the gene — to text, by name so that it
  applies whether or not the caller reads the guide column as the index. Count
  values and their dtypes are untouched.

  Two silent bugs went with it, both fixed by the same change:

  - Negative controls are matched as strings, so on these libraries the control
    sgRNA IDs never matched the integer guidemap and Chronos fell back to its
    default excess variance.
  - `pseudocount` is added to every non-object column, which included the guide
    IDs. Only bites when a workbook sets a pseudocount above 1, but it would
    have renumbered the library rather than adjusting the counts.

- **Chronos was being given one replicate per sample.** `_chronos_sequence_map`
  built its table by merging three per-replicate frames on `sample` and then
  calling `drop_duplicates(subset=["sample"])`, which kept a single replicate
  and discarded the rest. The merge was also a cross product, so the surviving
  row's day and trajectory came from an arbitrary pairing rather than from that
  replicate. Chronos models counts at the replicate level, so this halved or
  worse the data every model saw: in one screen with 31 replicates, Chronos
  received 11.

  The table is now built directly, one row per replicate, taking the day and
  trajectory from the sample (both are sample-level properties, and some
  workbooks fill them in on only one replicate row). Replicates with no readable
  `Days grown` are still dropped, and now counted in the log.

  Across the 226 screens in a test collection that run Chronos, this
  takes it from 17,946 replicates to 37,840 — **2.11x**, with 19,894 previously
  discarded. 16 screens are unchanged because they genuinely have one replicate
  per sample. Every replicate name was checked to resolve to a real column in
  its counts file.

  Inherited from crispr_tools, so this changes every Chronos result produced to
  date. Regenerate rather than mixing old and new output.

  It also removes the cause of the crash above: with all replicates present,
  none of the four one-guide-per-gene screens has a group left where every
  trajectory has a single late replicate. The guard stays as a backstop.

- **Chronos crashed with `ZeroDivisionError` on a one-guide-per-gene library
  whose group has a single late replicate per trajectory.** Occurs where the
  first fromstart group trains and saves normally and the second dies before
  training:

  ```
  File "chronos/model.py", line 475, in nan_outgrowths
      print("found %i outgrowths, %1.1E of the total"
            % (len(bad_rows), len(bad_rows)/len(lfc_stack)))
  ZeroDivisionError: division by zero
  ```

  `nan_outgrowths` finds outgrowths by comparing a guide against its peers
  within a trajectory, discarding first every case with only one guide *and*
  one replicate. This library has 5887 guides for 5887 genes, so a group whose
  trajectories each have one late replicate leaves nothing behind, and Chronos
  divides by the length of the empty table. It is a missing guard upstream, not
  a problem with the screen.

  Outgrowth masking is skipped when both conditions hold, with a
  `ZeroDivisionError` handler as a backstop. Nothing is maskable in that
  situation, so no result changes and the model trains as it otherwise would.

## 3.1.3

### Fixed
- **tabulate_chronos**: Handle failed Chronos group fitting gracefully. When Chronos fails to fit a group (e.g., due to negative control efficacies outside acceptable bounds), the tabulation code no longer crashes with "cannot reindex on an axis with duplicate labels". Missing or corrupted `gene_effect.hdf5` files are now skipped, and index mismatches during result merging are handled safely. Allows `exorcise-analyse` to complete successfully and produce output tables for successful groups even when some groups fail to converge.

## 3.1.2

### Fixed

- The image was unusable under Singularity, and under `docker run --user`:

  ```
  $ singularity run exorcise_3.1.1_amd64.sif
  bash: /exorcise/docker/entrypoint.sh: Permission denied
  ```

  `COPY` preserves the modes of the build context. A checkout on macOS is
  commonly `600`/`700`, and `chmod +x` with the default umask turns `700` into
  `711` — executable by anyone, readable only by root. Docker never showed this
  because the container runs as root. Singularity runs as the invoking user, and
  a shell script has to be *read* by its interpreter, not merely executed, so it
  fails immediately.

  It was not only the entrypoint: `R/*.R` were `600` and `data/*.gz` were `700`,
  so nothing under `/exorcise` was readable by an unprivileged user. `exorcise`
  itself would have failed to source its own modules even with the entrypoint
  bypassed.

  The image now runs `chmod -R a+rX` over `${EXORCISE_HOME}` and sets the
  scripts to `0755`, and a build step asserts that a representative file of each
  kind is world-readable, so a future build fails rather than shipping an image
  only root can use.

  This needs a version bump and a rebuild: `exorcise_3.1.1_amd64.sif` as already
  distributed still has the problem. Until then, `singularity exec` with the
  console script bypasses the entrypoint and works, which is what
  `scripts/exorcise-analyse.sbatch` does.

## 3.1.1

### Added

- The database is now indexed for the queries downstream tools actually make.
  `stat`'s primary key is ordered `(comparison_id, gene_id, analysis_type_id)`,
  so anything that asks about one gene across many comparisons could not use it
  and scanned the whole table. Two indexes are created once the rows are in:

  | Index                 | Columns                          |
  |-----------------------|----------------------------------|
  | `crave_idx_stat_gene` | `gene_id, analysis_type_id`      |
  | `crave_idx_stat_type` | `analysis_type_id, comparison_id`|

  On CRAVE's own example database this turns a gene lookup from `SCAN stat`
  into `SEARCH stat USING INDEX crave_idx_stat_gene`.

  The names are CRAVE's, matched deliberately. CRAVE builds these itself when
  they are absent, identifying them by exactly these names, so a database
  indexed here means it finds them present and skips a build that takes minutes
  on a large dataset. It also cannot build them at all when the dataset
  directory is mounted read-only, which is the usual way to deploy it, so for
  those deployments indexing here is the only way the queries are ever fast.

  Indexes are built after the statistics are written rather than declared on the
  table. Declared, SQLAlchemy would create them before any rows existed and
  every insert would pay to maintain them; built afterwards it is one sort.

- `exorcise-database --reindex --out-dir DIR` adds any missing index to an
  existing database and changes nothing else, for databases built before this
  release. Adding to or updating a database does the same thing on the way
  through, so a database also gets fixed simply by being used. Both are
  idempotent and report what they found.

  `ANALYZE` is run after creating indexes, without which SQLite's planner may
  not know they are worth using.

- Which indexes are required is declared in one place, `REQUIRED_INDEXES` in
  `database/schema.py`. Adding one there is enough; the check, the creation and
  the reporting all read from it.

### Fixed

- Chronos found no negative controls in any library that names them in the gene
  column rather than the guide column, which is most libraries counted against
  their own design. It only ever searched the guide column, so a library with
  guide IDs like `ID_1` and genes like `Non-targeting1` yielded nothing, and
  every Chronos run fell back to its no-negative-controls path. Both columns are
  now searched.

  This is longstanding, inherited from crispr_tools, not new in 3.x.

  Note that Chronos scores produced with negative controls are **not directly
  comparable** with scores produced without them: excess variance is now
  estimated from the controls rather than left at Chronos's flat default of
  0.02. Earlier Chronos output should be regenerated rather than mixed with new
  output.

- The no-negative-controls path failed outright with "excess_variance was passed
  as dict without key for 'default'" on current Chronos, so a screen genuinely
  without controls got no Chronos result at all. This worked under exorcise 1.6
  and broke without any change on our side, because `crispr_chronos` is the one
  unpinned dependency. The fallback now tries supplying the default excess
  variance explicitly, then the previous forms, and reports every attempt if all
  fail rather than a single opaque message.

- An empty set of negative controls is no longer handed to Chronos only for it
  to reject it. Roughly fifteen seconds per comparison was spent building a model
  that could not be fitted, and it logged as though the controls were faulty
  rather than absent.

### Changed

- `env/exorcise-py.yaml` documents why `crispr_chronos` being unpinned is a
  hazard, and how to pin it. It is still unpinned: the working version could not
  be determined from the files here.

## 3.1.0

### Added

- `exorcise-database --remove` removes experiments from a database, restoring
  the capability that `crispr-screen-viewer remove` provided before 3.0.0. The
  underlying functions were carried over in 3.0.0 but nothing reached them.

  Targets may be given either as analysis workbooks, in which case the
  experiment ID is read from the workbook's "Experiment name", or as experiment
  IDs directly. Workbooks are usually what you have to hand, since that is what
  the experiment was added with; IDs are what `experiments_metadata.csv.gz`
  lists, and what the old command took.

  ```bash
  exorcise-database --remove --out-dir db/ my-screen.xlsx
  exorcise-database --remove --out-dir db/ my-experiment-id
  ```

  Removal asks for confirmation, subject to the same rules as replacing a
  database with `--new-db`: the prompt only appears when stdin is a terminal,
  and `--force-overwrite` skips it. Without either, it refuses rather than
  proceeding. Experiments named but absent from the database are reported and
  skipped rather than being treated as an error.

  Statistics rows and both metadata tables are pruned. Gene records are left
  alone, since they are shared between experiments and hold no per-experiment
  data.

- `crispr-screen-viewer remove DB_DIR EXP_ID...` works again, with a deprecation
  warning, and is translated to
  `exorcise-database --remove --out-dir DB_DIR EXP_ID...`. The old form took the
  database directory as its first positional argument, so this needed argument
  rearrangement rather than the argument-stripping the other deprecated names
  use; `deprecation.py` now supports per-subcommand translation.

- `crispr-screen-viewer launch`, `genes` and `test` now fail with a message
  saying they went with the Dash web viewer in 3.0.0, rather than being passed
  through to `exorcise-database` as if they were arguments.

- `read_experiment_id()` reads an experiment's name from a workbook's
  "Experiment details" sheet alone. Removing an experiment needs nothing else,
  and should not fail because some sheet it will never consult is malformed.

### Changed

- The project version is now written down once, in the `VERSION` file at the
  root. Releasing means editing that file and nothing else. It had been repeated
  in four places — `bin/exorcise.R`, `bin/exorcise-trace.R`, `py/pyproject.toml`
  and `py/exorcise_screens/__init__.py` — of which only `pyproject.toml` was
  load-bearing for the image tag, so the others could drift unnoticed until
  `exorcise --version` disagreed with the tag it shipped under. They had already
  drifted once: `bin/exorcise.R` reached 3.0.1 while everything else said 3.0.0.

  Both R entry points read it through `R/version.R`, the Python package through
  `exorcise_screens.__version__`, `pyproject.toml` derives the package version
  from that attribute, and `docker/build-and-push.sh` reads the file directly.

- `bin/exorcise.R` locates its installation root rather than its `R/` directory,
  since it now needs both the modules and the version from there. `exorcise-trace`
  gained the same lookup; it sources only `R/version.R`, which depends on nothing,
  so it still does not load the Bioconductor stack.

### Fixed

- `--remove` together with `--new-db` is rejected, rather than silently letting
  one win.

## 3.0.0

crispr_tools and crispr_screen_viewer are no longer pulled from GitHub at build
time. Both have been absorbed into this repository as a single Python package,
`exorcise_screens`, holding only the functionality the toolchain actually
invokes. The Docker image now builds from the working tree.

### Commands renamed

Every old name still works and does the same thing. Each prints a warning naming
its replacement.

| Was                             | Now                 |
|---------------------------------|---------------------|
| `exorcise`                      | `exorcise`          |
| `ntByCycle`                     | `exorcise-trace`    |
| `count_reads`                   | `exorcise-count`    |
| `crispr_pipeline`               | `exorcise-analyse`  |
| `crispr-screen-viewer database` | `exorcise-database` |

The mapping is declared once, in `py/exorcise_screens/deprecation.py`, and is
used by the CLI, the shell wrappers and the Docker entrypoint alike.

### Removed

- The Dash web application: `launch`, `screen_explorer`, `multiscreen_gene_viewer`,
  `comparison_maker`, `selector_tables`, `shared_components`, `legal` and the
  `assets/` tree. With them go the `dash`, `dash-bootstrap-components`,
  `dash-bio`, `plotly` and `flask` dependencies. The database builder only ever
  needed eight small helpers out of `functions_etc.py`, none of which touch
  Dash; a single top-level `from dash import html` was dragging the entire web
  stack into every `crispr-screen-viewer database` run.
- The `launch`, `genes`, `remove` and `test` subcommands of
  `crispr-screen-viewer`. Only `database` is carried over.
- Modules unreachable from any entry point: `jacks_tools`, `plotting`, `qc`,
  `sample_down`, `pipeline_to_viewer`, `exp_class`, `tests`, `tsts`,
  `update_gene_table`, `dataset.DataSet`.
- JACKS support. It was already behind a `try/except ImportError` with a stub
  that raised, and `call_jacks` had no reachable caller.
- About 7,000 of the roughly 11,800 Python lines, none of it reachable from
  `count_reads`, `crispr_pipeline` or `crispr-screen-viewer database`.
- `fuzzyTwoLists`, a committed Go binary, and `fuzzyTwoLists.go`. See below.
- Dependencies no longer needed: `statsmodels` and `xlsxwriter` (used only by
  dead code), `scikit-learn` (declared but never imported anywhere, in either
  package), `pyaml` (only reached through `exp_class`, itself dead), and the
  `plotting` and `depreciated` extras. The latter declared `yaml`, which is not
  the PyPI name for PyYAML, so it could never have installed.

### Fixed

- `count_reads --allow-mismatch` could not work in the Docker image. It shelled
  out to `fuzzyTwoLists`, which was committed as a Mach-O x86_64 macOS build and
  so would not execute on Linux or Apple silicon. It has been reimplemented in
  Python: each library guide is expanded into the set of sequences one
  substitution away, so matching is a dictionary lookup rather than an
  all-against-all comparison. The old version also wrote three temporary files
  into the working directory and never removed them, so two concurrent runs in
  one directory corrupted each other.
- `call_mageck` built its command as a string and ran it with `shell=True`, with
  no quoting. A sample name or path containing a space or a shell metacharacter
  would break the command or inject into it. The command is now an argument list.
  The reason `shell=True` appeared necessary was that keyword arguments were
  being assembled as single strings containing a space, so each arrived as one
  argv element; they are now split properly.
- MAGeCK's exit status was ignored, so a failed comparison looked like a
  successful one until the tabulation step failed to find its output.
- `run_analyses` required `days_grown` and `cell_line_hash` positionally, but
  only `AnalysisWorkbook` produces them, so any JSON configuration raised a
  `TypeError`. They now default to empty, which is what a non-Chronos run wants.
- Result tabulation ran inside the per-analysis loop and used whichever
  `ctrl_map` had last leaked out of the inner loop over control groups. It now
  runs once, after every analysis, against the control map each analysis was
  actually given.
- `--skip-method` was matched with `in` against the raw string, so
  `--skip-method z` would silently also skip `drugz`. It is now split on commas
  like `--run-groups` and `--run-analyses` already were.
- `count_reads --debug` was parsed but never passed on, so it did nothing.
  `--quiet` claimed to imply `--just-go` but did not, so a quiet run still
  blocked on a confirmation prompt. That prompt is gone: counting no longer
  waits for confirmation, and `--just-go` is accepted and ignored.
- `count_reads -p out` (a prefix with no directory component) crashed with a
  `FileNotFoundError`, because `os.path.dirname("out")` is `""` and `os.makedirs`
  was called on it unguarded.
- Reads were identified in a FASTQ by testing each line against `[ATCGN]`, which
  a quality line can also satisfy. Records are now parsed properly, four lines
  at a time.
- `count_reads --file_type` was passed as far as the file filter but never
  reached the parser, so it had no effect on how files were read. It is now
  `--file-type`, consistent with the other flags, and is honoured.
- `tabulate_drugz` raised an unhelpful `UnboundLocalError` when no result files
  were found; it now reports which prefix it looked under, as
  `tabulate_mageck` already did.
- The database builder read `experiment_details.DOI` as an attribute, so a
  workbook without a DOI row failed with `AttributeError` rather than a message.
  A missing `Organism` behaved similarly.
- `update_database` gave a confusing error when pointed at a directory that was
  not a database. It now says which files are missing and suggests `--new-db`.
- `--verbosity 3` raised `IndexError`; it is now clamped, with a warning.
- `exorcise-database --new-db` over an existing database died with an `EOFError`
  from its own confirmation prompt whenever stdin was not a terminal, which is
  the case for `docker run` without `-it`. It now refuses to replace the database
  and says how to proceed, rather than crashing; the prompt is only shown when
  there is somebody to answer it. Ctrl+C and Ctrl+D at the prompt both cancel
  cleanly, leaving the database untouched.
- A bad `--counts-dir`, a missing counts file or a malformed workbook produced a
  traceback from `get_paths`. These are mistakes in the command, so they now
  report the problem and exit 2. Ctrl+C anywhere in any of the three commands
  exits 130 rather than printing a traceback.
- Reading a workbook emitted a pandas `FutureWarning` about silent downcasting on
  every run. Sheets are read with `dtype=object` deliberately, so the fill now
  opts out of downcasting explicitly.
- The circular import between `data_classes` and `crispr_pipeline`
  (`workbook_to_dict` imported `clargs_to_dict` from the pipeline, which imported
  the workbook) is gone: `clargs_to_dict` now lives in `util`.
- Importing anything at all from `crispr_tools` executed a package `__init__`
  that imported `count_reads`, `tools` and `exp_class`, which between them pulled
  in scipy, h5py, statsmodels, xlsxwriter, attrdictionary, PyYAML and, by way of
  `exp_class`, the pipeline itself. Nothing is imported eagerly now, so
  `exorcise-count --help` no longer waits for TensorFlow.

### Changed

- The Docker image builds from the working tree with `COPY`, not `git clone`.
  Because the build context is now the repository root, the Dockerfile must be
  named explicitly: `docker build -f docker/Dockerfile -t <tag> .`. A
  `.dockerignore` keeps the genome files and the manuscript out of the context.
- Three conda environments become two, one per language. MAGeCK and RRA now sit
  in the same environment as the code that calls them, and that environment is on
  the image's `PATH`, so the build no longer rewrites three source files with
  `sed` to hard-code absolute paths into them. The `sed` targeting MAGeCK's
  `crisprFunction.py` also hard-coded `python3.10` in a site-packages path.
- `exorcise-count` writes its per-sample counts as before but no longer prompts
  for confirmation, which made it unusable in a non-interactive container.
- Analysis and workbook validation collect every problem before reporting,
  rather than stopping at the first.
- `DETAILSTEMPLATE.xlsx` is now `example/example-analysis-workbook-template.xlsx`.
- `Hart2017_TableS2_core_genes.txt` is not carried over; nothing read it.

## 2.1.0

Refactoring release. No change to the reannotation algorithm; the pipeline
stages, their intermediate file names and the meaning of the `exo_` output
columns are all unchanged, so existing checkpoints are still valid.

### Structure

- Library code moved from `bin/` to `R/`; `bin/` now holds only the two
  executables and their wrappers.
- `bin/exorcise.R` finds its modules relative to itself, or via `EXORCISE_HOME`.
  It previously hard coded `/exorcise/bin`, so only the Docker image worked.
- BLAT and twoBitToFa are located through `EXORCISE_BLAT` and
  `EXORCISE_TWOBITTOFA`. The Dockerfile no longer rewrites the source with
  `sed` at build time.
- `psl.R` renamed to `blat.R`, `reannotate.R` to `pipeline.R` and `validate.R`
  to `options.R`.
- `data.table::fread` is no longer shadowed by a global override; reading is
  done through an explicit `read_table()`.
- Removed roughly 150 lines of commented-out code for the harmonisation and
  post-hoc features that were withdrawn in 2.0.

### Fixed

- `--exprcutoff` was compared against `class(x) == "numeric"` while always
  arriving from the command line as a character string, so any value the user
  supplied was rejected and silently replaced with the default of 10.
- Base editor `stoploss` was never reported: the consequence test compared the
  amino acid against `be_original`, a nucleotide string, instead of
  `be_original_in_aa`.
- Custom base editor modes logged `be_window_end`, which is never set, instead
  of `be_window_to`.
- `--expression` given without `--harm` aborted on a missing column part way
  through the run. It is now rejected during validation.
- In CRISPRi/a and proximity modes, padding a gene near the start of a contig
  produced a negative coordinate that was then parsed as a malformed range.
  Padding is now clamped at 1.
- Labelling non-targeting guides used `1:n`, which yields `c(1, 0)` when there
  are none and aborted on the length mismatch.
- `exo_id` was rebuilt from sequence, target and symbol after de-duplication,
  which could reintroduce identical rows. Input rows are now de-duplicated
  before keys are assigned, and the output is de-duplicated after.
- The `NA`/`""` to `"X"` sentinel round trip was applied to every column, so a
  legitimate value of `X` anywhere in the input came back as `NA` and an empty
  string became `NA`. The sentinel is gone; only `exo_symbol` is relabelled.
- The guide FASTA was written by `fwrite`, which prefixed it with a `V1` header
  line. It is now written with `writeLines`.
- Non-targeting guides were named `exo_Non-targeting1` or
  `exo_Non-targeting_1` depending on whether `--control` was given. They are
  now always `exo_Non-targeting_1`.
- Exit statuses from BLAT and twoBitToFa are checked, and a mismatch between the
  number of sequences returned and the number requested is now an error rather
  than a silent misalignment of coordinates and sequences.
- Base editor mode aborted on any codon containing an ambiguity code. Fuzzy
  codons are now resolved where the amino acid is unambiguous.
- ntByCycle: the plot title was built but never attached to the plot; a
  `--start` beyond the read length produced a descending cycle sequence; reads
  were identified by testing for `[ATCGN]`, which can also match a quality
  line; and running on more than one file blocked on a `readline` prompt that
  cannot be answered when the process is not interactive.

### Changed

- `--library` and `--priorities`, no-ops since 2.0, have been removed. Commands
  still passing them will now fail rather than silently ignore them.
- Base editor output column `be_position_in_grch38` renamed to
  `be_position_in_genome`, which is true of assemblies other than GRCh38.
- Rows whose sequence is empty or contains characters other than `[ACGTN]` are
  dropped with a warning, rather than being sent to BLAT to fail there.
- Validation reports every problem it finds at once, rather than the first.
- `--mode` accepts its argument case-insensitively and rejects a custom base
  editor window whose start is after its end.
- Bystander edit enumeration and the amino acid comparison no longer scan the
  whole table once per row.
- ntByCycle writes the counts alongside the plots as a TSV.
- Dependencies: `Biostrings` and `rtracklayer` are declared explicitly rather
  than relied upon transitively. `foreach`, `readxl`, `scales`, `stringi` and
  `plyranges` are no longer used and have been dropped. Two pins were wrong and
  would have failed to solve: `r-tidyr` was `.3.2`, which is not a version, and
  `bioconductor-rtracklayer` was `1.70.0`, which was never released.
- Two dependencies are needed without being named anywhere in the source, and are
  declared with a comment saying so, because both had been dropped as unused:
  - `R.utils`, which `data.table::fread` reaches for to decompress gzipped input.
    Most exorcise inputs are gzipped. It is no longer `library()`ed, only
    installed. `exorcise` now checks for it at startup rather than letting
    `fread` fail obscurely part way through a run.
  - `pandoc`, which `htmlwidgets::saveWidget` shells out to in order to inline
    JavaScript into a self-contained HTML file. Without it `exorcise-trace` wrote
    no interactive plot. It now falls back to a plot with its JavaScript in a
    sibling directory, and says what to install for a single file.

## 2.0.1

- Made the expression file optional; removed support for globbed inputs.

## 2.0

- Restructured; added the expression mask; removed support for harmonisation
  and post-hoc mode.

## 1.6

- Supported bystander edits in base editor mode.

## 1.5.3

- Fixed guide identifiers in base editor mode.

## 1.5.2

- Added custom base editor mode.

## 1.5.1

- Enabled inheriting arbitrary columns from the exome.

## 1.5

- Added base editor mode.

## 1.4.3

- Added arbitrary CRISPR chemistry mode with a user-supplied effect range.

## 1.4.2

- Relaxed the CRISPRi/a distance restraint; ignored genomic hits on contigs
  absent from the exome.

## 1.4

- Sped up harmonisation by vectorising it.

## 1.3

- Added CRISPRi/a support.

## 1.2

- Enforced stricter exome column naming, following the UCSC Table Browser
  format.

## 1.1

- Added `exo_id_harm` to handle non-unique input sequences.

## 1.0.2.4

- Supported exome files with comment headers.

## 1.0.2

- Warned on a potentially incorrect checkpointed PSL file.

## 1.0.1

- Improved input and output handling.

## 1.0

- First tested full release.

## 0.9

- First full release, for evaluation.
