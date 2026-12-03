"""Build a CRAVE guide library from exorcised libraries.

Writes `guideLibrary.db` and `libraries.txt.gz` into a CRAVE dataset
directory. Both are optional components that CRAVE reads only when a dataset
sets `guides = TRUE`: `R/15_mod_guides.R` queries the database for the Guides
tab, `R/07_analysis_correlate.R` queries it again for Correlate, and
`R/14_mod_tables.R` renders the text file as the Libraries tab.

Three facts about the inputs shape everything here.

* What a run did is read from `exorcise.manifest.json`, never from a log file.
  The log records what was typed, not what ran.
* Citation, lab, source link and the library's chemistry as a person would
  describe it are curated, and live in `curation.tsv` beside the manifest.
  Nothing derives them, so they are read, never regenerated.
* Both outputs are written from one pass over the same rows, so they cannot
  disagree about what a library contains.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import os
import sqlite3
import unicodedata
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

from loguru import logger

#: The guide table, in the order CRAVE's queries expect to find it.
GUIDE_COLUMNS = (
    "Sequence", "PAM", "Target", "Alignment", "Assembly", "Library",
    "Chemistry", "Organism", "Gene Type",
)

#: The Libraries tab, in the order R/14_mod_tables.R renders it.
LIBRARY_COLUMNS = (
    "Library", "Guide length", "Number of guides", "Number of targets",
    "Species", "CRISPR chemistry", "PAM", "Source link", "Reference",
    "Citation", "Lab",
)

#: Named for CRAVE, which builds these itself when they are absent by looking
#: for exactly these names. Matching them means it finds them already there, and
#: a read-only deployment cannot build them at all.
REQUIRED_INDEXES = {
    "crave_idx_guide_target": ("guideLibrary", ("Target", "Library")),
    "crave_idx_guide_library": ("guideLibrary", ("Library",)),
}

#: Rows per executemany. The largest library here is 300k guides and the whole
#: set is 15 million rows, so they are streamed a chunk at a time rather than
#: assembled in memory first.
INSERT_CHUNK_SIZE = 50_000

MANIFEST_FILENAME = "exorcise.manifest.json"
CURATION_FILENAME = "curation.tsv"

#: What exorcise resolved a --mode to, said the way a person would. A numeric
#: mode is a proximity distance rather than a chemistry, so it has no entry:
#: only the curated value can say whether such a library was interference,
#: activation or something else, and that is why curation wins.
CHEMISTRY_LABELS = {
    "ko": "Knockout",
    "a": "Activation",
    "i": "Interference",
    "cbe": "Cytosine base editor",
    "abe": "Adenine base editor",
}


def nfc(value: str) -> str:
    """Normalise to NFC at the boundary.

    Library names reach this from two places that disagree: a macOS directory
    name is NFD, and the text file CRAVE reads is NFC. Left alone, a library
    whose name carries an accent is two different libraries.
    """
    return unicodedata.normalize("NFC", value)


def open_text(path: str):
    """Read a file that may or may not be gzipped."""
    opener = gzip.open if str(path).endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8", errors="replace", newline="")


def find_table(directory: str) -> Optional[str]:
    """The exorcised library, gzipped or not."""
    for name in ("exorcise.tsv.gz", "exorcise.tsv"):
        candidate = os.path.join(directory, name)
        if os.path.isfile(candidate):
            return candidate
    return None


def read_manifest(directory: str) -> Optional[dict]:
    path = os.path.join(directory, MANIFEST_FILENAME)
    if not os.path.isfile(path):
        return None
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, json.JSONDecodeError) as error:
        logger.error(f"{os.path.basename(directory)}: unreadable manifest ({error}).")
        return None


def read_curation(directory: str) -> Dict[str, str]:
    """The curated fields, as a two-column key/value TSV.

    Absent is not an error here; the caller reports it, naming the library,
    rather than a neighbour's values being inherited in its place.
    """
    path = os.path.join(directory, CURATION_FILENAME)
    if not os.path.isfile(path):
        return {}
    values: Dict[str, str] = {}
    with open(path, encoding="utf-8", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) >= 2 and row[0] != "field":
                values[row[0].strip()] = row[1].strip()
    return values


def read_genetypes(path: Optional[str]) -> Dict[str, str]:
    """Symbol -> gene type, from the dataset's genetypes file.

    An argument with no default, unlike the script this replaces, which read
    the external dataset's copy to build the internal database.
    """
    if not path:
        logger.warning(
            "No --genetypes given, so every guide's Gene Type will fall back to "
            "its symbol's shape (base edit, array, non-targeting or other)."
        )
        return {}
    types: Dict[str, str] = {}
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            symbol = (row.get("Symbol") or "").strip()
            if symbol:
                types[symbol] = (row.get("Gene Type") or "").strip()
    logger.info(f"Read {len(types)} gene types from {path}.")
    return types


def gene_type(target: str, types: Dict[str, str]) -> str:
    """Classify a target, preferring the declared type over its shape."""
    declared = types.get(target, "")
    if declared == "PROTEIN_CODING":
        return "Protein-coding"
    if declared in ("ncRNA", "rRNA", "tRNA", "snRNA", "snoRNA", "scRNA"):
        return "Non-coding RNA"
    if declared == "PSEUDO":
        return "Pseudogene"
    if ":" in target:
        return "Base edit"
    if "|" in target:
        return "Array"
    if "non-targeting" in target.lower():
        return "Non-targeting"
    return "Other"


def chemistry_label(manifest: dict, curation: Dict[str, str]) -> str:
    """The chemistry as the Libraries tab should show it.

    The curated value wins and no warning is raised when it differs from the
    manifest: exorcise sees a resolved --mode, which for a proximity search is a
    distance and not a chemistry at all, so `proximity:1000` and `Interference`
    are both right about different things. Only a person can say which design a
    library had.
    """
    curated = (curation.get("chemistry") or "").strip()
    if curated:
        return curated
    resolved = str(manifest.get("chemistry") or "")
    return CHEMISTRY_LABELS.get(resolved, resolved)


def guide_length(manifest: dict) -> str:
    low, high = manifest.get("guide_length_min"), manifest.get("guide_length_max")
    if low is None or high is None:
        return ""
    return str(low) if low == high else f"{low} – {high}"


def iter_guide_rows(table: str, library: str, manifest: dict,
                    chemistry: str, types: Dict[str, str]) -> Iterator[tuple]:
    """One row per distinct (sequence, target, alignment) in a library.

    exo_be and combination take the place of exo_symbol where present, because
    for a base editor the target is the predicted protein change and for a
    combinatorial library it is the pair.
    """
    pam = manifest.get("pam") or ""
    assembly = manifest.get("assembly") or ""
    organism = manifest.get("organism") or ""

    seen = set()
    with open_text(table) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "exo_seq" not in reader.fieldnames:
            logger.error(f"{library}: {table} has no exo_seq column; skipping it.")
            return
        target_column = next(
            (c for c in ("exo_be", "combination", "exo_symbol") if c in reader.fieldnames),
            None,
        )
        if target_column is None:
            logger.error(f"{library}: {table} has no target column; skipping it.")
            return

        for row in reader:
            sequence = (row.get("exo_seq") or "").strip()
            target = (row.get(target_column) or "").strip()
            alignment = (row.get("exo_target") or "").strip()
            if not sequence or not target:
                continue
            key = (sequence, target, alignment)
            if key in seen:
                continue
            seen.add(key)
            yield (sequence, pam, target, alignment, assembly, library,
                   chemistry, organism, gene_type(target, types))


def chunked(rows: Iterable[tuple], size: int = INSERT_CHUNK_SIZE) -> Iterator[List[tuple]]:
    buffer: List[tuple] = []
    for row in rows:
        buffer.append(row)
        if len(buffer) >= size:
            yield buffer
            buffer = []
    if buffer:
        yield buffer


def ensure_schema(connection: sqlite3.Connection) -> None:
    columns = ", ".join(f'"{name}" TEXT' for name in GUIDE_COLUMNS)
    connection.execute(f"CREATE TABLE IF NOT EXISTS guideLibrary ({columns})")


def ensure_indexes(connection: sqlite3.Connection) -> None:
    """After the rows, not before.

    Declaring them up front would make every insert maintain a B-tree; building
    them once at the end is a sort instead. IF NOT EXISTS because the script
    this replaces created them unconditionally, so every incremental top-up
    wrote its rows and then died on "index idx already exists".
    """
    for name, (table, columns) in REQUIRED_INDEXES.items():
        spec = ", ".join(f'"{c}"' for c in columns)
        logger.info(f"  creating {name} on {table} ({', '.join(columns)})")
        connection.execute(
            f'CREATE INDEX IF NOT EXISTS {name} ON {table} ({spec})'
        )
    logger.info("Collecting statistics (ANALYZE)...")
    connection.execute("ANALYZE")


def write_libraries_file(out_dir: str, rows: List[Dict[str, str]]) -> str:
    """The Libraries tab, as UTF-8.

    readTableGlob() forces encoding = "UTF-8" on read, so anything else renders
    as mojibake. The file this replaces held three MacRoman bytes in hand-typed
    author names and did exactly that.
    """
    path = os.path.join(out_dir, "libraries.txt.gz")
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(LIBRARY_COLUMNS),
                            delimiter="\t", lineterminator="\n",
                            extrasaction="ignore")
    writer.writeheader()
    for row in sorted(rows, key=lambda r: r["Library"]):
        writer.writerow(row)
    with gzip.open(path, "wb") as handle:
        handle.write(buffer.getvalue().encode("utf-8"))
    return path


def existing_libraries(db_path: str) -> List[str]:
    """Library names already in a database, for reconciliation."""
    if not os.path.isfile(db_path):
        return []
    connection = sqlite3.connect(db_path)
    try:
        cursor = connection.execute(
            "SELECT name FROM sqlite_master WHERE type='table' AND name='guideLibrary'"
        )
        if not cursor.fetchone():
            return []
        return [r[0] for r in connection.execute(
            "SELECT DISTINCT Library FROM guideLibrary ORDER BY 1")]
    finally:
        connection.close()


def reconcile(on_disk: List[str], in_output: List[str]) -> None:
    """Report both directions rather than silently skipping either.

    A library in the output with no directory is usually a rename: one here was
    published under a new name and the old row stayed behind. Nothing can
    detect that automatically, so it is reported for a person to resolve.
    """
    missing_dir = sorted(set(in_output) - set(on_disk))
    missing_row = sorted(set(on_disk) - set(in_output))
    if missing_dir:
        logger.warning(
            f"{len(missing_dir)} librar(ies) are in the existing output but "
            f"have no directory under --lib-dir: {', '.join(missing_dir)}. "
            "If one was renamed, its curation needs moving to the new name; "
            "nothing here can tell a rename from a deletion."
        )
    if missing_row:
        logger.info(
            f"{len(missing_row)} librar(ies) on disk are not yet in the output "
            "and will be added."
        )


def build_guides(lib_dir: str, out_dir: str, genetypes: Optional[str] = None,
                 new_db: bool = False, reindex: bool = False) -> int:
    """Walk the libraries and write both files from one pass."""
    os.makedirs(out_dir, exist_ok=True)
    db_path = os.path.join(out_dir, "guideLibrary.db")

    if reindex:
        if not os.path.isfile(db_path):
            logger.error(f"No database at {db_path} to index.")
            return 2
        connection = sqlite3.connect(db_path)
        try:
            ensure_indexes(connection)
            connection.commit()
        finally:
            connection.close()
        logger.info(f"Indexed {db_path}.")
        return 0

    directories = sorted(
        p for p in (os.path.join(lib_dir, d) for d in os.listdir(lib_dir))
        if os.path.isdir(p)
    )
    if not directories:
        logger.error(f"No library directories under {lib_dir}.")
        return 2

    on_disk = [nfc(os.path.basename(d)) for d in directories]
    reconcile(on_disk, existing_libraries(db_path))

    if new_db and os.path.exists(db_path):
        logger.info(f"Replacing the existing database at {db_path}.")
        os.remove(db_path)

    types = read_genetypes(genetypes)
    connection = sqlite3.connect(db_path)
    metadata: List[Dict[str, str]] = []
    total = 0
    skipped: List[str] = []
    uncurated: List[str] = []

    try:
        ensure_schema(connection)
        placeholders = ", ".join("?" * len(GUIDE_COLUMNS))
        columns = ", ".join(f'"{c}"' for c in GUIDE_COLUMNS)
        insert = f"INSERT INTO guideLibrary ({columns}) VALUES ({placeholders})"

        for directory in directories:
            library = nfc(os.path.basename(directory))
            manifest = read_manifest(directory)
            table = find_table(directory)
            if manifest is None or table is None:
                reason = "no manifest" if manifest is None else "no exorcise.tsv"
                logger.error(f"{library}: {reason}; skipping it.")
                skipped.append(library)
                continue

            curation = read_curation(directory)
            if not curation.get("citation") and not curation.get("reference"):
                uncurated.append(library)
            chemistry = chemistry_label(manifest, curation)

            rows = 0
            for chunk in chunked(iter_guide_rows(table, library, manifest,
                                                 chemistry, types)):
                connection.executemany(insert, chunk)
                rows += len(chunk)
            total += rows
            logger.info(f"{library}: {rows} guide row(s), {chemistry}.")

            metadata.append({
                "Library": library,
                "Guide length": guide_length(manifest),
                "Number of guides": manifest.get("n_guides", ""),
                "Number of targets": manifest.get("n_targets", ""),
                "Species": manifest.get("organism") or "",
                "CRISPR chemistry": chemistry,
                "PAM": manifest.get("pam") or "",
                "Source link": curation.get("source_link", ""),
                "Reference": curation.get("reference", ""),
                "Citation": curation.get("citation", ""),
                "Lab": curation.get("lab", ""),
            })

        logger.info(f"Committing {total} guide row(s) from {len(metadata)} librar(ies).")
        connection.commit()
        ensure_indexes(connection)
        connection.commit()
    finally:
        connection.close()

    path = write_libraries_file(out_dir, metadata)
    logger.info(f"Wrote {path} with {len(metadata)} row(s).")

    if uncurated:
        logger.warning(
            f"{len(uncurated)} librar(ies) have no citation or reference in "
            f"{CURATION_FILENAME}: {', '.join(uncurated)}."
        )
    if skipped:
        logger.error(f"{len(skipped)} librar(ies) were skipped: {', '.join(skipped)}.")
        return 1
    return 0
