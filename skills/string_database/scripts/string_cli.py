#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "polite-http",
# ]
# ///
"""STRING Database CLI tool for protein interaction networks and functional enrichment.

Adheres to Science Skill standards:
- 1 QPS rate limiting via polite-http with caller_identity='science-skills'
- Output redirection to avoid context window flooding
- Mandatory Taxon ID resolution and built-in model organism lookup
- License verification guardrail
- Structured logging to stderr (``--log-level``); only machine-consumable result
  lines are written to stdout
- Credentials are never hardcoded: API keys come from ``--api_key`` or the
  ``STRING_API_KEY`` environment variable
"""

import argparse
import contextlib
import csv
import json
import logging
import math
import os
import sys
import time
from datetime import datetime, timezone
from typing import Any, Callable, Dict, Iterator, List, Optional, Sequence, Tuple
from urllib.parse import urlencode, urlsplit

from polite_http.http_client import HttpClient, HttpError

# API Configuration
STRING_BASE_URL = "https://string-db.org/api/"
CALLER_IDENTITY = "science-skills"
RATE_LIMIT_QPS = 1.0

# Exit codes (stable contract for pipeline callers)
EXIT_OK = 0
EXIT_ERROR = 1
EXIT_USAGE = 2

LOGGER = logging.getLogger("string_cli")

# Built-in Top 20 Model Organisms
MODEL_ORGANISMS = [
    {"taxon_id": 9606, "scientific_name": "Homo sapiens", "common_name": "Human"},
    {"taxon_id": 10090, "scientific_name": "Mus musculus", "common_name": "Mouse"},
    {"taxon_id": 10116, "scientific_name": "Rattus norvegicus", "common_name": "Rat"},
    {"taxon_id": 7955, "scientific_name": "Danio rerio", "common_name": "Zebrafish"},
    {"taxon_id": 7227, "scientific_name": "Drosophila melanogaster", "common_name": "Fruit fly"},
    {"taxon_id": 6239, "scientific_name": "Caenorhabditis elegans", "common_name": "Nematode / C. elegans"},
    {"taxon_id": 4932, "scientific_name": "Saccharomyces cerevisiae", "common_name": "Baker's yeast"},
    {"taxon_id": 4896, "scientific_name": "Schizosaccharomyces pombe", "common_name": "Fission yeast"},
    {"taxon_id": 3702, "scientific_name": "Arabidopsis thaliana", "common_name": "Thale cress / Arabidopsis"},
    {"taxon_id": 511145, "scientific_name": "Escherichia coli str. K-12 substr. MG1655", "common_name": "E. coli K-12"},
    {"taxon_id": 224308, "scientific_name": "Bacillus subtilis subsp. subtilis str. 168", "common_name": "B. subtilis"},
    {"taxon_id": 9615, "scientific_name": "Canis lupus familiaris", "common_name": "Dog"},
    {"taxon_id": 9823, "scientific_name": "Sus scrofa", "common_name": "Pig"},
    {"taxon_id": 9913, "scientific_name": "Bos taurus", "common_name": "Cow / Cattle"},
    {"taxon_id": 9031, "scientific_name": "Gallus gallus", "common_name": "Chicken"},
    {"taxon_id": 8364, "scientific_name": "Xenopus tropicalis", "common_name": "Tropical clawed frog"},
    {"taxon_id": 9544, "scientific_name": "Macaca mulatta", "common_name": "Rhesus macaque"},
    {"taxon_id": 9598, "scientific_name": "Pan troglodytes", "common_name": "Chimpanzee"},
    {"taxon_id": 44689, "scientific_name": "Dictyostelium discoideum", "common_name": "Slime mold"},
    {"taxon_id": 227321, "scientific_name": "Aspergillus nidulans FGSC A4", "common_name": "Aspergillus"},
]


# ----------------------------------------------------------------------
# Logging and output helpers
# ----------------------------------------------------------------------

_VALID_LOG_LEVELS: Dict[str, int] = {
    "DEBUG": logging.DEBUG,
    "INFO": logging.INFO,
    "WARNING": logging.WARNING,
    "ERROR": logging.ERROR,
}


def _configure_stdio() -> None:
    """Reconfigure stdout/stderr for UTF-8 with replacement so narrow consoles never crash."""
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if callable(reconfigure):
            try:
                reconfigure(encoding="utf-8", errors="replace")
            except (OSError, ValueError):
                pass


def configure_logging(verbosity: str = "INFO") -> None:
    """Configure structured logging to stderr.

    Diagnostics, warnings and errors are logged; stdout is reserved for
    machine-consumable result lines so the CLI composes cleanly in pipelines.
    """
    key = str(verbosity).strip().upper()
    if key not in _VALID_LOG_LEVELS:
        logging.basicConfig(
            level=logging.ERROR,
            format="%(asctime)s %(levelname)-8s %(name)s: %(message)s",
            stream=sys.stderr,
            force=True,
        )
        LOGGER.error(
            "Invalid log level %r (from --log-level or STRING_CLI_LOG_LEVEL); expected one of: %s",
            verbosity,
            ", ".join(_VALID_LOG_LEVELS),
        )
        sys.exit(EXIT_USAGE)

    level = _VALID_LOG_LEVELS[key]
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)-8s %(name)s: %(message)s",
        stream=sys.stderr,
        force=True,
    )
    logging.getLogger("dashboard_builder").setLevel(level)


def emit(message: str) -> None:
    """Write a result line to stdout (reserved for consumable output)."""
    line = message if message.endswith("\n") else message + "\n"
    try:
        sys.stdout.write(line)
    except UnicodeEncodeError:
        enc = getattr(sys.stdout, "encoding", None) or "utf-8"
        sys.stdout.write(line.encode(enc, errors="replace").decode(enc, errors="replace"))


def ensure_license_check() -> None:
    """Verify license tracking file exists, creating it if missing."""
    license_paths = [
        os.path.join(os.getcwd(), ".licenses", "string_database_LICENSE.txt"),
        os.path.join(os.path.dirname(__file__), "..", "..", "..", ".licenses", "string_database_LICENSE.txt"),
    ]
    target_path = license_paths[0]
    for path in license_paths:
        if os.path.isfile(path):
            return

    try:
        os.makedirs(os.path.dirname(target_path), exist_ok=True)
        now_utc = datetime.now(timezone.utc).isoformat()
        with open(target_path, "w", encoding="utf-8") as f:
            f.write(
                f"STRING Database Terms of Access\n"
                f"URL: https://string-db.org/cgi/access\n"
                f"Notice: Academic and non-profit usage of STRING is freely permitted under CC-BY 4.0.\n"
                f"Commercial users require a license.\n"
                f"License verified at: {now_utc}\n"
            )
        LOGGER.info(
            "License terms available at https://string-db.org/cgi/access. Logged to %s", target_path
        )
    except OSError as exc:
        LOGGER.warning("Could not write license file %s: %s", target_path, exc)


def get_http_client(*, timeout: float = 60.0, max_retries: int = 5) -> HttpClient:
    """Initialize rate-limited HTTP client."""
    return HttpClient(
        base_url=STRING_BASE_URL,
        qps=RATE_LIMIT_QPS,
        user_agent=CALLER_IDENTITY,
        max_retries=max_retries,
        timeout=timeout,
    )


#: First-column header names emitted by STRING TSV endpoints. A leading line whose
#: first field matches one of these is a header row, not a protein identifier.
STRING_TSV_HEADERS = frozenset(
    {
        "queryIndex",
        "queryItem",
        "stringId",
        "stringId_A",
        "preferredName",
        "preferredName_A",
        "category",
        "term",
        "identifier",
    }
)


def resolve_identifiers(identifiers: Sequence[str]) -> List[str]:
    """Expand identifiers, reading files if argument begins with '@'.

    A file supplies one identifier per line; blank lines and ``#`` comments are
    skipped. If a line contains tabs only its identifier column is used, and a
    leading STRING TSV header row is dropped (when ``queryIndex`` is column 0,
    the ``stringId`` column is extracted instead of row indices), so a STRING
    result table can be piped back in cleanly.
    """
    expanded: List[str] = []
    for item in identifiers:
        if item.startswith("@"):
            filepath = item[1:]
            if not os.path.isfile(filepath):
                LOGGER.error("Identifier file not found: %s", filepath)
                sys.exit(EXIT_ERROR)
            try:
                with open(filepath, "r", encoding="utf-8-sig") as f:
                    first_payload_line = True
                    id_col = 0
                    for line in f:
                        stripped = line.strip()
                        if not stripped or stripped.startswith("#"):
                            continue
                        fields = stripped.split("\t")
                        first_field = fields[0].strip()
                        if first_payload_line:
                            first_payload_line = False
                            if first_field in STRING_TSV_HEADERS:
                                header_cols = [col.strip() for col in fields]
                                if first_field == "queryIndex":
                                    if "stringId" in header_cols:
                                        id_col = header_cols.index("stringId")
                                    elif "preferredName" in header_cols:
                                        id_col = header_cols.index("preferredName")
                                LOGGER.debug("Skipping header row in %s: %s (using col %d)", filepath, first_field, id_col)
                                continue
                        value = fields[id_col].strip() if len(fields) > id_col else ""
                        if value:
                            expanded.append(value)
            except OSError as exc:
                LOGGER.error("Could not read identifier file %s: %s", filepath, exc)
                sys.exit(EXIT_ERROR)
        else:
            tokens = [t.strip() for t in item.replace(",", " ").split()]
            expanded.extend([t for t in tokens if t])
    return expanded


def require_identifiers(ids: Sequence[str]) -> None:
    """Abort with a usage error when no identifiers could be resolved."""
    if not ids:
        LOGGER.error("No identifiers specified.")
        sys.exit(EXIT_USAGE)


def require_api_key(api_key: Optional[str]) -> str:
    """Return the API key, or abort with guidance on how to supply one."""
    cleaned = (api_key or "").strip()
    if not cleaned:
        LOGGER.error(
            "No API key supplied. Pass --api_key or set the STRING_API_KEY environment "
            "variable (obtain one with the 'valuesranks-key' subcommand)."
        )
        sys.exit(EXIT_USAGE)
    return cleaned


def ensure_output_dir(output_path: str) -> None:
    """Ensure parent directory of output path exists."""
    parent = os.path.dirname(os.path.abspath(output_path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def write_text(output_path: str, text: str) -> None:
    """Write text output, creating parent directories as needed."""
    ensure_output_dir(output_path)
    with open(output_path, "w", encoding="utf-8") as f:
        f.write(text)


def handle_api_error(
    exc: Exception,
    identifiers: Optional[Sequence[str]] = None,
    species: Optional[int] = None,
) -> None:
    """Diagnostic error handler with actionable guidance."""
    status = getattr(exc, "status_code", None)
    url = getattr(exc, "url", None)
    msg = str(exc)
    if status is not None:
        LOGGER.error("STRING API request failed (HTTP %s) for %s: %s", status, url or "<unknown url>", msg)
    else:
        LOGGER.error("STRING API request failed: %s", msg)

    transient = status in (429, 500, 502, 503, 504)
    if transient:
        LOGGER.error("The STRING service reported a transient error; retry the command shortly.")
    elif status in (400, 404) or "not found" in msg.lower():
        if species:
            LOGGER.error(
                "HINT: Check if Taxon ID %s matches the organism for these identifiers. "
                "Run 'species --query <name>' to find valid Taxon IDs, or 'map' to resolve symbols.",
                species,
            )
        if identifiers:
            LOGGER.error(
                "HINT: One or more input identifiers (%s...) may not exist in STRING. "
                "Try resolving identifiers first using 'map'.",
                list(identifiers)[:5],
            )
    sys.exit(EXIT_ERROR)


@contextlib.contextmanager
def api_guard(
    identifiers: Optional[Sequence[str]] = None,
    species: Optional[int] = None,
    output: Optional[str] = None,
) -> Iterator[None]:
    """Translate transport, decoding and filesystem failures into clean exits.

    HTTP failures are surfaced distinctly from response-parsing failures so that
    pipeline operators can tell a service outage apart from a schema change.
    """
    try:
        yield
    except HttpError as exc:
        handle_api_error(exc, identifiers=identifiers, species=species)
    except (json.JSONDecodeError, ValueError) as exc:
        LOGGER.error(
            "Could not parse the STRING response (possible API schema change): %s", exc
        )
        sys.exit(EXIT_ERROR)
    except OSError as exc:
        LOGGER.error("Filesystem error while writing %s: %s", output or "<output>", exc)
        sys.exit(EXIT_ERROR)


# ----------------------------------------------------------------------
# Pure data-processing helpers (imported directly by the test suite)
# ----------------------------------------------------------------------

def _row_fdr(cols: Sequence[str], fdr_idx: int) -> float:
    """Extract the finite FDR value from a split TSV row, defaulting to 1.0."""
    if fdr_idx < 0 or len(cols) <= fdr_idx:
        return 1.0
    try:
        val = float(cols[fdr_idx])
    except ValueError:
        return 1.0
    return val if math.isfinite(val) else 1.0


def _record_fdr(record: Dict[str, Any]) -> float:
    """Extract the finite FDR value from a JSON enrichment record, defaulting to 1.0."""
    raw = record.get("fdr", 1.0)
    if isinstance(raw, bool):
        return 1.0
    try:
        val = float(raw)
    except (TypeError, ValueError):
        return 1.0
    return val if math.isfinite(val) else 1.0


def _validate_enrichment_filters(fdr: Optional[float], limit: Optional[int]) -> None:
    """Validate optional FDR and limit parameters fail-closed."""
    if fdr is not None:
        if isinstance(fdr, bool) or not isinstance(fdr, (int, float)) or not math.isfinite(fdr) or not (0.0 <= fdr <= 1.0):
            raise ValueError(f"fdr must be a finite number in [0.0, 1.0], got {fdr!r}")
    if limit is not None:
        if isinstance(limit, bool) or not isinstance(limit, int) or limit <= 0:
            raise ValueError(f"limit must be a positive integer, got {limit!r}")


def filter_enrichment_rows(
    header: Sequence[str],
    rows: Sequence[str],
    category: Optional[str] = None,
    fdr: Optional[float] = None,
    limit: Optional[int] = None,
) -> List[str]:
    """Filter, sort and truncate raw STRING enrichment TSV rows.

    Pure function (no I/O) operating on whatever the live API returned:
    - keeps rows whose ``category`` matches (case-insensitive) when requested
    - keeps rows whose finite ``fdr`` is <= the threshold when requested
    - always returns rows sorted by ascending FDR
    - truncates to ``limit`` rows when a positive limit is given
    """
    _validate_enrichment_filters(fdr, limit)
    header = list(header)
    cat_idx = header.index("category") if "category" in header else -1
    fdr_idx = header.index("fdr") if "fdr" in header else -1
    target = category.strip().lower() if category else None

    scored: List[Tuple[float, str]] = []
    for row in rows:
        cols = row.split("\t")
        if target:
            row_cat = cols[cat_idx].strip().lower() if (cat_idx >= 0 and len(cols) > cat_idx) else ""
            if row_cat != target:
                continue
        value = _row_fdr(cols, fdr_idx)
        if fdr is not None and value > fdr:
            continue
        scored.append((value, row))

    scored.sort(key=lambda item: item[0])
    if limit is not None:
        scored = scored[:limit]
    return [row for _, row in scored]


def filter_enrichment_records(
    records: Sequence[Dict[str, Any]],
    category: Optional[str] = None,
    fdr: Optional[float] = None,
    limit: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """JSON counterpart of :func:`filter_enrichment_rows`."""
    _validate_enrichment_filters(fdr, limit)
    target = category.strip().lower() if category else None
    scored: List[Tuple[float, Dict[str, Any]]] = []
    for record in records:
        if target and str(record.get("category", "")).strip().lower() != target:
            continue
        value = _record_fdr(record)
        if fdr is not None and value > fdr:
            continue
        scored.append((value, record))

    scored.sort(key=lambda item: item[0])
    if limit is not None:
        scored = scored[:limit]
    return [record for _, record in scored]


def summarize_network_rows(header: Sequence[str], rows: Sequence[str]) -> Dict[str, Any]:
    """Compute node count, edge count and mean confidence for network TSV rows."""
    header = list(header)
    ida_idx = header.index("stringId_A") if "stringId_A" in header else 0
    idb_idx = header.index("stringId_B") if "stringId_B" in header else 1
    score_idx = header.index("score") if "score" in header else -1

    nodes: set = set()
    scores: List[float] = []
    for row in rows:
        cols = row.split("\t")
        if len(cols) > ida_idx:
            nodes.add(cols[ida_idx])
        if len(cols) > idb_idx:
            nodes.add(cols[idb_idx])
        if score_idx >= 0 and len(cols) > score_idx:
            try:
                scores.append(float(cols[score_idx]))
            except ValueError:
                continue
    return {
        "nodes": len(nodes),
        "edges": len(rows),
        "average_score": (sum(scores) / len(scores)) if scores else 0.0,
    }


def summarize_network_records(records: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """JSON counterpart of :func:`summarize_network_rows`."""
    nodes: set = set()
    scores: List[float] = []
    for edge in records:
        if "stringId_A" in edge:
            nodes.add(edge["stringId_A"])
        if "stringId_B" in edge:
            nodes.add(edge["stringId_B"])
        if "score" in edge:
            try:
                scores.append(float(edge["score"]))
            except (TypeError, ValueError):
                continue
    return {
        "nodes": len(nodes),
        "edges": len(records),
        "average_score": (sum(scores) / len(scores)) if scores else 0.0,
    }


def parse_ranked_tsv(input_file: str) -> Tuple[List[str], List[Tuple[int, str]]]:
    """Validate a two-column ranked dataset (identifier, numeric score).

    Returns ``(valid_rows, malformed)`` where ``valid_rows`` are normalized
    ``"identifier\\tscore"`` strings and ``malformed`` is a list of
    ``(line_number, reason)`` tuples. Blank lines and ``#`` comments are skipped.
    """
    valid_rows: List[str] = []
    malformed: List[Tuple[int, str]] = []
    with open(input_file, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        for line_num, row in enumerate(reader, 1):
            if not row or all(not c.strip() for c in row):
                continue
            if row[0].strip().startswith("#"):
                continue
            if len(row) < 2:
                malformed.append((line_num, "Fewer than 2 columns"))
                continue
            ident = row[0].strip()
            score_str = row[1].strip()
            if not ident:
                malformed.append((line_num, "Empty identifier"))
                continue
            try:
                score = float(score_str)
            except ValueError:
                malformed.append((line_num, f"Non-numeric score '{score_str}'"))
                continue
            if not math.isfinite(score):
                malformed.append((line_num, f"Non-finite score '{score_str}'"))
                continue
            valid_rows.append(f"{ident}\t{score}")
    return valid_rows, malformed


def split_tsv(raw_text: str) -> Tuple[List[str], List[str]]:
    """Split a raw TSV payload into (header columns, data rows)."""
    lines = [line for line in raw_text.splitlines() if line.strip()]
    if not lines:
        return [], []
    return lines[0].split("\t"), lines[1:]


# ----------------------------------------------------------------------
# Subcommand implementations
# ----------------------------------------------------------------------

def cmd_species(args: argparse.Namespace) -> None:
    """Subcommand: species lookup."""
    query = (args.query or "").strip().lower()
    if query:
        matches = [
            org
            for org in MODEL_ORGANISMS
            if query in str(org["taxon_id"])
            or query in org["scientific_name"].lower()
            or query in org["common_name"].lower()
        ]

        if not matches:
            emit(f"No built-in match found for query: '{args.query}'.")
            emit("Use NCBI Taxonomy browser (https://www.ncbi.nlm.nih.gov/taxonomy) for other species.")
            sys.exit(EXIT_OK)

        emit(f"Found {len(matches)} matching model organism(s):")
        emit(f"{'Taxon ID':<10} {'Scientific Name':<35} {'Common Name'}")
        emit(f"{'-'*10} {'-'*35} {'-'*25}")
        for org in matches:
            emit(f"{org['taxon_id']:<10} {org['scientific_name']:<35} {org['common_name']}")
    else:
        emit("Common Model Organisms and NCBI Taxon IDs:")
        emit(f"{'Taxon ID':<10} {'Scientific Name':<42} {'Common Name'}")
        emit(f"{'-'*10} {'-'*42} {'-'*30}")
        for org in MODEL_ORGANISMS:
            emit(f"{org['taxon_id']:<10} {org['scientific_name']:<42} {org['common_name']}")


def cmd_map(args: argparse.Namespace) -> None:
    """Subcommand: map identifiers to STRING IDs."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "echo_query": args.echo_query,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/get_string_ids"
    LOGGER.debug("Mapping %d identifier(s) against taxon %s", len(ids), args.species)

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))

        if fmt == "json":
            data = json.loads(raw_text)
            if args.limit_to_best and isinstance(data, list):
                seen: set = set()
                filtered = []
                for row in data:
                    q = row.get("queryIndex") if row.get("queryIndex") is not None else row.get("queryItem")
                    if q not in seen:
                        seen.add(q)
                        filtered.append(row)
                data = filtered
            write_text(args.output, json.dumps(data, indent=2))
            emit(f"Mapped {len(data)} identifiers to JSON: {args.output}")
            return

        header_cols, data_rows = split_tsv(raw_text)
        if not header_cols:
            LOGGER.warning("STRING returned no mapping rows for the supplied identifiers.")
            write_text(args.output, "")
            emit(f"Mapped 0 matches to TSV: {args.output}")
            return

        if args.limit_to_best:
            seen_queries: set = set()
            best_rows = []
            query_idx = header_cols.index("queryIndex") if "queryIndex" in header_cols else 0
            for row in data_rows:
                cols = row.split("\t")
                q_val = cols[query_idx] if len(cols) > query_idx else row
                if q_val not in seen_queries:
                    seen_queries.add(q_val)
                    best_rows.append(row)
            data_rows = best_rows

        write_text(args.output, "\t".join(header_cols) + "\n" + "".join(r + "\n" for r in data_rows))
        emit(f"Mapped {len(data_rows)} matches to TSV: {args.output}")


def cmd_network(args: argparse.Namespace) -> None:
    """Subcommand: network interaction query."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "required_score": args.required_score,
        "network_type": args.network_type,
        "add_nodes": args.add_nodes,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/network"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        write_text(args.output, raw_text)

        if args.summary:
            if fmt == "json":
                data = json.loads(raw_text)
                stats = summarize_network_records(data if isinstance(data, list) else [])
            else:
                header_cols, rows = split_tsv(raw_text)
                stats = summarize_network_rows(header_cols, rows)
            emit(
                f"Network summary: {stats['nodes']} nodes, {stats['edges']} interactions, "
                f"average score: {stats['average_score']:.3f}"
            )

        emit(f"Saved network data to: {args.output}")


def cmd_partners(args: argparse.Namespace) -> None:
    """Subcommand: interaction partners."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "limit": args.limit,
        "required_score": args.required_score,
        "network_type": args.network_type,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/interaction_partners"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        write_text(args.output, raw_text)
        emit(f"Saved interaction partners to: {args.output}")


def cmd_ppi_enrichment(args: argparse.Namespace) -> None:
    """Subcommand: PPI enrichment analysis."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "required_score": args.required_score,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/ppi_enrichment"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        write_text(args.output, raw_text)

        if fmt == "json":
            data = json.loads(raw_text)
            record = data[0] if isinstance(data, list) and data else (data if isinstance(data, dict) else {})
        else:
            header_cols, rows = split_tsv(raw_text)
            record = dict(zip(header_cols, rows[0].split("\t"), strict=False)) if rows else {}

        if not record:
            LOGGER.warning("STRING returned no PPI enrichment statistics for this query.")

        emit("PPI Enrichment Statistical Report:")
        emit(f"- Nodes: {record.get('number_of_nodes', 'N/A')}")
        emit(f"- Observed Edges: {record.get('number_of_edges', 'N/A')}")
        emit(f"- Expected Edges: {record.get('expected_number_of_edges', 'N/A')}")
        emit(f"- Average Node Degree: {record.get('average_node_degree', 'N/A')}")
        emit(f"- Enrichment P-value: {record.get('p_value', 'N/A')}")
        emit(f"Full report saved to: {args.output}")


def cmd_enrichment(args: argparse.Namespace) -> None:
    """Subcommand: functional enrichment with filtering."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/enrichment"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))

        if fmt == "json":
            data = json.loads(raw_text)
            records = filter_enrichment_records(
                data if isinstance(data, list) else [],
                category=args.category,
                fdr=args.fdr,
                limit=args.limit,
            )
            write_text(args.output, json.dumps(records, indent=2))

            if args.summary:
                emit(f"Top {min(5, len(records))} Enriched Terms:")
                emit(f"{'Category':<15} {'Term':<15} {'FDR':<10} {'Description'}")
                emit(f"{'-'*15} {'-'*15} {'-'*10} {'-'*40}")
                for record in records[:5]:
                    try:
                        fdr_val = f"{float(record.get('fdr', 1.0)):.2e}"
                    except (TypeError, ValueError):
                        fdr_val = "N/A"
                    emit(
                        f"{str(record.get('category', ''))[:14]:<15} "
                        f"{str(record.get('term', ''))[:14]:<15} "
                        f"{fdr_val:<10} {str(record.get('description', ''))[:45]}"
                    )

            emit(f"Saved {len(records)} enrichment terms to: {args.output}")
            return

        header_cols, rows = split_tsv(raw_text)
        if not header_cols:
            LOGGER.warning("STRING returned no enrichment terms for the supplied identifiers.")
            write_text(args.output, "")
            emit(f"Saved 0 enrichment terms to: {args.output}")
            return

        kept = filter_enrichment_rows(
            header_cols, rows, category=args.category, fdr=args.fdr, limit=args.limit
        )
        write_text(args.output, "\t".join(header_cols) + "\n" + "".join(r + "\n" for r in kept))

        if args.summary:
            cat_idx = header_cols.index("category") if "category" in header_cols else -1
            term_idx = header_cols.index("term") if "term" in header_cols else -1
            desc_idx = header_cols.index("description") if "description" in header_cols else -1
            fdr_idx = header_cols.index("fdr") if "fdr" in header_cols else -1

            emit(f"Top {min(5, len(kept))} Enriched Terms:")
            emit(f"{'Category':<15} {'Term':<15} {'FDR':<10} {'Description'}")
            emit(f"{'-'*15} {'-'*15} {'-'*10} {'-'*40}")
            for row in kept[:5]:
                cols = row.split("\t")
                cat = cols[cat_idx][:14] if (cat_idx >= 0 and len(cols) > cat_idx) else "N/A"
                term = cols[term_idx][:14] if (term_idx >= 0 and len(cols) > term_idx) else "N/A"
                desc = cols[desc_idx][:45] if (desc_idx >= 0 and len(cols) > desc_idx) else "N/A"
                emit(f"{cat:<15} {term:<15} {_row_fdr(cols, fdr_idx):.2e}   {desc}")

        emit(f"Saved {len(kept)} enrichment terms to: {args.output}")


def cmd_functional_terms(args: argparse.Namespace) -> None:
    """Subcommand: functional terms query."""
    client = get_http_client()
    params: Dict[str, Any] = {
        "term_text": args.term_text,
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "limit": args.limit,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/functional_terms"

    with api_guard(species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        write_text(args.output, raw_text)
        emit(f"Saved functional terms matching '{args.term_text}' to: {args.output}")


def cmd_functional_annotation(args: argparse.Namespace) -> None:
    """Subcommand: functional annotations for proteins."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "allow_pubmed": args.allow_pubmed,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/functional_annotation"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        write_text(args.output, raw_text)
        emit(f"Saved functional annotations to: {args.output}")


def _homology(args: argparse.Namespace, endpoint_name: str, label: str) -> None:
    """Shared implementation for the homology subcommands."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
    }
    if args.species_b:
        params["species_b"] = args.species_b

    fmt = args.format.lower()
    endpoint = f"{fmt}/{endpoint_name}"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        write_text(args.output, raw_text)
        emit(f"Saved {label} to: {args.output}")


def cmd_homology(args: argparse.Namespace) -> None:
    """Subcommand: homology between species."""
    _homology(args, "homology", "homology data")


def cmd_homology_best(args: argparse.Namespace) -> None:
    """Subcommand: homology best hits."""
    _homology(args, "homology_best", "best homology hits")


def cmd_image(args: argparse.Namespace) -> None:
    """Subcommand: generate network visualization image."""
    ids = resolve_identifiers(args.identifiers)
    require_identifiers(ids)
    client = get_http_client()

    img_format = args.format.lower()
    endpoint = f"{img_format}/network"

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "network_flavor": args.network_flavor,
        "add_color_nodes": args.add_color_nodes,
        "hide_node_labels": 1 if args.hide_node_labels else 0,
    }

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        data_bytes = client.fetch_bytes(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "wb") as f:
            f.write(data_bytes)
        emit(f"Saved network image ({img_format}) to: {args.output} ({len(data_bytes)} bytes)")


def fetch_absolute_text(url: str, *, timeout: float = 60.0) -> str:
    """Fetch an absolute HTTPS URL hosted on ``string-db.org`` (or a subdomain).

    ``HttpClient`` rejects URLs that do not match its ``base_url``, but the
    Values/Ranks status record hands back a fully qualified ``download_url`` on a
    version-pinned host (e.g. ``https://version-12-0.string-db.org/api/tsv/...``).
    A throw-away client scoped to that host preserves polite rate limiting and
    retry behaviour instead of dropping down to a raw urllib call.
    """
    if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError(f"Invalid positive finite timeout required, got {timeout!r}")
    parsed = urlsplit(url)
    host = (parsed.hostname or "").rstrip(".").lower()
    if parsed.scheme != "https" or not host or parsed.username or parsed.password:
        raise ValueError(f"Refusing to fetch non-HTTPS or malformed URL: {url}")
    if host != "string-db.org" and not host.endswith(".string-db.org"):
        raise ValueError(f"Refusing to fetch URL outside string-db.org: {url}")
    client = HttpClient(
        base_url=f"{parsed.scheme}://{parsed.netloc}/",
        qps=RATE_LIMIT_QPS,
        user_agent=CALLER_IDENTITY,
        max_retries=2,
        timeout=float(timeout),
    )
    path = parsed.path.lstrip("/")
    if parsed.query:
        path = f"{path}?{parsed.query}"
    return client.fetch_text(path, method="GET")


def first_record(data: Any) -> Dict[str, Any]:
    """Normalise a STRING JSON payload (dict, or single-element list) to one record."""
    if isinstance(data, dict):
        return data
    if isinstance(data, list) and data and isinstance(data[0], dict):
        return data[0]
    return {}


def cmd_valuesranks_key(args: argparse.Namespace) -> None:
    """Subcommand: request an anonymous API key for the Values/Ranks workflow.

    Endpoint: ``GET json/get_api_key``. STRING returns a single-element list such
    as ``[{"api_key": "...", "note": "This key will be activated within 30
    minutes."}]``. The note is surfaced verbatim: a new key is often usable right
    away, but a submit rejected with ``status == "error"`` usually means it has not
    activated yet.
    """
    client = get_http_client()
    endpoint = "json/get_api_key"

    with api_guard(output=args.output):
        raw_text = client.fetch_text(endpoint, method="GET")
        data = json.loads(raw_text)
        record = first_record(data)
        api_key = record.get("api_key")

        if args.output is not None:
            write_text(args.output, json.dumps(data, indent=2))
            emit(f"Saved API key to: {args.output}")

        if api_key:
            emit(f"API Key: {api_key}")
            LOGGER.info(
                "%s",
                record.get("note")
                or "New keys are activated within ~30 minutes; submits may fail until then.",
            )
        else:
            LOGGER.warning("STRING did not return an 'api_key' field; writing the raw response instead.")
            emit(f"Response: {raw_text}")


def cmd_valuesranks_submit(args: argparse.Namespace) -> None:
    """Subcommand: submit a ranked dataset for GSEA-style aggregate enrichment.

    Endpoint: ``POST json/valuesranks_enrichment_submit``. The ranked dataset goes
    in the ``identifiers`` parameter as newline-separated ``protein<TAB>value``
    pairs.
    """
    api_key = require_api_key(args.api_key)

    if not os.path.isfile(args.input_file):
        LOGGER.error("Input file not found: %s", args.input_file)
        sys.exit(EXIT_ERROR)

    try:
        valid_rows, malformed = parse_ranked_tsv(args.input_file)
    except OSError as exc:
        LOGGER.error("Could not read %s: %s", args.input_file, exc)
        sys.exit(EXIT_ERROR)

    if malformed:
        LOGGER.warning("Encountered %d malformed row(s) in %s:", len(malformed), args.input_file)
        for line_num, reason in malformed[:5]:
            LOGGER.warning("  Line %d: %s", line_num, reason)
        if len(malformed) > 5:
            LOGGER.warning("  ... and %d more.", len(malformed) - 5)

    if not valid_rows:
        LOGGER.error("No valid data rows found in input file: %s", args.input_file)
        sys.exit(EXIT_ERROR)

    client = get_http_client()
    params: Dict[str, Any] = {
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "api_key": api_key,
        "ge_fdr": args.ge_fdr,
        "identifiers": "\n".join(valid_rows),
    }
    if args.rank_direction is not None:
        params["ge_enrichment_rank_direction"] = args.rank_direction

    with api_guard(species=args.species, output=args.output):
        raw_text = client.fetch_text(
            "json/valuesranks_enrichment_submit",
            method="POST",
            data=urlencode(params).encode("utf-8"),
        )
        write_text(args.output, raw_text)

        record = first_record(json.loads(raw_text))
        if str(record.get("status", "")).lower() == "error":
            LOGGER.error(
                "STRING rejected the submission: %s",
                record.get("message") or raw_text,
            )
            LOGGER.error(
                "If the API key was just issued it may not be active yet (STRING allows "
                "up to 30 minutes); wait and retry rather than minting a new key. "
                "Raw response saved to %s",
                args.output,
            )
            sys.exit(EXIT_ERROR)

        job_id = record.get("job_id")
        if not job_id:
            LOGGER.error("STRING did not return a job_id. Raw response saved to %s", args.output)
            sys.exit(EXIT_ERROR)

        emit(f"Valuesranks job submitted successfully. Job ID: {job_id}")
        emit(f"Job metadata saved to: {args.output}")


def _handle_valuesranks_success(record: Dict[str, Any], output_path: str, timeout: float) -> None:
    """Download completed Values/Ranks TSV results fail-closed without corrupting ``output_path``."""
    emit(f"Job completed successfully: status={record.get('status')}")
    download_url = record.get("download_url")
    if not download_url or not isinstance(download_url, str):
        LOGGER.error("Job finished but STRING returned no download_url.")
        sys.exit(EXIT_ERROR)
    if not isinstance(timeout, (int, float)) or isinstance(timeout, bool) or not math.isfinite(timeout) or timeout <= 0:
        LOGGER.error("Job finished but timeout budget expired before downloading results.")
        sys.exit(EXIT_ERROR)
    with api_guard(output=output_path):
        res_text = fetch_absolute_text(download_url, timeout=timeout)
        write_text(output_path, res_text)
        emit(f"Saved completed valuesranks results to: {output_path}")
        if record.get("page_url"):
            emit(f"Interactive results page: {record['page_url']}")


def cmd_valuesranks_status(args: argparse.Namespace) -> None:
    """Subcommand: check (and optionally wait on) a Values/Ranks job.

    Endpoint: ``GET json/valuesranks_enrichment_status``. The response is a
    single-element list carrying ``status`` (``queued``/``running``/``failed``/
    ``success``) plus ``page_url``, ``graph_url`` and, once finished, an absolute
    ``download_url`` for the TSV results. There is no separate results endpoint -
    the download URL must be followed directly.

    Transient transport failures are retried against the overall ``--timeout``
    budget so a single network blip does not abort a long-running job.
    """
    api_key = require_api_key(args.api_key)
    params: Dict[str, Any] = {
        "job_id": args.job_id,
        "api_key": api_key,
        "caller_identity": CALLER_IDENTITY,
    }

    endpoint = "json/valuesranks_enrichment_status"
    query_path = f"{endpoint}?{urlencode(params)}"

    if not args.wait:
        client = get_http_client(timeout=min(float(args.timeout), 60.0), max_retries=0)
        with api_guard(output=args.output):
            raw_text = client.fetch_text(query_path, method="GET")
            record = first_record(json.loads(raw_text))
            status_val = record.get("status")
            write_text(args.output, raw_text)
        emit(f"Job status: {status_val}. Saved status to: {args.output}")
        return

    start_time = time.monotonic()
    sleep_interval = 3.0
    consecutive_errors = 0
    max_consecutive_errors = 5

    while True:
        remaining = args.timeout - (time.monotonic() - start_time)
        if remaining <= 0:
            LOGGER.error("Job %s exceeded timeout of %ss.", args.job_id, args.timeout)
            sys.exit(EXIT_ERROR)

        client = get_http_client(timeout=max(1.0, min(remaining, 30.0)), max_retries=0)
        try:
            raw_text = client.fetch_text(query_path, method="GET")
            record = first_record(json.loads(raw_text))
            status_val = record.get("status")
            consecutive_errors = 0
        except (HttpError, json.JSONDecodeError, ValueError) as exc:
            status_code = getattr(exc, "status_code", None)
            if isinstance(status_code, int) and 400 <= status_code < 500 and status_code != 429:
                handle_api_error(exc)
            consecutive_errors += 1
            remaining = args.timeout - (time.monotonic() - start_time)
            if consecutive_errors >= max_consecutive_errors or remaining <= 0:
                LOGGER.error(
                    "Giving up after %d consecutive polling failure(s): %s", consecutive_errors, exc
                )
                handle_api_error(exc)
            sleep_for = min(sleep_interval, remaining)
            LOGGER.warning(
                "Transient polling failure %d/%d (%s); retrying in %.1fs",
                consecutive_errors,
                max_consecutive_errors,
                exc,
                sleep_for,
            )
            time.sleep(sleep_for)
            sleep_interval = min(sleep_interval * 1.5, 10.0)
            continue

        if status_val == "success":
            remaining = args.timeout - (time.monotonic() - start_time)
            _handle_valuesranks_success(record, args.output, remaining)
            return

        if status_val in ("failed", "error"):
            LOGGER.error(
                "Job failed with status '%s': %s", status_val, record.get("message") or raw_text
            )
            with api_guard(output=args.output):
                write_text(args.output, raw_text)
            sys.exit(EXIT_ERROR)

        remaining = args.timeout - (time.monotonic() - start_time)
        if remaining <= 0:
            LOGGER.error("Job status '%s' exceeded timeout of %ss.", status_val, args.timeout)
            sys.exit(EXIT_ERROR)
        sleep_for = min(sleep_interval, remaining)
        LOGGER.debug("Job %s status=%s; polling again in %.1fs", args.job_id, status_val, sleep_for)
        time.sleep(sleep_for)
        sleep_interval = min(sleep_interval * 1.5, 10.0)


def cmd_dashboard(args: argparse.Namespace) -> None:
    """Subcommand: generate interactive HTML dashboard from CLI output files."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        from dashboard_builder import build_dashboard_html
    except ImportError as exc:  # pragma: no cover - packaging failure
        LOGGER.error("Could not import dashboard_builder: %s", exc)
        sys.exit(EXIT_ERROR)

    supplied = {
        key: value
        for key, value in vars(args).items()
        if key.endswith("_file") and value
    }
    if not supplied:
        LOGGER.error(
            "No input files supplied; at least one of --map_file/--network_file/"
            "--ppi_file/--enrichment_file is required."
        )
        sys.exit(EXIT_USAGE)

    missing = sorted(path for path in supplied.values() if not os.path.isfile(path))
    if missing:
        LOGGER.error("Input file(s) not found: %s", ", ".join(missing))
        sys.exit(EXIT_ERROR)

    try:
        html_content = build_dashboard_html(
            title=args.title,
            fetch_structures=args.fetch_structures,
            structure_timeout=args.structure_timeout,
            **supplied,
        )
        write_text(args.output, html_content)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        LOGGER.error("Failed to generate dashboard %s: %s", args.output, exc)
        sys.exit(EXIT_ERROR)

    emit(f"Interactive dashboard generated successfully: {args.output}")


# ----------------------------------------------------------------------
# CLI parser configuration
# ----------------------------------------------------------------------

def _int_range(
    min_val: Optional[int] = None,
    max_val: Optional[int] = None,
    name: str = "value",
) -> Callable[[str], int]:
    """Build an argparse type validator for bounded integers."""
    def _parse(raw: str) -> int:
        try:
            val = int(raw)
        except ValueError as exc:
            raise argparse.ArgumentTypeError(f"{name} must be an integer, got {raw!r}") from exc
        if min_val is not None and val < min_val:
            raise argparse.ArgumentTypeError(f"{name} must be >= {min_val}, got {val}")
        if max_val is not None and val > max_val:
            raise argparse.ArgumentTypeError(f"{name} must be <= {max_val}, got {val}")
        return val
    return _parse


def _float_range(
    min_val: Optional[float] = None,
    max_val: Optional[float] = None,
    *,
    min_exclusive: bool = False,
    name: str = "value",
) -> Callable[[str], float]:
    """Build an argparse type validator for bounded finite floats."""
    def _parse(raw: str) -> float:
        try:
            val = float(raw)
        except ValueError as exc:
            raise argparse.ArgumentTypeError(f"{name} must be a number, got {raw!r}") from exc
        if not math.isfinite(val):
            raise argparse.ArgumentTypeError(f"{name} must be finite, got {raw!r}")
        if min_val is not None and (val <= min_val if min_exclusive else val < min_val):
            op = ">" if min_exclusive else ">="
            raise argparse.ArgumentTypeError(f"{name} must be {op} {min_val}, got {val}")
        if max_val is not None and val > max_val:
            raise argparse.ArgumentTypeError(f"{name} must be <= {max_val}, got {val}")
        return val
    return _parse


def _non_empty_str(raw: str) -> str:
    """Reject empty or whitespace-only string arguments (e.g. ``--output ""``)."""
    if not raw.strip():
        raise argparse.ArgumentTypeError("value must be a non-empty string")
    return raw


def _log_level_arg(raw: str) -> str:
    """Normalize CLI ``--log-level`` values consistently with ``STRING_CLI_LOG_LEVEL``."""
    return raw.strip().upper()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="string_cli.py",
        description="STRING Database v12.0 Command-Line Interface for PPI and Enrichment Analysis",
    )
    parser.add_argument(
        "--log-level",
        default=os.getenv("STRING_CLI_LOG_LEVEL", "INFO"),
        type=_log_level_arg,
        choices=list(_VALID_LOG_LEVELS),
        help="Logging verbosity for stderr diagnostics (env: STRING_CLI_LOG_LEVEL)",
    )
    subparsers = parser.add_subparsers(dest="subcommand", required=True, help="Subcommand to execute")

    pos_int = _int_range(min_val=1, name="value")
    non_neg_int = _int_range(min_val=0, name="value")
    score_int = _int_range(0, 1000, name="required_score")
    fdr_float = _float_range(0.0, 1.0, name="fdr")
    pos_float = _float_range(0.0, min_exclusive=True, name="structure-timeout")

    # 1. species
    p_species = subparsers.add_parser("species", help="Lookup NCBI Taxon ID for model organisms")
    p_species.add_argument("--query", "-q", type=str, help="Search query (common name, scientific name, or taxon ID)")
    p_species.set_defaults(func=cmd_species)

    # 2. map
    p_map = subparsers.add_parser("map", help="Map identifiers to STRING IDs")
    p_map.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_map.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_map.add_argument("--echo_query", type=int, default=1, choices=[0, 1], help="Include query item in output")
    p_map.add_argument("--limit_to_best", action="store_true", help="Keep only best match per query")
    p_map.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_map.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_map.set_defaults(func=cmd_map)

    # 3. network
    p_net = subparsers.add_parser("network", help="Retrieve interaction network for identifiers")
    p_net.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_net.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_net.add_argument("--required_score", type=score_int, default=400, help="Confidence threshold (0-1000)")
    p_net.add_argument("--network_type", choices=["functional", "physical"], default="functional", help="Network type")
    p_net.add_argument("--add_nodes", type=non_neg_int, default=0, help="Number of additional interactors to add")
    p_net.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_net.add_argument("--summary", action="store_true", help="Print summary statistics to stdout")
    p_net.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_net.set_defaults(func=cmd_network)

    # 4. partners
    p_part = subparsers.add_parser("partners", help="Retrieve interaction partners for seed proteins")
    p_part.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_part.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_part.add_argument("--limit", type=pos_int, default=10, help="Maximum partners per seed protein")
    p_part.add_argument("--required_score", type=score_int, default=400, help="Confidence threshold (0-1000)")
    p_part.add_argument("--network_type", choices=["functional", "physical"], default="functional", help="Network type")
    p_part.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_part.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_part.set_defaults(func=cmd_partners)

    # 5. ppi-enrichment
    p_ppi = subparsers.add_parser("ppi-enrichment", help="Calculate PPI network statistical enrichment")
    p_ppi.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_ppi.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_ppi.add_argument("--required_score", type=score_int, default=400, help="Confidence threshold (0-1000)")
    p_ppi.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_ppi.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_ppi.set_defaults(func=cmd_ppi_enrichment)

    # 6. enrichment
    p_enr = subparsers.add_parser("enrichment", help="Calculate functional enrichment (GO, KEGG, Reactome)")
    p_enr.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_enr.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_enr.add_argument("--category", type=str, help="Filter category (e.g. Process, Component, Function, KEGG, Reactome)")
    p_enr.add_argument("--fdr", type=fdr_float, help="FDR significance threshold (0.0-1.0, e.g. 0.05)")
    p_enr.add_argument("--limit", type=pos_int, help="Limit to top N enriched terms (>= 1)")
    p_enr.add_argument("--summary", action="store_true", help="Print top 5 enriched terms to stdout")
    p_enr.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_enr.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_enr.set_defaults(func=cmd_enrichment)

    # 7. functional-terms
    p_ft = subparsers.add_parser("functional-terms", help="Search functional terms by description or ID")
    p_ft.add_argument("--term_text", required=True, help="Search text (e.g. 'Melanoma' or 'GO:0008543')")
    p_ft.add_argument("--species", "-s", type=pos_int, default=9606, help="NCBI Taxon ID (default: 9606)")
    p_ft.add_argument("--limit", type=pos_int, default=100, help="Maximum terms to return")
    p_ft.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_ft.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_ft.set_defaults(func=cmd_functional_terms)

    # 8. functional-annotation
    p_fa = subparsers.add_parser("functional-annotation", help="Retrieve functional annotations for proteins")
    p_fa.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_fa.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_fa.add_argument("--allow_pubmed", type=int, default=0, choices=[0, 1], help="Include PubMed textmining annotations")
    p_fa.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_fa.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_fa.set_defaults(func=cmd_functional_annotation)

    # 9. homology & homology-best
    p_hom = subparsers.add_parser("homology", help="Retrieve cross-species homology data")
    p_hom.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_hom.add_argument("--species", "-s", type=pos_int, required=True, help="Primary NCBI Taxon ID")
    p_hom.add_argument("--species_b", type=str, help="Target species Taxon ID (or comma-separated IDs)")
    p_hom.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_hom.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_hom.set_defaults(func=cmd_homology)

    p_homb = subparsers.add_parser("homology-best", help="Retrieve best cross-species homology matches")
    p_homb.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_homb.add_argument("--species", "-s", type=pos_int, required=True, help="Primary NCBI Taxon ID")
    p_homb.add_argument("--species_b", type=str, help="Target species Taxon ID (or comma-separated IDs)")
    p_homb.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_homb.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_homb.set_defaults(func=cmd_homology_best)

    # 10. image
    p_img = subparsers.add_parser("image", help="Generate network visualization image (PNG or SVG)")
    p_img.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_img.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_img.add_argument("--format", "-f", choices=["image", "highres_image", "svg"], default="image", help="Image format")
    p_img.add_argument("--network_flavor", choices=["evidence", "confidence", "actions"], default="evidence", help="Edge style")
    p_img.add_argument("--add_color_nodes", type=non_neg_int, default=0, help="Number of white neighbor nodes to add")
    p_img.add_argument("--hide_node_labels", action="store_true", help="Hide protein labels on nodes")
    p_img.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path (.png or .svg)")
    p_img.set_defaults(func=cmd_image)

    # 11. valuesranks workflow
    p_vr_k = subparsers.add_parser("valuesranks-key", help="Fetch anonymous API key for valuesranks analysis")
    p_vr_k.add_argument("--output", "-o", type=_non_empty_str, help="Optional output path to save key JSON")
    p_vr_k.set_defaults(func=cmd_valuesranks_key)

    p_vr_s = subparsers.add_parser("valuesranks-submit", help="Submit ranked expression dataset for GSEA-style enrichment")
    p_vr_s.add_argument("--input_file", required=True, help="Path to TSV file with columns: identifier, numeric_score")
    p_vr_s.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    p_vr_s.add_argument(
        "--api_key",
        default=os.getenv("STRING_API_KEY"),
        help="API key from valuesranks-key (default: STRING_API_KEY environment variable)",
    )
    p_vr_s.add_argument("--ge_fdr", type=fdr_float, default=0.05, help="Genome-wide FDR threshold (default: 0.05)")
    p_vr_s.add_argument(
        "--rank_direction",
        type=int,
        choices=(-1, 0, 1),
        default=None,
        help=(
            "Optional ge_enrichment_rank_direction: -1 tests the low-value tail, "
            "1 the high-value tail, 0 both (STRING default)"
        ),
    )
    p_vr_s.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path for job metadata JSON")
    p_vr_s.set_defaults(func=cmd_valuesranks_submit)

    p_vr_st = subparsers.add_parser("valuesranks-status", help="Check status or wait for valuesranks analysis completion")
    p_vr_st.add_argument("--job_id", required=True, help="Job ID returned from valuesranks-submit")
    p_vr_st.add_argument(
        "--api_key",
        default=os.getenv("STRING_API_KEY"),
        help="API key used during job submission (default: STRING_API_KEY environment variable)",
    )
    p_vr_st.add_argument("--wait", action="store_true", help="Poll until job finishes and download final TSV results")
    p_vr_st.add_argument("--timeout", type=pos_int, default=300, help="Maximum seconds to wait (default: 300)")
    p_vr_st.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output file path")
    p_vr_st.set_defaults(func=cmd_valuesranks_status)

    # 12. dashboard
    p_dash = subparsers.add_parser("dashboard", help="Generate standalone interactive HTML dashboard")
    p_dash.add_argument("--title", default="STRING Database Analysis Dashboard", help="Dashboard title")
    p_dash.add_argument("--map_file", help="Path to mapped proteins TSV/JSON")
    p_dash.add_argument("--network_file", help="Path to network edges TSV/JSON")
    p_dash.add_argument("--ppi_file", help="Path to PPI enrichment stats TSV/JSON")
    p_dash.add_argument("--enrichment_file", help="Path to functional enrichment TSV/JSON")
    p_dash.add_argument(
        "--fetch-structures",
        dest="fetch_structures",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Resolve UniProt accessions and download AlphaFold/RCSB structures (use "
        "--no-fetch-structures for fully offline, deterministic runs)",
    )
    p_dash.add_argument(
        "--structure-timeout",
        dest="structure_timeout",
        type=pos_float,
        default=10.0,
        help="Per-request timeout in seconds for UniProt/AlphaFold/RCSB lookups (default: 10)",
    )
    p_dash.add_argument("--output", "-o", type=_non_empty_str, required=True, help="Destination output HTML file (e.g. dashboard.html)")
    p_dash.set_defaults(func=cmd_dashboard)

    return parser


def main(argv: Optional[Sequence[str]] = None) -> None:
    _configure_stdio()
    parser = build_parser()
    args = parser.parse_args(argv)
    configure_logging(getattr(args, "log_level", "INFO"))
    ensure_license_check()
    args.func(args)


if __name__ == "__main__":
    main()
