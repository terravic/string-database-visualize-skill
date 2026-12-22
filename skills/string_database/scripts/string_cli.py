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
import email.utils
import gzip
import heapq
import http.client
import io
import json
import logging
import math
import operator
import os
import re
import sys
import time
import urllib.error
import urllib.request
import zlib
from datetime import datetime, timezone
from typing import Any, Callable, Dict, Iterable, Iterator, List, Optional, Sequence, Tuple, TypeVar
from urllib.parse import urlencode, urljoin, urlsplit, urlunsplit

from polite_http.http_client import HttpClient, HttpError, RETRYABLE_STATUS_CODES

# API Configuration
STRING_BASE_URL = "https://string-db.org/api/"
CALLER_IDENTITY = "science-skills"
RATE_LIMIT_QPS = 1.0

# Exit codes (stable contract for pipeline callers)
EXIT_OK = 0
EXIT_ERROR = 1
EXIT_USAGE = 2

LOGGER = logging.getLogger("string_cli")
_LOG_FORMAT = "%(asctime)s %(levelname)-8s %(name)s: %(message)s"
_ENRICHMENT_SUMMARY_LIMIT = 5
_TABULAR_FORMATS = ("tsv", "json")
_NETWORK_TYPES = ("functional", "physical")
_POLL_INITIAL_INTERVAL = 3.0
_POLL_BACKOFF_FACTOR = 1.5
_POLL_MAX_INTERVAL = 10.0
_POLL_REQUEST_CAP = 30.0
_SINGLE_STATUS_TIMEOUT_CAP = 60.0
_POLL_MAX_CONSECUTIVE_ERRORS = 5
_JOB_STATUS_SUCCESS = "success"
_JOB_STATUS_ERROR = "error"
_JOB_STATUS_ERRORS = frozenset({"failed", _JOB_STATUS_ERROR})
_DASHBOARD_INPUT_KEYS = ("map_file", "network_file", "ppi_file", "enrichment_file")

_T = TypeVar("_T")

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

_URL_USERINFO_RE = re.compile(r"(://)[^\s/]+@")
_JSON_API_KEY_RE = re.compile(r'(["\']api_key["\']\s*:\s*["\'])[^"\']*(["\'])', re.IGNORECASE)
_PCT_API_KEY_RE = re.compile(r"(api_key%3[dD])(?:(?!%26)[^\s&;])+", re.IGNORECASE)
_API_KEY_PARAM_RE = re.compile(r"((?:^|[?&;\s])api_key=)[^&\s;]+", re.IGNORECASE)
_VALID_HOSTNAME_RE = re.compile(
    r"^[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?(?:\.[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?)*$"
)
_SENSITIVE_REDIRECT_HEADERS = frozenset({"proxy-authorization", "authorization", "cookie"})
_MAX_DOWNLOAD_BYTES = 100 * 1024 * 1024
_MAX_ERROR_BODY_BYTES = 16 * 1024


def _redact_secrets(text: str) -> str:
    """Mask URL userinfo and ``api_key`` values before logging URLs, errors, or bodies."""
    redacted = _URL_USERINFO_RE.sub(r"\1<REDACTED>@", text)
    redacted = _JSON_API_KEY_RE.sub(r"\1<REDACTED>\2", redacted)
    redacted = _PCT_API_KEY_RE.sub(r"\1<REDACTED>", redacted)
    return _API_KEY_PARAM_RE.sub(r"\1<REDACTED>", redacted)


def _sanitize_url_for_log(url: str) -> str:
    """Return a diagnostic URL summary omitting userinfo, query string, and fragment."""
    try:
        parsed = urlsplit(url)
    except ValueError:
        return "<malformed url>"
    netloc = parsed.netloc
    if "@" in netloc:
        netloc = "<REDACTED>@" + netloc.rsplit("@", 1)[1]
    return _redact_secrets(urlunsplit((parsed.scheme, netloc, parsed.path, "", "")))


class _RedactingFormatter(logging.Formatter):
    """Log formatter that centrally redacts secrets across all loggers (including third-party clients)."""

    def format(self, record: logging.LogRecord) -> str:
        return _redact_secrets(super().format(record))


def _configure_stdio() -> None:
    """Reconfigure stdout/stderr for UTF-8 with replacement so narrow consoles never crash."""
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if not callable(reconfigure):
            continue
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
    level = _VALID_LOG_LEVELS.get(key)
    logging.basicConfig(
        level=level if level is not None else logging.ERROR,
        format=_LOG_FORMAT,
        stream=sys.stderr,
        force=True,
    )
    redacting_formatter = _RedactingFormatter(_LOG_FORMAT)
    for handler in logging.getLogger().handlers:
        handler.setFormatter(redacting_formatter)
    if level is None:
        LOGGER.error(
            "Invalid log level %r (from --log-level or STRING_CLI_LOG_LEVEL); expected one of: %s",
            verbosity,
            ", ".join(_VALID_LOG_LEVELS),
        )
        sys.exit(EXIT_USAGE)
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
    fallback_path = os.path.join(os.path.dirname(__file__), "..", "..", "..", ".licenses", "string_database_LICENSE.txt")
    target_path = os.path.join(os.getcwd(), ".licenses", "string_database_LICENSE.txt")
    if os.path.isfile(fallback_path) or os.path.isfile(target_path):
        return

    try:
        os.makedirs(os.path.dirname(target_path), exist_ok=True)
        now_utc = datetime.now(timezone.utc).isoformat()
        with open(target_path, "x", encoding="utf-8") as f:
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
    except FileExistsError:
        return
    except OSError as exc:
        LOGGER.warning("Could not write license file %s: %s", target_path, exc)


def get_http_client(
    *, base_url: str = STRING_BASE_URL, timeout: float = 60.0, max_retries: int = 5
) -> HttpClient:
    """Create a fresh rate-limited HTTP client."""
    return HttpClient(
        base_url=base_url,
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


def _iter_tsv_rows(filepath: str) -> Iterator[Tuple[int, List[str]]]:
    """Yield ``(line_number, columns)`` for non-blank, non-comment TSV rows."""
    with open(filepath, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        for line_num, row in enumerate(reader, 1):
            if not row:
                continue
            first = row[0].strip()
            if not first and all(not c or c.isspace() for c in row[1:]):
                continue
            if first.startswith("#"):
                continue
            yield line_num, row


@contextlib.contextmanager
def _input_file_guard(filepath: str, label: str) -> Iterator[None]:
    """Translate missing/unreadable input file errors into clean CLI exits."""
    try:
        yield
    except (FileNotFoundError, IsADirectoryError):
        LOGGER.error("%s not found: %s", label, filepath)
        sys.exit(EXIT_ERROR)
    except OSError as exc:
        # Windows raises PermissionError instead of IsADirectoryError when opening a directory.
        if os.path.isdir(filepath):
            LOGGER.error("%s not found: %s", label, filepath)
        else:
            LOGGER.error("Could not read %s %s: %s", label.lower(), filepath, exc)
        sys.exit(EXIT_ERROR)
    except (UnicodeDecodeError, csv.Error) as exc:
        LOGGER.error("Could not parse %s %s: %s", label.lower(), filepath, exc)
        sys.exit(EXIT_ERROR)


def _select_identifier_column(header_cols: Sequence[str]) -> int:
    """Choose the identifier column index for a detected STRING TSV header."""
    if header_cols[0] == "queryIndex":
        for candidate in ("stringId", "preferredName"):
            if candidate in header_cols:
                return header_cols.index(candidate)
    return 0


def _read_identifier_file(filepath: str) -> List[str]:
    """Read protein identifiers from a line- or tab-delimited file."""
    values: List[str] = []
    with _input_file_guard(filepath, "Identifier file"):
        rows = _iter_tsv_rows(filepath)
        first = next(rows, None)
        if first is None:
            return values
        _, first_fields = first
        first_field = first_fields[0].strip()
        id_col = 0
        if first_field in STRING_TSV_HEADERS:
            id_col = _select_identifier_column([col.strip() for col in first_fields])
            LOGGER.debug("Skipping header row in %s: %s (using col %d)", filepath, first_field, id_col)
        elif first_field:
            values.append(first_field)
        for _, fields in rows:
            value = fields[id_col].strip() if len(fields) > id_col else ""
            if value:
                values.append(value)
    return values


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
        if not item.startswith("@"):
            expanded.extend(item.replace(",", " ").split())
            continue
        expanded.extend(_read_identifier_file(item[1:]))
    return expanded


def _load_identifiers(raw_identifiers: Sequence[str]) -> List[str]:
    """Resolve identifiers and abort with ``EXIT_USAGE`` if none remain."""
    ids = resolve_identifiers(raw_identifiers)
    require_identifiers(ids)
    return ids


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
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)


def write_text(output_path: str, text: str) -> None:
    """Write text output, creating parent directories as needed."""
    ensure_output_dir(output_path)
    with open(output_path, "w", encoding="utf-8") as f:
        f.write(text)


def _write_json(output_path: str, payload: Any) -> None:
    """Stream pretty-printed JSON output directly to disk."""
    ensure_output_dir(output_path)
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)


def _write_tsv(output_path: str, header_cols: Sequence[str], rows: Sequence[str]) -> None:
    """Stream TSV header and row lines directly to disk."""
    ensure_output_dir(output_path)
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("\t".join(header_cols) + "\n")
        f.writelines(f"{row}\n" for row in rows)


def _string_params(species: int, *, ids: Optional[Sequence[str]] = None, **extra: Any) -> Dict[str, Any]:
    """Build standard form parameters for STRING API POST endpoints."""
    params: Dict[str, Any] = {"species": species, "caller_identity": CALLER_IDENTITY}
    if ids is not None:
        params["identifiers"] = "\r".join(ids)
    params.update(extra)
    return params


def _post_text(client: HttpClient, endpoint: str, params: Dict[str, Any]) -> str:
    """POST URL-encoded form parameters to a STRING API endpoint."""
    return client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))


def _run_text_endpoint(
    endpoint: str,
    params: Dict[str, Any],
    output: str,
    label: str,
    *,
    ids: Optional[Sequence[str]] = None,
    species: Optional[int] = None,
) -> None:
    """Fetch a text payload from STRING, write it verbatim, and report the path."""
    client = get_http_client()
    with api_guard(identifiers=ids, species=species, output=output):
        write_text(output, _post_text(client, endpoint, params))
        emit(f"Saved {label} to: {output}")


def handle_api_error(
    exc: Exception,
    identifiers: Optional[Sequence[str]] = None,
    species: Optional[int] = None,
) -> None:
    """Diagnostic error handler with actionable guidance."""
    status = getattr(exc, "status_code", None)
    url = getattr(exc, "url", None)
    msg = _redact_secrets(str(exc))
    if status is not None:
        safe_url = _redact_secrets(url) if url else "<unknown url>"
        LOGGER.error("STRING API request failed (HTTP %s) for %s: %s", status, safe_url, msg)
    else:
        LOGGER.error("STRING API request failed: %s", msg)

    if status in RETRYABLE_STATUS_CODES:
        LOGGER.error("The STRING service reported a transient error; retry the command shortly.")
        sys.exit(EXIT_ERROR)
    if status not in (400, 404) and "not found" not in msg.lower():
        sys.exit(EXIT_ERROR)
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
    except (HttpError, http.client.HTTPException, EOFError, zlib.error) as exc:
        handle_api_error(exc, identifiers=identifiers, species=species)
    except ValueError as exc:
        LOGGER.error(
            "Could not parse the STRING response (possible API schema change): %s",
            _redact_secrets(str(exc)),
        )
        sys.exit(EXIT_ERROR)
    except OSError as exc:
        LOGGER.error("Filesystem error while writing %s: %s", output or "<output>", exc)
        sys.exit(EXIT_ERROR)


# ----------------------------------------------------------------------
# Pure data-processing helpers
# ----------------------------------------------------------------------

def _is_finite_number(value: Any) -> bool:
    """Return True for non-bool real numbers that are finite."""
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _col_map(header: Sequence[str]) -> Dict[str, int]:
    """Map each TSV header name to its first column index."""
    mapping: Dict[str, int] = {}
    for idx, name in enumerate(header):
        mapping.setdefault(name, idx)
    return mapping


def _col_value(cols: Sequence[str], idx: Optional[int], default: str = "") -> str:
    """Return column ``idx`` when present in ``cols``, else ``default``."""
    return cols[idx] if idx is not None and len(cols) > idx else default


def _parse_finite_float(raw: Any) -> Optional[float]:
    """Convert ``raw`` to a finite float, returning ``None`` for invalid, bool, or non-finite inputs."""
    if raw is None or isinstance(raw, bool):
        return None
    try:
        val = float(raw)
    except (TypeError, ValueError, OverflowError):
        return None
    return val if math.isfinite(val) else None


def _parse_finite_fdr(raw: Any) -> float:
    """Extract a finite FDR float from a raw TSV cell or JSON value, defaulting to 1.0."""
    val = _parse_finite_float(raw)
    return 1.0 if val is None else val


def _validate_enrichment_filters(fdr: Optional[float], limit: Optional[int]) -> None:
    """Validate optional FDR and limit parameters fail-closed."""
    if fdr is not None and (not _is_finite_number(fdr) or not (0.0 <= fdr <= 1.0)):
        raise ValueError(f"fdr must be a finite number in [0.0, 1.0], got {fdr!r}")
    if limit is not None and (isinstance(limit, bool) or not isinstance(limit, int) or limit <= 0):
        raise ValueError(f"limit must be a positive integer, got {limit!r}")


def _rank_enrichment(scored: Iterable[Tuple[float, _T]], limit: Optional[int]) -> List[_T]:
    """Order ``(fdr, item)`` pairs ascending by FDR, keeping at most ``limit`` when specified."""
    key_fn = operator.itemgetter(0)
    ordered = heapq.nsmallest(limit, scored, key=key_fn) if limit is not None else sorted(scored, key=key_fn)
    return [item for _, item in ordered]


def _dedupe_first(items: Iterable[_T], key_fn: Callable[[_T], Any]) -> List[_T]:
    """Return items keeping only the first element seen for each computed key."""
    seen: set = set()
    unique: List[_T] = []
    for item in items:
        key = key_fn(item)
        if key not in seen:
            seen.add(key)
            unique.append(item)
    return unique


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
    columns = _col_map(header)
    cat_idx = columns.get("category")
    fdr_idx = columns.get("fdr")
    target = category.strip().lower() if category else None
    if target and cat_idx is None:
        return []
    if fdr is not None and fdr < 1.0 and fdr_idx is None:
        return []
    needed = [idx for idx in (cat_idx if target else None, fdr_idx) if idx is not None]
    maxsplit = max(needed) + 1 if needed else 0

    def _iter_scored() -> Iterator[Tuple[float, str]]:
        for row in rows:
            cols = row.split("\t", maxsplit) if maxsplit else ()
            if target and _col_value(cols, cat_idx).strip().lower() != target:
                continue
            value = _parse_finite_fdr(_col_value(cols, fdr_idx)) if fdr_idx is not None else 1.0
            if fdr is not None and value > fdr:
                continue
            yield value, row

    return _rank_enrichment(_iter_scored(), limit)


def _require_json_record_list(payload: Any, endpoint: str) -> List[Dict[str, Any]]:
    """Validate that a parsed JSON payload is a list of JSON objects."""
    if not isinstance(payload, list) or any(not isinstance(item, dict) for item in payload):
        raise ValueError(f"Expected JSON list of objects from {endpoint}")
    return payload


def filter_enrichment_records(
    records: Sequence[Dict[str, Any]],
    category: Optional[str] = None,
    fdr: Optional[float] = None,
    limit: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """JSON counterpart of :func:`filter_enrichment_rows`."""
    _validate_enrichment_filters(fdr, limit)
    target = category.strip().lower() if category else None

    def _iter_scored() -> Iterator[Tuple[float, Dict[str, Any]]]:
        for record in records:
            if not isinstance(record, dict):
                raise ValueError(f"Expected enrichment record object, got {type(record).__name__}")
            raw_cat = record.get("category")
            cat_text = "" if raw_cat is None else str(raw_cat)
            if target and cat_text.strip().lower() != target:
                continue
            value = _parse_finite_fdr(record.get("fdr", 1.0))
            if fdr is not None and value > fdr:
                continue
            yield value, record

    return _rank_enrichment(_iter_scored(), limit)


def _summarize_network(entries: Iterable[Tuple[Any, Any, Any]]) -> Dict[str, Any]:
    """Accumulate unique node count, edge count, and mean confidence score in a single pass."""
    nodes: set = set()
    edge_count = 0
    score_sum = 0.0
    score_count = 0
    for id_a, id_b, raw_score in entries:
        edge_count += 1
        if id_a is not None:
            nodes.add(id_a)
        if id_b is not None:
            nodes.add(id_b)
        score_val = _parse_finite_float(raw_score)
        if score_val is None:
            continue
        score_sum += score_val
        score_count += 1
    return {
        "nodes": len(nodes),
        "edges": edge_count,
        "average_score": (score_sum / score_count) if score_count else 0.0,
    }


def summarize_network_rows(header: Sequence[str], rows: Sequence[str]) -> Dict[str, Any]:
    """Compute node count, edge count and mean confidence for network TSV rows."""
    columns = _col_map(header)
    ida_idx = columns.get("stringId_A", 0)
    idb_idx = columns.get("stringId_B", 1)
    score_idx = columns.get("score")
    maxsplit = max(idx for idx in (ida_idx, idb_idx, score_idx) if idx is not None) + 1

    def _iter_entries() -> Iterator[Tuple[Any, Any, Any]]:
        for row in rows:
            cols = row.split("\t", maxsplit)
            n = len(cols)
            yield (
                cols[ida_idx] if n > ida_idx else None,
                cols[idb_idx] if n > idb_idx else None,
                cols[score_idx] if score_idx is not None and n > score_idx else None,
            )

    return _summarize_network(_iter_entries())


def summarize_network_records(records: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """JSON counterpart of :func:`summarize_network_rows`."""
    def _iter_entries() -> Iterator[Tuple[Any, Any, Any]]:
        for edge in records:
            if not isinstance(edge, dict):
                raise ValueError(f"Expected network edge object, got {type(edge).__name__}")
            yield edge.get("stringId_A"), edge.get("stringId_B"), edge.get("score")

    return _summarize_network(_iter_entries())


def parse_ranked_tsv(input_file: str) -> Tuple[List[str], List[Tuple[int, str]]]:
    """Validate a two-column ranked dataset (identifier, numeric score).

    Returns ``(valid_rows, malformed)`` where ``valid_rows`` are normalized
    ``"identifier\\tscore"`` strings and ``malformed`` is a list of
    ``(line_number, reason)`` tuples. Blank lines and ``#`` comments are skipped.
    """
    valid_rows: List[str] = []
    malformed: List[Tuple[int, str]] = []
    for line_num, row in _iter_tsv_rows(input_file):
        if len(row) < 2:
            malformed.append((line_num, "Fewer than 2 columns"))
            continue
        ident = row[0].strip()
        if not ident:
            malformed.append((line_num, "Empty identifier"))
            continue
        raw_score = row[1]
        try:
            score = float(raw_score)
        except ValueError:
            malformed.append((line_num, f"Non-numeric score '{raw_score.strip()}'"))
            continue
        if not math.isfinite(score):
            malformed.append((line_num, f"Non-finite score '{raw_score.strip()}'"))
            continue
        valid_rows.append(f"{ident}\t{score}")
    return valid_rows, malformed


def split_tsv(raw_text: str) -> Tuple[List[str], List[str]]:
    """Split a raw TSV payload into (header columns, data rows)."""
    lines = [line for line in raw_text.splitlines() if line and not line.isspace()]
    if not lines:
        return [], []
    return lines[0].split("\t"), lines[1:]


# ----------------------------------------------------------------------
# Subcommand implementations
# ----------------------------------------------------------------------

def _json_query_key(row: Dict[str, Any]) -> Any:
    """Return the deduplication key for a STRING mapping JSON record (preserving index 0)."""
    query_index = row.get("queryIndex")
    return query_index if query_index is not None else row.get("queryItem")


def _emit_enrichment_summary(entries: Sequence[Tuple[str, str, str, str]]) -> None:
    """Print the top-5 enriched term table to stdout."""
    emit(f"Top {len(entries)} Enriched Terms:")
    emit(f"{'Category':<15} {'Term':<15} {'FDR':<10} {'Description'}")
    emit(f"{'-'*15} {'-'*15} {'-'*10} {'-'*40}")
    for cat, term, fdr_text, desc in entries:
        emit(f"{cat[:14]:<15} {term[:14]:<15} {fdr_text:<10} {desc[:45]}")


def _summarize_enrichment_tsv_rows(
    header_cols: Sequence[str], rows: Sequence[str]
) -> List[Tuple[str, str, str, str]]:
    """Build top-N ``(category, term, fdr_text, description)`` rows from enrichment TSV lines."""
    columns = _col_map(header_cols)
    cat_idx = columns.get("category")
    term_idx = columns.get("term")
    desc_idx = columns.get("description")
    fdr_idx = columns.get("fdr")
    entries: List[Tuple[str, str, str, str]] = []
    for row in rows[:_ENRICHMENT_SUMMARY_LIMIT]:
        cols = row.split("\t")
        fdr_val = _parse_finite_fdr(_col_value(cols, fdr_idx)) if fdr_idx is not None else 1.0
        entries.append((
            _col_value(cols, cat_idx, "N/A"),
            _col_value(cols, term_idx, "N/A"),
            f"{fdr_val:.2e}",
            _col_value(cols, desc_idx, "N/A"),
        ))
    return entries


def _summarize_enrichment_records(
    records: Sequence[Dict[str, Any]],
) -> List[Tuple[str, str, str, str]]:
    """Build top-N ``(category, term, fdr_text, description)`` rows from enrichment JSON records."""
    entries: List[Tuple[str, str, str, str]] = []
    for record in records[:_ENRICHMENT_SUMMARY_LIMIT]:
        cat = record.get("category")
        term = record.get("term")
        desc = record.get("description")
        fdr_val = _parse_finite_fdr(record.get("fdr", 1.0))
        entries.append((
            str(cat) if cat is not None else "N/A",
            str(term) if term is not None else "N/A",
            f"{fdr_val:.2e}",
            str(desc) if desc is not None else "N/A",
        ))
    return entries


def cmd_species(args: argparse.Namespace) -> None:
    """Subcommand: species lookup."""
    query = (args.query or "").strip().lower()
    if query:
        organisms = [
            org
            for org in MODEL_ORGANISMS
            if query in str(org["taxon_id"])
            or query in org["scientific_name"].lower()
            or query in org["common_name"].lower()
        ]
        if not organisms:
            emit(f"No built-in match found for query: '{args.query}'.")
            emit("Use NCBI Taxonomy browser (https://www.ncbi.nlm.nih.gov/taxonomy) for other species.")
            return
        heading, sci_w, common_w = f"Found {len(organisms)} matching model organism(s):", 35, 25
    else:
        organisms = MODEL_ORGANISMS
        heading, sci_w, common_w = "Common Model Organisms and NCBI Taxon IDs:", 42, 30

    emit(heading)
    emit(f"{'Taxon ID':<10} {'Scientific Name':<{sci_w}} {'Common Name'}")
    emit(f"{'-'*10} {'-'*sci_w} {'-'*common_w}")
    for org in organisms:
        emit(f"{org['taxon_id']:<10} {org['scientific_name']:<{sci_w}} {org['common_name']}")


def cmd_map(args: argparse.Namespace) -> None:
    """Subcommand: map identifiers to STRING IDs."""
    ids = _load_identifiers(args.identifiers)
    params = _string_params(args.species, ids=ids, echo_query=args.echo_query)
    endpoint = f"{args.format}/get_string_ids"
    LOGGER.debug("Mapping %d identifier(s) against taxon %s", len(ids), args.species)

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = _post_text(get_http_client(), endpoint, params)

        if args.format == "json":
            records = _require_json_record_list(json.loads(raw_text), endpoint)
            if args.limit_to_best:
                records = _dedupe_first(records, _json_query_key)
            _write_json(args.output, records)
            emit(f"Mapped {len(records)} identifiers to JSON: {args.output}")
            return

        header_cols, data_rows = split_tsv(raw_text)
        if not header_cols:
            LOGGER.warning("STRING returned no mapping rows for the supplied identifiers.")
            write_text(args.output, "")
            emit(f"Mapped 0 matches to TSV: {args.output}")
            return

        if args.limit_to_best:
            query_idx = _col_map(header_cols).get("queryIndex", 0)
            maxsplit = query_idx + 1
            data_rows = _dedupe_first(
                data_rows,
                lambda row: _col_value(row.split("\t", maxsplit), query_idx, row),
            )

        _write_tsv(args.output, header_cols, data_rows)
        emit(f"Mapped {len(data_rows)} matches to TSV: {args.output}")


def cmd_network(args: argparse.Namespace) -> None:
    """Subcommand: network interaction query."""
    ids = _load_identifiers(args.identifiers)
    params = _string_params(
        args.species,
        ids=ids,
        required_score=args.required_score,
        network_type=args.network_type,
        add_nodes=args.add_nodes,
    )
    endpoint = f"{args.format}/network"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = _post_text(get_http_client(), endpoint, params)
        stats: Optional[Dict[str, Any]] = None
        if args.format == "json":
            edges = _require_json_record_list(json.loads(raw_text), endpoint)
            if args.summary:
                stats = summarize_network_records(edges)
        elif args.summary:
            header_cols, rows = split_tsv(raw_text)
            stats = summarize_network_rows(header_cols, rows)

        write_text(args.output, raw_text)

        if stats is not None:
            emit(
                f"Network summary: {stats['nodes']} nodes, {stats['edges']} interactions, "
                f"average score: {stats['average_score']:.3f}"
            )

        emit(f"Saved network data to: {args.output}")


def cmd_partners(args: argparse.Namespace) -> None:
    """Subcommand: interaction partners."""
    ids = _load_identifiers(args.identifiers)
    params = _string_params(
        args.species,
        ids=ids,
        limit=args.limit,
        required_score=args.required_score,
        network_type=args.network_type,
    )
    _run_text_endpoint(
        f"{args.format}/interaction_partners", params, args.output, "interaction partners", ids=ids, species=args.species
    )


def cmd_ppi_enrichment(args: argparse.Namespace) -> None:
    """Subcommand: PPI enrichment analysis."""
    ids = _load_identifiers(args.identifiers)
    params = _string_params(args.species, ids=ids, required_score=args.required_score)
    endpoint = f"{args.format}/ppi_enrichment"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = _post_text(get_http_client(), endpoint, params)
        if args.format == "json":
            record = first_record(json.loads(raw_text))
        else:
            header_cols, rows = split_tsv(raw_text)
            record = dict(zip(header_cols, rows[0].split("\t"), strict=False)) if rows else {}
        write_text(args.output, raw_text)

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
    ids = _load_identifiers(args.identifiers)
    params = _string_params(args.species, ids=ids)
    endpoint = f"{args.format}/enrichment"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        raw_text = _post_text(get_http_client(), endpoint, params)

        if args.format == "json":
            payload = _require_json_record_list(json.loads(raw_text), endpoint)
            records = filter_enrichment_records(
                payload,
                category=args.category,
                fdr=args.fdr,
                limit=args.limit,
            )
            _write_json(args.output, records)
            if args.summary:
                _emit_enrichment_summary(_summarize_enrichment_records(records))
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
        _write_tsv(args.output, header_cols, kept)

        if args.summary:
            _emit_enrichment_summary(_summarize_enrichment_tsv_rows(header_cols, kept))

        emit(f"Saved {len(kept)} enrichment terms to: {args.output}")


def cmd_functional_terms(args: argparse.Namespace) -> None:
    """Subcommand: functional terms query."""
    params = _string_params(args.species, term_text=args.term_text, limit=args.limit)
    _run_text_endpoint(
        f"{args.format}/functional_terms",
        params,
        args.output,
        f"functional terms matching '{args.term_text}'",
        species=args.species,
    )


def cmd_functional_annotation(args: argparse.Namespace) -> None:
    """Subcommand: functional annotations for proteins."""
    ids = _load_identifiers(args.identifiers)
    params = _string_params(args.species, ids=ids, allow_pubmed=args.allow_pubmed)
    _run_text_endpoint(
        f"{args.format}/functional_annotation",
        params,
        args.output,
        "functional annotations",
        ids=ids,
        species=args.species,
    )


def _homology(args: argparse.Namespace, endpoint_name: str, label: str) -> None:
    """Shared implementation for the homology subcommands."""
    ids = _load_identifiers(args.identifiers)
    params = _string_params(args.species, ids=ids)
    if args.species_b:
        params["species_b"] = args.species_b
    _run_text_endpoint(f"{args.format}/{endpoint_name}", params, args.output, label, ids=ids, species=args.species)


def cmd_homology(args: argparse.Namespace) -> None:
    """Subcommand: homology between species."""
    _homology(args, "homology", "homology data")


def cmd_homology_best(args: argparse.Namespace) -> None:
    """Subcommand: homology best hits."""
    _homology(args, "homology_best", "best homology hits")


def cmd_image(args: argparse.Namespace) -> None:
    """Subcommand: generate network visualization image."""
    ids = _load_identifiers(args.identifiers)
    params = _string_params(
        args.species,
        ids=ids,
        network_flavor=args.network_flavor,
        add_color_nodes=args.add_color_nodes,
        hide_node_labels=1 if args.hide_node_labels else 0,
    )
    endpoint = f"{args.format}/network"

    with api_guard(identifiers=ids, species=args.species, output=args.output):
        data_bytes = get_http_client().fetch_bytes(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "wb") as f:
            f.write(data_bytes)
        emit(f"Saved network image ({args.format}) to: {args.output} ({len(data_bytes)} bytes)")


def _validate_string_https_url(url: str) -> Tuple[str, str]:
    """Validate an absolute HTTPS URL on ``string-db.org`` and return ``(base_url, full_url)``."""
    safe_diag_url = _sanitize_url_for_log(url)
    try:
        parsed = urlsplit(url)
    except ValueError as exc:
        raise ValueError(f"Refusing malformed URL: {safe_diag_url}") from exc
    host = (parsed.hostname or "").lower()
    if (
        parsed.scheme != "https"
        or not host
        or parsed.username is not None
        or parsed.password is not None
        or "@" in parsed.netloc
    ):
        raise ValueError(f"Refusing to fetch non-HTTPS or malformed URL: {safe_diag_url}")
    if len(host) > 253 or not _VALID_HOSTNAME_RE.fullmatch(host):
        raise ValueError(f"Refusing malformed host in URL: {safe_diag_url}")
    try:
        port = parsed.port
    except ValueError as exc:
        raise ValueError(f"Refusing invalid port in URL: {safe_diag_url}") from exc
    if port not in (None, 443):
        raise ValueError(f"Refusing non-HTTPS port in URL: {safe_diag_url}")
    if host != "string-db.org" and not host.endswith(".string-db.org"):
        raise ValueError(f"Refusing to fetch URL outside string-db.org: {safe_diag_url}")
    safe_netloc = host if port is None else f"{host}:{port}"
    base_url = urlunsplit(("https", safe_netloc, "/", "", ""))
    full_url = urlunsplit(("https", safe_netloc, parsed.path or "/", parsed.query, ""))
    return base_url, full_url


class _HttpsOnlyProxyHandler(urllib.request.ProxyHandler):
    """Apply environment HTTPS proxy settings without registering non-HTTPS schemes."""

    def __init__(self) -> None:
        super().__init__(proxies={})

    def https_open(self, req: urllib.request.Request):
        proxy = urllib.request.getproxies().get("https")
        if not proxy:
            return None
        return self.proxy_open(req, proxy, "https")


class _SafeStringRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Re-validate every HTTP redirect target against the HTTPS/string-db.org allowlist."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        resolved = urljoin(req.full_url, newurl)
        try:
            _, safe_url = _validate_string_https_url(resolved)
        except ValueError as exc:
            raise urllib.error.URLError(f"Refusing redirect: {exc}") from exc
        new_req = super().redirect_request(req, fp, code, msg, headers, safe_url)
        if new_req is not None:
            for hdr_dict in (new_req.headers, new_req.unredirected_hdrs):
                for key in [k for k in hdr_dict if k.lower() in _SENSITIVE_REDIRECT_HEADERS]:
                    del hdr_dict[key]
        return new_req


def _build_string_https_opener() -> urllib.request.OpenerDirector:
    """Build an HTTPS-only opener that re-validates redirects against string-db.org."""
    opener = urllib.request.OpenerDirector()
    for handler in (
        _HttpsOnlyProxyHandler(),
        urllib.request.HTTPSHandler(),
        urllib.request.HTTPDefaultErrorHandler(),
        _SafeStringRedirectHandler(),
        urllib.request.HTTPErrorProcessor(),
    ):
        opener.add_handler(handler)
    return opener


_STRING_HTTPS_OPENER = _build_string_https_opener()


def _read_bounded(stream: Any, max_bytes: int) -> bytes:
    """Read at most ``max_bytes`` from ``stream``, failing closed with ``ValueError`` if exceeded."""
    data = stream.read(max_bytes + 1)
    if len(data) > max_bytes:
        raise ValueError(f"HTTP response exceeded maximum allowed size of {max_bytes} bytes")
    return data


def _bounded_gzip_decompress(data: bytes, max_bytes: int) -> bytes:
    """Decompress a gzip payload with an upper bound on decompressed size."""
    with gzip.GzipFile(fileobj=io.BytesIO(data)) as gz:
        out = gz.read(max_bytes + 1)
    if len(out) > max_bytes:
        raise ValueError(f"Decompressed payload exceeded maximum allowed size of {max_bytes} bytes")
    return out


def _decode_http_text(
    payload: bytes,
    content_encoding: Optional[str],
    charset: Optional[str],
    *,
    max_bytes: int = _MAX_DOWNLOAD_BYTES,
) -> str:
    """Decompress HTTP transport and payload gzip layers (bounded) and decode to text."""
    encoding = (content_encoding or "").strip().lower()
    if payload and encoding in ("gzip", "x-gzip"):
        payload = _bounded_gzip_decompress(payload, max_bytes)
    if payload.startswith(b"\x1f\x8b"):
        payload = _bounded_gzip_decompress(payload, max_bytes)
    target_charset = charset or "utf-8"
    try:
        return payload.decode(target_charset)
    except LookupError:
        return payload.decode("utf-8")


def _read_error_summary_body(exc: urllib.error.HTTPError) -> bytes:
    """Bounded-read a small error snippet (safely decompressing gzip) and always close ``exc``."""
    try:
        raw = exc.read(_MAX_ERROR_BODY_BYTES)
    except (OSError, http.client.HTTPException):
        return b""
    finally:
        exc.close()
    if not raw:
        return b""
    encoding = (exc.headers.get("Content-Encoding") or "").strip().lower() if exc.headers else ""
    if encoding in ("gzip", "x-gzip") or raw.startswith(b"\x1f\x8b"):
        try:
            raw = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(raw, _MAX_ERROR_BODY_BYTES)
        except zlib.error:
            return b""
    # Never pass gzip magic bytes to HttpError._summarize_body (which calls unbounded gzip.decompress).
    if raw.startswith(b"\x1f\x8b"):
        return b""
    return raw


def _parse_retry_after(raw: Optional[str]) -> Optional[float]:
    """Parse an HTTP ``Retry-After`` header (delta-seconds or RFC 7231 HTTP-date)."""
    if raw is None:
        return None
    delta = _parse_finite_float(raw)
    if delta is not None:
        return max(0.0, delta)
    try:
        retry_dt = email.utils.parsedate_to_datetime(raw)
    except (TypeError, ValueError, OverflowError):
        return None
    if retry_dt is None:
        return None
    if retry_dt.tzinfo is None:
        retry_dt = retry_dt.replace(tzinfo=timezone.utc)
    return max(0.0, (retry_dt - datetime.now(timezone.utc)).total_seconds())


def fetch_absolute_text(url: str, *, timeout: float = 60.0) -> str:
    """Fetch an absolute HTTPS URL hosted on ``string-db.org`` (or a subdomain).

    Values/Ranks status records hand back a fully qualified ``download_url`` on a
    version-pinned host (e.g. ``https://version-12-0.string-db.org/api/tsv/...``).
    Uses a rate-limited ``HttpClient`` for polite pacing together with an
    HTTPS-only opener that re-validates every HTTP redirect against the
    ``string-db.org`` allowlist.
    """
    if not _is_finite_number(timeout) or timeout <= 0:
        raise ValueError(f"Invalid positive finite timeout required, got {timeout!r}")
    base_url, full_url = _validate_string_https_url(url)
    safe_log_url = _sanitize_url_for_log(full_url)
    client = get_http_client(base_url=base_url)
    max_retries = 2
    next_min_sleep = 0.0

    for attempt in range(max_retries + 1):
        client.wait(min_sleep=next_min_sleep)
        req = urllib.request.Request(
            full_url,
            headers={"User-Agent": CALLER_IDENTITY, "Accept-Encoding": "gzip"},
            method="GET",
        )
        try:
            with _STRING_HTTPS_OPENER.open(req, timeout=float(timeout)) as resp:
                payload = _read_bounded(resp, _MAX_DOWNLOAD_BYTES)
                return _decode_http_text(
                    payload,
                    resp.headers.get("Content-Encoding"),
                    resp.headers.get_content_charset(),
                    max_bytes=_MAX_DOWNLOAD_BYTES,
                )
        except urllib.error.HTTPError as exc:
            status = exc.code
            retry_after_raw = exc.headers.get("Retry-After") if exc.headers else None
            if status in RETRYABLE_STATUS_CODES and attempt < max_retries:
                exc.close()
                retry_after = _parse_retry_after(retry_after_raw)
                delay = max(3.0 * (2**attempt), retry_after or 0.0)
                next_min_sleep = min(delay, 60.0)
                continue
            error_body = _read_error_summary_body(exc)
            raise HttpError(
                f"HTTP Error {status} while fetching {safe_log_url}",
                status_code=status,
                body=error_body,
                url=safe_log_url,
            ) from exc
        except (urllib.error.URLError, http.client.HTTPException, EOFError, zlib.error, OSError) as exc:
            if isinstance(exc, urllib.error.URLError) and isinstance(exc.__cause__, ValueError):
                raise exc.__cause__
            if attempt < max_retries:
                next_min_sleep = 3.0 * (2**attempt)
                continue
            raise HttpError(
                f"Network error fetching {safe_log_url}: {_redact_secrets(str(exc))}",
                url=safe_log_url,
            ) from exc

    raise AssertionError("unreachable")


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
        payload = json.loads(raw_text)
        record = first_record(payload)
        api_key = record.get("api_key")

        if args.output is not None:
            _write_json(args.output, payload)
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

    with _input_file_guard(args.input_file, "Input file"):
        valid_rows, malformed = parse_ranked_tsv(args.input_file)

    if malformed:
        LOGGER.warning("Encountered %d malformed row(s) in %s:", len(malformed), args.input_file)
        for line_num, reason in malformed[:5]:
            LOGGER.warning("  Line %d: %s", line_num, reason)
        if len(malformed) > 5:
            LOGGER.warning("  ... and %d more.", len(malformed) - 5)

    if not valid_rows:
        LOGGER.error("No valid data rows found in input file: %s", args.input_file)
        sys.exit(EXIT_ERROR)

    params = _string_params(
        args.species,
        api_key=api_key,
        ge_fdr=args.ge_fdr,
        identifiers="\n".join(valid_rows),
    )
    if args.rank_direction is not None:
        params["ge_enrichment_rank_direction"] = args.rank_direction

    with api_guard(species=args.species, output=args.output):
        raw_text = _post_text(get_http_client(), "json/valuesranks_enrichment_submit", params)
        write_text(args.output, raw_text)

        record = first_record(json.loads(raw_text))
        if str(record.get("status", "")).lower() == _JOB_STATUS_ERROR:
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
    with api_guard(output=output_path):
        try:
            results_tsv = fetch_absolute_text(download_url, timeout=timeout)
        except ValueError as exc:
            LOGGER.error("Could not download completed valuesranks results: %s", exc)
            sys.exit(EXIT_ERROR)
        write_text(output_path, results_tsv)
        emit(f"Saved completed valuesranks results to: {output_path}")
        if record.get("page_url"):
            emit(f"Interactive results page: {record['page_url']}")


def _fetch_valuesranks_status(
    client: HttpClient, query_path: str, timeout: float
) -> Tuple[str, Dict[str, Any], Any]:
    """Fetch and unpack a single Values/Ranks status payload."""
    raw_text = client.fetch_text(query_path, method="GET", timeout=timeout)
    record = first_record(json.loads(raw_text))
    return raw_text, record, record.get("status")


def _is_fatal_client_error(exc: Exception) -> bool:
    """Return True for non-retryable 4xx HTTP errors (excluding 429 rate limits)."""
    status_code = getattr(exc, "status_code", None)
    return isinstance(status_code, int) and 400 <= status_code < 500 and status_code != 429


def _wait_poll_backoff(
    sleep_interval: float, remaining: float, level: int, msg: str, *args: Any
) -> float:
    """Log ``msg % args`` with the computed backoff delay, sleep up to ``remaining`` seconds, and advance backoff."""
    sleep_for = min(sleep_interval, remaining)
    if LOGGER.isEnabledFor(level):
        detail = msg % args if args else msg
        LOGGER.log(level, "%s in %.1fs", detail, sleep_for)
    time.sleep(sleep_for)
    return min(sleep_interval * _POLL_BACKOFF_FACTOR, _POLL_MAX_INTERVAL)


def _poll_valuesranks_status(
    client: HttpClient,
    query_path: str,
    *,
    job_id: str,
    output_path: str,
    timeout: float,
) -> None:
    """Poll Values/Ranks job status with exponential backoff until terminal state or timeout."""
    deadline = time.monotonic() + timeout
    sleep_interval = _POLL_INITIAL_INTERVAL
    consecutive_errors = 0

    while True:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            LOGGER.error("Job %s exceeded timeout of %ss.", job_id, timeout)
            sys.exit(EXIT_ERROR)

        try:
            raw_text, record, status_val = _fetch_valuesranks_status(
                client, query_path, timeout=max(1.0, min(remaining, _POLL_REQUEST_CAP))
            )
            consecutive_errors = 0
        except (HttpError, http.client.HTTPException, EOFError, zlib.error, ValueError) as exc:
            if _is_fatal_client_error(exc):
                handle_api_error(exc)
            consecutive_errors += 1
            remaining = deadline - time.monotonic()
            safe_exc = _redact_secrets(str(exc))
            if consecutive_errors >= _POLL_MAX_CONSECUTIVE_ERRORS or remaining <= 0:
                LOGGER.error(
                    "Giving up after %d consecutive polling failure(s): %s",
                    consecutive_errors,
                    safe_exc,
                )
                handle_api_error(exc)
            sleep_interval = _wait_poll_backoff(
                sleep_interval,
                remaining,
                logging.WARNING,
                "Transient polling failure %d/%d (%s); retrying",
                consecutive_errors,
                _POLL_MAX_CONSECUTIVE_ERRORS,
                safe_exc,
            )
            continue

        status_norm = str(status_val or "").strip().lower()
        if status_norm == _JOB_STATUS_SUCCESS:
            _handle_valuesranks_success(record, output_path, deadline - time.monotonic())
            return

        if status_norm in _JOB_STATUS_ERRORS:
            LOGGER.error(
                "Job failed with status '%s': %s", status_val, record.get("message") or raw_text
            )
            with api_guard(output=output_path):
                write_text(output_path, raw_text)
            sys.exit(EXIT_ERROR)

        remaining = deadline - time.monotonic()
        if remaining <= 0:
            LOGGER.error("Job status '%s' exceeded timeout of %ss.", status_val, timeout)
            sys.exit(EXIT_ERROR)
        sleep_interval = _wait_poll_backoff(
            sleep_interval,
            remaining,
            logging.DEBUG,
            "Job %s status=%s; polling again",
            job_id,
            status_val,
        )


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
    query_path = f"json/valuesranks_enrichment_status?{urlencode(params)}"
    client = get_http_client(max_retries=0)

    if not args.wait:
        with api_guard(output=args.output):
            raw_text, _, status_val = _fetch_valuesranks_status(
                client, query_path, timeout=min(float(args.timeout), _SINGLE_STATUS_TIMEOUT_CAP)
            )
            write_text(args.output, raw_text)
        emit(f"Job status: {status_val}. Saved status to: {args.output}")
        return

    _poll_valuesranks_status(
        client, query_path, job_id=args.job_id, output_path=args.output, timeout=args.timeout
    )


def cmd_dashboard(args: argparse.Namespace) -> None:
    """Subcommand: generate interactive HTML dashboard from CLI output files."""
    scripts_dir = os.path.dirname(os.path.abspath(__file__))
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    try:
        from dashboard_builder import build_dashboard_html
    except ImportError as exc:  # pragma: no cover - packaging failure
        LOGGER.error("Could not import dashboard_builder: %s", exc)
        sys.exit(EXIT_ERROR)

    supplied = {key: value for key in _DASHBOARD_INPUT_KEYS if (value := getattr(args, key, None)) is not None}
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
    except (OSError, ValueError, UnicodeDecodeError, csv.Error) as exc:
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


_POSITIVE_SPECIES_B = _int_range(min_val=1, name="species_b")


def _taxon_id_list(raw: str) -> str:
    """Validate one or more comma-separated positive NCBI Taxon IDs."""
    parts = [part.strip() for part in raw.split(",")]
    if any(not part for part in parts):
        raise argparse.ArgumentTypeError(f"species_b must be positive integer taxon ID(s), got {raw!r}")
    return ",".join(str(_POSITIVE_SPECIES_B(part)) for part in parts)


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
    structure_timeout_float = _float_range(0.0, min_exclusive=True, name="structure-timeout")
    env_api_key = os.getenv("STRING_API_KEY")

    def add_query_args(sub: argparse.ArgumentParser, species_help: str = "NCBI Taxon ID") -> None:
        sub.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
        sub.add_argument("--species", "-s", type=pos_int, required=True, help=species_help)

    def add_output_arg(sub: argparse.ArgumentParser, help_text: str = "Destination output file path") -> None:
        sub.add_argument("--output", "-o", type=_non_empty_str, required=True, help=help_text)

    def add_tabular_output(sub: argparse.ArgumentParser) -> None:
        sub.add_argument("--format", "-f", choices=_TABULAR_FORMATS, default="tsv", help="Output format")
        add_output_arg(sub)

    def add_api_key_arg(sub: argparse.ArgumentParser, help_text: str) -> None:
        sub.add_argument("--api_key", default=env_api_key, help=help_text)

    p_species = subparsers.add_parser("species", help="Lookup NCBI Taxon ID for model organisms")
    p_species.add_argument("--query", "-q", type=str, help="Search query (common name, scientific name, or taxon ID)")
    p_species.set_defaults(func=cmd_species)

    p_map = subparsers.add_parser("map", help="Map identifiers to STRING IDs")
    add_query_args(p_map)
    p_map.add_argument("--echo_query", type=int, default=1, choices=[0, 1], help="Include query item in output")
    p_map.add_argument("--limit_to_best", action="store_true", help="Keep only best match per query")
    add_tabular_output(p_map)
    p_map.set_defaults(func=cmd_map)

    p_net = subparsers.add_parser("network", help="Retrieve interaction network for identifiers")
    add_query_args(p_net)
    p_net.add_argument("--required_score", type=score_int, default=400, help="Confidence threshold (0-1000)")
    p_net.add_argument("--network_type", choices=_NETWORK_TYPES, default="functional", help="Network type")
    p_net.add_argument("--add_nodes", type=non_neg_int, default=0, help="Number of additional interactors to add")
    p_net.add_argument("--summary", action="store_true", help="Print summary statistics to stdout")
    add_tabular_output(p_net)
    p_net.set_defaults(func=cmd_network)

    p_part = subparsers.add_parser("partners", help="Retrieve interaction partners for seed proteins")
    add_query_args(p_part)
    p_part.add_argument("--limit", type=pos_int, default=10, help="Maximum partners per seed protein")
    p_part.add_argument("--required_score", type=score_int, default=400, help="Confidence threshold (0-1000)")
    p_part.add_argument("--network_type", choices=_NETWORK_TYPES, default="functional", help="Network type")
    add_tabular_output(p_part)
    p_part.set_defaults(func=cmd_partners)

    p_ppi = subparsers.add_parser("ppi-enrichment", help="Calculate PPI network statistical enrichment")
    add_query_args(p_ppi)
    p_ppi.add_argument("--required_score", type=score_int, default=400, help="Confidence threshold (0-1000)")
    add_tabular_output(p_ppi)
    p_ppi.set_defaults(func=cmd_ppi_enrichment)

    p_enr = subparsers.add_parser("enrichment", help="Calculate functional enrichment (GO, KEGG, Reactome)")
    add_query_args(p_enr)
    p_enr.add_argument("--category", type=str, help="Filter category (e.g. Process, Component, Function, KEGG, Reactome)")
    p_enr.add_argument("--fdr", type=fdr_float, help="FDR significance threshold (0.0-1.0, e.g. 0.05)")
    p_enr.add_argument("--limit", type=pos_int, help="Limit to top N enriched terms (>= 1)")
    p_enr.add_argument("--summary", action="store_true", help="Print top 5 enriched terms to stdout")
    add_tabular_output(p_enr)
    p_enr.set_defaults(func=cmd_enrichment)

    p_ft = subparsers.add_parser("functional-terms", help="Search functional terms by description or ID")
    p_ft.add_argument("--term_text", type=_non_empty_str, required=True, help="Search text (e.g. 'Melanoma' or 'GO:0008543')")
    p_ft.add_argument("--species", "-s", type=pos_int, default=9606, help="NCBI Taxon ID (default: 9606)")
    p_ft.add_argument("--limit", type=pos_int, default=100, help="Maximum terms to return")
    add_tabular_output(p_ft)
    p_ft.set_defaults(func=cmd_functional_terms)

    p_fa = subparsers.add_parser("functional-annotation", help="Retrieve functional annotations for proteins")
    add_query_args(p_fa)
    p_fa.add_argument("--allow_pubmed", type=int, default=0, choices=[0, 1], help="Include PubMed textmining annotations")
    add_tabular_output(p_fa)
    p_fa.set_defaults(func=cmd_functional_annotation)

    for cmd_name, cmd_help, handler in (
        ("homology", "Retrieve cross-species homology data", cmd_homology),
        ("homology-best", "Retrieve best cross-species homology matches", cmd_homology_best),
    ):
        p_hom = subparsers.add_parser(cmd_name, help=cmd_help)
        add_query_args(p_hom, species_help="Primary NCBI Taxon ID")
        p_hom.add_argument("--species_b", type=_taxon_id_list, help="Target species Taxon ID (or comma-separated IDs)")
        add_tabular_output(p_hom)
        p_hom.set_defaults(func=handler)

    p_img = subparsers.add_parser("image", help="Generate network visualization image (PNG or SVG)")
    add_query_args(p_img)
    p_img.add_argument("--format", "-f", choices=["image", "highres_image", "svg"], default="image", help="Image format")
    p_img.add_argument("--network_flavor", choices=["evidence", "confidence", "actions"], default="evidence", help="Edge style")
    p_img.add_argument("--add_color_nodes", type=non_neg_int, default=0, help="Number of white neighbor nodes to add")
    p_img.add_argument("--hide_node_labels", action="store_true", help="Hide protein labels on nodes")
    add_output_arg(p_img, "Destination output file path (.png or .svg)")
    p_img.set_defaults(func=cmd_image)

    p_vr_k = subparsers.add_parser("valuesranks-key", help="Fetch anonymous API key for valuesranks analysis")
    p_vr_k.add_argument("--output", "-o", type=_non_empty_str, help="Optional output path to save key JSON")
    p_vr_k.set_defaults(func=cmd_valuesranks_key)

    p_vr_s = subparsers.add_parser("valuesranks-submit", help="Submit ranked expression dataset for GSEA-style enrichment")
    p_vr_s.add_argument("--input_file", type=_non_empty_str, required=True, help="Path to TSV file with columns: identifier, numeric_score")
    p_vr_s.add_argument("--species", "-s", type=pos_int, required=True, help="NCBI Taxon ID")
    add_api_key_arg(p_vr_s, "API key from valuesranks-key (default: STRING_API_KEY environment variable)")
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
    add_output_arg(p_vr_s, "Destination output file path for job metadata JSON")
    p_vr_s.set_defaults(func=cmd_valuesranks_submit)

    p_vr_st = subparsers.add_parser("valuesranks-status", help="Check status or wait for valuesranks analysis completion")
    p_vr_st.add_argument("--job_id", type=_non_empty_str, required=True, help="Job ID returned from valuesranks-submit")
    add_api_key_arg(p_vr_st, "API key used during job submission (default: STRING_API_KEY environment variable)")
    p_vr_st.add_argument("--wait", action="store_true", help="Poll until job finishes and download final TSV results")
    p_vr_st.add_argument("--timeout", type=pos_int, default=300, help="Maximum seconds to wait (default: 300)")
    add_output_arg(p_vr_st)
    p_vr_st.set_defaults(func=cmd_valuesranks_status)

    p_dash = subparsers.add_parser("dashboard", help="Generate standalone interactive HTML dashboard")
    p_dash.add_argument("--title", default="STRING Database Analysis Dashboard", help="Dashboard title")
    p_dash.add_argument("--map_file", type=_non_empty_str, help="Path to mapped proteins TSV/JSON")
    p_dash.add_argument("--network_file", type=_non_empty_str, help="Path to network edges TSV/JSON")
    p_dash.add_argument("--ppi_file", type=_non_empty_str, help="Path to PPI enrichment stats TSV/JSON")
    p_dash.add_argument("--enrichment_file", type=_non_empty_str, help="Path to functional enrichment TSV/JSON")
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
        type=structure_timeout_float,
        default=10.0,
        help="Per-request timeout in seconds for UniProt/AlphaFold/RCSB lookups (default: 10)",
    )
    add_output_arg(p_dash, "Destination output HTML file (e.g. dashboard.html)")
    p_dash.set_defaults(func=cmd_dashboard)

    return parser


def main(argv: Optional[Sequence[str]] = None) -> None:
    _configure_stdio()
    parser = build_parser()
    args = parser.parse_args(argv)
    configure_logging(args.log_level)
    ensure_license_check()
    args.func(args)


if __name__ == "__main__":
    main()
