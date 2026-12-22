"""Interactive HTML Dashboard Builder for STRING Database Analysis.

Generates standalone, responsive HTML/JS/CSS dashboards with:
- Zero external library/CDN dependencies: runs 100% reliably in sandboxes, iframes, and offline environments.
- Native HTML5 3D Canvas Macromolecular Viewer: real-time 3D ribbon, spline backbone, ball & stick, and
  spacefill rendering of *real* AlphaFold or RCSB PDB coordinates, with mouse drag rotation, zoom, auto-spin,
  and pLDDT confidence coloring for AlphaFold models. Proteins whose structure cannot be resolved show an
  explicit empty state - coordinates and confidence values are never synthesized.
- Interactive Linear Domain Architecture Map built from UniProt feature annotations resolved at build time.
- Interactive Physics-based Network Graph: drag, pan, zoom, layout selector (Physics, Concentric, Circular),
  Ego-network focus, and live confidence score slider.
- STRING Multi-Channel Evidence Inspector: Experimental, Curated DB, and Text Mining subscores
  listed per direct interacting partner.
- Bidirectional Cross-Highlighting: Hovering pathways highlights network nodes; clicking nodes filters enrichment terms.
- Dual Enrichment Views: Searchable, category-filterable table and Significance Bubble / Dot Plot.
- Light / Dark / System icon-only theme selector with live system-preference tracking.
- CSV export for filtered functional enrichment terms.

Every value rendered by the dashboard originates either from the STRING CLI output files supplied by the
caller or from a live lookup against UniProt / AlphaFold / RCSB. There is no built-in gene table and no
placeholder content.
"""

import concurrent.futures
import contextlib
import csv
import gzip
import heapq
import html
import http.client
import io
import json
import logging
import math
import operator
import os
import re
import stat
import urllib.error
import urllib.parse
import urllib.request
import zlib
from typing import Any, Dict, Iterator, List, NamedTuple, Optional, Sequence, Set, TextIO, Tuple

LOGGER = logging.getLogger("dashboard_builder")

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_FIELDS = "accession,length,ft_domain,ft_region,ft_dna_bind,ft_zn_fing,xref_pdb"
ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"
RCSB_DOWNLOAD_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
USER_AGENT = "science-skills-string-dashboard/1.0"

_ALLOWED_HOST_SUFFIXES = ("uniprot.org", "ebi.ac.uk", "rcsb.org")
_VALID_HOSTNAME_RE = re.compile(
    r"^[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?(?:\.[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?)*$"
)
_SENSITIVE_REDIRECT_HEADERS = frozenset({"proxy-authorization", "authorization", "cookie"})
_MAX_RESPONSE_BYTES = 32 * 1024 * 1024

DEFAULT_TIMEOUT = 10.0
MAX_DOMAINS_PER_PROTEIN = 8
MAX_ENRICHMENT_TERMS = 150
_MAX_FETCH_WORKERS = 6
_SOURCE_ALPHAFOLD = "alphafold"
_SOURCE_RCSB = "rcsb"
_PREFERRED_FEATURE_TYPES = frozenset({"Domain", "DNA binding", "Zinc finger"})
_PRIMARY_ALT_LOCS = (" ", "A")
_JS_JSON_TRANS = str.maketrans({
    "&": "\\u0026",
    "<": "\\u003c",
    ">": "\\u003e",
    "\u2028": "\\u2028",
    "\u2029": "\\u2029",
})

# Deterministic palette applied to whatever domains UniProt reports.
DOMAIN_PALETTE = [
    "#3b82f6", "#10b981", "#f59e0b", "#8b5cf6",
    "#ef4444", "#14b8a6", "#ec4899", "#6366f1",
]

# UniProt "Region" descriptions that carry no architectural meaning for the domain track.
_NOISY_REGION_PREFIXES = ("Interaction with", "Disordered", "Necessary for", "Required for", "Sufficient for")


def _validate_timeout(timeout: float) -> float:
    """Validate that a network timeout is a positive finite number."""
    if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError(f"Invalid positive finite timeout required, got {timeout!r}")
    return float(timeout)


def _sanitize_url_for_log(url: str) -> str:
    """Return a diagnostic URL summary omitting userinfo, query string, and fragment."""
    try:
        parsed = urllib.parse.urlsplit(url)
    except ValueError:
        return "<malformed url>"
    netloc = parsed.netloc
    if "@" in netloc:
        netloc = "<REDACTED>@" + netloc.rsplit("@", 1)[1]
    return urllib.parse.urlunsplit((parsed.scheme, netloc, parsed.path, "", ""))


def _validate_https_url(url: str) -> str:
    """Allow only HTTPS URLs targeting approved bioinformatic hosts (blocks file:// and SSRF)."""
    safe_diag_url = _sanitize_url_for_log(url)
    try:
        parsed = urllib.parse.urlsplit(url)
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
        raise ValueError(f"Refusing non-HTTPS or malformed URL: {safe_diag_url}")
    if len(host) > 253 or not _VALID_HOSTNAME_RE.fullmatch(host):
        raise ValueError(f"Refusing malformed host in URL: {safe_diag_url}")
    try:
        port = parsed.port
    except ValueError as exc:
        raise ValueError(f"Refusing invalid port in URL: {safe_diag_url}") from exc
    if port not in (None, 443):
        raise ValueError(f"Refusing non-HTTPS port in URL: {safe_diag_url}")
    if not any(host == suffix or host.endswith(f".{suffix}") for suffix in _ALLOWED_HOST_SUFFIXES):
        raise ValueError(f"Refusing URL outside approved bioinformatic hosts: {safe_diag_url}")
    safe_netloc = host if port is None else f"{host}:{port}"
    return urllib.parse.urlunsplit(("https", safe_netloc, parsed.path or "/", parsed.query, ""))


class _HttpsOnlyProxyHandler(urllib.request.ProxyHandler):
    """Apply environment HTTPS proxy settings without registering non-HTTPS schemes."""

    def __init__(self) -> None:
        super().__init__(proxies={})

    def https_open(self, req: urllib.request.Request):
        proxy = urllib.request.getproxies().get("https")
        if not proxy:
            return None
        return self.proxy_open(req, proxy, "https")


class _SafeRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Re-validate every HTTP redirect target against the HTTPS/host allowlist."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        resolved = urllib.parse.urljoin(req.full_url, newurl)
        try:
            safe_url = _validate_https_url(resolved)
        except ValueError as exc:
            raise urllib.error.URLError(f"Refusing redirect: {exc}") from exc
        new_req = super().redirect_request(req, fp, code, msg, headers, safe_url)
        if new_req is not None:
            for hdr_dict in (new_req.headers, new_req.unredirected_hdrs):
                for key in [k for k in hdr_dict if k.lower() in _SENSITIVE_REDIRECT_HEADERS]:
                    del hdr_dict[key]
        return new_req


def _build_https_opener() -> urllib.request.OpenerDirector:
    """Build an opener supporting only HTTPS (no file://, ftp://, or plaintext http://)."""
    opener = urllib.request.OpenerDirector()
    for handler in (
        _HttpsOnlyProxyHandler(),
        urllib.request.HTTPSHandler(),
        urllib.request.HTTPDefaultErrorHandler(),
        _SafeRedirectHandler(),
        urllib.request.HTTPErrorProcessor(),
    ):
        opener.add_handler(handler)
    return opener


_HTTPS_OPENER = _build_https_opener()


def _bounded_gzip_decompress(data: bytes, max_bytes: int) -> bytes:
    """Decompress a gzip payload with an upper bound on decompressed size."""
    with gzip.GzipFile(fileobj=io.BytesIO(data)) as gz:
        out = gz.read(max_bytes + 1)
    if len(out) > max_bytes:
        raise ValueError(f"Decompressed payload exceeded maximum allowed size of {max_bytes} bytes")
    return out


def _decompress_response_bytes(
    payload: bytes,
    content_encoding: Optional[str],
    *,
    max_bytes: int = _MAX_RESPONSE_BYTES,
) -> bytes:
    """Decompress transport and payload gzip layers with an upper size bound."""
    encoding = (content_encoding or "").strip().lower()
    if payload and encoding in ("gzip", "x-gzip"):
        payload = _bounded_gzip_decompress(payload, max_bytes)
    if payload.startswith(b"\x1f\x8b"):
        payload = _bounded_gzip_decompress(payload, max_bytes)
    return payload


def _http_get(url: str, timeout: float) -> Optional[bytes]:
    """Perform an HTTPS GET to an approved host, returning ``None`` on failure."""
    timeout = _validate_timeout(timeout)
    try:
        safe_url = _validate_https_url(url)
    except ValueError as exc:
        LOGGER.warning("%s", exc)
        return None
    log_url = _sanitize_url_for_log(safe_url)
    request = urllib.request.Request(
        safe_url, headers={"User-Agent": USER_AGENT, "Accept-Encoding": "gzip"}
    )
    try:
        with _HTTPS_OPENER.open(request, timeout=timeout) as response:
            payload = response.read(_MAX_RESPONSE_BYTES + 1)
            if len(payload) > _MAX_RESPONSE_BYTES:
                raise ValueError(
                    f"HTTP response exceeded maximum allowed size of {_MAX_RESPONSE_BYTES} bytes"
                )
            return _decompress_response_bytes(
                payload, response.headers.get("Content-Encoding"), max_bytes=_MAX_RESPONSE_BYTES
            )
    except urllib.error.HTTPError as exc:
        exc.close()
        LOGGER.debug("HTTP %s from %s", exc.code, log_url)
    except (
        urllib.error.URLError,
        http.client.HTTPException,
        TimeoutError,
        gzip.BadGzipFile,
        EOFError,
        zlib.error,
        ValueError,
        OSError,
    ) as exc:
        LOGGER.debug("Network failure for %s: %s", log_url, exc)
    return None


def _http_get_json(url: str, timeout: float) -> Optional[Any]:
    """GET a URL and decode the JSON body, returning ``None`` on any failure."""
    payload = _http_get(url, timeout)
    if payload is None:
        return None
    try:
        return json.loads(payload.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        LOGGER.debug("Malformed JSON from %s: %s", _sanitize_url_for_log(url), exc)
        return None


def _uniprot_query(preferred_name: str, string_id: str, taxon_id: str) -> str:
    """Build a UniProt query preferring the exact STRING cross-reference."""
    clauses = []
    if string_id and "." in string_id:
        clauses.append(f"(xref:string-{string_id})")
    if preferred_name:
        gene_clause = f"(gene:{preferred_name} AND reviewed:true"
        gene_clause += f" AND organism_id:{taxon_id})" if taxon_id else ")"
        clauses.append(gene_clause)
    return " OR ".join(clauses)


def _is_plain_int(value: Any) -> bool:
    """Return True for ``int`` values excluding ``bool``."""
    return isinstance(value, int) and not isinstance(value, bool)


def _empty_annotation() -> Dict[str, Any]:
    """Return a fresh empty protein annotation record."""
    return {"uniprot": "", "pdb": "", "length": 0, "domain_list": [], "domains": ""}


def _first_dict(payload: Any) -> Optional[Dict[str, Any]]:
    """Return ``payload`` if it is a dict, or its first element if it is a list starting with a dict."""
    if isinstance(payload, dict):
        return payload
    if isinstance(payload, list) and payload and isinstance(payload[0], dict):
        return payload[0]
    return None


def _parse_domain_feature(feature: Any) -> Optional[Dict[str, Any]]:
    """Extract a validated domain feature dict from a single UniProt feature object."""
    if not isinstance(feature, dict):
        return None
    raw_type = feature.get("type")
    ftype = raw_type if isinstance(raw_type, str) else ""
    location = feature.get("location")
    if not isinstance(location, dict):
        return None
    start_obj = location.get("start")
    end_obj = location.get("end")
    start = start_obj.get("value") if isinstance(start_obj, dict) else None
    end = end_obj.get("value") if isinstance(end_obj, dict) else None
    if not _is_plain_int(start) or not _is_plain_int(end) or end < start:
        return None
    raw_desc = feature.get("description")
    name = raw_desc.strip() if isinstance(raw_desc, str) else ""
    return {"type": ftype, "name": name or ftype, "start": start, "end": end}


def _extract_domains(entry: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Convert UniProt feature records into domain-track segments."""
    raw_features = entry.get("features")
    features = raw_features if isinstance(raw_features, list) else []
    typed = [parsed for feature in features if (parsed := _parse_domain_feature(feature)) is not None]

    selected = [f for f in typed if f["type"] in _PREFERRED_FEATURE_TYPES]
    if not selected:
        selected = [
            f
            for f in typed
            if f["type"] == "Region" and not f["name"].startswith(_NOISY_REGION_PREFIXES)
        ]

    selected.sort(key=operator.itemgetter("start"))
    return [
        {
            "name": feature["name"],
            "start": feature["start"],
            "end": feature["end"],
            "color": DOMAIN_PALETTE[index % len(DOMAIN_PALETTE)],
        }
        for index, feature in enumerate(selected[:MAX_DOMAINS_PER_PROTEIN])
    ]


def _first_pdb_xref(entry: Dict[str, Any]) -> str:
    """Return the first PDB cross-reference ID from a UniProt entry, or empty string."""
    raw_xrefs = entry.get("uniProtKBCrossReferences")
    if not isinstance(raw_xrefs, list):
        return ""
    for xref in raw_xrefs:
        if isinstance(xref, dict) and xref.get("database") == "PDB":
            pdb_id = xref.get("id")
            if isinstance(pdb_id, str) and pdb_id:
                return pdb_id
    return ""


def resolve_protein_annotation(
    preferred_name: str,
    string_id: str = "",
    taxon_id: str = "",
    timeout: float = DEFAULT_TIMEOUT,
) -> Dict[str, Any]:
    """Resolve UniProt accession, sequence length, domains and a PDB entry for a protein.

    Works for any protein in any organism by querying the UniProt REST API with the
    STRING cross-reference (falling back to a reviewed gene-name lookup). Returns an
    empty-but-well-formed record when nothing can be resolved, so callers never have
    to substitute placeholder values.
    """
    query = _uniprot_query(preferred_name, string_id, taxon_id)
    if not query:
        return _empty_annotation()

    params = urllib.parse.urlencode(
        {"query": query, "fields": UNIPROT_FIELDS, "format": "json", "size": 1}
    )
    payload = _http_get_json(f"{UNIPROT_SEARCH_URL}?{params}", timeout)
    results = payload.get("results") if isinstance(payload, dict) else None
    entry = _first_dict(results) if isinstance(results, list) else None
    if entry is None:
        LOGGER.info("No UniProt entry resolved for %s (%s)", preferred_name or "?", string_id or "no STRING id")
        return _empty_annotation()

    first_pdb = _first_pdb_xref(entry)
    domain_list = _extract_domains(entry)
    raw_acc = entry.get("primaryAccession")
    seq_obj = entry.get("sequence")
    raw_len = seq_obj.get("length", 0) if isinstance(seq_obj, dict) else 0
    seq_len = raw_len if _is_plain_int(raw_len) and raw_len >= 0 else 0
    return {
        "uniprot": raw_acc if isinstance(raw_acc, str) else "",
        "pdb": first_pdb,
        "length": seq_len,
        "domain_list": domain_list,
        "domains": ", ".join(f"{d['name']} ({d['start']}-{d['end']})" for d in domain_list),
    }


def _safe_finite_float(value: Any, default: float = 0.0) -> float:
    """Convert ``value`` to a finite float, returning ``default`` if invalid or non-finite."""
    if value is None or value == "" or isinstance(value, bool):
        return default
    try:
        num = float(value)
    except (TypeError, ValueError, OverflowError):
        return default
    return num if math.isfinite(num) else default


def _safe_int(value: Any, default: int = 0) -> int:
    """Convert ``value`` to an int, returning ``default`` if invalid."""
    if value is None or value == "" or isinstance(value, bool):
        return default
    try:
        return int(value)
    except (TypeError, ValueError, OverflowError):
        return default


def _sanitize_metric(value: Any, default: Any = "N/A") -> Any:
    """Ensure a PPI summary metric is JSON-safe (no NaN/Infinity or None)."""
    if value is None or value == "":
        return default
    if isinstance(value, float) and not math.isfinite(value):
        return default
    return value


def _serialize_js_json(data: Any) -> str:
    """Serialize JSON safely for embedding inside an HTML ``<script>`` block."""
    return json.dumps(data, allow_nan=False, separators=(",", ":")).translate(_JS_JSON_TRANS)


def _open_regular_text(filepath: Optional[str]) -> Optional[TextIO]:
    """Open ``filepath`` as UTF-8 (stripping any BOM) if it refers to a regular file."""
    if not filepath:
        return None
    try:
        handle = open(filepath, "r", encoding="utf-8-sig", newline="")
    except (FileNotFoundError, IsADirectoryError):
        return None
    except PermissionError:
        # Windows raises PermissionError instead of IsADirectoryError when opening a directory.
        if os.path.isdir(filepath):
            return None
        raise
    if not stat.S_ISREG(os.fstat(handle.fileno()).st_mode):
        handle.close()
        return None
    return handle


def _is_blank_tsv_row(row: Sequence[str]) -> bool:
    """Return True when every cell in ``row`` is empty or whitespace."""
    return not row or all(not cell or cell.isspace() for cell in row)


def _parse_tsv_header(reader: Any) -> List[str]:
    """Advance ``reader`` past blank lines and leading ``#`` comments to return the header."""
    for row in reader:
        if _is_blank_tsv_row(row) or row[0].lstrip().startswith("#"):
            continue
        return [col.strip() for col in row]
    return []


def _iter_tsv_dicts(reader: Any, header: Sequence[str]) -> Iterator[Dict[str, str]]:
    """Yield stripped column dicts from the remaining rows of a TSV reader."""
    header_len = len(header)
    for row in reader:
        if _is_blank_tsv_row(row):
            continue
        if len(row) <= header_len:
            yield dict(zip(header, map(str.strip, row), strict=False))
        else:
            yield {
                (header[i] if i < header_len else f"col_{i}"): col.strip()
                for i, col in enumerate(row)
            }


def _peek_first_nonspace(handle: TextIO) -> str:
    """Return the first non-whitespace character in ``handle`` and rewind to offset 0."""
    first_char = ""
    for line in handle:
        stripped = line.lstrip()
        if stripped:
            first_char = stripped[0]
            break
    handle.seek(0)
    return first_char


def _iter_json_records(data: Any, filepath: Optional[str]) -> Iterator[Dict[str, Any]]:
    """Validate a parsed JSON payload and yield its object records."""
    if isinstance(data, list):
        if any(not isinstance(row, dict) for row in data):
            raise ValueError(f"Expected list of JSON objects in {filepath}")
        return iter(data)
    if isinstance(data, dict):
        return iter((data,))
    raise ValueError(f"Expected JSON object or list of objects in {filepath}")


@contextlib.contextmanager
def _open_records(filepath: Optional[str]) -> Iterator[Iterator[Dict[str, Any]]]:
    """Stream row dicts from a STRING TSV or JSON file, opening it at most once."""
    handle = _open_regular_text(filepath)
    if handle is None:
        yield iter(())
        return
    with handle:
        first_char = _peek_first_nonspace(handle)
        if not first_char:
            yield iter(())
            return
        if first_char in ("[", "{"):
            yield _iter_json_records(json.load(handle), filepath)
            return
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = _parse_tsv_header(reader)
        yield _iter_tsv_dicts(reader, header) if header else iter(())


def parse_tsv(filepath: str) -> Tuple[List[str], List[Dict[str, str]]]:
    """Parse TSV file into header columns and row dicts."""
    handle = _open_regular_text(filepath)
    if handle is None:
        return [], []
    with handle:
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = _parse_tsv_header(reader)
        return (header, list(_iter_tsv_dicts(reader, header))) if header else ([], [])


def parse_records(filepath: str) -> List[Dict[str, Any]]:
    """Parse a STRING CLI TSV or JSON output file into a list of row dicts."""
    with _open_records(filepath) as records:
        return list(records)


def parse_ppi_stats(filepath: str) -> Dict[str, Any]:
    """Parse PPI enrichment stats from TSV or JSON (failing loudly on malformed JSON)."""
    with _open_records(filepath) as records:
        return next(records, {})


def parse_pdb_ca_atoms(pdb_text: str) -> List[List[Any]]:
    """Extract centered Alpha-Carbon records ``[x, y, z, bfactor, res_name, res_num]``.

    Keeps the first ``MODEL``, primary alternate conformation (``' '`` or ``'A'``),
    and first protein chain so homomultimers/NMR ensembles do not draw spurious
    cross-chain bonds.
    """
    ca_residues: List[List[Any]] = []
    target_chain: Optional[str] = None
    sum_x = 0.0
    sum_y = 0.0
    sum_z = 0.0
    for line in io.StringIO(pdb_text):
        if line.startswith("ENDMDL") and ca_residues:
            break
        if not line.startswith("ATOM"):
            continue
        atom = line[12:16]
        if atom != " CA " and ("CA" not in atom or atom.strip() != "CA"):
            continue
        if line[16:17] not in _PRIMARY_ALT_LOCS:
            continue
        chain_id = line[21:22]
        if target_chain is None:
            target_chain = chain_id
        elif chain_id != target_chain:
            continue
        try:
            res_name = line[17:20].strip()
            res_num = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            b_field = line[60:66].strip()
            b = float(b_field) if b_field else 0.0
        except ValueError:
            continue
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z) and math.isfinite(b)):
            continue
        rx = round(x, 2)
        ry = round(y, 2)
        rz = round(z, 2)
        sum_x += rx
        sum_y += ry
        sum_z += rz
        ca_residues.append([rx, ry, rz, round(b, 1), res_name, res_num])

    if not ca_residues:
        return []
    count = len(ca_residues)
    avg_x = sum_x / count
    avg_y = sum_y / count
    avg_z = sum_z / count
    for r in ca_residues:
        r[0] = round(r[0] - avg_x, 2)
        r[1] = round(r[1] - avg_y, 2)
        r[2] = round(r[2] - avg_z, 2)
    return ca_residues


def _fetch_pdb_ca_atoms(url: str, timeout: float) -> List[List[Any]]:
    """Download a PDB file from an approved host and return centered C-alpha records."""
    payload = _http_get(url, timeout)
    if payload is None:
        return []
    return parse_pdb_ca_atoms(payload.decode("utf-8", errors="replace"))


def fetch_structure_coords(
    uniprot_acc: str,
    pdb_fallback: str = "",
    timeout: float = DEFAULT_TIMEOUT,
) -> Tuple[List[List[Any]], str]:
    """Download real backbone coordinates for a protein.

    Tries the AlphaFold prediction for ``uniprot_acc`` first, then the experimental
    RCSB entry ``pdb_fallback``. Returns ``(residues, source)`` where ``source`` is
    ``"alphafold"``, ``"rcsb"`` or ``""`` when nothing could be retrieved. Failures are
    logged rather than silently swallowed, so an outage is distinguishable from a
    protein that genuinely has no structure.
    """
    timeout = _validate_timeout(timeout)
    if not uniprot_acc and not pdb_fallback:
        return [], ""

    if uniprot_acc:
        quoted_acc = urllib.parse.quote(uniprot_acc, safe="")
        entry = _first_dict(_http_get_json(ALPHAFOLD_API_URL.format(accession=quoted_acc), timeout))
        raw_url = entry.get("pdbUrl") if entry else None
        if isinstance(raw_url, str) and raw_url:
            residues = _fetch_pdb_ca_atoms(raw_url, timeout)
            if residues:
                LOGGER.debug("AlphaFold structure resolved for %s (%d residues)", uniprot_acc, len(residues))
                return residues, _SOURCE_ALPHAFOLD
        LOGGER.info("No AlphaFold model retrieved for %s", uniprot_acc)

    if pdb_fallback:
        quoted_pdb = urllib.parse.quote(pdb_fallback, safe="")
        residues = _fetch_pdb_ca_atoms(RCSB_DOWNLOAD_URL.format(pdb_id=quoted_pdb), timeout)
        if residues:
            LOGGER.debug("RCSB structure %s resolved (%d residues)", pdb_fallback, len(residues))
            return residues, _SOURCE_RCSB
        LOGGER.info("No experimental structure retrieved for PDB entry %s", pdb_fallback)

    return [], ""


def _format_species_label(proteins: List[Dict[str, Any]]) -> str:
    """Derive a truthful organism label from the loaded proteins."""
    taxa = {(p["taxonName"].strip(), p["ncbiTaxonId"].strip()) for p in proteins} - {("", "")}
    if not taxa:
        return "Species unspecified"
    if len(taxa) > 1:
        return f"{len(taxa)} organisms"
    name, tid = next(iter(taxa))
    if name and tid:
        return f"{name} (NCBI: {tid})"
    return name or f"NCBI Taxon: {tid}"


_VALID_PPI_SIGNIFICANCE = frozenset({"significant", "not-significant", "unknown"})


def _format_ppi_significance(ppi_pval: Any) -> Tuple[str, str]:
    """Return ``(significance_state, subtext)`` derived from the actual PPI enrichment p-value."""
    val = _safe_finite_float(ppi_pval, default=math.nan)
    if math.isnan(val):
        return "unknown", "PPI enrichment not provided"
    if val <= 0.05:
        return "significant", "Significant network connectivity (p \u2264 0.05)"
    return "not-significant", "Not statistically significant (p > 0.05)"


def _format_enrichment_subtext(max_fdr: Optional[float]) -> str:
    """Return an accurate FDR summary for the loaded enrichment terms."""
    if max_fdr is None:
        return "No enrichment terms loaded"
    if max_fdr < 0.001:
        return f"Max FDR: {max_fdr:.2e}"
    return f"Max FDR: {max_fdr:.4f}"


class _ProteinSeed(NamedTuple):
    """Normalized protein metadata row prior to UniProt/structure resolution."""

    query_item: str
    preferred_name: str
    string_id: str
    annotation: str
    taxon_id: str
    taxon_name: str

    @property
    def cache_key(self) -> str:
        return self.string_id or self.preferred_name


def _build_protein_record(seed: _ProteinSeed, info: Dict[str, Any]) -> Dict[str, Any]:
    """Assemble one serialized protein entry for the dashboard payload."""
    return {
        "queryItem": seed.query_item,
        "preferredName": seed.preferred_name,
        "stringId": seed.string_id,
        "annotation": seed.annotation,
        "ncbiTaxonId": seed.taxon_id,
        "taxonName": seed.taxon_name,
        "uniprotId": info["uniprot"],
        "pdbId": info["pdb"],
        "domainList": info["domain_list"],
        "seqLength": info["length"],
    }


def _load_edges(network_file: Optional[str]) -> List[Dict[str, Any]]:
    """Load network interaction records from TSV or JSON."""
    edges: List[Dict[str, Any]] = []
    with _open_records(network_file) as net_rows:
        for row in net_rows:
            edges.append({
                "source": str(row.get("preferredName_A") or row.get("stringId_A") or ""),
                "target": str(row.get("preferredName_B") or row.get("stringId_B") or ""),
                "score": _safe_finite_float(row.get("score"), 0.0),
                "escore": _safe_finite_float(row.get("escore"), 0.0),
                "dscore": _safe_finite_float(row.get("dscore"), 0.0),
                "tscore": _safe_finite_float(row.get("tscore"), 0.0),
                "ascore": _safe_finite_float(row.get("ascore"), 0.0),
            })
    return edges


def _load_protein_seeds(
    map_file: Optional[str], edges: Sequence[Dict[str, Any]]
) -> List[_ProteinSeed]:
    """Collect normalized protein seed records from the map file or network edges."""
    seeds: List[_ProteinSeed] = []
    with _open_records(map_file) as mapped_rows:
        for row in mapped_rows:
            query_item = str(row.get("queryItem") or "")
            string_id = str(row.get("stringId") or "")
            pname = str(row.get("preferredName") or query_item or string_id)
            raw_taxon = row.get("ncbiTaxonId")
            taxon = str(raw_taxon) if raw_taxon is not None else ""
            seeds.append(_ProteinSeed(
                query_item=query_item or pname,
                preferred_name=pname,
                string_id=string_id,
                annotation=str(row.get("annotation") or ""),
                taxon_id=taxon,
                taxon_name=str(row.get("taxonName") or ""),
            ))
    if seeds or not edges:
        return seeds

    # Derive nodes from the network when no mapping file was supplied.
    seen_nodes: Set[str] = set()
    for edge in edges:
        for node_name in (edge["source"], edge["target"]):
            if not node_name or node_name in seen_nodes:
                continue
            seen_nodes.add(node_name)
            seeds.append(_ProteinSeed(
                query_item=node_name,
                preferred_name=node_name,
                string_id=node_name,
                annotation="Derived from interaction network edges",
                taxon_id="",
                taxon_name="",
            ))
    return seeds


def _resolve_protein_assets(
    seeds: Sequence[_ProteinSeed],
    timeout: float,
) -> Tuple[Dict[str, Dict[str, Any]], Dict[str, List[List[Any]]], Dict[str, str]]:
    """Concurrently resolve unique UniProt annotations and 3D structures with bounded concurrency."""
    unique_targets: Dict[str, _ProteinSeed] = {}
    for seed in seeds:
        unique_targets.setdefault(seed.cache_key, seed)
    if not unique_targets:
        return {}, {}, {}

    workers = min(_MAX_FETCH_WORKERS, len(unique_targets))
    annotations: Dict[str, Dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        ann_futures = {
            pool.submit(
                resolve_protein_annotation,
                preferred_name=seed.preferred_name,
                string_id=seed.string_id,
                taxon_id=seed.taxon_id,
                timeout=timeout,
            ): cache_key
            for cache_key, seed in unique_targets.items()
        }
        for future in concurrent.futures.as_completed(ann_futures):
            annotations[ann_futures[future]] = future.result()

        unique_struct_keys = {
            (info["uniprot"], info["pdb"])
            for info in annotations.values()
            if info["uniprot"] or info["pdb"]
        }
        struct_cache: Dict[Tuple[str, str], Tuple[List[List[Any]], str]] = {}
        if unique_struct_keys:
            struct_futures = {
                pool.submit(fetch_structure_coords, uniprot, pdb, timeout=timeout): (uniprot, pdb)
                for uniprot, pdb in unique_struct_keys
            }
            for future in concurrent.futures.as_completed(struct_futures):
                struct_cache[struct_futures[future]] = future.result()

    structures: Dict[str, List[List[Any]]] = {}
    structure_sources: Dict[str, str] = {}
    for seed in seeds:
        info = annotations[seed.cache_key]
        coords, source = struct_cache.get((info["uniprot"], info["pdb"]), ([], ""))
        if coords:
            structures[seed.preferred_name] = coords
            structure_sources[seed.preferred_name] = source
    return annotations, structures, structure_sources


def _load_enrichment(
    enrichment_file: Optional[str],
) -> Tuple[List[Dict[str, Any]], int, Optional[float], List[str]]:
    """Stream enrichment records and retain the top ``MAX_ENRICHMENT_TERMS`` by ascending FDR."""
    enrichment_count = 0
    max_fdr: Optional[float] = None
    # Bounded max-heap of (-fdr, -row_idx, record) skips formatting/dict creation for discarded rows.
    top_heap: List[Tuple[float, int, Dict[str, Any]]] = []

    with _open_records(enrichment_file) as enrich_rows:
        for idx, row in enumerate(enrich_rows):
            fdr_num = _safe_finite_float(row.get("fdr"), 1.0)
            enrichment_count += 1
            if max_fdr is None or fdr_num > max_fdr:
                max_fdr = fdr_num
            if len(top_heap) == MAX_ENRICHMENT_TERMS and fdr_num >= -top_heap[0][0]:
                continue
            # Prefer preferredNames so cross-highlighting matches node preferredName even
            # when enrichment was queried with STRING or UniProt IDs.
            raw_genes = row.get("preferredNames") or row.get("inputGenes") or ""
            genes_str = ",".join(str(g) for g in raw_genes) if isinstance(raw_genes, list) else str(raw_genes)
            record = {
                "category": str(row.get("category") or "General"),
                "term": str(row.get("term") or ""),
                "description": str(row.get("description") or ""),
                "fdr": fdr_num,
                "p_value": _safe_finite_float(row.get("p_value"), 1.0),
                "geneCount": _safe_int(row.get("number_of_genes"), 0),
                "inputGenes": genes_str,
            }
            entry = (-fdr_num, -idx, record)
            if len(top_heap) < MAX_ENRICHMENT_TERMS:
                heapq.heappush(top_heap, entry)
            else:
                heapq.heappushpop(top_heap, entry)

    top_heap.sort(key=lambda item: (-item[0], -item[1]))
    top_enrichment = [item[2] for item in top_heap]
    categories = sorted({item["category"] for item in top_enrichment})
    return top_enrichment, enrichment_count, max_fdr, categories


def build_dashboard_html(
    title: str = "STRING Database Analysis Dashboard",
    map_file: Optional[str] = None,
    network_file: Optional[str] = None,
    ppi_file: Optional[str] = None,
    enrichment_file: Optional[str] = None,
    fetch_structures: bool = True,
    structure_timeout: float = DEFAULT_TIMEOUT,
) -> str:
    """Construct a standalone dashboard from STRING CLI output files.

    Args:
      title: Dashboard heading.
      map_file / network_file / ppi_file / enrichment_file: TSV or JSON files produced
        by ``string_cli.py``. Every metric, node, edge and pathway shown in the output
        comes from these files.
      fetch_structures: When True, resolve UniProt annotations and download AlphaFold /
        RCSB coordinates for each mapped protein. Set to False for deterministic,
        fully offline builds - the viewer then shows an explicit empty state.
      structure_timeout: Per-request timeout (seconds) for the external lookups.
    """
    structure_timeout = _validate_timeout(structure_timeout)

    edges = _load_edges(network_file)
    seeds = _load_protein_seeds(map_file, edges)

    if fetch_structures:
        annotations, structures, structure_sources = _resolve_protein_assets(seeds, structure_timeout)
    else:
        annotations, structures, structure_sources = {}, {}, {}

    proteins = [
        _build_protein_record(seed, annotations.get(seed.cache_key) or _empty_annotation())
        for seed in seeds
    ]

    ppi_data = parse_ppi_stats(ppi_file)
    nodes_count = _sanitize_metric(ppi_data.get("number_of_nodes"), len(proteins))
    edges_count = _sanitize_metric(ppi_data.get("number_of_edges"), "N/A")
    exp_edges = _sanitize_metric(ppi_data.get("expected_number_of_edges"), "N/A")
    avg_degree = _sanitize_metric(ppi_data.get("average_node_degree"), "N/A")
    ppi_pval = _sanitize_metric(ppi_data.get("p_value"), "N/A")

    top_enrichment, enrichment_count, max_fdr, categories = _load_enrichment(enrichment_file)

    species_label = _format_species_label(proteins)
    ppi_significance, ppi_subtext = _format_ppi_significance(ppi_pval)
    enrichment_subtext = _format_enrichment_subtext(max_fdr)

    app_data = {
        "title": title,
        "ppi": {
            "nodes": nodes_count,
            "edges": edges_count,
            "expectedEdges": exp_edges,
            "avgDegree": avg_degree,
            "pValue": ppi_pval,
        },
        "proteins": proteins,
        "edges": edges,
        "enrichment": top_enrichment,
        "categories": categories,
        "structures": structures,
        "structureSources": structure_sources,
    }
    LOGGER.info(
        "Dashboard payload: %d protein(s), %d edge(s), %d enrichment term(s), %d structure(s) resolved",
        len(proteins),
        len(edges),
        enrichment_count,
        len(structures),
    )
    return _render_dashboard_template(_DashboardTemplateContext(
        title=title,
        nodes_count=nodes_count,
        species_label=species_label,
        edges_count=edges_count,
        expected_edges=exp_edges,
        avg_degree=avg_degree,
        ppi_significance=ppi_significance,
        ppi_pval=ppi_pval,
        ppi_subtext=ppi_subtext,
        enrichment_count=enrichment_count,
        enrichment_subtext=enrichment_subtext,
        app_data=app_data,
    ))


class _DashboardTemplateContext(NamedTuple):
    """Raw, unescaped values rendered with context-specific escaping by ``_render_dashboard_template``."""

    title: str
    nodes_count: Any
    species_label: str
    edges_count: Any
    expected_edges: Any
    avg_degree: Any
    ppi_significance: str
    ppi_pval: Any
    ppi_subtext: str
    enrichment_count: int
    enrichment_subtext: str
    app_data: Dict[str, Any]


_TEMPLATE_TOKEN_RE = re.compile(r"__[A-Z][A-Z0-9_]*__")


def _render_dashboard_template(ctx: _DashboardTemplateContext) -> str:
    """Substitute dashboard template tokens in a single pass with context-specific escaping."""
    if ctx.ppi_significance not in _VALID_PPI_SIGNIFICANCE:
        raise ValueError(f"Invalid PPI significance state: {ctx.ppi_significance!r}")
    replacements = {
        "__DASHBOARD_TITLE__": html.escape(str(ctx.title)),
        "__NODES_COUNT__": html.escape(str(ctx.nodes_count)),
        "__SPECIES_LABEL__": html.escape(str(ctx.species_label)),
        "__EDGES_COUNT__": html.escape(str(ctx.edges_count)),
        "__EXPECTED_EDGES__": html.escape(str(ctx.expected_edges)),
        "__AVG_DEGREE__": html.escape(str(ctx.avg_degree)),
        "__PPI_SIGNIFICANCE__": ctx.ppi_significance,
        "__PPI_PVAL__": html.escape(str(ctx.ppi_pval)),
        "__PPI_SUBTEXT__": html.escape(str(ctx.ppi_subtext)),
        "__ENRICHMENT_COUNT__": html.escape(str(ctx.enrichment_count)),
        "__ENRICHMENT_SUBTEXT__": html.escape(str(ctx.enrichment_subtext)),
        "__APP_DATA_JSON__": _serialize_js_json(ctx.app_data),
    }
    return _TEMPLATE_TOKEN_RE.sub(lambda match: replacements[match.group(0)], _DASHBOARD_HTML_TEMPLATE)


_DASHBOARD_HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>__DASHBOARD_TITLE__</title>
<script>
  // Resolve saved/system theme before first paint to prevent a light/dark flash (FOUC).
  (function() {
    var mode = 'system';
    try {
      var saved = localStorage.getItem('string-dashboard-theme');
      if (saved === 'light' || saved === 'dark' || saved === 'system') mode = saved;
    } catch (e) {}
    var prefersDark = Boolean(window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches);
    var effective = mode;
    if (effective === 'system') effective = prefersDark ? 'dark' : 'light';
    document.documentElement.setAttribute('data-theme', effective);
  })();
</script>
<style>
  :root {
    color-scheme: light;
    --bg-primary: #ffffff;
    --bg-secondary: #f8fafc;
    --bg-card: #ffffff;
    --border-color: #e2e8f0;
    --text-primary: #0f172a;
    --text-secondary: #475569;
    --text-muted: #64748b;
    --accent-blue: #2563eb;
    --badge-bg: #eff6ff;
    --badge-text: #1d4ed8;
    --card-shadow: 0 1px 3px 0 rgb(0 0 0 / 0.1), 0 1px 2px -1px rgb(0 0 0 / 0.1);
    --table-header: #f1f5f9;
    --table-hover: #f8fafc;
    --bar-fill: #3b82f6;
    --graph-bg: #f8fafc;
    --canvas-3d-bg: #0b0f19;
    --controls-bg: rgba(255, 255, 255, 0.9);
    --track-bg: #e2e8f0;
  }

  :root[data-theme="dark"] {
    color-scheme: dark;
    --bg-primary: #0b0f19;
    --bg-secondary: #111827;
    --bg-card: #1f2937;
    --border-color: #374151;
    --text-primary: #f9fafb;
    --text-secondary: #d1d5db;
    --text-muted: #9ca3af;
    --accent-blue: #3b82f6;
    --badge-bg: #1e293b;
    --badge-text: #93c5fd;
    --card-shadow: 0 1px 3px 0 rgb(0 0 0 / 0.3), 0 1px 2px -1px rgb(0 0 0 / 0.2);
    --table-header: #1e293b;
    --table-hover: #26334d;
    --bar-fill: #60a5fa;
    --graph-bg: #111827;
    --canvas-3d-bg: #030712;
    --controls-bg: rgba(31, 41, 55, 0.9);
    --track-bg: #1e293b;
  }

  * {
    box-sizing: border-box;
    margin: 0;
    padding: 0;
  }

  body {
    font-family: system-ui, sans-serif;
    background-color: var(--bg-secondary);
    color: var(--text-primary);
    line-height: 1.5;
    padding: 1.25rem;
    transition: background-color 0.2s ease, color 0.2s ease;
  }

  .dashboard-container {
    max-width: 1440px;
    margin: 0 auto;
    display: flex;
    flex-direction: column;
    gap: 1.25rem;
  }

  /* Header */
  .dashboard-header {
    display: flex;
    justify-content: space-between;
    align-items: center;
    background-color: var(--bg-card);
    padding: 1.25rem 1.5rem;
    border-radius: 0.75rem;
    border: 1px solid var(--border-color);
    box-shadow: var(--card-shadow);
  }

  .header-titles h1 {
    font-size: 1.35rem;
    font-weight: 700;
    color: var(--text-primary);
  }

  .header-titles p {
    font-size: 0.85rem;
    color: var(--text-secondary);
    margin-top: 0.2rem;
  }

  .header-controls {
    display: flex;
    align-items: center;
    gap: 0.75rem;
  }

  .theme-selector {
    display: inline-flex;
    align-items: center;
    gap: 2px;
    padding: 3px;
    background-color: var(--bg-secondary);
    border: 1px solid var(--border-color);
    border-radius: 0.5rem;
  }

  .theme-selector-btn {
    background: transparent;
    border: 1px solid transparent;
    border-radius: 0.375rem;
    padding: 0;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    justify-content: center;
    color: var(--text-muted);
    transition: background-color 0.15s ease, color 0.15s ease, border-color 0.15s ease, box-shadow 0.15s ease;
    width: 2rem;
    height: 2rem;
  }

  .theme-selector-btn:hover {
    color: var(--text-primary);
    background-color: var(--table-header);
  }

  .theme-selector-btn:focus-visible {
    outline: 2px solid var(--accent-blue);
    outline-offset: 1px;
  }

  .theme-selector-btn[aria-pressed="true"] {
    background-color: var(--bg-card);
    color: var(--badge-text);
    border-color: var(--border-color);
    box-shadow: var(--card-shadow);
  }

  .theme-selector-btn svg {
    width: 15px;
    height: 15px;
    display: block;
    flex-shrink: 0;
    fill: none;
    stroke: currentColor;
    stroke-width: 2;
    stroke-linecap: round;
    stroke-linejoin: round;
  }

  /* Metrics Grid */
  .metrics-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    gap: 1rem;
  }

  .metric-card {
    background-color: var(--bg-card);
    padding: 1rem 1.25rem;
    border-radius: 0.75rem;
    border: 1px solid var(--border-color);
    box-shadow: var(--card-shadow);
  }

  .metric-label {
    font-size: 0.75rem;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--text-muted);
  }

  .metric-value {
    font-size: 1.5rem;
    font-weight: 700;
    color: var(--text-primary);
    margin-top: 0.25rem;
  }

  .metric-value[data-significance="significant"] {
    color: #10b981;
  }

  .metric-value[data-significance="not-significant"] {
    color: var(--text-secondary);
  }

  .metric-value[data-significance="unknown"] {
    color: var(--text-muted);
  }

  .metric-subtext {
    font-size: 0.75rem;
    color: var(--text-secondary);
    margin-top: 0.2rem;
  }

  /* Content Layout */
  .content-layout {
    display: grid;
    grid-template-columns: 1fr;
    gap: 1.25rem;
  }

  @media (min-width: 1024px) {
    .content-layout {
      grid-template-columns: 1.1fr 0.9fr;
    }
  }

  .card {
    background-color: var(--bg-card);
    border-radius: 0.75rem;
    border: 1px solid var(--border-color);
    box-shadow: var(--card-shadow);
    padding: 1.25rem;
    display: flex;
    flex-direction: column;
    gap: 1rem;
  }

  .card-header {
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 1px solid var(--border-color);
    padding-bottom: 0.75rem;
  }

  .card-header h2 {
    font-size: 1.1rem;
    font-weight: 600;
  }

  .toolbar-group {
    display: flex;
    align-items: center;
    gap: 0.5rem;
    flex-wrap: wrap;
  }

  .select-sm, .btn-sm {
    padding: 0.35rem 0.6rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    background-color: var(--bg-primary);
    color: var(--text-primary);
    font-size: 0.8rem;
    cursor: pointer;
  }

  .btn-sm.active {
    background-color: var(--accent-blue);
    color: #ffffff;
    border-color: var(--accent-blue);
  }

  /* Interactive Network Graph */
  .graph-wrapper {
    position: relative;
    width: 100%;
    height: 480px;
    background-color: var(--graph-bg);
    border-radius: 0.5rem;
    border: 1px solid var(--border-color);
    overflow: hidden;
  }

  canvas#networkCanvas {
    width: 100%;
    height: 100%;
    display: block;
    cursor: grab;
  }

  canvas#networkCanvas:active {
    cursor: grabbing;
  }

  .graph-controls {
    position: absolute;
    bottom: 0.75rem;
    left: 0.75rem;
    right: 0.75rem;
    display: flex;
    justify-content: space-between;
    align-items: center;
    background: var(--controls-bg);
    backdrop-filter: blur(6px);
    padding: 0.5rem 0.75rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    font-size: 0.8rem;
    flex-wrap: wrap;
    gap: 0.5rem;
  }

  .score-slider-group {
    display: flex;
    align-items: center;
    gap: 0.5rem;
  }

  .score-slider-group input {
    width: 90px;
  }

  /* Protein Chips */
  .protein-chips {
    display: flex;
    flex-wrap: wrap;
    gap: 0.4rem;
    max-height: 120px;
    overflow-y: auto;
    padding-right: 0.25rem;
  }

  .protein-chip {
    background-color: var(--badge-bg);
    color: var(--badge-text);
    border: 1px solid var(--border-color);
    padding: 0.25rem 0.55rem;
    border-radius: 0.375rem;
    font-size: 0.8rem;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.15s ease;
  }

  .protein-chip:hover {
    filter: brightness(0.92);
    transform: translateY(-1px);
  }

  .protein-chip.active-focus {
    background-color: #f59e0b;
    color: #ffffff;
    border-color: #d97706;
  }

  /* Table & Chart Controls */
  .table-controls {
    display: flex;
    flex-wrap: wrap;
    gap: 0.5rem;
    justify-content: space-between;
    align-items: center;
  }

  .search-input, .category-select {
    padding: 0.4rem 0.7rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    background-color: var(--bg-primary);
    color: var(--text-primary);
    font-size: 0.85rem;
  }

  .search-input {
    flex: 1;
    min-width: 140px;
  }

  .btn-export {
    padding: 0.4rem 0.7rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    background-color: var(--bg-secondary);
    color: var(--text-primary);
    font-size: 0.85rem;
    cursor: pointer;
    font-weight: 600;
  }

  .btn-export:hover {
    background-color: var(--table-header);
  }

  .table-wrapper {
    overflow-x: auto;
    max-height: 480px;
    border: 1px solid var(--border-color);
    border-radius: 0.5rem;
  }

  table {
    width: 100%;
    border-collapse: collapse;
    font-size: 0.85rem;
    text-align: left;
  }

  th {
    background-color: var(--table-header);
    padding: 0.6rem 0.75rem;
    font-weight: 600;
    color: var(--text-secondary);
    position: sticky;
    top: 0;
    z-index: 2;
    border-bottom: 1px solid var(--border-color);
  }

  td {
    padding: 0.6rem 0.75rem;
    border-bottom: 1px solid var(--border-color);
  }

  tr.highlighted-pathway td {
    background-color: rgba(245, 158, 11, 0.15) !important;
  }

  tr:hover td {
    background-color: var(--table-hover);
    cursor: pointer;
  }

  .category-pill {
    display: inline-block;
    padding: 0.15rem 0.45rem;
    border-radius: 0.25rem;
    font-size: 0.75rem;
    font-weight: 600;
    background-color: var(--badge-bg);
    color: var(--badge-text);
  }

  .fdr-bar-container {
    display: flex;
    align-items: center;
    gap: 0.5rem;
  }

  .fdr-bar {
    height: 0.5rem;
    border-radius: 0.25rem;
    background-color: var(--bar-fill);
    min-width: 4px;
  }

  /* Dot / Bubble Plot Container */
  .bubble-plot-wrapper {
    position: relative;
    width: 100%;
    height: 480px;
    background-color: var(--graph-bg);
    border-radius: 0.5rem;
    border: 1px solid var(--border-color);
    overflow: hidden;
    display: none;
  }

  canvas#bubbleCanvas {
    width: 100%;
    height: 100%;
    display: block;
  }

  /* Modal Dialog */
  .modal-overlay {
    display: none;
    position: fixed;
    top: 0;
    left: 0;
    right: 0;
    bottom: 0;
    background-color: rgba(0, 0, 0, 0.65);
    backdrop-filter: blur(4px);
    z-index: 100;
    justify-content: center;
    align-items: center;
    padding: 1rem;
  }

  .modal-overlay.active {
    display: flex;
  }

  .modal-content {
    background-color: var(--bg-card);
    border: 1px solid var(--border-color);
    border-radius: 0.75rem;
    max-width: 880px;
    width: 100%;
    max-height: 92vh;
    overflow-y: auto;
    padding: 1.5rem;
    display: flex;
    flex-direction: column;
    gap: 1.25rem;
    box-shadow: 0 25px 50px -12px rgb(0 0 0 / 0.35);
  }

  .modal-header {
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 1px solid var(--border-color);
    padding-bottom: 0.75rem;
  }

  .modal-tabs {
    display: flex;
    gap: 0.5rem;
    border-bottom: 1px solid var(--border-color);
    padding-bottom: 0.5rem;
    flex-wrap: wrap;
  }

  .modal-tab-btn {
    padding: 0.4rem 0.8rem;
    border-radius: 0.375rem;
    border: 1px solid transparent;
    background: transparent;
    color: var(--text-secondary);
    font-size: 0.85rem;
    font-weight: 600;
    cursor: pointer;
  }

  .modal-tab-btn.active {
    background-color: var(--badge-bg);
    color: var(--badge-text);
    border-color: var(--border-color);
  }

  .tab-pane {
    display: none;
  }

  .tab-pane.active {
    display: block;
  }

  /* Native 3D Mol Canvas Viewer */
  .viewer-3d-box {
    position: relative;
    width: 100%;
    height: 400px;
    background-color: var(--canvas-3d-bg);
    border-radius: 0.5rem;
    border: 1px solid var(--border-color);
    overflow: hidden;
  }

  canvas#mol3dCanvas {
    width: 100%;
    height: 100%;
    display: block;
    cursor: grab;
  }

  canvas#mol3dCanvas:active {
    cursor: grabbing;
  }

  .viewer-toolbar {
    display: flex;
    align-items: center;
    gap: 0.5rem;
    flex-wrap: wrap;
    margin-bottom: 0.75rem;
  }

  .plddt-legend {
    display: flex;
    align-items: center;
    gap: 0.75rem;
    font-size: 0.75rem;
    margin-top: 0.5rem;
    color: var(--text-secondary);
    flex-wrap: wrap;
  }

  .plddt-item {
    display: flex;
    align-items: center;
    gap: 0.3rem;
  }

  .plddt-color-box {
    width: 12px;
    height: 12px;
    border-radius: 2px;
  }

  /* Interactive Domain Architecture Track */
  .domain-track-box {
    background-color: var(--bg-secondary);
    border: 1px solid var(--border-color);
    border-radius: 0.5rem;
    padding: 0.85rem 1rem;
    margin-top: 0.75rem;
    display: flex;
    flex-direction: column;
    gap: 0.6rem;
  }

  .domain-track-bar {
    position: relative;
    width: 100%;
    height: 28px;
    background: var(--track-bg);
    border-radius: 6px;
    overflow: hidden;
    border: 1px solid var(--border-color);
  }

  .domain-segment {
    position: absolute;
    top: 0;
    bottom: 0;
    border-radius: 4px;
    display: flex;
    align-items: center;
    justify-content: center;
    font-size: 0.7rem;
    font-weight: 700;
    color: #ffffff;
    cursor: pointer;
    transition: filter 0.15s ease, transform 0.15s ease;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
    padding: 0 4px;
  }

  .domain-segment:hover {
    filter: brightness(1.15);
    z-index: 5;
    box-shadow: 0 0 8px rgba(255,255,255,0.6);
  }

  .domain-segment.active-highlight {
    box-shadow: 0 0 10px #f59e0b;
    border: 2px solid #ffffff;
  }

  .close-btn {
    background: transparent;
    border: none;
    font-size: 1.5rem;
    cursor: pointer;
    color: var(--text-muted);
  }
</style>
</head>
<body>

<div class="dashboard-container">

  <header class="dashboard-header">
    <div class="header-titles">
      <h1>__DASHBOARD_TITLE__</h1>
      <p>STRING Database API v12.0 Interactive Analysis & 3D Macromolecular Suite</p>
    </div>
    <div class="header-controls">
      <div id="themeSelector" class="theme-selector" role="group" aria-label="Color theme">
        <button type="button" id="themeBtnLight" class="theme-selector-btn" data-theme="light" title="Light theme" aria-label="Light theme" aria-pressed="false">
          <svg viewBox="0 0 24 24" aria-hidden="true">
            <circle cx="12" cy="12" r="4"></circle>
            <path d="M12 2v2M12 20v2M4.93 4.93l1.41 1.41M17.66 17.66l1.41 1.41M2 12h2M20 12h2M4.93 19.07l1.41-1.41M17.66 6.34l1.41-1.41"></path>
          </svg>
        </button>
        <button type="button" id="themeBtnDark" class="theme-selector-btn" data-theme="dark" title="Dark theme" aria-label="Dark theme" aria-pressed="false">
          <svg viewBox="0 0 24 24" aria-hidden="true">
            <path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"></path>
          </svg>
        </button>
        <button type="button" id="themeBtnSystem" class="theme-selector-btn" data-theme="system" title="System theme" aria-label="System theme" aria-pressed="false">
          <svg viewBox="0 0 24 24" aria-hidden="true">
            <rect x="2" y="3" width="20" height="14" rx="2"></rect>
            <path d="M8 21h8M12 17v4"></path>
          </svg>
        </button>
      </div>
    </div>
  </header>

  <section class="metrics-grid">
    <div class="metric-card">
      <div class="metric-label">Mapped Proteins</div>
      <div class="metric-value" id="valNodes">__NODES_COUNT__</div>
      <div class="metric-subtext">__SPECIES_LABEL__</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Total Interactions</div>
      <div class="metric-value" id="valEdges">__EDGES_COUNT__</div>
      <div class="metric-subtext">Expected: __EXPECTED_EDGES__</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Average Node Degree</div>
      <div class="metric-value" id="valDegree">__AVG_DEGREE__</div>
      <div class="metric-subtext">Interactions per protein</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">PPI Enrichment p-value</div>
      <div class="metric-value" id="valPval" data-significance="__PPI_SIGNIFICANCE__">__PPI_PVAL__</div>
      <div class="metric-subtext">__PPI_SUBTEXT__</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Enriched Pathways</div>
      <div class="metric-value" id="valPathways">__ENRICHMENT_COUNT__</div>
      <div class="metric-subtext">__ENRICHMENT_SUBTEXT__</div>
    </div>
  </section>

  <!-- Main Content Grid -->
  <div class="content-layout">
    
    <!-- Left Column: Protein Interaction Network Graph -->
    <div class="card">
      <div class="card-header">
        <h2>Protein Interaction Network</h2>
        <div class="toolbar-group">
          <select id="layoutSelect" class="select-sm" title="Graph Layout Strategy">
            <option value="physics">Dynamic Force Physics</option>
            <option value="concentric">Concentric Rings (Hubs Center)</option>
            <option value="circular">Circular Layout</option>
          </select>
          <button id="btnToggleEgo" class="btn-sm" title="Filter to 1-hop neighborhood of selected node">Ego Focus</button>
          <button id="btnResetView" class="btn-sm">Reset View</button>
        </div>
      </div>

      <!-- Protein quick-picker bar -->
      <div class="protein-chips" id="proteinChips"></div>

      <!-- Network Canvas -->
      <div class="graph-wrapper">
        <canvas id="networkCanvas"></canvas>
        <div class="graph-controls">
          <div class="score-slider-group">
            <label for="scoreSlider"><strong>Min Score:</strong></label>
            <input type="range" id="scoreSlider" min="0.40" max="0.99" step="0.05" value="0.40">
            <span id="scoreDisplay">0.40</span>
          </div>
          <div id="activeCountsDisplay" style="color:var(--text-secondary);">Showing __EDGES_COUNT__ edges</div>
        </div>
      </div>
    </div>

    <!-- Right Column: Functional Enrichment -->
    <div class="card">
      <div class="card-header">
        <h2>Functional Enrichment Analysis</h2>
        <div class="toolbar-group">
          <button id="btnViewTable" class="btn-sm active">Table View</button>
          <button id="btnViewPlot" class="btn-sm">Dot / Bubble Plot</button>
        </div>
      </div>

      <!-- Controls -->
      <div class="table-controls">
        <input type="text" id="enrichSearch" class="search-input" placeholder="Search pathways, GO terms, KEGG...">
        <select id="enrichCategory" class="category-select">
          <option value="ALL">All Categories</option>
        </select>
        <button id="btnExportCSV" class="btn-export">Export CSV</button>
      </div>

      <!-- Table View -->
      <div class="table-wrapper" id="enrichTableWrapper">
        <table id="enrichTable">
          <thead>
            <tr>
              <th>Category</th>
              <th>Term / Description</th>
              <th>Genes</th>
              <th>FDR (-log10)</th>
            </tr>
          </thead>
          <tbody id="enrichTableBody"></tbody>
        </table>
      </div>

      <!-- Bubble Plot View -->
      <div class="bubble-plot-wrapper" id="enrichPlotWrapper">
        <canvas id="bubbleCanvas"></canvas>
      </div>
    </div>

  </div>
</div>

<!-- Macromolecular Structure & Biological Inspector Modal -->
<div class="modal-overlay" id="proteinModal" role="dialog" aria-modal="true" aria-labelledby="modalTitle">
  <div class="modal-content">
    <div class="modal-header">
      <h3 id="modalTitle" style="font-size: 1.25rem;">Protein Macromolecular Details</h3>
      <button type="button" class="close-btn" id="closeModal" aria-label="Close modal">&times;</button>
    </div>

    <!-- Modal Tabs -->
    <div class="modal-tabs">
      <button class="modal-tab-btn active" data-tab="tab3D">3D Macromolecular Structure</button>
      <button class="modal-tab-btn" data-tab="tabEvidence">STRING Evidence & Partners</button>
      <button class="modal-tab-btn" data-tab="tabInfo">Biological Annotation</button>
    </div>

    <!-- Tab 1: 3D Macromolecular Structure -->
    <div class="tab-pane active" id="tab3D">
      <div class="viewer-toolbar">
        <label for="molStyleSelect" style="font-size:0.85rem;font-weight:600;">Style:</label>
        <select id="molStyleSelect" class="select-sm">
          <option value="ribbon">3D Ribbon / Spline Backbone</option>
          <option value="ballstick">Ball & Stick Residues</option>
          <option value="spacefill">VDW Spacefill Spheres</option>
          <option value="cartoon">Cartoon Secondary Structure</option>
        </select>

        <label for="molColorSelect" style="font-size:0.85rem;font-weight:600;margin-left:0.5rem;">Color:</label>
        <select id="molColorSelect" class="select-sm">
          <option value="plddt">AlphaFold pLDDT Confidence</option>
          <option value="spectrum">Rainbow Spectrum (N &rarr; C)</option>
          <option value="ss">Secondary Structure</option>
          <option value="hydro">Hydrophobicity</option>
        </select>

        <button id="btnToggleSpin" class="btn-sm" style="margin-left:auto;">Toggle Auto-Spin</button>
        <button id="btnResetMolCamera" class="btn-sm">Reset View</button>
      </div>

      <!-- 3D Canvas Box -->
      <div class="viewer-3d-box">
        <canvas id="mol3dCanvas"></canvas>
        <div id="molTooltip" style="position:absolute;top:12px;left:12px;background:rgba(15,23,42,0.85);color:#f9fafb;padding:0.35rem 0.65rem;border-radius:0.375rem;font-size:0.75rem;border:1px solid #374151;pointer-events:none;display:none;"></div>
        <div id="molEmptyState" style="position:absolute;inset:0;display:none;flex-direction:column;align-items:center;justify-content:center;gap:0.5rem;text-align:center;padding:1.5rem;color:var(--text-muted);font-size:0.9rem;"></div>
      </div>

      <!-- Structure provenance: states exactly which database the coordinates came from -->
      <div id="structureSourceNote" style="font-size:0.75rem;color:var(--text-secondary);margin-top:0.4rem;"></div>

      <!-- AlphaFold pLDDT Legend (shown only for AlphaFold predicted models) -->
      <div class="plddt-legend" id="plddtLegend">
        <span style="font-weight:600;">Model Confidence:</span>
        <div class="plddt-item"><div class="plddt-color-box" style="background:#0053D6;"></div> Very high (pLDDT &gt; 90)</div>
        <div class="plddt-item"><div class="plddt-color-box" style="background:#65CBF3;"></div> Confident (90 &gt; pLDDT &gt; 70)</div>
        <div class="plddt-item"><div class="plddt-color-box" style="background:#FFDB13;"></div> Low (70 &gt; pLDDT &gt; 50)</div>
        <div class="plddt-item"><div class="plddt-color-box" style="background:#FF7D45;"></div> Very low (pLDDT &lt; 50)</div>
      </div>

      <!-- Interactive Linear Domain Architecture Map -->
      <div class="domain-track-box" id="domainTrackBox">
        <!-- Injected dynamically -->
      </div>
    </div>

    <div class="tab-pane" id="tabEvidence">
      <div id="evidenceContent" style="display:flex;flex-direction:column;gap:0.75rem;"></div>
    </div>

    <!-- Tab 3: Biological Annotation -->
    <div class="tab-pane" id="tabInfo">
      <div id="infoContent" style="line-height:1.6;font-size:0.9rem;"></div>
    </div>

  </div>
</div>

<script id="appDataJson" type="application/json">__APP_DATA_JSON__</script>
<script>
  const appData = JSON.parse(document.getElementById('appDataJson').textContent);
  const structuresMap = new Map(Object.entries(appData.structures || {}));
  const structureSourcesMap = new Map(Object.entries(appData.structureSources || {}));

  // Shared UI & Canvas Utilities
  const clamp = (val, lo, hi) => Math.min(hi, Math.max(lo, val));

  function createEl(tag, opts = {}, ...children) {
    const node = document.createElement(tag);
    if (opts.className) node.className = opts.className;
    if (opts.id) node.id = opts.id;
    if (opts.text !== undefined) node.textContent = String(opts.text);
    if (opts.title !== undefined) node.title = String(opts.title);
    if (opts.style) Object.assign(node.style, opts.style);
    if (opts.dataset) Object.assign(node.dataset, opts.dataset);
    if (opts.attrs) {
      for (const [key, val] of Object.entries(opts.attrs)) node.setAttribute(key, String(val));
    }
    for (const child of children) {
      if (child !== null && child !== undefined && child !== false) {
        node.appendChild(typeof child === 'string' ? document.createTextNode(child) : child);
      }
    }
    return node;
  }

  function resizeCanvasToParent(canvasEl, parentEl = canvasEl.parentElement) {
    const rect = parentEl.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    const targetW = Math.round(rect.width * dpr);
    const targetH = Math.round(rect.height * dpr);
    if (canvasEl.width !== targetW || canvasEl.height !== targetH) {
      canvasEl.width = targetW;
      canvasEl.height = targetH;
    }
    return { width: rect.width, height: rect.height, dpr };
  }

  const CANVAS_PALETTE = {
    light: {
      text: '#475569',
      grid: '#e2e8f0',
      bubbleFill: 'rgba(37, 99, 235, 0.75)',
      bubbleStroke: '#1d4ed8',
      edgeDefault: 'rgba(100, 116, 139, 0.65)',
      edgeMuted: 'rgba(203, 213, 225, 0.25)',
      nodeFill: '#2563eb',
      nodeMutedFill: '#cbd5e1',
      nodeStroke: '#1d4ed8',
      nodeMutedLabel: '#64748b',
    },
    dark: {
      text: '#d1d5db',
      grid: '#374151',
      bubbleFill: 'rgba(96, 165, 250, 0.75)',
      bubbleStroke: '#93c5fd',
      edgeDefault: 'rgba(148, 163, 184, 0.65)',
      edgeMuted: 'rgba(75, 85, 99, 0.15)',
      nodeFill: '#3b82f6',
      nodeMutedFill: '#374151',
      nodeStroke: '#93c5fd',
      nodeMutedLabel: '#9ca3af',
    },
  };

  // Theme Management (Light / Dark / System)
  const THEME_STORAGE_KEY = 'string-dashboard-theme';
  const VALID_THEMES = new Set(['light', 'dark', 'system']);
  const themeButtons = Array.from(document.querySelectorAll('#themeSelector .theme-selector-btn'));
  const systemThemeQuery = window.matchMedia ? window.matchMedia('(prefers-color-scheme: dark)') : null;
  let currentThemeMode = 'system';
  let isDarkMode = document.documentElement.getAttribute('data-theme') === 'dark';
  let isPlotViewActive = false;

  function readSavedTheme() {
    try {
      const saved = localStorage.getItem(THEME_STORAGE_KEY);
      if (VALID_THEMES.has(saved)) return saved;
    } catch (_err) {
      // Ignore storage access errors in restricted/sandboxed contexts.
    }
    return 'system';
  }

  function saveTheme(mode) {
    try {
      localStorage.setItem(THEME_STORAGE_KEY, mode);
    } catch (_err) {
      // Ignore storage access errors in restricted/sandboxed contexts.
    }
  }

  function resolveEffectiveTheme(mode) {
    if (mode === 'light' || mode === 'dark') return mode;
    return (systemThemeQuery && systemThemeQuery.matches) ? 'dark' : 'light';
  }

  function applyTheme(mode, { persist = true } = {}) {
    currentThemeMode = mode;
    if (persist) saveTheme(mode);

    const effective = resolveEffectiveTheme(mode);
    isDarkMode = effective === 'dark';
    document.documentElement.setAttribute('data-theme', effective);

    themeButtons.forEach(btn => {
      btn.setAttribute('aria-pressed', String(btn.dataset.theme === mode));
    });

    if (isPlotViewActive) renderBubblePlot();
    wakeGraph();
  }

  themeButtons.forEach(btn => {
    btn.addEventListener('click', () => applyTheme(btn.dataset.theme));
  });

  if (systemThemeQuery) {
    const handleSystemThemeChange = () => {
      if (currentThemeMode === 'system') {
        applyTheme('system', { persist: false });
      }
    };
    if (typeof systemThemeQuery.addEventListener === 'function') {
      systemThemeQuery.addEventListener('change', handleSystemThemeChange);
    } else if (typeof systemThemeQuery.addListener === 'function') {
      systemThemeQuery.addListener(handleSystemThemeChange);
    }
  }

  // ------------------------------------------------------------------
  // Functional Enrichment Table & Interactive Dot Plot
  // ------------------------------------------------------------------
  const enrichSearch = document.getElementById('enrichSearch');
  const enrichCategory = document.getElementById('enrichCategory');
  const enrichTableBody = document.getElementById('enrichTableBody');
  const btnViewTable = document.getElementById('btnViewTable');
  const btnViewPlot = document.getElementById('btnViewPlot');
  const enrichTableWrapper = document.getElementById('enrichTableWrapper');
  const enrichPlotWrapper = document.getElementById('enrichPlotWrapper');
  const bubbleCanvas = document.getElementById('bubbleCanvas');
  const bubbleCtx = bubbleCanvas.getContext('2d');
  const btnExportCSV = document.getElementById('btnExportCSV');

  function negLog10Fdr(fdr) {
    return -Math.log10(Math.max(fdr, 1e-30));
  }

  function parseGeneList(raw) {
    return raw ? raw.split(',').map(s => s.trim().toUpperCase()).filter(Boolean) : [];
  }

  // Precompute search index, gene sets, and display metrics once at startup.
  const enrichmentRows = appData.enrichment.map(row => {
    const negLog = negLog10Fdr(row.fdr);
    return {
      ...row,
      _negLog: negLog,
      _barWidth: clamp(negLog * 7, 8, 100),
      _fdrText: row.fdr < 0.0001 ? row.fdr.toExponential(2) : row.fdr.toFixed(4),
      _searchText: `${row.description}\\0${row.term}\\0${row.inputGenes || ''}`.toLowerCase(),
      _geneSet: new Set(parseGeneList(row.inputGenes)),
    };
  });

  {
    const catFrag = document.createDocumentFragment();
    appData.categories.forEach(cat => {
      const opt = document.createElement('option');
      opt.value = cat;
      opt.textContent = cat;
      catFrag.appendChild(opt);
    });
    enrichCategory.appendChild(catFrag);
  }

  let filteredEnrichment = enrichmentRows;
  let hoveredPathwayGenes = new Set();
  let activeEnrichRow = null;
  let selectedProteinNode = null;

  function clearHoveredPathway() {
    if (activeEnrichRow) {
      activeEnrichRow.classList.remove('highlighted-pathway');
      activeEnrichRow = null;
    }
    if (hoveredPathwayGenes.size > 0) {
      hoveredPathwayGenes = new Set();
      wakeGraph();
    }
  }

  function renderEnrichmentTable() {
    const query = enrichSearch.value.trim().toLowerCase();
    const selCat = enrichCategory.value;
    const selectedUpper = selectedProteinNode ? selectedProteinNode.toUpperCase() : null;

    clearHoveredPathway();
    filteredEnrichment = enrichmentRows.filter(row => (
      (selCat === 'ALL' || row.category === selCat) &&
      (!query || row._searchText.includes(query)) &&
      (!selectedUpper || row._geneSet.has(selectedUpper))
    ));

    if (filteredEnrichment.length === 0) {
      const emptyCell = createEl('td', {
        attrs: { colspan: '4' },
        style: { textAlign: 'center', color: 'var(--text-muted)', padding: '2rem' },
        text: 'No matching functional enrichment pathways found.',
      });
      enrichTableBody.replaceChildren(createEl('tr', {}, emptyCell));
      if (isPlotViewActive) renderBubblePlot();
      return;
    }

    const visibleCount = Math.min(filteredEnrichment.length, 100);
    const frag = document.createDocumentFragment();
    for (let i = 0; i < visibleCount; i++) {
      const row = filteredEnrichment[i];
      frag.appendChild(createEl(
        'tr',
        { dataset: { idx: String(i) } },
        createEl('td', {}, createEl('span', { className: 'category-pill', text: row.category })),
        createEl(
          'td',
          {},
          createEl('strong', { text: row.description || row.term }),
          createEl('div', { style: { fontSize: '0.75rem', color: 'var(--text-muted)' }, text: row.term }),
        ),
        createEl('td', {}, createEl('strong', { text: row.geneCount })),
        createEl(
          'td',
          {},
          createEl(
            'div',
            { className: 'fdr-bar-container' },
            createEl('div', { className: 'fdr-bar', style: { width: `${row._barWidth}px` } }),
            createEl('span', { style: { fontSize: '0.75rem', fontFamily: 'monospace' }, text: row._fdrText }),
          ),
        ),
      ));
    }
    enrichTableBody.replaceChildren(frag);

    if (isPlotViewActive) renderBubblePlot();
  }

  enrichTableBody.addEventListener('mouseover', (e) => {
    const tr = e.target.closest('tr[data-idx]');
    if (!tr || tr === activeEnrichRow) return;
    if (activeEnrichRow) activeEnrichRow.classList.remove('highlighted-pathway');
    activeEnrichRow = tr;
    tr.classList.add('highlighted-pathway');
    const row = filteredEnrichment[Number.parseInt(tr.dataset.idx, 10)];
    hoveredPathwayGenes = row ? row._geneSet : new Set();
    wakeGraph();
  });

  enrichTableBody.addEventListener('mouseleave', clearHoveredPathway);
  enrichSearch.addEventListener('input', renderEnrichmentTable);
  enrichCategory.addEventListener('change', renderEnrichmentTable);

  function setEnrichmentView(view) {
    isPlotViewActive = view === 'plot';
    btnViewTable.classList.toggle('active', !isPlotViewActive);
    btnViewPlot.classList.toggle('active', isPlotViewActive);
    enrichTableWrapper.style.display = isPlotViewActive ? 'none' : 'block';
    enrichPlotWrapper.style.display = isPlotViewActive ? 'block' : 'none';
    if (isPlotViewActive) renderBubblePlot();
  }

  btnViewTable.addEventListener('click', () => setEnrichmentView('table'));
  btnViewPlot.addEventListener('click', () => setEnrichmentView('plot'));

  function renderBubblePlot() {
    if (!isPlotViewActive) return;
    const { width, height, dpr } = resizeCanvasToParent(bubbleCanvas, enrichPlotWrapper);
    bubbleCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
    bubbleCtx.clearRect(0, 0, width, height);

    const items = filteredEnrichment.slice(0, 15);
    if (items.length === 0) return;

    const palette = isDarkMode ? CANVAS_PALETTE.dark : CANVAS_PALETTE.light;
    let maxNegLog = 4;
    let maxGenes = 1;
    for (let i = 0; i < items.length; i++) {
      if (items[i]._negLog > maxNegLog) maxNegLog = items[i]._negLog;
      if (items[i].geneCount > maxGenes) maxGenes = items[i].geneCount;
    }

    const padLeft = Math.min(180, Math.max(80, Math.floor(width * 0.4)));
    const padRight = 40;
    const padTop = 30;
    const padBottom = 50;
    const chartW = width - padLeft - padRight;
    const chartH = height - padTop - padBottom;
    if (chartW <= 0 || chartH <= 0) return;
    const rowStep = chartH / items.length;

    bubbleCtx.strokeStyle = palette.grid;
    bubbleCtx.lineWidth = 1;
    bubbleCtx.fillStyle = palette.text;
    bubbleCtx.font = '10px system-ui, sans-serif';
    bubbleCtx.textAlign = 'center';
    for (let i = 0; i <= 4; i++) {
      const x = padLeft + (chartW / 4) * i;
      bubbleCtx.beginPath();
      bubbleCtx.moveTo(x, padTop);
      bubbleCtx.lineTo(x, height - padBottom);
      bubbleCtx.stroke();
      bubbleCtx.fillText(((maxNegLog / 4) * i).toFixed(1), x, height - padBottom + 15);
    }
    bubbleCtx.fillText('-log10(FDR Significance)', padLeft + chartW / 2, height - 12);

    bubbleCtx.font = '11px system-ui, sans-serif';
    bubbleCtx.textAlign = 'right';
    bubbleCtx.strokeStyle = palette.bubbleStroke;
    bubbleCtx.lineWidth = 1.5;

    items.forEach((item, idx) => {
      const y = padTop + rowStep * idx + rowStep / 2;
      const x = padLeft + (item._negLog / maxNegLog) * chartW;
      const radius = clamp((item.geneCount / maxGenes) * 16, 5, 16);

      bubbleCtx.fillStyle = palette.text;
      const rawLabel = item.description || item.term;
      const label = rawLabel.length > 24 ? rawLabel.substring(0, 24) + '...' : rawLabel;
      bubbleCtx.fillText(label, padLeft - 12, y + 4);

      bubbleCtx.beginPath();
      bubbleCtx.arc(x, y, radius, 0, Math.PI * 2);
      bubbleCtx.fillStyle = palette.bubbleFill;
      bubbleCtx.fill();
      bubbleCtx.stroke();
    });
  }

  btnExportCSV.addEventListener('click', () => {
    const csvCell = (val) => {
      let text = String(val ?? '');
      if (/^[\\t\\r\\n ]*[=+\\-@]/.test(text) || /^[\\t\\r]/.test(text)) {
        text = `'${text}`;
      }
      return `"${text.replace(/"/g, '""')}"`;
    };
    const lines = ['Category,Term,Description,FDR,p_value,GeneCount,InputGenes'];
    filteredEnrichment.forEach(r => {
      lines.push([
        csvCell(r.category),
        csvCell(r.term),
        csvCell(r.description),
        r.fdr,
        r.p_value,
        r.geneCount,
        csvCell(r.inputGenes),
      ].join(','));
    });
    const blob = new Blob([lines.join('\\n') + '\\n'], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = 'functional_enrichment.csv';
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  });

  // ------------------------------------------------------------------
  // Interactive Physics Network Graph Engine
  // ------------------------------------------------------------------
  const canvas = document.getElementById('networkCanvas');
  const ctx = canvas.getContext('2d');
  const layoutSelect = document.getElementById('layoutSelect');
  const btnToggleEgo = document.getElementById('btnToggleEgo');
  const btnResetView = document.getElementById('btnResetView');
  const scoreSlider = document.getElementById('scoreSlider');
  const scoreDisplay = document.getElementById('scoreDisplay');
  const activeCountsDisplay = document.getElementById('activeCountsDisplay');
  const proteinChips = document.getElementById('proteinChips');

  let currentLayout = 'physics';
  let egoFocusMode = false;
  let minConfidenceScore = 0.40;
  let graphAnimFrame = null;

  const nodeMap = new Map();
  const numNodes = appData.proteins.length;
  appData.proteins.forEach((p, idx) => {
    const theta = (idx / (numNodes || 1)) * 2 * Math.PI;
    const initialRadius = 155 + (idx % 2 === 0 ? 35 : -25);
    nodeMap.set(p.preferredName, {
      id: p.preferredName,
      upperId: p.preferredName.toUpperCase(),
      data: p,
      x: Math.cos(theta) * initialRadius,
      y: Math.sin(theta) * initialRadius,
      vx: 0,
      vy: 0,
      radius: 17,
      degree: 0,
    });
  });

  const nodes = Array.from(nodeMap.values());
  // Pre-resolve valid edges once and sort descending by score so slider filtering breaks early.
  const allEdges = [];
  appData.edges.forEach(e => {
    const src = nodeMap.get(e.source);
    const tgt = nodeMap.get(e.target);
    if (src && tgt) allEdges.push({ ...e, source: src, target: tgt });
  });
  allEdges.sort((a, b) => b.score - a.score);

  const chipByProtein = new Map();
  {
    const chipFrag = document.createDocumentFragment();
    appData.proteins.forEach(p => {
      const chip = document.createElement('button');
      chip.type = 'button';
      chip.className = 'protein-chip';
      chip.textContent = p.preferredName;
      chip.dataset.protein = p.preferredName;
      chipByProtein.set(p.preferredName, chip);
      chipFrag.appendChild(chip);
    });
    proteinChips.appendChild(chipFrag);
  }

  proteinChips.addEventListener('click', (e) => {
    const chip = e.target.closest('.protein-chip');
    if (!chip) return;
    const node = nodeMap.get(chip.dataset.protein);
    if (node) {
      selectProtein(node.id);
      showProteinModal(node.data);
    }
  });

  let links = [];
  let adjacencyMap = new Map();
  let egoNeighbors = new Set();

  function updateEgoNeighbors() {
    egoNeighbors = new Set();
    if (!selectedProteinNode || !egoFocusMode) return;
    egoNeighbors.add(selectedProteinNode);
    const incident = adjacencyMap.get(selectedProteinNode);
    if (!incident) return;
    for (let i = 0; i < incident.length; i++) {
      const l = incident[i];
      egoNeighbors.add(l.source.id === selectedProteinNode ? l.target.id : l.source.id);
    }
  }

  function selectProtein(pname) {
    const prev = selectedProteinNode;
    selectedProteinNode = (prev === pname) ? null : pname;
    if (prev) chipByProtein.get(prev)?.classList.remove('active-focus');
    if (selectedProteinNode) chipByProtein.get(selectedProteinNode)?.classList.add('active-focus');
    updateEgoNeighbors();
    renderEnrichmentTable();
    wakeGraph();
  }

  function filterEdges() {
    minConfidenceScore = parseFloat(scoreSlider.value);
    scoreDisplay.textContent = minConfidenceScore.toFixed(2);

    links = [];
    adjacencyMap = new Map();
    for (let i = 0; i < nodes.length; i++) nodes[i].degree = 0;

    for (let i = 0; i < allEdges.length; i++) {
      const link = allEdges[i];
      if (link.score < minConfidenceScore) break;
      links.push(link);
      link.source.degree++;
      link.target.degree++;

      let srcList = adjacencyMap.get(link.source.id);
      if (!srcList) { srcList = []; adjacencyMap.set(link.source.id, srcList); }
      srcList.push(link);

      if (link.target.id !== link.source.id) {
        let tgtList = adjacencyMap.get(link.target.id);
        if (!tgtList) { tgtList = []; adjacencyMap.set(link.target.id, tgtList); }
        tgtList.push(link);
      }
    }

    for (let i = 0; i < nodes.length; i++) {
      nodes[i].radius = clamp(14 + Math.sqrt(nodes[i].degree) * 1.8, 14, 24);
    }

    updateEgoNeighbors();
    activeCountsDisplay.textContent = `Showing ${links.length} of ${appData.edges.length} edges`;
    wakeGraph();
  }

  scoreSlider.addEventListener('input', filterEdges);

  function placeRing(ringNodes, radius) {
    const count = ringNodes.length;
    if (count === 0) return;
    ringNodes.forEach((node, i) => {
      const theta = (i / count) * 2 * Math.PI;
      node.targetX = radius * Math.cos(theta);
      node.targetY = radius * Math.sin(theta);
    });
  }

  function applyLayout(mode) {
    currentLayout = mode;
    if (mode === 'circular') {
      placeRing(nodes, 210);
    } else if (mode === 'concentric') {
      const sorted = [...nodes].sort((a, b) => b.degree - a.degree);
      const splitIdx = Math.ceil(nodes.length * 0.35);
      placeRing(sorted.slice(0, splitIdx), 105);
      placeRing(sorted.slice(splitIdx), 225);
    }
    wakeGraph();
  }

  layoutSelect.addEventListener('change', (e) => applyLayout(e.target.value));

  btnToggleEgo.addEventListener('click', () => {
    egoFocusMode = !egoFocusMode;
    updateEgoNeighbors();
    btnToggleEgo.classList.toggle('active', egoFocusMode);
    wakeGraph();
  });

  // Pan & Zoom
  let transform = { x: 0, y: 0, scale: 1 };
  let graphCanvasSize = { width: 0, height: 0, dpr: 1 };
  let isPanning = false;
  let startPan = { x: 0, y: 0 };
  let draggedNode = null;
  let dragCanvasRect = null;
  let dragStartScreen = { x: 0, y: 0 };
  let didDragGraph = false;

  function resizeGraphView() {
    graphCanvasSize = resizeCanvasToParent(canvas);
    transform.x = graphCanvasSize.width / 2;
    transform.y = graphCanvasSize.height / 2;
    wakeGraph();
  }

  function fitGraphToView() {
    const rect = canvas.parentElement.getBoundingClientRect();
    if (nodes.length === 0 || rect.width === 0 || rect.height === 0) {
      transform = { x: rect.width / 2, y: rect.height / 2, scale: 1 };
      wakeGraph();
      return;
    }
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    nodes.forEach(n => {
      minX = Math.min(minX, n.x - n.radius - 16);
      maxX = Math.max(maxX, n.x + n.radius + 16);
      minY = Math.min(minY, n.y - n.radius - 16);
      maxY = Math.max(maxY, n.y + n.radius + 16);
    });
    const graphW = Math.max(maxX - minX, 100);
    const graphH = Math.max(maxY - minY, 100);
    const padding = 55;
    const scaleX = (rect.width - padding * 2) / graphW;
    const scaleY = (rect.height - padding * 2) / graphH;
    const fitScale = clamp(Math.min(scaleX, scaleY), 0.55, 1.4);
    const centerX = (minX + maxX) / 2;
    const centerY = (minY + maxY) / 2;
    transform.scale = fitScale;
    transform.x = rect.width / 2 - centerX * fitScale;
    transform.y = rect.height / 2 - centerY * fitScale;
    wakeGraph();
  }

  window.addEventListener('resize', () => {
    resizeGraphView();
    fitGraphToView();
    if (isPlotViewActive) renderBubblePlot();
    if (modal.classList.contains('active') && activeResidues.length > 0) {
      resizeMolCanvas();
      requestMolFrame();
    }
  });

  btnResetView.addEventListener('click', fitGraphToView);

  function simulate() {
    let maxDelta = 0;
    if (currentLayout !== 'physics') {
      for (let i = 0; i < nodes.length; i++) {
        const n = nodes[i];
        if (n !== draggedNode) {
          const dx = (n.targetX - n.x) * 0.12;
          const dy = (n.targetY - n.y) * 0.12;
          n.x += dx;
          n.y += dy;
          const delta = Math.abs(dx) + Math.abs(dy);
          if (delta > maxDelta) maxDelta = delta;
        }
      }
      return maxDelta;
    }

    const kRepel = 9500;
    const kAttract = 0.038;
    const damping = 0.86;
    const maxRepelDist = 550;
    const maxRepelDistSq = maxRepelDist * maxRepelDist;

    // Max minDist is 24 + 24 + 32 = 80, strictly below the 550px cutoff.
    for (let i = 0; i < nodes.length; i++) {
      const a = nodes[i];
      for (let j = i + 1; j < nodes.length; j++) {
        const b = nodes[j];
        const dx = b.x - a.x;
        if (dx >= maxRepelDist || dx <= -maxRepelDist) continue;
        const dy = b.y - a.y;
        if (dy >= maxRepelDist || dy <= -maxRepelDist) continue;
        const distSq = dx * dx + dy * dy;
        if (distSq >= maxRepelDistSq) continue;
        const dist = Math.sqrt(distSq) || 1;
        const minDist = a.radius + b.radius + 32; // Guaranteed clear gap between circles
        const strength = dist < minDist ? (minDist - dist) * 0.4 : kRepel / (distSq || 1);
        const fx = (dx / dist) * strength;
        const fy = (dy / dist) * strength;
        a.vx -= fx;
        a.vy -= fy;
        b.vx += fx;
        b.vy += fy;
      }
    }

    for (let i = 0; i < links.length; i++) {
      const l = links[i];
      const dx = l.target.x - l.source.x;
      const dy = l.target.y - l.source.y;
      const dist = Math.hypot(dx, dy) || 1;
      const targetDist = 145 + (1 - l.score) * 95;
      const force = (dist - targetDist) * kAttract;
      const fx = (dx / dist) * force;
      const fy = (dy / dist) * force;
      l.source.vx += fx;
      l.source.vy += fy;
      l.target.vx -= fx;
      l.target.vy -= fy;
    }

    for (let i = 0; i < nodes.length; i++) {
      const n = nodes[i];
      n.vx -= n.x * 0.0008;
      n.vy -= n.y * 0.0008;
      if (n !== draggedNode) {
        n.x += n.vx;
        n.y += n.vy;
        const delta = Math.abs(n.vx) + Math.abs(n.vy);
        if (delta > maxDelta) maxDelta = delta;
      }
      n.vx *= damping;
      n.vy *= damping;
    }
    return maxDelta;
  }

  function wakeGraph() {
    if (graphAnimFrame === null && !document.hidden) {
      graphAnimFrame = requestAnimationFrame(draw);
    }
  }

  function draw() {
    graphAnimFrame = null;
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.clearRect(0, 0, canvas.width, canvas.height);

    ctx.save();
    const dpr = graphCanvasSize.dpr || window.devicePixelRatio || 1;
    ctx.scale(dpr, dpr);
    ctx.translate(transform.x, transform.y);
    ctx.scale(transform.scale, transform.scale);

    const palette = isDarkMode ? CANVAS_PALETTE.dark : CANVAS_PALETTE.light;
    const hasMutedBatch = Boolean(selectedProteinNode && egoFocusMode);

    if (hasMutedBatch) {
      ctx.beginPath();
      for (let i = 0; i < links.length; i++) {
        const link = links[i];
        if (link.source.id === selectedProteinNode || link.target.id === selectedProteinNode) continue;
        ctx.moveTo(link.source.x, link.source.y);
        ctx.lineTo(link.target.x, link.target.y);
      }
      ctx.strokeStyle = palette.edgeMuted;
      ctx.lineWidth = 1;
      ctx.stroke();
    }

    for (let i = 0; i < links.length; i++) {
      const link = links[i];
      const isIncidentToFocus = Boolean(
        selectedProteinNode && (link.source.id === selectedProteinNode || link.target.id === selectedProteinNode)
      );
      if (hasMutedBatch && !isIncidentToFocus) continue;

      ctx.beginPath();
      ctx.moveTo(link.source.x, link.source.y);
      ctx.lineTo(link.target.x, link.target.y);
      if (isIncidentToFocus) {
        ctx.strokeStyle = '#f59e0b';
        ctx.lineWidth = Math.max(2.5, link.score * 4.5);
      } else {
        ctx.strokeStyle = palette.edgeDefault;
        ctx.lineWidth = Math.max(1.5, link.score * 2.8);
      }
      ctx.stroke();
    }

    const now = Date.now() / 300.0;
    ctx.font = '700 10.5px system-ui, sans-serif';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';

    for (let i = 0; i < nodes.length; i++) {
      const n = nodes[i];
      const isSelected = n.id === selectedProteinNode;
      const isPathwayHovered = hoveredPathwayGenes.has(n.upperId);
      const isEgoMember = !egoFocusMode || !selectedProteinNode || egoNeighbors.has(n.id);

      let fill = palette.nodeMutedFill;
      if (isSelected) fill = '#f59e0b';
      else if (isEgoMember) fill = palette.nodeFill;

      let stroke = palette.nodeStroke;
      if (isSelected) stroke = '#ffffff';
      else if (isPathwayHovered) stroke = '#f59e0b';

      const labelColor = (isEgoMember || isSelected) ? '#ffffff' : palette.nodeMutedLabel;

      if (isPathwayHovered) {
        ctx.beginPath();
        const pulseR = n.radius + 6 + Math.sin(now) * 3;
        ctx.arc(n.x, n.y, pulseR, 0, Math.PI * 2);
        ctx.fillStyle = 'rgba(245, 158, 11, 0.35)';
        ctx.fill();
      }

      ctx.beginPath();
      ctx.arc(n.x, n.y, n.radius, 0, Math.PI * 2);
      ctx.fillStyle = fill;
      ctx.fill();
      ctx.strokeStyle = stroke;
      ctx.lineWidth = isSelected || isPathwayHovered ? 3 : 2;
      ctx.stroke();

      ctx.fillStyle = labelColor;
      ctx.fillText(n.id, n.x, n.y);
    }

    ctx.restore();

    const maxDelta = simulate();
    const shouldContinue = (
      maxDelta >= 0.05 ||
      draggedNode !== null ||
      isPanning ||
      hoveredPathwayGenes.size > 0
    );
    if (shouldContinue && !document.hidden) {
      graphAnimFrame = requestAnimationFrame(draw);
    }
  }

  function getMousePos(e, rect = canvas.getBoundingClientRect()) {
    const screenX = e.clientX - rect.left;
    const screenY = e.clientY - rect.top;
    return {
      x: (screenX - transform.x) / transform.scale,
      y: (screenY - transform.y) / transform.scale,
      screenX,
      screenY,
    };
  }

  function findNodeAt(pos) {
    for (let i = 0; i < nodes.length; i++) {
      const n = nodes[i];
      const dx = n.x - pos.x;
      const dy = n.y - pos.y;
      if (dx * dx + dy * dy <= n.radius * n.radius) return n;
    }
    return undefined;
  }

  canvas.addEventListener('mousedown', (e) => {
    dragCanvasRect = canvas.getBoundingClientRect();
    const pos = getMousePos(e, dragCanvasRect);
    dragStartScreen = { x: e.clientX, y: e.clientY };
    didDragGraph = false;
    draggedNode = findNodeAt(pos) || null;
    if (!draggedNode) {
      isPanning = true;
      startPan = { x: pos.screenX - transform.x, y: pos.screenY - transform.y };
    }
    wakeGraph();
  });

  window.addEventListener('mousemove', (e) => {
    if ((draggedNode || isPanning) && !didDragGraph) {
      const moveDx = e.clientX - dragStartScreen.x;
      const moveDy = e.clientY - dragStartScreen.y;
      if (moveDx * moveDx + moveDy * moveDy > 16) didDragGraph = true;
    }
    if (draggedNode) {
      const pos = getMousePos(e, dragCanvasRect || canvas.getBoundingClientRect());
      draggedNode.x = pos.x;
      draggedNode.y = pos.y;
      draggedNode.vx = 0;
      draggedNode.vy = 0;
      wakeGraph();
    } else if (isPanning) {
      const rect = dragCanvasRect || canvas.getBoundingClientRect();
      transform.x = (e.clientX - rect.left) - startPan.x;
      transform.y = (e.clientY - rect.top) - startPan.y;
      wakeGraph();
    }
  });

  window.addEventListener('mouseup', () => {
    draggedNode = null;
    isPanning = false;
    dragCanvasRect = null;
  });

  canvas.addEventListener('wheel', (e) => {
    e.preventDefault();
    const zoomFactor = e.deltaY < 0 ? 1.1 : 0.9;
    transform.scale = clamp(transform.scale * zoomFactor, 0.25, 3.5);
    wakeGraph();
  }, { passive: false });

  canvas.addEventListener('click', (e) => {
    if (didDragGraph) {
      didDragGraph = false;
      return;
    }
    const clicked = findNodeAt(getMousePos(e));
    if (clicked) {
      selectProtein(clicked.id);
      showProteinModal(clicked.data);
    }
  });

  // ------------------------------------------------------------------
  // Native HTML5 3D Macromolecular Canvas Engine
  // ------------------------------------------------------------------
  const modal = document.getElementById('proteinModal');
  const modalTitle = document.getElementById('modalTitle');
  const closeModal = document.getElementById('closeModal');
  const modalTabButtons = Array.from(document.querySelectorAll('.modal-tab-btn'));
  const modalTabPanes = Array.from(document.querySelectorAll('.tab-pane'));
  const mol3dCanvas = document.getElementById('mol3dCanvas');
  const molTooltip = document.getElementById('molTooltip');
  const molStyleSelect = document.getElementById('molStyleSelect');
  const molColorSelect = document.getElementById('molColorSelect');
  const btnToggleSpin = document.getElementById('btnToggleSpin');
  const btnResetMolCamera = document.getElementById('btnResetMolCamera');
  const domainTrackBox = document.getElementById('domainTrackBox');
  const molEmptyState = document.getElementById('molEmptyState');
  const structureSourceNote = document.getElementById('structureSourceNote');
  const plddtLegend = document.getElementById('plddtLegend');
  const evidenceBox = document.getElementById('evidenceContent');
  const infoBox = document.getElementById('infoContent');

  const HYDROPHOBIC_RESIDUES = new Set(['ALA', 'VAL', 'ILE', 'LEU', 'MET', 'PHE', 'TYR', 'TRP']);
  const molCtx = mol3dCanvas.getContext('2d');
  const sphereSpriteCache = new Map();
  let currentProtein = null;
  let activeResidues = []; // [[x, y, z, plddt, resName, resNum], ...]
  let activeMaxDist = 0;
  let residueColors = [];
  let residueDomainFlags = [];
  let projectedPool = [];
  let sortedSpheres = [];
  let lastProjected = [];
  let lastHoveredResidue = null;
  let molCanvasSize = { width: 0, height: 0, dpr: 1 };
  let rotX = 0.3;
  let rotY = 0.5;
  let molZoom = 1.0;
  let isAutoSpinning = true;
  let isMolDragging = false;
  let lastMouseMol = { x: 0, y: 0 };
  let highlightedDomainRange = null; // [start, end]
  let pinnedDomainRange = null; // [start, end]
  let activeModalTab = 'tab3D';
  let molAnimFrame = null;
  let molLoadTimer = null;

  function stopMolAnimation() {
    if (molAnimFrame !== null) {
      cancelAnimationFrame(molAnimFrame);
      molAnimFrame = null;
    }
  }

  function requestMolFrame() {
    if (
      molAnimFrame === null &&
      activeResidues.length > 0 &&
      activeModalTab === 'tab3D' &&
      modal.classList.contains('active') &&
      !document.hidden
    ) {
      molAnimFrame = requestAnimationFrame(render3DMolecule);
    }
  }

  document.addEventListener('visibilitychange', () => {
    if (!document.hidden) {
      wakeGraph();
      if (isAutoSpinning) requestMolFrame();
    }
  });

  modalTabButtons.forEach(btn => {
    btn.addEventListener('click', () => {
      activeModalTab = btn.dataset.tab;
      modalTabButtons.forEach(b => b.classList.toggle('active', b === btn));
      modalTabPanes.forEach(p => p.classList.toggle('active', p.id === activeModalTab));
      if (activeModalTab === 'tab3D') {
        resizeMolCanvas();
        requestMolFrame();
      } else {
        stopMolAnimation();
      }
    });
  });

  function resizeMolCanvas() {
    molCanvasSize = resizeCanvasToParent(mol3dCanvas);
  }

  function getResidueColor(res, idx, colorScheme, isHighlighted) {
    if (isHighlighted) return '#f59e0b';
    const [, , , plddt, resName, resNum] = res;

    if (colorScheme === 'plddt') {
      if (plddt >= 90) return '#0053D6';
      if (plddt >= 70) return '#65CBF3';
      if (plddt >= 50) return '#FFDB13';
      return '#FF7D45';
    }
    if (colorScheme === 'spectrum') {
      const frac = activeResidues.length > 1 ? idx / (activeResidues.length - 1) : 0;
      const hue = Math.round((1 - frac) * 240);
      return `hsl(${hue}, 85%, 55%)`;
    }
    if (colorScheme === 'ss') {
      // Fixed 18-residue periodic banding heuristic (not computed DSSP assignment).
      const mod = Math.floor(resNum / 18) % 3;
      if (mod === 0) return '#ec4899';
      if (mod === 1) return '#eab308';
      return '#06b6d4';
    }
    if (colorScheme === 'hydro') {
      return HYDROPHOBIC_RESIDUES.has(resName) ? '#f97316' : '#38bdf8';
    }
    return '#3b82f6';
  }

  function rebuildResidueColors() {
    const scheme = molColorSelect.value;
    const count = activeResidues.length;
    residueColors = new Array(count);
    residueDomainFlags = new Array(count);
    for (let i = 0; i < count; i++) {
      const res = activeResidues[i];
      const resNum = res[5];
      const isHigh = Boolean(
        highlightedDomainRange && resNum >= highlightedDomainRange[0] && resNum <= highlightedDomainRange[1]
      );
      residueDomainFlags[i] = isHigh;
      residueColors[i] = getResidueColor(res, i, scheme, isHigh);
    }
  }

  function getSphereSprite(color) {
    let sprite = sphereSpriteCache.get(color);
    if (sprite) return sprite;
    const size = 48;
    const half = size / 2;
    const r = half - 2;
    sprite = document.createElement('canvas');
    sprite.width = size;
    sprite.height = size;
    const sCtx = sprite.getContext('2d');
    const grad = sCtx.createRadialGradient(half - r * 0.35, half - r * 0.35, r * 0.08, half, half, r);
    grad.addColorStop(0, '#ffffff');
    grad.addColorStop(0.25, color);
    grad.addColorStop(0.85, color);
    grad.addColorStop(1, '#020617');
    sCtx.beginPath();
    sCtx.arc(half, half, r, 0, Math.PI * 2);
    sCtx.fillStyle = grad;
    sCtx.fill();
    sCtx.strokeStyle = 'rgba(15, 23, 42, 0.6)';
    sCtx.lineWidth = 1.5;
    sCtx.stroke();
    sphereSpriteCache.set(color, sprite);
    return sprite;
  }

  function strokeBackbone(projected, getColor, widthScale) {
    for (let i = 0; i < projected.length - 1; i++) {
      const p1 = projected[i];
      const p2 = projected[i + 1];
      molCtx.beginPath();
      molCtx.moveTo(p1.x, p1.y);
      molCtx.lineTo(p2.x, p2.y);
      molCtx.strokeStyle = getColor(p1);
      molCtx.lineWidth = widthScale * p1.p * molZoom;
      molCtx.stroke();
    }
  }

  function projectResidues(width, height) {
    const baseScale = Math.min(width, height) / (activeMaxDist * 2.35 || 110);
    const cosY = Math.cos(rotY), sinY = Math.sin(rotY);
    const cosX = Math.cos(rotX), sinX = Math.sin(rotX);
    const halfW = width / 2;
    const halfH = height / 2;
    const zoomScale = baseScale * molZoom;

    for (let i = 0; i < activeResidues.length; i++) {
      const r = activeResidues[i];
      const x1 = r[0] * cosY + r[2] * sinY;
      const z1 = -r[0] * sinY + r[2] * cosY;
      const y2 = r[1] * cosX - z1 * sinX;
      const z2 = r[1] * sinX + z1 * cosX;
      // Focal length 450 with camera offset 730 keeps large AlphaFold domains free of clipping.
      const perspective = 450 / (730 + z2);
      const slot = projectedPool[i];
      slot.x = halfW + x1 * perspective * zoomScale;
      slot.y = halfH + y2 * perspective * zoomScale;
      slot.z = z2;
      slot.p = perspective;
      slot.raw = r;
      slot.color = residueColors[i];
      slot.isDomainHigh = residueDomainFlags[i];
    }
    return projectedPool;
  }

  function drawRibbonStyle(projected, isCartoon) {
    molCtx.lineCap = 'round';
    molCtx.lineJoin = 'round';
    strokeBackbone(projected, () => 'rgba(15, 23, 42, 0.75)', isCartoon ? 7.5 : 5.0);
    strokeBackbone(projected, p1 => p1.color, isCartoon ? 5.5 : 3.8);

    for (let i = 0; i < projected.length; i++) {
      const p = projected[i];
      if (i % 2 === 0 || p.isDomainHigh) {
        molCtx.beginPath();
        molCtx.arc(p.x, p.y, (p.isDomainHigh ? 3.8 : 2.2) * p.p * molZoom, 0, Math.PI * 2);
        molCtx.fillStyle = p.isDomainHigh ? '#ffffff' : p.color;
        molCtx.fill();
      }
    }
  }

  function drawSphereStyle(projected, style) {
    if (style === 'ballstick') {
      strokeBackbone(projected, () => 'rgba(100, 116, 139, 0.85)', 2.4);
    }

    // Sort spheres by depth Z (painter's algorithm).
    for (let i = 0; i < projected.length; i++) sortedSpheres[i] = projected[i];
    sortedSpheres.sort((a, b) => a.z - b.z);
    const sphereRadiusBase = style === 'spacefill' ? 6.5 : 4.0;

    for (let i = 0; i < sortedSpheres.length; i++) {
      const p = sortedSpheres[i];
      const r = Math.max(2.5, sphereRadiusBase * p.p * molZoom * (p.isDomainHigh ? 1.35 : 1.0));
      molCtx.drawImage(getSphereSprite(p.color), p.x - r, p.y - r, r * 2, r * 2);
      if (p.isDomainHigh) {
        molCtx.beginPath();
        molCtx.arc(p.x, p.y, r, 0, Math.PI * 2);
        molCtx.strokeStyle = '#ffffff';
        molCtx.lineWidth = 1.8;
        molCtx.stroke();
      }
    }
  }

  function render3DMolecule() {
    molAnimFrame = null;
    if (molCanvasSize.width === 0 || molCanvasSize.height === 0) {
      resizeMolCanvas();
    }
    const { width, height, dpr } = molCanvasSize;

    molCtx.setTransform(1, 0, 0, 1, 0, 0);
    molCtx.clearRect(0, 0, mol3dCanvas.width, mol3dCanvas.height);

    if (activeResidues.length === 0) {
      lastProjected = [];
      return;
    }

    molCtx.save();
    molCtx.scale(dpr, dpr);

    if (isAutoSpinning && !isMolDragging) {
      rotY += 0.007;
    }

    const projected = projectResidues(width, height);
    lastProjected = projected;

    const style = molStyleSelect.value;
    if (style === 'ribbon' || style === 'cartoon') {
      drawRibbonStyle(projected, style === 'cartoon');
    } else if (style === 'ballstick' || style === 'spacefill') {
      drawSphereStyle(projected, style);
    }

    molCtx.restore();

    if (isAutoSpinning && !isMolDragging && activeModalTab === 'tab3D' && modal.classList.contains('active') && !document.hidden) {
      molAnimFrame = requestAnimationFrame(render3DMolecule);
    }
  }

  molStyleSelect.addEventListener('change', requestMolFrame);
  molColorSelect.addEventListener('change', () => {
    rebuildResidueColors();
    requestMolFrame();
  });

  mol3dCanvas.addEventListener('mousedown', (e) => {
    isMolDragging = true;
    lastMouseMol = { x: e.clientX, y: e.clientY };
  });

  window.addEventListener('mousemove', (e) => {
    if (!isMolDragging) return;
    const dx = e.clientX - lastMouseMol.x;
    const dy = e.clientY - lastMouseMol.y;
    rotY += dx * 0.009;
    rotX += dy * 0.009;
    lastMouseMol = { x: e.clientX, y: e.clientY };
    requestMolFrame();
  });

  window.addEventListener('mouseup', () => {
    if (!isMolDragging) return;
    isMolDragging = false;
    if (isAutoSpinning) requestMolFrame();
  });

  mol3dCanvas.addEventListener('wheel', (e) => {
    e.preventDefault();
    const zoomFactor = e.deltaY < 0 ? 1.1 : 0.9;
    molZoom = clamp(molZoom * zoomFactor, 0.4, 4.0);
    requestMolFrame();
  }, { passive: false });

  btnToggleSpin.addEventListener('click', () => {
    isAutoSpinning = !isAutoSpinning;
    btnToggleSpin.textContent = isAutoSpinning ? 'Pause Auto-Spin' : 'Resume Auto-Spin';
    if (isAutoSpinning) requestMolFrame();
    else stopMolAnimation();
  });

  btnResetMolCamera.addEventListener('click', () => {
    rotX = 0.3;
    rotY = 0.5;
    molZoom = 1.0;
    highlightedDomainRange = null;
    pinnedDomainRange = null;
    domainTrackBox.querySelectorAll('.domain-segment').forEach(s => s.classList.remove('active-highlight'));
    rebuildResidueColors();
    requestMolFrame();
  });

  mol3dCanvas.addEventListener('mousemove', (e) => {
    if (isMolDragging || lastProjected.length === 0) return;
    const mouseX = e.offsetX;
    const mouseY = e.offsetY;

    let nearest = null;
    let minDistSq = 196; // 14px squared

    for (let i = 0; i < lastProjected.length; i++) {
      const proj = lastProjected[i];
      const dx = proj.x - mouseX;
      const dy = proj.y - mouseY;
      const distSq = dx * dx + dy * dy;
      if (distSq < minDistSq) {
        minDistSq = distSq;
        nearest = proj.raw;
      }
    }

    if (nearest) {
      molTooltip.style.display = 'block';
      molTooltip.style.left = `${mouseX + 12}px`;
      molTooltip.style.top = `${mouseY + 12}px`;
      if (nearest !== lastHoveredResidue) {
        lastHoveredResidue = nearest;
        const metricLabel = structureSourcesMap.get(currentProtein.preferredName) === 'alphafold' ? 'pLDDT' : 'B-factor';
        molTooltip.replaceChildren(
          createEl('strong', { text: `${nearest[4]} ${nearest[5]}` }),
          ` (${metricLabel}: ${nearest[3]})`,
        );
      }
    } else if (lastHoveredResidue !== null) {
      lastHoveredResidue = null;
      molTooltip.style.display = 'none';
    }
  });

  mol3dCanvas.addEventListener('mouseleave', () => {
    lastHoveredResidue = null;
    molTooltip.style.display = 'none';
  });

  function loadProtein3D(protein) {
    currentProtein = protein;
    highlightedDomainRange = null;
    pinnedDomainRange = null;
    lastProjected = [];
    lastHoveredResidue = null;
    molTooltip.style.display = 'none';

    // Coordinates come exclusively from structures resolved at build time.
    // Nothing is synthesized: if no structure was retrieved we say so.
    const source = structureSourcesMap.get(protein.preferredName) || '';
    activeResidues = structuresMap.get(protein.preferredName) || [];
    activeMaxDist = activeResidues.reduce((max, [x, y, z]) => Math.max(max, Math.hypot(x, y, z)), 0);
    projectedPool = activeResidues.map(() => ({ x: 0, y: 0, z: 0, p: 1, raw: null, color: '', isDomainHigh: false }));
    sortedSpheres = new Array(activeResidues.length);

    if (activeResidues.length > 0) {
      mol3dCanvas.style.display = 'block';
      molEmptyState.style.display = 'none';
      const isAlphaFold = source === 'alphafold';
      plddtLegend.style.display = isAlphaFold ? 'flex' : 'none';
      molColorSelect.querySelector('option[value="plddt"]').disabled = !isAlphaFold;
      if (!isAlphaFold && molColorSelect.value === 'plddt') molColorSelect.value = 'spectrum';
      structureSourceNote.textContent = isAlphaFold
        ? `Structure: AlphaFold DB predicted model for ${protein.uniprotId} (${activeResidues.length} residues, colours show pLDDT confidence).`
        : `Structure: RCSB PDB experimental entry ${protein.pdbId} (${activeResidues.length} residues).`;
      rebuildResidueColors();
    } else {
      mol3dCanvas.style.display = 'none';
      plddtLegend.style.display = 'none';
      structureSourceNote.textContent = '';
      molEmptyState.replaceChildren(
        createEl('strong', { text: `No structure available for ${protein.preferredName}` }),
        createEl('span', {
          text: 'No AlphaFold or RCSB PDB coordinates could be retrieved for this protein, so no model is displayed.',
        }),
      );
      molEmptyState.style.display = 'flex';
    }

    renderDomainTrack(protein);
    stopMolAnimation();
    if (activeResidues.length > 0) {
      resizeMolCanvas();
      render3DMolecule();
    }
  }

  function buildDomainMetaIds(protein) {
    return createEl(
      'span',
      {},
      'UniProt: ',
      createEl('code', { text: protein.uniprotId || '\\u2014' }),
      ' | PDB: ',
      createEl('code', { text: protein.pdbId || '\\u2014' }),
    );
  }

  function buildDomainTrackBody(protein) {
    const seqLen = protein.seqLength;
    const domainList = protein.domainList;
    const metaNode = buildDomainMetaIds(protein);
    if (!seqLen || domainList.length === 0) {
      return [
        createEl('div', {
          style: { fontSize: '0.8rem', color: 'var(--text-muted)', padding: '0.5rem 0' },
          text: `No UniProt domain annotation was resolved for ${protein.preferredName}.`,
        }),
        createEl('div', { style: { fontSize: '0.75rem', color: 'var(--text-secondary)' } }, metaNode),
      ];
    }
    const trackBar = createEl('div', { className: 'domain-track-bar', id: 'domainTrackBar' });
    domainList.forEach(d => {
      const leftPct = ((d.start - 1) / seqLen) * 100;
      const widthPct = Math.max(3, ((d.end - d.start + 1) / seqLen) * 100);
      trackBar.appendChild(createEl('div', {
        className: 'domain-segment',
        dataset: { start: String(d.start), end: String(d.end) },
        style: { left: `${leftPct}%`, width: `${widthPct}%`, backgroundColor: d.color },
        title: `${d.name} (${d.start}-${d.end})`,
        text: d.name,
      }));
    });
    return [
      trackBar,
      createEl(
        'div',
        {
          style: {
            fontSize: '0.75rem',
            color: 'var(--text-secondary)',
            display: 'flex',
            justifyContent: 'space-between',
            alignItems: 'center',
          },
        },
        createEl('span', { text: 'Domains from UniProt. Click or hover domain chips to highlight on the 3D structure.' }),
        metaNode,
      ),
    ];
  }

  function renderDomainTrack(protein) {
    const seqLen = protein.seqLength;
    const hasDomains = Boolean(seqLen && protein.domainList.length > 0);
    const lengthLabel = seqLen ? `Sequence Length: ${seqLen} aa` : 'Sequence length unavailable';

    const header = createEl(
      'div',
      { style: { display: 'flex', justifyContent: 'space-between', alignItems: 'center', fontSize: '0.85rem' } },
      createEl('strong', { text: 'Protein Architecture & Functional Domains' }),
      createEl('span', { style: { fontSize: '0.75rem', color: 'var(--text-muted)' }, text: lengthLabel }),
    );
    domainTrackBox.replaceChildren(header, ...buildDomainTrackBody(protein));
    if (!hasDomains) return;

    const parseRange = (seg) => [Number.parseInt(seg.dataset.start, 10), Number.parseInt(seg.dataset.end, 10)];
    const sameRange = (a, b) => Boolean(a && b && a[0] === b[0] && a[1] === b[1]);
    const segments = Array.from(domainTrackBox.querySelectorAll('.domain-segment'));
    const syncSegmentHighlights = () => {
      segments.forEach(s => {
        s.classList.toggle('active-highlight', sameRange(parseRange(s), highlightedDomainRange));
      });
    };
    segments.forEach(seg => {
      seg.addEventListener('mouseenter', () => {
        highlightedDomainRange = parseRange(seg);
        syncSegmentHighlights();
        rebuildResidueColors();
        requestMolFrame();
      });

      seg.addEventListener('mouseleave', () => {
        highlightedDomainRange = pinnedDomainRange;
        syncSegmentHighlights();
        rebuildResidueColors();
        requestMolFrame();
      });

      seg.addEventListener('click', () => {
        const range = parseRange(seg);
        pinnedDomainRange = sameRange(pinnedDomainRange, range) ? null : range;
        highlightedDomainRange = pinnedDomainRange;
        syncSegmentHighlights();
        rebuildResidueColors();
        requestMolFrame();
      });
    });
  }

  function renderEvidenceTab(protein) {
    const partnerEdges = adjacencyMap.get(protein.preferredName) || [];
    const header = createEl(
      'div',
      { style: { display: 'flex', justifyContent: 'space-between', alignItems: 'center' } },
      createEl('strong', { text: `Direct STRING Interacting Partners (${partnerEdges.length})` }),
      createEl('span', { className: 'category-pill', text: `${protein.preferredName} Ego-Network` }),
    );

    if (partnerEdges.length === 0) {
      evidenceBox.replaceChildren(
        header,
        createEl('p', {
          style: { color: 'var(--text-muted)', fontSize: '0.85rem' },
          text: 'No direct interactions meeting current score threshold.',
        }),
      );
      return;
    }

    const listEl = createEl('div', {
      style: {
        maxHeight: '260px',
        overflowY: 'auto',
        border: '1px solid var(--border-color)',
        borderRadius: '0.375rem',
        padding: '0.5rem',
        display: 'flex',
        flexDirection: 'column',
        gap: '0.5rem',
      },
    });
    partnerEdges.forEach(e => {
      const neighbor = (e.source.id === protein.preferredName) ? e.target.id : e.source.id;
      listEl.appendChild(createEl(
        'div',
        {
          style: {
            display: 'flex',
            justifyContent: 'space-between',
            alignItems: 'center',
            padding: '0.4rem 0.6rem',
            background: 'var(--bg-secondary)',
            borderRadius: '0.375rem',
            fontSize: '0.85rem',
          },
        },
        createEl('strong', { text: neighbor }),
        createEl(
          'div',
          {
            style: {
              display: 'flex',
              gap: '0.6rem',
              fontFamily: 'monospace',
              fontSize: '0.75rem',
              alignItems: 'center',
            },
          },
          createEl('span', {
            title: 'Combined STRING Confidence Score',
            style: { color: 'var(--accent-blue)', fontWeight: '700' },
            text: `Score: ${e.score.toFixed(3)}`,
          }),
          createEl('span', {
            title: 'Experimental Evidence',
            style: { color: 'var(--text-muted)' },
            text: `Exp: ${e.escore.toFixed(2)}`,
          }),
          createEl('span', {
            title: 'Curated Database Evidence',
            style: { color: 'var(--text-muted)' },
            text: `DB: ${e.dscore.toFixed(2)}`,
          }),
          createEl('span', {
            title: 'Text Mining Evidence',
            style: { color: 'var(--text-muted)' },
            text: `Text: ${e.tscore.toFixed(2)}`,
          }),
        ),
      ));
    });
    evidenceBox.replaceChildren(header, listEl);
  }

  function renderInfoTab(protein) {
    const encStringId = encodeURIComponent(protein.stringId);
    const encPrefName = encodeURIComponent(protein.preferredName);
    const rcsbReq = encodeURIComponent(JSON.stringify({
      query: { type: 'terminal', service: 'text', parameters: { value: protein.preferredName } },
      return_type: 'entry',
    }));
    const makeResourceLink = (href, label) => createEl('a', {
      className: 'btn-export',
      style: { textDecoration: 'none', fontSize: '0.8rem' },
      attrs: { href, target: '_blank', rel: 'noopener noreferrer' },
      text: `${label} \\u2192`,
    });

    infoBox.replaceChildren(
      createEl('p', {}, createEl('strong', { text: 'STRING Protein ID:' }), ' ', createEl('code', { text: protein.stringId })),
      createEl('p', { style: { marginTop: '0.35rem' } }, createEl('strong', { text: 'Query Item:' }), ` ${protein.queryItem}`),
      createEl(
        'div',
        { style: { marginTop: '0.75rem' } },
        createEl('strong', { text: 'Functional Description & Molecular Role:' }),
        createEl('p', {
          style: { marginTop: '0.35rem', lineHeight: '1.6', color: 'var(--text-secondary)' },
          text: protein.annotation || 'No detailed functional annotation provided.',
        }),
      ),
      createEl(
        'div',
        { style: { marginTop: '1.25rem' } },
        createEl('strong', { text: 'External Bioinformatic Resources:' }),
        createEl(
          'div',
          { style: { display: 'flex', gap: '0.75rem', marginTop: '0.5rem', flexWrap: 'wrap' } },
          makeResourceLink(`https://string-db.org/network/${encStringId}`, 'STRING DB'),
          makeResourceLink(`https://www.uniprot.org/uniprotkb?query=${encPrefName}`, 'UniProt'),
          makeResourceLink(`https://alphafold.ebi.ac.uk/search/text/${encPrefName}`, 'AlphaFold DB'),
          makeResourceLink(`https://www.rcsb.org/search?request=${rcsbReq}`, 'RCSB PDB'),
        ),
      ),
    );
  }

  function showProteinModal(protein) {
    const taxonLabel = protein.taxonName || (protein.ncbiTaxonId ? `Taxon ${protein.ncbiTaxonId}` : '');
    modalTitle.textContent = taxonLabel ? `${protein.preferredName} (${taxonLabel})` : protein.preferredName;
    modal.classList.add('active');

    if (molLoadTimer !== null) clearTimeout(molLoadTimer);
    molLoadTimer = setTimeout(() => {
      molLoadTimer = null;
      loadProtein3D(protein);
    }, 20);

    renderEvidenceTab(protein);
    renderInfoTab(protein);
  }

  function hideProteinModal() {
    modal.classList.remove('active');
    if (molLoadTimer !== null) {
      clearTimeout(molLoadTimer);
      molLoadTimer = null;
    }
    stopMolAnimation();
  }

  closeModal.addEventListener('click', hideProteinModal);
  modal.addEventListener('click', (e) => {
    if (e.target === modal) hideProteinModal();
  });
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && modal.classList.contains('active')) hideProteinModal();
  });

  applyTheme(readSavedTheme(), { persist: false });
  resizeGraphView();
  filterEdges();
  fitGraphToView();
  renderEnrichmentTable();
  wakeGraph();
</script>
</body>
</html>
"""
