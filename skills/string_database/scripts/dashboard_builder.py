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
- Light / Dark Theme toggle with SVG icons.
- CSV export for filtered functional enrichment terms.

Every value rendered by the dashboard originates either from the STRING CLI output files supplied by the
caller or from a live lookup against UniProt / AlphaFold / RCSB. There is no built-in gene table and no
placeholder content.
"""

import contextlib
import csv
import heapq
import html
import io
import json
import logging
import math
import os
import stat
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Dict, Iterable, Iterator, List, Optional, Sequence, Set, TextIO, Tuple

LOGGER = logging.getLogger("dashboard_builder")

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_FIELDS = "accession,length,ft_domain,ft_region,ft_dna_bind,ft_zn_fing,xref_pdb"
ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"
RCSB_DOWNLOAD_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
USER_AGENT = "science-skills-string-dashboard/1.0"

_ALLOWED_HOST_SUFFIXES = ("uniprot.org", "ebi.ac.uk", "rcsb.org")

DEFAULT_TIMEOUT = 10.0
MAX_DOMAINS_PER_PROTEIN = 8
MAX_ENRICHMENT_TERMS = 150
_SOURCE_ALPHAFOLD = "alphafold"
_SOURCE_RCSB = "rcsb"
_PREFERRED_FEATURE_TYPES = frozenset({"Domain", "DNA binding", "Zinc finger"})
_PRIMARY_ALT_LOCS = (" ", "A")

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


def _validate_https_url(url: str) -> str:
    """Allow only HTTPS URLs targeting approved bioinformatic hosts (blocks file:// and SSRF)."""
    parsed = urllib.parse.urlsplit(url)
    host = (parsed.hostname or "").rstrip(".").lower()
    if parsed.scheme != "https" or not host or parsed.username or parsed.password:
        raise ValueError(f"Refusing non-HTTPS or malformed URL: {url}")
    if not any(host == suffix or host.endswith(f".{suffix}") for suffix in _ALLOWED_HOST_SUFFIXES):
        raise ValueError(f"Refusing URL outside approved bioinformatic hosts: {url}")
    return url


class _SafeRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Re-validate every HTTP redirect target against the HTTPS/host allowlist."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        resolved = urllib.parse.urljoin(req.full_url, newurl)
        try:
            _validate_https_url(resolved)
        except ValueError as exc:
            raise urllib.error.URLError(f"Refusing redirect: {exc}") from exc
        return super().redirect_request(req, fp, code, msg, headers, resolved)


def _build_https_opener() -> urllib.request.OpenerDirector:
    """Build an opener supporting only HTTPS (no file://, ftp://, or plaintext http://)."""
    opener = urllib.request.OpenerDirector()
    for handler in (
        urllib.request.HTTPSHandler(),
        urllib.request.HTTPDefaultErrorHandler(),
        _SafeRedirectHandler(),
        urllib.request.HTTPErrorProcessor(),
    ):
        opener.add_handler(handler)
    return opener


_HTTPS_OPENER = _build_https_opener()


def _http_get(url: str, timeout: float) -> Optional[bytes]:
    """Perform an HTTPS GET to an approved host, returning ``None`` on failure."""
    timeout = _validate_timeout(timeout)
    try:
        _validate_https_url(url)
    except ValueError as exc:
        LOGGER.warning("%s", exc)
        return None
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with _HTTPS_OPENER.open(request, timeout=timeout) as response:
            return response.read()
    except urllib.error.HTTPError as exc:
        LOGGER.debug("HTTP %s from %s", exc.code, url)
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        LOGGER.debug("Network failure for %s: %s", url, exc)
    return None


def _http_get_json(url: str, timeout: float) -> Optional[Any]:
    """GET a URL and decode the JSON body, returning ``None`` on any failure."""
    payload = _http_get(url, timeout)
    if payload is None:
        return None
    try:
        return json.loads(payload.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        LOGGER.debug("Malformed JSON from %s: %s", url, exc)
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

    preferred = [f for f in typed if f["type"] in _PREFERRED_FEATURE_TYPES]
    if not preferred:
        preferred = [
            f
            for f in typed
            if f["type"] == "Region" and not f["name"].startswith(_NOISY_REGION_PREFIXES)
        ]

    preferred.sort(key=lambda f: f["start"])
    return [
        {
            "name": feature["name"],
            "start": feature["start"],
            "end": feature["end"],
            "color": DOMAIN_PALETTE[index % len(DOMAIN_PALETTE)],
        }
        for index, feature in enumerate(preferred[:MAX_DOMAINS_PER_PROTEIN])
    ]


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

    url = (
        f"{UNIPROT_SEARCH_URL}?query={urllib.parse.quote(query)}"
        f"&fields={UNIPROT_FIELDS}&format=json&size=1"
    )
    payload = _http_get_json(url, timeout)
    results = payload.get("results") if isinstance(payload, dict) else None
    entry = _first_dict(results) if isinstance(results, list) else None
    if entry is None:
        LOGGER.info("No UniProt entry resolved for %s (%s)", preferred_name or "?", string_id or "no STRING id")
        return _empty_annotation()

    raw_xrefs = entry.get("uniProtKBCrossReferences")
    xrefs = raw_xrefs if isinstance(raw_xrefs, list) else []
    first_pdb = next(
        (
            xref["id"]
            for xref in xrefs
            if isinstance(xref, dict) and xref.get("database") == "PDB" and isinstance(xref.get("id"), str) and xref["id"]
        ),
        "",
    )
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
    except (TypeError, ValueError):
        return default
    return num if math.isfinite(num) else default


def _safe_int(value: Any, default: int = 0) -> int:
    """Convert ``value`` to an int, returning ``default`` if invalid."""
    if value is None or value == "" or isinstance(value, bool):
        return default
    try:
        return int(value)
    except (TypeError, ValueError):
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
    return (
        json.dumps(data, allow_nan=False, separators=(",", ":"))
        .replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _open_regular_text(filepath: Optional[str]) -> Optional[TextIO]:
    """Open ``filepath`` as UTF-8 (stripping any BOM) if it refers to a regular file."""
    if not filepath:
        return None
    try:
        handle = open(filepath, "r", encoding="utf-8-sig", newline="")
    except (FileNotFoundError, IsADirectoryError):
        return None
    except PermissionError:
        if os.path.isdir(filepath):
            return None
        raise
    if not stat.S_ISREG(os.fstat(handle.fileno()).st_mode):
        handle.close()
        return None
    return handle


def _parse_tsv_header(reader: Any) -> List[str]:
    """Advance ``reader`` past blank lines and leading ``#`` comments to return the header."""
    for row in reader:
        if row and not row[0].startswith("#"):
            return [col.strip() for col in row]
    return []


def _iter_tsv_dicts(reader: Any, header: Sequence[str]) -> Iterator[Dict[str, str]]:
    """Yield stripped column dicts from the remaining rows of a TSV reader."""
    header_len = len(header)
    for row in reader:
        if not row:
            continue
        yield {
            (header[i] if i < header_len else f"col_{i}"): col.strip()
            for i, col in enumerate(row)
        }


@contextlib.contextmanager
def _open_records(filepath: Optional[str]) -> Iterator[Iterator[Dict[str, Any]]]:
    """Stream row dicts from a STRING TSV or JSON file, opening it at most once."""
    handle = _open_regular_text(filepath)
    if handle is None:
        yield iter(())
        return
    with handle:
        first_char = ""
        while True:
            ch = handle.read(1)
            if not ch or not ch.isspace():
                first_char = ch
                break
        if not first_char:
            yield iter(())
            return
        handle.seek(0)
        if first_char in ("[", "{"):
            data = json.load(handle)
            if isinstance(data, list):
                if any(not isinstance(row, dict) for row in data):
                    raise ValueError(f"Expected list of JSON objects in {filepath}")
                yield iter(data)
            else:
                yield iter((data,))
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


def _parse_pdb_ca_lines(lines: Iterable[str]) -> List[List[Any]]:
    """Extract centered Alpha-Carbon records from an iterable of PDB lines."""
    ca_residues: List[List[Any]] = []
    target_chain: Optional[str] = None
    for line in lines:
        if line.startswith("ENDMDL") and ca_residues:
            break
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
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
            res_num = int(line[22:26].strip())
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
            b = float(line[60:66].strip()) if len(line) >= 66 else 0.0
        except ValueError:
            continue
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z) and math.isfinite(b)):
            continue
        ca_residues.append([round(x, 2), round(y, 2), round(z, 2), round(b, 1), res_name, res_num])

    if not ca_residues:
        return []
    count = len(ca_residues)
    avg_x = sum(r[0] for r in ca_residues) / count
    avg_y = sum(r[1] for r in ca_residues) / count
    avg_z = sum(r[2] for r in ca_residues) / count
    for r in ca_residues:
        r[0] = round(r[0] - avg_x, 2)
        r[1] = round(r[1] - avg_y, 2)
        r[2] = round(r[2] - avg_z, 2)
    return ca_residues


def parse_pdb_ca_atoms(pdb_text: str) -> List[List[Any]]:
    """Extract centered Alpha-Carbon records ``[x, y, z, bfactor, res_name, res_num]``.

    Keeps the first ``MODEL``, primary alternate conformation (``' '`` or ``'A'``),
    and first protein chain so homomultimers/NMR ensembles do not draw spurious
    cross-chain bonds.
    """
    return _parse_pdb_ca_lines(io.StringIO(pdb_text))


def _fetch_pdb_ca_atoms(url: str, timeout: float) -> List[List[Any]]:
    """Download a PDB file from an approved host and return centered C-alpha records."""
    payload = _http_get(url, timeout)
    if payload is None:
        return []
    return _parse_pdb_ca_lines(io.StringIO(payload.decode("utf-8", errors="replace")))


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
    taxa = []
    seen = set()
    for p in proteins:
        name = p["taxonName"].strip()
        tid = p["ncbiTaxonId"].strip()
        if not name and not tid:
            continue
        key = (name, tid)
        if key not in seen:
            seen.add(key)
            taxa.append(key)
    if not taxa:
        return "Species unspecified"
    if len(taxa) > 1:
        return f"{len(taxa)} organisms"
    name, tid = taxa[0]
    if name and tid:
        return f"{name} (NCBI: {tid})"
    return name or f"NCBI Taxon: {tid}"


def _format_ppi_significance(ppi_pval: Any) -> Tuple[str, str]:
    """Return ``(color, subtext)`` derived from the actual PPI enrichment p-value."""
    val = _safe_finite_float(ppi_pval, default=math.nan)
    if math.isnan(val):
        return "var(--text-muted)", "PPI enrichment not provided"
    if val <= 0.05:
        return "#10b981", "Significant network connectivity (p \u2264 0.05)"
    return "var(--text-secondary)", "Not statistically significant (p > 0.05)"


def _format_enrichment_subtext(max_fdr: Optional[float]) -> str:
    """Return an accurate FDR summary for the loaded enrichment terms."""
    if max_fdr is None:
        return "No enrichment terms loaded"
    if max_fdr < 0.001:
        return f"Max FDR: {max_fdr:.2e}"
    return f"Max FDR: {max_fdr:.4f}"


def _build_protein_record(
    query_item: str,
    preferred_name: str,
    string_id: str,
    annotation: str,
    taxon_id: str,
    taxon_name: str,
    info: Dict[str, Any],
    structure_source: str,
) -> Dict[str, Any]:
    """Assemble one serialized protein entry for the dashboard payload."""
    return {
        "queryItem": query_item,
        "preferredName": preferred_name,
        "stringId": string_id,
        "annotation": annotation,
        "ncbiTaxonId": taxon_id,
        "taxonName": taxon_name,
        "uniprotId": info["uniprot"],
        "pdbId": info["pdb"],
        "domains": info["domains"],
        "domainList": info["domain_list"],
        "seqLength": info["length"],
        "structureSource": structure_source,
    }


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

    annotation_cache: Dict[str, Tuple[Dict[str, Any], List[List[Any]], str]] = {}
    structure_cache: Dict[Tuple[str, str], Tuple[List[List[Any]], str]] = {}
    structures: Dict[str, List[List[Any]]] = {}
    structure_sources: Dict[str, str] = {}

    def resolve_and_record(preferred_name: str, string_id: str, taxon_id: str) -> Tuple[Dict[str, Any], str]:
        """Resolve (and cache) live annotation and structure coordinates for one protein."""
        if not fetch_structures:
            return _empty_annotation(), ""
        cache_key = string_id or preferred_name
        cached = annotation_cache.get(cache_key)
        if cached is None:
            info = resolve_protein_annotation(
                preferred_name=preferred_name,
                string_id=string_id,
                taxon_id=taxon_id,
                timeout=structure_timeout,
            )
            struct_key = (info["uniprot"], info["pdb"])
            if any(struct_key):
                if struct_key not in structure_cache:
                    structure_cache[struct_key] = fetch_structure_coords(
                        struct_key[0], struct_key[1], timeout=structure_timeout
                    )
                coords, source = structure_cache[struct_key]
            else:
                coords, source = [], ""
            cached = (info, coords, source)
            annotation_cache[cache_key] = cached

        info, coords, source = cached
        if coords:
            structures[preferred_name] = coords
            structure_sources[preferred_name] = source
            return info, source
        return info, ""

    proteins: List[Dict[str, Any]] = []
    with _open_records(map_file) as mapped_rows:
        for row in mapped_rows:
            query_item = str(row.get("queryItem") or "")
            pname = str(row.get("preferredName") or query_item)
            string_id = str(row.get("stringId") or "")
            raw_taxon = row.get("ncbiTaxonId")
            taxon = str(raw_taxon) if raw_taxon is not None else ""
            info, source = resolve_and_record(pname, string_id, taxon)
            proteins.append(
                _build_protein_record(
                    query_item=query_item or pname,
                    preferred_name=pname,
                    string_id=string_id,
                    annotation=str(row.get("annotation") or ""),
                    taxon_id=taxon,
                    taxon_name=str(row.get("taxonName") or ""),
                    info=info,
                    structure_source=source,
                )
            )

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

    # Derive nodes from the network when no mapping file was supplied.
    if not proteins and edges:
        seen_nodes: Set[str] = set()
        for edge in edges:
            for node_name in (edge["source"], edge["target"]):
                if not node_name or node_name in seen_nodes:
                    continue
                seen_nodes.add(node_name)
                info, source = resolve_and_record(node_name, "", "")
                proteins.append(
                    _build_protein_record(
                        query_item=node_name,
                        preferred_name=node_name,
                        string_id=node_name,
                        annotation="Derived from interaction network edges",
                        taxon_id="",
                        taxon_name="",
                        info=info,
                        structure_source=source,
                    )
                )

    ppi_data = parse_ppi_stats(ppi_file) if ppi_file else {}
    nodes_count = _sanitize_metric(ppi_data.get("number_of_nodes"), len(proteins))
    edges_count = _sanitize_metric(ppi_data.get("number_of_edges"), "N/A")
    exp_edges = _sanitize_metric(ppi_data.get("expected_number_of_edges"), "N/A")
    avg_degree = _sanitize_metric(ppi_data.get("average_node_degree"), "N/A")
    ppi_pval = _sanitize_metric(ppi_data.get("p_value"), "N/A")

    enrichment_count = 0
    max_fdr: Optional[float] = None
    categories_set: Set[str] = set()

    def _iter_enrichment(rows: Iterable[Dict[str, Any]]) -> Iterator[Dict[str, Any]]:
        nonlocal enrichment_count, max_fdr
        for row in rows:
            cat = str(row.get("category") or "General")
            categories_set.add(cat)
            fdr_num = _safe_finite_float(row.get("fdr"), 1.0)
            enrichment_count += 1
            if max_fdr is None or fdr_num > max_fdr:
                max_fdr = fdr_num
            # Prefer preferredNames so cross-highlighting matches node preferredName even
            # when enrichment was queried with STRING or UniProt IDs.
            raw_genes = row.get("preferredNames") or row.get("inputGenes") or ""
            genes_str = ",".join(str(g) for g in raw_genes) if isinstance(raw_genes, list) else str(raw_genes)
            yield {
                "category": cat,
                "term": str(row.get("term") or ""),
                "description": str(row.get("description") or ""),
                "fdr": fdr_num,
                "p_value": _safe_finite_float(row.get("p_value"), 1.0),
                "geneCount": _safe_int(row.get("number_of_genes"), 0),
                "inputGenes": genes_str,
            }

    with _open_records(enrichment_file) as enrich_rows:
        top_enrichment = heapq.nsmallest(
            MAX_ENRICHMENT_TERMS, _iter_enrichment(enrich_rows), key=lambda item: item["fdr"]
        )

    species_label = _format_species_label(proteins)
    ppi_pval_color, ppi_subtext = _format_ppi_significance(ppi_pval)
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
        "categories": sorted(categories_set),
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
    data_json = _serialize_js_json(app_data)


    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{html.escape(title)}</title>
<style>
  :root {{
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
  }}

  [data-theme="dark"] {{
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
  }}

  * {{
    box-sizing: border-box;
    margin: 0;
    padding: 0;
  }}

  body {{
    font-family: system-ui, sans-serif;
    background-color: var(--bg-secondary);
    color: var(--text-primary);
    line-height: 1.5;
    padding: 1.25rem;
    transition: background-color 0.2s ease, color 0.2s ease;
  }}

  .dashboard-container {{
    max-width: 1440px;
    margin: 0 auto;
    display: flex;
    flex-direction: column;
    gap: 1.25rem;
  }}

  /* Header */
  .dashboard-header {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    background-color: var(--bg-card);
    padding: 1.25rem 1.5rem;
    border-radius: 0.75rem;
    border: 1px solid var(--border-color);
    box-shadow: var(--card-shadow);
  }}

  .header-titles h1 {{
    font-size: 1.35rem;
    font-weight: 700;
    color: var(--text-primary);
  }}

  .header-titles p {{
    font-size: 0.85rem;
    color: var(--text-secondary);
    margin-top: 0.2rem;
  }}

  .header-controls {{
    display: flex;
    align-items: center;
    gap: 0.75rem;
  }}

  .theme-toggle-btn {{
    background: transparent;
    border: 1px solid var(--border-color);
    border-radius: 0.5rem;
    padding: 0.5rem;
    cursor: pointer;
    display: flex;
    align-items: center;
    justify-content: center;
    color: var(--text-primary);
    transition: background-color 0.15s ease;
    width: 2.4rem;
    height: 2.4rem;
  }}

  .theme-toggle-btn:hover {{
    background-color: var(--bg-secondary);
  }}

  .theme-toggle-btn svg {{
    width: 1.2rem;
    height: 1.2rem;
    fill: currentColor;
  }}

  /* Metrics Grid */
  .metrics-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    gap: 1rem;
  }}

  .metric-card {{
    background-color: var(--bg-card);
    padding: 1rem 1.25rem;
    border-radius: 0.75rem;
    border: 1px solid var(--border-color);
    box-shadow: var(--card-shadow);
  }}

  .metric-label {{
    font-size: 0.75rem;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--text-muted);
  }}

  .metric-value {{
    font-size: 1.5rem;
    font-weight: 700;
    color: var(--text-primary);
    margin-top: 0.25rem;
  }}

  .metric-subtext {{
    font-size: 0.75rem;
    color: var(--text-secondary);
    margin-top: 0.2rem;
  }}

  /* Content Layout */
  .content-layout {{
    display: grid;
    grid-template-columns: 1fr;
    gap: 1.25rem;
  }}

  @media (min-width: 1024px) {{
    .content-layout {{
      grid-template-columns: 1.1fr 0.9fr;
    }}
  }}

  .card {{
    background-color: var(--bg-card);
    border-radius: 0.75rem;
    border: 1px solid var(--border-color);
    box-shadow: var(--card-shadow);
    padding: 1.25rem;
    display: flex;
    flex-direction: column;
    gap: 1rem;
  }}

  .card-header {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 1px solid var(--border-color);
    padding-bottom: 0.75rem;
  }}

  .card-header h2 {{
    font-size: 1.1rem;
    font-weight: 600;
  }}

  .toolbar-group {{
    display: flex;
    align-items: center;
    gap: 0.5rem;
    flex-wrap: wrap;
  }}

  .select-sm, .btn-sm {{
    padding: 0.35rem 0.6rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    background-color: var(--bg-primary);
    color: var(--text-primary);
    font-size: 0.8rem;
    cursor: pointer;
  }}

  .btn-sm.active {{
    background-color: var(--accent-blue);
    color: #ffffff;
    border-color: var(--accent-blue);
  }}

  /* Interactive Network Graph */
  .graph-wrapper {{
    position: relative;
    width: 100%;
    height: 480px;
    background-color: var(--graph-bg);
    border-radius: 0.5rem;
    border: 1px solid var(--border-color);
    overflow: hidden;
  }}

  canvas#networkCanvas {{
    width: 100%;
    height: 100%;
    display: block;
    cursor: grab;
  }}

  canvas#networkCanvas:active {{
    cursor: grabbing;
  }}

  .graph-controls {{
    position: absolute;
    bottom: 0.75rem;
    left: 0.75rem;
    right: 0.75rem;
    display: flex;
    justify-content: space-between;
    align-items: center;
    background: rgba(255, 255, 255, 0.9);
    backdrop-filter: blur(6px);
    padding: 0.5rem 0.75rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    font-size: 0.8rem;
    flex-wrap: wrap;
    gap: 0.5rem;
  }}

  [data-theme="dark"] .graph-controls {{
    background: rgba(31, 41, 55, 0.9);
  }}

  .score-slider-group {{
    display: flex;
    align-items: center;
    gap: 0.5rem;
  }}

  .score-slider-group input {{
    width: 90px;
  }}

  /* Protein Chips */
  .protein-chips {{
    display: flex;
    flex-wrap: wrap;
    gap: 0.4rem;
    max-height: 120px;
    overflow-y: auto;
    padding-right: 0.25rem;
  }}

  .protein-chip {{
    background-color: var(--badge-bg);
    color: var(--badge-text);
    border: 1px solid var(--border-color);
    padding: 0.25rem 0.55rem;
    border-radius: 0.375rem;
    font-size: 0.8rem;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.15s ease;
  }}

  .protein-chip:hover {{
    filter: brightness(0.92);
    transform: translateY(-1px);
  }}

  .protein-chip.active-focus {{
    background-color: #f59e0b;
    color: #ffffff;
    border-color: #d97706;
  }}

  /* Table & Chart Controls */
  .table-controls {{
    display: flex;
    flex-wrap: wrap;
    gap: 0.5rem;
    justify-content: space-between;
    align-items: center;
  }}

  .search-input, .category-select {{
    padding: 0.4rem 0.7rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    background-color: var(--bg-primary);
    color: var(--text-primary);
    font-size: 0.85rem;
  }}

  .search-input {{
    flex: 1;
    min-width: 140px;
  }}

  .btn-export {{
    padding: 0.4rem 0.7rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    background-color: var(--bg-secondary);
    color: var(--text-primary);
    font-size: 0.85rem;
    cursor: pointer;
    font-weight: 600;
  }}

  .btn-export:hover {{
    background-color: var(--table-header);
  }}

  .table-wrapper {{
    overflow-x: auto;
    max-height: 480px;
    border: 1px solid var(--border-color);
    border-radius: 0.5rem;
  }}

  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 0.85rem;
    text-align: left;
  }}

  th {{
    background-color: var(--table-header);
    padding: 0.6rem 0.75rem;
    font-weight: 600;
    color: var(--text-secondary);
    position: sticky;
    top: 0;
    z-index: 2;
    border-bottom: 1px solid var(--border-color);
  }}

  td {{
    padding: 0.6rem 0.75rem;
    border-bottom: 1px solid var(--border-color);
  }}

  tr.highlighted-pathway td {{
    background-color: rgba(245, 158, 11, 0.15) !important;
  }}

  tr:hover td {{
    background-color: var(--table-hover);
    cursor: pointer;
  }}

  .category-pill {{
    display: inline-block;
    padding: 0.15rem 0.45rem;
    border-radius: 0.25rem;
    font-size: 0.75rem;
    font-weight: 600;
    background-color: var(--badge-bg);
    color: var(--badge-text);
  }}

  .fdr-bar-container {{
    display: flex;
    align-items: center;
    gap: 0.5rem;
  }}

  .fdr-bar {{
    height: 0.5rem;
    border-radius: 0.25rem;
    background-color: var(--bar-fill);
    min-width: 4px;
  }}

  /* Dot / Bubble Plot Container */
  .bubble-plot-wrapper {{
    position: relative;
    width: 100%;
    height: 480px;
    background-color: var(--graph-bg);
    border-radius: 0.5rem;
    border: 1px solid var(--border-color);
    overflow: hidden;
    display: none;
  }}

  canvas#bubbleCanvas {{
    width: 100%;
    height: 100%;
    display: block;
  }}

  /* Modal Dialog */
  .modal-overlay {{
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
  }}

  .modal-overlay.active {{
    display: flex;
  }}

  .modal-content {{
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
  }}

  .modal-header {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 1px solid var(--border-color);
    padding-bottom: 0.75rem;
  }}

  .modal-tabs {{
    display: flex;
    gap: 0.5rem;
    border-bottom: 1px solid var(--border-color);
    padding-bottom: 0.5rem;
    flex-wrap: wrap;
  }}

  .modal-tab-btn {{
    padding: 0.4rem 0.8rem;
    border-radius: 0.375rem;
    border: 1px solid transparent;
    background: transparent;
    color: var(--text-secondary);
    font-size: 0.85rem;
    font-weight: 600;
    cursor: pointer;
  }}

  .modal-tab-btn.active {{
    background-color: var(--badge-bg);
    color: var(--badge-text);
    border-color: var(--border-color);
  }}

  .tab-pane {{
    display: none;
  }}

  .tab-pane.active {{
    display: block;
  }}

  /* Native 3D Mol Canvas Viewer */
  .viewer-3d-box {{
    position: relative;
    width: 100%;
    height: 400px;
    background-color: var(--canvas-3d-bg);
    border-radius: 0.5rem;
    border: 1px solid var(--border-color);
    overflow: hidden;
  }}

  canvas#mol3dCanvas {{
    width: 100%;
    height: 100%;
    display: block;
    cursor: grab;
  }}

  canvas#mol3dCanvas:active {{
    cursor: grabbing;
  }}

  .viewer-toolbar {{
    display: flex;
    align-items: center;
    gap: 0.5rem;
    flex-wrap: wrap;
    margin-bottom: 0.75rem;
  }}

  .plddt-legend {{
    display: flex;
    align-items: center;
    gap: 0.75rem;
    font-size: 0.75rem;
    margin-top: 0.5rem;
    color: var(--text-secondary);
    flex-wrap: wrap;
  }}

  .plddt-item {{
    display: flex;
    align-items: center;
    gap: 0.3rem;
  }}

  .plddt-color-box {{
    width: 12px;
    height: 12px;
    border-radius: 2px;
  }}

  /* Interactive Domain Architecture Track */
  .domain-track-box {{
    background-color: var(--bg-secondary);
    border: 1px solid var(--border-color);
    border-radius: 0.5rem;
    padding: 0.85rem 1rem;
    margin-top: 0.75rem;
    display: flex;
    flex-direction: column;
    gap: 0.6rem;
  }}

  .domain-track-bar {{
    position: relative;
    width: 100%;
    height: 28px;
    background: #e2e8f0;
    border-radius: 6px;
    overflow: hidden;
    border: 1px solid var(--border-color);
  }}

  [data-theme="dark"] .domain-track-bar {{
    background: #1e293b;
  }}

  .domain-segment {{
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
  }}

  .domain-segment:hover {{
    filter: brightness(1.15);
    z-index: 5;
    box-shadow: 0 0 8px rgba(255,255,255,0.6);
  }}

  .domain-segment.active-highlight {{
    box-shadow: 0 0 10px #f59e0b;
    border: 2px solid #ffffff;
  }}

  .close-btn {{
    background: transparent;
    border: none;
    font-size: 1.5rem;
    cursor: pointer;
    color: var(--text-muted);
  }}
</style>
</head>
<body>

<div class="dashboard-container">
  
  <!-- Header -->
  <header class="dashboard-header">
    <div class="header-titles">
      <h1>{html.escape(title)}</h1>
      <p>STRING Database API v12.0 Interactive Analysis & 3D Macromolecular Suite</p>
    </div>
    <div class="header-controls">
      <button class="theme-toggle-btn" id="themeToggle" title="Toggle Light/Dark Theme" aria-label="Toggle Theme">
        <!-- Sun Icon -->
        <svg id="themeIconSun" viewBox="0 0 20 20" style="display:none;"><path fill-rule="evenodd" d="M10 2a1 1 0 011 1v1a1 1 0 11-2 0V3a1 1 0 011-1zm4 8a4 4 0 11-8 0 4 4 0 018 0zm-.464 4.95l.707.707a1 1 0 001.414-1.414l-.707-.707a1 1 0 00-1.414 1.414zm2.12-10.607a1 1 0 010 1.414l-.706.707a1 1 0 11-1.414-1.414l.707-.707a1 1 0 011.414 0zM17 11a1 1 0 100-2h-1a1 1 0 100 2h1zm-7 4a1 1 0 011 1v1a1 1 0 11-2 0v-1a1 1 0 011-1zM5.05 6.464A1 1 0 106.465 5.05l-.708-.707a1 1 0 00-1.414 1.414l.707.707zm1.414 8.486l-.707.707a1 1 0 01-1.414-1.414l.707-.707a1 1 0 011.414 1.414zM4 11a1 1 0 100-2H3a1 1 0 000 2h1z" clip-rule="evenodd"/></svg>
        <!-- Moon Icon -->
        <svg id="themeIconMoon" viewBox="0 0 20 20"><path d="M17.293 13.293A8 8 0 016.707 2.707a8.001 8.001 0 1010.586 10.586z"/></svg>
      </button>
    </div>
  </header>

  <!-- Metrics Grid -->
  <section class="metrics-grid">
    <div class="metric-card">
      <div class="metric-label">Mapped Proteins</div>
      <div class="metric-value" id="valNodes">{html.escape(str(nodes_count))}</div>
      <div class="metric-subtext">{html.escape(species_label)}</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Total Interactions</div>
      <div class="metric-value" id="valEdges">{html.escape(str(edges_count))}</div>
      <div class="metric-subtext">Expected: {html.escape(str(exp_edges))}</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Average Node Degree</div>
      <div class="metric-value" id="valDegree">{html.escape(str(avg_degree))}</div>
      <div class="metric-subtext">Interactions per protein</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">PPI Enrichment p-value</div>
      <div class="metric-value" id="valPval" style="color: {ppi_pval_color};">{html.escape(str(ppi_pval))}</div>
      <div class="metric-subtext">{html.escape(ppi_subtext)}</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Enriched Pathways</div>
      <div class="metric-value" id="valPathways">{enrichment_count}</div>
      <div class="metric-subtext">{html.escape(enrichment_subtext)}</div>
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
          <div id="activeCountsDisplay" style="color:var(--text-secondary);">Showing {html.escape(str(edges_count))} edges</div>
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
<div class="modal-overlay" id="proteinModal">
  <div class="modal-content">
    <div class="modal-header">
      <h3 id="modalTitle" style="font-size: 1.25rem;">Protein Macromolecular Details</h3>
      <button class="close-btn" id="closeModal">&times;</button>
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

    <!-- Tab 2: STRING Multi-Channel Evidence & Partners -->
    <div class="tab-pane" id="tabEvidence">
      <div style="display:grid;grid-template-columns:1fr;gap:1.25rem;">
        <div id="evidenceContent" style="display:flex;flex-direction:column;gap:0.75rem;"></div>
      </div>
    </div>

    <!-- Tab 3: Biological Annotation -->
    <div class="tab-pane" id="tabInfo">
      <div id="infoContent" style="line-height:1.6;font-size:0.9rem;"></div>
    </div>

  </div>
</div>

<script>
  // Complete Dataset from Python Builder
  const appData = {data_json};

  // Theme Management
  const themeToggle = document.getElementById('themeToggle');
  const themeIconSun = document.getElementById('themeIconSun');
  const themeIconMoon = document.getElementById('themeIconMoon');

  function isDarkTheme() {{
    return document.documentElement.getAttribute('data-theme') === 'dark';
  }}

  function negLog10Fdr(fdr) {{
    return -Math.log10(Math.max(fdr, 1e-30));
  }}

  function parseGeneList(raw) {{
    return raw ? raw.split(',').map(s => s.trim().toUpperCase()) : [];
  }}

  function setTheme(isDark) {{
    if (isDark) {{
      document.documentElement.setAttribute('data-theme', 'dark');
      themeIconSun.style.display = 'block';
      themeIconMoon.style.display = 'none';
    }} else {{
      document.documentElement.removeAttribute('data-theme');
      themeIconSun.style.display = 'none';
      themeIconMoon.style.display = 'block';
    }}
  }}

  themeToggle.addEventListener('click', () => {{
    setTheme(!isDarkTheme());
  }});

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
  const btnExportCSV = document.getElementById('btnExportCSV');

  // Populate categories
  appData.categories.forEach(cat => {{
    const opt = document.createElement('option');
    opt.value = cat;
    opt.textContent = cat;
    enrichCategory.appendChild(opt);
  }});

  let filteredEnrichment = [...appData.enrichment];
  let hoveredPathwayGenes = new Set();
  let selectedProteinNode = null;

  function renderEnrichmentTable() {{
    const query = enrichSearch.value.trim().toLowerCase();
    const selCat = enrichCategory.value;

    filteredEnrichment = appData.enrichment.filter(row => {{
      const matchQuery = !query || 
        row.description.toLowerCase().includes(query) || 
        row.term.toLowerCase().includes(query) ||
        (row.inputGenes && row.inputGenes.toLowerCase().includes(query));
      const matchCat = (selCat === 'ALL' || row.category === selCat);
      const matchSelectedProtein = !selectedProteinNode ||
        parseGeneList(row.inputGenes).includes(selectedProteinNode.toUpperCase());
      return matchQuery && matchCat && matchSelectedProtein;
    }});

    enrichTableBody.innerHTML = '';
    if (filteredEnrichment.length === 0) {{
      enrichTableBody.innerHTML = `<tr><td colspan="4" style="text-align:center;color:var(--text-muted);padding:2rem;">No matching functional enrichment pathways found.</td></tr>`;
      return;
    }}

    filteredEnrichment.slice(0, 100).forEach(row => {{
      const tr = document.createElement('tr');
      const barWidth = Math.min(100, Math.max(8, negLog10Fdr(row.fdr) * 7));

      tr.innerHTML = `
        <td><span class="category-pill">${{escapeHtml(row.category)}}</span></td>
        <td>
          <strong>${{escapeHtml(row.description || row.term)}}</strong>
          <div style="font-size:0.75rem;color:var(--text-muted);">${{escapeHtml(row.term)}}</div>
        </td>
        <td><strong>${{row.geneCount}}</strong></td>
        <td>
          <div class="fdr-bar-container">
            <div class="fdr-bar" style="width: ${{barWidth}}px;"></div>
            <span style="font-size:0.75rem;font-family:monospace;">${{row.fdr < 0.0001 ? row.fdr.toExponential(2) : row.fdr.toFixed(4)}}</span>
          </div>
        </td>
      `;

      // Cross-highlighting on hover
      tr.addEventListener('mouseenter', () => {{
        hoveredPathwayGenes = new Set(parseGeneList(row.inputGenes));
        tr.classList.add('highlighted-pathway');
      }});

      tr.addEventListener('mouseleave', () => {{
        hoveredPathwayGenes.clear();
        tr.classList.remove('highlighted-pathway');
      }});

      enrichTableBody.appendChild(tr);
    }});

    if (enrichPlotWrapper.style.display === 'block') {{
      renderBubblePlot();
    }}
  }}

  enrichSearch.addEventListener('input', renderEnrichmentTable);
  enrichCategory.addEventListener('change', renderEnrichmentTable);

  function setEnrichmentView(showPlot) {{
    btnViewTable.classList.toggle('active', !showPlot);
    btnViewPlot.classList.toggle('active', showPlot);
    enrichTableWrapper.style.display = showPlot ? 'none' : 'block';
    enrichPlotWrapper.style.display = showPlot ? 'block' : 'none';
    if (showPlot) renderBubblePlot();
  }}

  btnViewTable.addEventListener('click', () => setEnrichmentView(false));
  btnViewPlot.addEventListener('click', () => setEnrichmentView(true));

  function renderBubblePlot() {{
    const ctx = bubbleCanvas.getContext('2d');
    const dpr = window.devicePixelRatio || 1;
    const rect = enrichPlotWrapper.getBoundingClientRect();
    bubbleCanvas.width = rect.width * dpr;
    bubbleCanvas.height = rect.height * dpr;
    ctx.scale(dpr, dpr);

    const width = rect.width;
    const height = rect.height;
    ctx.clearRect(0, 0, width, height);

    const isDark = isDarkTheme();
    const textColor = isDark ? '#d1d5db' : '#475569';
    const gridColor = isDark ? '#374151' : '#e2e8f0';

    const items = filteredEnrichment.slice(0, 15);
    if (items.length === 0) return;

    const maxNegLog = Math.max(...items.map(d => negLog10Fdr(d.fdr)), 4);
    const maxGenes = Math.max(...items.map(d => d.geneCount), 1);

    const padLeft = 180;
    const padRight = 40;
    const padTop = 30;
    const padBottom = 50;

    const chartW = width - padLeft - padRight;
    const chartH = height - padTop - padBottom;
    const rowStep = chartH / items.length;

    // Grid Lines & Axis Labels
    ctx.strokeStyle = gridColor;
    ctx.lineWidth = 1;
    for (let i = 0; i <= 4; i++) {{
      const x = padLeft + (chartW / 4) * i;
      ctx.beginPath();
      ctx.moveTo(x, padTop);
      ctx.lineTo(x, height - padBottom);
      ctx.stroke();

      const val = ((maxNegLog / 4) * i).toFixed(1);
      ctx.fillStyle = textColor;
      ctx.font = '10px system-ui, sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText(val, x, height - padBottom + 15);
    }}

    ctx.fillText('-log10(FDR Significance)', padLeft + chartW / 2, height - 12);

    // Draw Pathway Bubbles
    items.forEach((item, idx) => {{
      const y = padTop + rowStep * idx + rowStep / 2;
      const negLog = negLog10Fdr(item.fdr);
      const x = padLeft + (negLog / maxNegLog) * chartW;
      const radius = Math.min(16, Math.max(5, (item.geneCount / maxGenes) * 16));

      // Pathway Label
      ctx.fillStyle = textColor;
      ctx.font = '11px system-ui, sans-serif';
      ctx.textAlign = 'right';
      const label = item.description.length > 24 ? item.description.substring(0, 24) + '...' : item.description;
      ctx.fillText(label, padLeft - 12, y + 4);

      // Bubble
      ctx.beginPath();
      ctx.arc(x, y, radius, 0, Math.PI * 2);
      ctx.fillStyle = isDark ? 'rgba(96, 165, 250, 0.75)' : 'rgba(37, 99, 235, 0.75)';
      ctx.fill();
      ctx.strokeStyle = isDark ? '#93c5fd' : '#1d4ed8';
      ctx.lineWidth = 1.5;
      ctx.stroke();
    }});
  }}

  btnExportCSV.addEventListener('click', () => {{
    const csvCell = (val) => `"${{String(val ?? '').replace(/"/g, '""')}}"`;
    const lines = ["Category,Term,Description,FDR,p_value,GeneCount,InputGenes"];
    filteredEnrichment.forEach(r => {{
      lines.push([
        csvCell(r.category),
        csvCell(r.term),
        csvCell(r.description),
        r.fdr,
        r.p_value,
        r.geneCount,
        csvCell(r.inputGenes),
      ].join(','));
    }});
    const blob = new Blob([lines.join('\\n') + '\\n'], {{ type: 'text/csv;charset=utf-8' }});
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = 'functional_enrichment.csv';
    a.click();
    URL.revokeObjectURL(url);
  }});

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

  // Setup Nodes and Degrees with initial circular spread
  const nodeMap = new Map();
  const numNodes = appData.proteins.length;
  appData.proteins.forEach((p, idx) => {{
    const theta = (idx / (numNodes || 1)) * 2 * Math.PI;
    const initialRadius = 155 + (idx % 2 === 0 ? 35 : -25);
    nodeMap.set(p.preferredName, {{
      id: p.preferredName,
      data: p,
      x: Math.cos(theta) * initialRadius,
      y: Math.sin(theta) * initialRadius,
      vx: 0,
      vy: 0,
      radius: 17,
      degree: 0,
    }});
  }});

  // Quick Chips
  appData.proteins.forEach(p => {{
    const chip = document.createElement('button');
    chip.className = 'protein-chip';
    chip.textContent = p.preferredName;
    chip.dataset.protein = p.preferredName;
    chip.addEventListener('click', () => {{
      selectProtein(p.preferredName);
      showProteinModal(p);
    }});
    proteinChips.appendChild(chip);
  }});

  let egoNeighbors = new Set();

  function updateEgoNeighbors() {{
    egoNeighbors = new Set();
    if (!selectedProteinNode || !egoFocusMode) return;
    egoNeighbors.add(selectedProteinNode);
    links.forEach(l => {{
      if (l.source.id === selectedProteinNode) egoNeighbors.add(l.target.id);
      if (l.target.id === selectedProteinNode) egoNeighbors.add(l.source.id);
    }});
  }}

  function selectProtein(pname) {{
    selectedProteinNode = (selectedProteinNode === pname) ? null : pname;
    updateEgoNeighbors();
    document.querySelectorAll('.protein-chip').forEach(c => {{
      c.classList.toggle('active-focus', c.dataset.protein === selectedProteinNode);
    }});
    renderEnrichmentTable();
  }}

  let nodes = Array.from(nodeMap.values());
  let links = [];

  function filterEdges() {{
    minConfidenceScore = parseFloat(scoreSlider.value);
    scoreDisplay.textContent = minConfidenceScore.toFixed(2);

    links = [];
    nodes.forEach(n => n.degree = 0);

    appData.edges.forEach(e => {{
      if (e.score >= minConfidenceScore) {{
        const src = nodeMap.get(e.source);
        const tgt = nodeMap.get(e.target);
        if (src && tgt) {{
          links.push({{ ...e, source: src, target: tgt }});
          src.degree++;
          tgt.degree++;
        }}
      }}
    }});

    nodes.forEach(n => {{
      n.radius = Math.max(14, Math.min(24, 14 + Math.sqrt(n.degree) * 1.8));
    }});

    updateEgoNeighbors();
    activeCountsDisplay.textContent = `Showing ${{links.length}} of ${{appData.edges.length}} edges`;
  }}

  scoreSlider.addEventListener('input', filterEdges);

  function placeRing(ringNodes, radius) {{
    const count = ringNodes.length;
    if (count === 0) return;
    ringNodes.forEach((node, i) => {{
      const theta = (i / count) * 2 * Math.PI;
      node.targetX = radius * Math.cos(theta);
      node.targetY = radius * Math.sin(theta);
    }});
  }}

  function applyLayout(mode) {{
    currentLayout = mode;
    if (mode === 'circular') {{
      placeRing(nodes, 210);
    }} else if (mode === 'concentric') {{
      const sorted = [...nodes].sort((a, b) => b.degree - a.degree);
      const splitIdx = Math.ceil(nodes.length * 0.35);
      placeRing(sorted.slice(0, splitIdx), 105);
      placeRing(sorted.slice(splitIdx), 225);
    }}
  }}

  layoutSelect.addEventListener('change', (e) => applyLayout(e.target.value));

  btnToggleEgo.addEventListener('click', () => {{
    egoFocusMode = !egoFocusMode;
    updateEgoNeighbors();
    btnToggleEgo.classList.toggle('active', egoFocusMode);
  }});

  // Pan & Zoom
  let transform = {{ x: 0, y: 0, scale: 1 }};
  let isPanning = false;
  let startPan = {{ x: 0, y: 0 }};
  let draggedNode = null;

  function resizeGraphView() {{
    const rect = canvas.parentElement.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    canvas.width = rect.width * dpr;
    canvas.height = rect.height * dpr;
    transform.x = rect.width / 2;
    transform.y = rect.height / 2;
  }}

  // Auto-fit all nodes within the visible canvas viewport
  function fitGraphToView() {{
    const rect = canvas.parentElement.getBoundingClientRect();
    if (nodes.length === 0 || rect.width === 0 || rect.height === 0) {{
      transform = {{ x: rect.width / 2, y: rect.height / 2, scale: 1 }};
      return;
    }}
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    nodes.forEach(n => {{
      minX = Math.min(minX, n.x - n.radius - 16);
      maxX = Math.max(maxX, n.x + n.radius + 16);
      minY = Math.min(minY, n.y - n.radius - 16);
      maxY = Math.max(maxY, n.y + n.radius + 16);
    }});
    const graphW = Math.max(maxX - minX, 100);
    const graphH = Math.max(maxY - minY, 100);
    const padding = 55;
    const scaleX = (rect.width - padding * 2) / graphW;
    const scaleY = (rect.height - padding * 2) / graphH;
    const fitScale = Math.min(Math.max(Math.min(scaleX, scaleY), 0.55), 1.4);
    const centerX = (minX + maxX) / 2;
    const centerY = (minY + maxY) / 2;
    transform.scale = fitScale;
    transform.x = rect.width / 2 - centerX * fitScale;
    transform.y = rect.height / 2 - centerY * fitScale;
  }}

  window.addEventListener('resize', () => {{
    resizeGraphView();
    fitGraphToView();
    if (enrichPlotWrapper.style.display === 'block') renderBubblePlot();
    if (modal.classList.contains('active') && activeResidues.length > 0) resizeMolCanvas();
  }});

  btnResetView.addEventListener('click', fitGraphToView);

  function simulate() {{
    if (currentLayout !== 'physics') {{
      nodes.forEach(n => {{
        if (n !== draggedNode) {{
          n.x += (n.targetX - n.x) * 0.12;
          n.y += (n.targetY - n.y) * 0.12;
        }}
      }});
      return;
    }}

    const kRepel = 9500;
    const kAttract = 0.038;
    const damping = 0.86;
    const maxRepelDistSq = 550 * 550;

    // Max minDist is 24 + 24 + 32 = 80, strictly below the 550px cutoff.
    for (let i = 0; i < nodes.length; i++) {{
      for (let j = i + 1; j < nodes.length; j++) {{
        const a = nodes[i];
        const b = nodes[j];
        const dx = b.x - a.x;
        const dy = b.y - a.y;
        const distSq = dx * dx + dy * dy;
        if (distSq >= maxRepelDistSq) continue;
        const dist = Math.sqrt(distSq) || 1;
        const minDist = a.radius + b.radius + 32; // Guaranteed clear gap between circles
        const strength = dist < minDist ? (minDist - dist) * 0.4 : kRepel / (dist * dist);
        const fx = (dx / dist) * strength;
        const fy = (dy / dist) * strength;
        a.vx -= fx;
        a.vy -= fy;
        b.vx += fx;
        b.vy += fy;
      }}
    }}

    links.forEach(l => {{
      const dx = l.target.x - l.source.x;
      const dy = l.target.y - l.source.y;
      const dist = Math.sqrt(dx * dx + dy * dy) || 1;
      const targetDist = 145 + (1 - l.score) * 95;
      const force = (dist - targetDist) * kAttract;
      const fx = (dx / dist) * force;
      const fy = (dy / dist) * force;
      l.source.vx += fx;
      l.source.vy += fy;
      l.target.vx -= fx;
      l.target.vy -= fy;
    }});

    nodes.forEach(n => {{
      n.vx -= n.x * 0.0008;
      n.vy -= n.y * 0.0008;
      if (n !== draggedNode) {{
        n.x += n.vx;
        n.y += n.vy;
      }}
      n.vx *= damping;
      n.vy *= damping;
    }});
  }}

  function getNodeColors(isSelected, isPathwayHovered, isEgoMember, isDark) {{
    const defaultFill = isDark ? '#3b82f6' : '#2563eb';
    const mutedFill = isDark ? '#374151' : '#cbd5e1';
    const defaultStroke = isDark ? '#93c5fd' : '#1d4ed8';
    const fill = isSelected ? '#f59e0b' : (isEgoMember ? defaultFill : mutedFill);
    const stroke = isSelected ? '#ffffff' : (isPathwayHovered ? '#f59e0b' : defaultStroke);
    const label = (isEgoMember || isSelected) ? '#ffffff' : (isDark ? '#9ca3af' : '#64748b');
    return {{ fill, stroke, label }};
  }}

  // Graph Render Loop with Cross-Highlighting
  function draw() {{
    ctx.clearRect(0, 0, canvas.width, canvas.height);

    ctx.save();
    const dpr = window.devicePixelRatio || 1;
    ctx.scale(dpr, dpr);
    ctx.translate(transform.x, transform.y);
    ctx.scale(transform.scale, transform.scale);

    const isDark = isDarkTheme();
    const edgeDefaultColor = isDark ? 'rgba(148, 163, 184, 0.65)' : 'rgba(100, 116, 139, 0.65)';

    links.forEach(link => {{
      const isIncidentToFocus = (selectedProteinNode && (link.source.id === selectedProteinNode || link.target.id === selectedProteinNode));
      const isVisibleInEgo = !selectedProteinNode || !egoFocusMode || isIncidentToFocus;

      ctx.beginPath();
      ctx.moveTo(link.source.x, link.source.y);
      ctx.lineTo(link.target.x, link.target.y);

      if (isIncidentToFocus) {{
        ctx.strokeStyle = '#f59e0b';
        ctx.lineWidth = Math.max(2.5, link.score * 4.5);
      }} else if (isVisibleInEgo) {{
        ctx.strokeStyle = edgeDefaultColor;
        ctx.lineWidth = Math.max(1.5, link.score * 2.8);
      }} else {{
        ctx.strokeStyle = isDark ? 'rgba(75, 85, 99, 0.15)' : 'rgba(203, 213, 225, 0.25)';
        ctx.lineWidth = 1;
      }}
      ctx.stroke();
    }});

    const now = Date.now() / 300.0;
    nodes.forEach(n => {{
      const isSelected = (n.id === selectedProteinNode);
      const isPathwayHovered = hoveredPathwayGenes.has(n.id.toUpperCase());
      const isEgoMember = !egoFocusMode || !selectedProteinNode || egoNeighbors.has(n.id);
      const colors = getNodeColors(isSelected, isPathwayHovered, isEgoMember, isDark);

      if (isPathwayHovered) {{
        ctx.beginPath();
        const pulseR = n.radius + 6 + Math.sin(now) * 3;
        ctx.arc(n.x, n.y, pulseR, 0, Math.PI * 2);
        ctx.fillStyle = 'rgba(245, 158, 11, 0.35)';
        ctx.fill();
      }}

      ctx.beginPath();
      ctx.arc(n.x, n.y, n.radius, 0, Math.PI * 2);
      ctx.fillStyle = colors.fill;
      ctx.fill();
      ctx.strokeStyle = colors.stroke;
      ctx.lineWidth = isSelected || isPathwayHovered ? 3 : 2;
      ctx.stroke();

      ctx.fillStyle = colors.label;
      ctx.font = '700 10.5px system-ui, sans-serif';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.fillText(n.id, n.x, n.y);
    }});

    ctx.restore();

    simulate();
    requestAnimationFrame(draw);
  }}

  function getMousePos(e) {{
    const rect = canvas.getBoundingClientRect();
    return {{
      x: (e.clientX - rect.left - transform.x) / transform.scale,
      y: (e.clientY - rect.top - transform.y) / transform.scale,
      screenX: e.clientX - rect.left,
      screenY: e.clientY - rect.top,
    }};
  }}

  function findNodeAt(pos) {{
    return nodes.find(n => Math.hypot(n.x - pos.x, n.y - pos.y) <= n.radius);
  }}

  canvas.addEventListener('mousedown', (e) => {{
    const pos = getMousePos(e);
    draggedNode = findNodeAt(pos);

    if (!draggedNode) {{
      isPanning = true;
      startPan = {{ x: pos.screenX - transform.x, y: pos.screenY - transform.y }};
    }}
  }});

  window.addEventListener('mousemove', (e) => {{
    if (draggedNode) {{
      const pos = getMousePos(e);
      draggedNode.x = pos.x;
      draggedNode.y = pos.y;
      draggedNode.vx = 0;
      draggedNode.vy = 0;
    }} else if (isPanning) {{
      const rect = canvas.getBoundingClientRect();
      transform.x = (e.clientX - rect.left) - startPan.x;
      transform.y = (e.clientY - rect.top) - startPan.y;
    }}
  }});

  window.addEventListener('mouseup', () => {{
    draggedNode = null;
    isPanning = false;
  }});

  canvas.addEventListener('wheel', (e) => {{
    e.preventDefault();
    const zoomFactor = e.deltaY < 0 ? 1.1 : 0.9;
    transform.scale = Math.min(Math.max(transform.scale * zoomFactor, 0.25), 3.5);
  }}, {{ passive: false }});

  canvas.addEventListener('click', (e) => {{
    const clicked = findNodeAt(getMousePos(e));
    if (clicked) {{
      selectProtein(clicked.id);
      showProteinModal(clicked.data);
    }}
  }});

  // ------------------------------------------------------------------
  // Native HTML5 3D Macromolecular Canvas Engine
  // ------------------------------------------------------------------
  const modal = document.getElementById('proteinModal');
  const modalTitle = document.getElementById('modalTitle');
  const closeModal = document.getElementById('closeModal');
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

  const HYDROPHOBIC_RESIDUES = new Set(['ALA', 'VAL', 'ILE', 'LEU', 'MET', 'PHE', 'TYR', 'TRP']);
  let molCtx = mol3dCanvas.getContext('2d');
  let currentProtein = null;
  let activeResidues = []; // [[x, y, z, plddt, resName, resNum], ...]
  let activeMaxDist = 0;
  let lastProjected = [];
  let molCanvasSize = {{ width: 0, height: 0, dpr: 1 }};
  let rotX = 0.3;
  let rotY = 0.5;
  let molZoom = 1.0;
  let isAutoSpinning = true;
  let isMolDragging = false;
  let lastMouseMol = {{ x: 0, y: 0 }};
  let highlightedDomainRange = null; // [start, end]
  let molAnimFrame = null;
  let molLoadTimer = null;

  function stopMolAnimation() {{
    if (molAnimFrame !== null) {{
      cancelAnimationFrame(molAnimFrame);
      molAnimFrame = null;
    }}
  }}

  // Modal Tabs
  document.querySelectorAll('.modal-tab-btn').forEach(btn => {{
    btn.addEventListener('click', () => {{
      document.querySelectorAll('.modal-tab-btn').forEach(b => b.classList.remove('active'));
      document.querySelectorAll('.tab-pane').forEach(p => p.classList.remove('active'));
      btn.classList.add('active');
      const targetPane = document.getElementById(btn.dataset.tab);
      if (targetPane) targetPane.classList.add('active');
      if (btn.dataset.tab === 'tab3D') {{
        resizeMolCanvas();
        if (activeResidues.length > 0 && molAnimFrame === null) render3DMolecule();
      }} else {{
        stopMolAnimation();
      }}
    }});
  }});

  function resizeMolCanvas() {{
    const rect = mol3dCanvas.parentElement.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    molCanvasSize = {{ width: rect.width, height: rect.height, dpr }};
    const targetW = Math.round(rect.width * dpr);
    const targetH = Math.round(rect.height * dpr);
    if (mol3dCanvas.width !== targetW || mol3dCanvas.height !== targetH) {{
      mol3dCanvas.width = targetW;
      mol3dCanvas.height = targetH;
    }}
  }}

  function getResidueColor(res, colorScheme, isHighlighted) {{
    if (isHighlighted) return '#f59e0b';
    const [, , , plddt, resName, resNum] = res;

    if (colorScheme === 'plddt') {{
      if (plddt >= 90) return '#0053D6';
      if (plddt >= 70) return '#65CBF3';
      if (plddt >= 50) return '#FFDB13';
      return '#FF7D45';
    }}
    if (colorScheme === 'spectrum') {{
      const t = resNum / (activeResidues.length || 1);
      return `hsl(${{(1 - t) * 240}}, 85%, 55%)`;
    }}
    if (colorScheme === 'ss') {{
      // Fixed 18-residue periodic banding heuristic (not computed DSSP assignment).
      const mod = Math.floor(resNum / 18) % 3;
      if (mod === 0) return '#ec4899';
      if (mod === 1) return '#eab308';
      return '#06b6d4';
    }}
    if (colorScheme === 'hydro') {{
      return HYDROPHOBIC_RESIDUES.has(resName) ? '#f97316' : '#38bdf8';
    }}
    return '#3b82f6';
  }}

  function strokeBackbone(projected, getColor, widthScale) {{
    for (let i = 0; i < projected.length - 1; i++) {{
      const p1 = projected[i];
      const p2 = projected[i + 1];
      molCtx.beginPath();
      molCtx.moveTo(p1.x, p1.y);
      molCtx.lineTo(p2.x, p2.y);
      molCtx.strokeStyle = getColor(p1);
      molCtx.lineWidth = widthScale * p1.p * molZoom;
      molCtx.stroke();
    }}
  }}

  function render3DMolecule() {{
    if (molCanvasSize.width === 0 || molCanvasSize.height === 0) {{
      resizeMolCanvas();
    }}
    const {{ width, height, dpr }} = molCanvasSize;

    molCtx.save();
    molCtx.clearRect(0, 0, mol3dCanvas.width, mol3dCanvas.height);
    molCtx.scale(dpr, dpr);

    if (activeResidues.length === 0) {{
      lastProjected = [];
      molAnimFrame = null;
      molCtx.restore();
      return;
    }}

    if (isAutoSpinning && !isMolDragging) {{
      rotY += 0.007;
    }}

    const baseScale = Math.min(width, height) / (activeMaxDist * 2.35 || 110);
    const cosY = Math.cos(rotY), sinY = Math.sin(rotY);
    const cosX = Math.cos(rotX), sinX = Math.sin(rotX);
    const halfW = width / 2;
    const halfH = height / 2;
    const zoomScale = baseScale * molZoom;
    const colorScheme = molColorSelect.value;

    const projected = activeResidues.map(r => {{
      const [x, y, z, , , resNum] = r;
      const x1 = x * cosY + z * sinY;
      const z1 = -x * sinY + z * cosY;
      const y2 = y * cosX - z1 * sinX;
      const z2 = y * sinX + z1 * cosX;
      const perspective = 450 / (730 + z2);
      const isDomainHigh = Boolean(
        highlightedDomainRange && resNum >= highlightedDomainRange[0] && resNum <= highlightedDomainRange[1]
      );
      return {{
        x: halfW + x1 * perspective * zoomScale,
        y: halfH + y2 * perspective * zoomScale,
        z: z2,
        p: perspective,
        raw: r,
        color: getResidueColor(r, colorScheme, isDomainHigh),
        isDomainHigh,
      }};
    }});
    lastProjected = projected;

    const style = molStyleSelect.value;

    if (style === 'ribbon' || style === 'cartoon') {{
      molCtx.lineCap = 'round';
      molCtx.lineJoin = 'round';
      const isCartoon = style === 'cartoon';
      strokeBackbone(projected, () => 'rgba(15, 23, 42, 0.75)', isCartoon ? 7.5 : 5.0);
      strokeBackbone(projected, p1 => p1.color, isCartoon ? 5.5 : 3.8);

      projected.forEach((p, idx) => {{
        if (idx % 2 === 0 || p.isDomainHigh) {{
          molCtx.beginPath();
          molCtx.arc(p.x, p.y, (p.isDomainHigh ? 3.8 : 2.2) * p.p * molZoom, 0, Math.PI * 2);
          molCtx.fillStyle = p.isDomainHigh ? '#ffffff' : p.color;
          molCtx.fill();
        }}
      }});
    }} else if (style === 'ballstick' || style === 'spacefill') {{
      if (style === 'ballstick') {{
        strokeBackbone(projected, () => 'rgba(100, 116, 139, 0.85)', 2.4);
      }}

      // Sort spheres by depth Z (painter's algorithm).
      const sortedSpheres = [...projected].sort((a, b) => a.z - b.z);
      const sphereRadiusBase = (style === 'spacefill' ? 6.5 : 4.0);

      sortedSpheres.forEach(p => {{
        const r = Math.max(2.5, sphereRadiusBase * p.p * molZoom * (p.isDomainHigh ? 1.35 : 1.0));
        const grad = molCtx.createRadialGradient(p.x - r * 0.35, p.y - r * 0.35, r * 0.08, p.x, p.y, r);
        grad.addColorStop(0, '#ffffff');
        grad.addColorStop(0.25, p.color);
        grad.addColorStop(0.85, p.color);
        grad.addColorStop(1, '#020617');

        molCtx.beginPath();
        molCtx.arc(p.x, p.y, r, 0, Math.PI * 2);
        molCtx.fillStyle = grad;
        molCtx.fill();
        molCtx.strokeStyle = p.isDomainHigh ? '#ffffff' : 'rgba(15, 23, 42, 0.6)';
        molCtx.lineWidth = p.isDomainHigh ? 1.8 : 0.75;
        molCtx.stroke();
      }});
    }}

    molCtx.restore();

    molAnimFrame = requestAnimationFrame(render3DMolecule);
  }}

  // 3D Canvas Mouse & Wheel Interaction
  mol3dCanvas.addEventListener('mousedown', (e) => {{
    isMolDragging = true;
    lastMouseMol = {{ x: e.clientX, y: e.clientY }};
  }});

  window.addEventListener('mousemove', (e) => {{
    if (!isMolDragging) return;
    const dx = e.clientX - lastMouseMol.x;
    const dy = e.clientY - lastMouseMol.y;
    rotY += dx * 0.009;
    rotX += dy * 0.009;
    lastMouseMol = {{ x: e.clientX, y: e.clientY }};
  }});

  window.addEventListener('mouseup', () => {{
    isMolDragging = false;
  }});

  mol3dCanvas.addEventListener('wheel', (e) => {{
    e.preventDefault();
    const zoomFactor = e.deltaY < 0 ? 1.1 : 0.9;
    molZoom = Math.min(Math.max(molZoom * zoomFactor, 0.4), 4.0);
  }}, {{ passive: false }});

  btnToggleSpin.addEventListener('click', () => {{
    isAutoSpinning = !isAutoSpinning;
    btnToggleSpin.textContent = isAutoSpinning ? 'Pause Auto-Spin' : 'Resume Auto-Spin';
  }});

  btnResetMolCamera.addEventListener('click', () => {{
    rotX = 0.3;
    rotY = 0.5;
    molZoom = 1.0;
    highlightedDomainRange = null;
    document.querySelectorAll('.domain-segment').forEach(s => s.classList.remove('active-highlight'));
  }});

  // Tooltip Residue Inspection
  mol3dCanvas.addEventListener('mousemove', (e) => {{
    const rect = mol3dCanvas.getBoundingClientRect();
    const mouseX = e.clientX - rect.left;
    const mouseY = e.clientY - rect.top;

    let nearest = null;
    let minDist = 14;

    lastProjected.forEach(proj => {{
      const dist = Math.hypot(proj.x - mouseX, proj.y - mouseY);
      if (dist < minDist) {{
        minDist = dist;
        nearest = proj.raw;
      }}
    }});

    if (nearest) {{
      molTooltip.style.display = 'block';
      molTooltip.style.left = `${{mouseX + 12}}px`;
      molTooltip.style.top = `${{mouseY + 12}}px`;
      const metricLabel = appData.structureSources[currentProtein.preferredName] === 'alphafold' ? 'pLDDT' : 'B-factor';
      molTooltip.innerHTML = `<strong>${{escapeHtml(nearest[4])}} ${{escapeHtml(nearest[5])}}</strong> (${{escapeHtml(metricLabel)}}: ${{escapeHtml(nearest[3])}})`;
    }} else {{
      molTooltip.style.display = 'none';
    }}
  }});

  // Load and Render 3D Model for Protein
  function loadProtein3D(protein) {{
    currentProtein = protein;
    highlightedDomainRange = null;
    lastProjected = [];

    // Coordinates come exclusively from structures resolved at build time.
    // Nothing is synthesized: if no structure was retrieved we say so.
    const source = appData.structureSources[protein.preferredName] || '';
    activeResidues = appData.structures[protein.preferredName] || [];
    activeMaxDist = activeResidues.reduce((max, [x, y, z]) => Math.max(max, Math.hypot(x, y, z)), 0);

    if (activeResidues.length > 0) {{
      mol3dCanvas.style.display = 'block';
      molEmptyState.style.display = 'none';
      const isAlphaFold = (source === 'alphafold');
      plddtLegend.style.display = isAlphaFold ? 'flex' : 'none';
      molColorSelect.querySelector('option[value="plddt"]').disabled = !isAlphaFold;
      if (!isAlphaFold && molColorSelect.value === 'plddt') molColorSelect.value = 'spectrum';
      structureSourceNote.textContent = isAlphaFold
        ? `Structure: AlphaFold DB predicted model for ${{protein.uniprotId}} (${{activeResidues.length}} residues, colours show pLDDT confidence).`
        : `Structure: RCSB PDB experimental entry ${{protein.pdbId}} (${{activeResidues.length}} residues).`;
    }} else {{
      mol3dCanvas.style.display = 'none';
      plddtLegend.style.display = 'none';
      structureSourceNote.textContent = '';
      molEmptyState.innerHTML = `
        <strong>No structure available for ${{escapeHtml(protein.preferredName)}}</strong>
        <span>No AlphaFold or RCSB PDB coordinates could be retrieved for this protein,
        so no model is displayed.</span>
      `;
      molEmptyState.style.display = 'flex';
    }}

    renderDomainTrack(protein);
    stopMolAnimation();
    if (activeResidues.length > 0) {{
      resizeMolCanvas();
      render3DMolecule();
    }}
  }}

  function renderDomainTrack(protein) {{
    const seqLen = protein.seqLength;
    const domainList = protein.domainList;
    const hasDomains = Boolean(seqLen && domainList.length > 0);
    const lengthLabel = seqLen ? `Sequence Length: ${{seqLen}} aa` : 'Sequence length unavailable';
    const metaIds = `UniProt: <code>${{escapeHtml(protein.uniprotId || '—')}}</code> | PDB: <code>${{escapeHtml(protein.pdbId || '—')}}</code>`;
    const bodyHtml = hasDomains
      ? `<div class="domain-track-bar" id="domainTrackBar">${{domainList.map(d => {{
          const leftPct = ((d.start - 1) / seqLen) * 100;
          const widthPct = Math.max(3, ((d.end - d.start + 1) / seqLen) * 100);
          return `
            <div class="domain-segment" data-start="${{d.start}}" data-end="${{d.end}}"
                 style="left:${{leftPct}}%;width:${{widthPct}}%;background:${{d.color}};"
                 title="${{escapeHtml(d.name)}} (${{d.start}}-${{d.end}})">
              ${{escapeHtml(d.name)}}
            </div>`;
        }}).join('')}}</div>
        <div style="font-size:0.75rem;color:var(--text-secondary);display:flex;justify-content:space-between;align-items:center;">
          <span>Domains from UniProt. Click or hover domain chips to highlight on the 3D structure.</span>
          <span>${{metaIds}}</span>
        </div>`
      : `<div style="font-size:0.8rem;color:var(--text-muted);padding:0.5rem 0;">
          No UniProt domain annotation was resolved for ${{escapeHtml(protein.preferredName)}}.
        </div>
        <div style="font-size:0.75rem;color:var(--text-secondary);">${{metaIds}}</div>`;

    domainTrackBox.innerHTML = `
      <div style="display:flex;justify-content:space-between;align-items:center;font-size:0.85rem;">
        <strong>Protein Architecture & Functional Domains</strong>
        <span style="font-size:0.75rem;color:var(--text-muted);">${{lengthLabel}}</span>
      </div>
      ${{bodyHtml}}
    `;
    if (!hasDomains) return;

    // Attach domain highlight listeners
    document.querySelectorAll('.domain-segment').forEach(seg => {{
      seg.addEventListener('mouseenter', () => {{
        const start = parseInt(seg.dataset.start);
        const end = parseInt(seg.dataset.end);
        highlightedDomainRange = [start, end];
        seg.classList.add('active-highlight');
      }});

      seg.addEventListener('mouseleave', () => {{
        highlightedDomainRange = null;
        seg.classList.remove('active-highlight');
      }});

      seg.addEventListener('click', () => {{
        const start = parseInt(seg.dataset.start);
        const end = parseInt(seg.dataset.end);
        highlightedDomainRange = (highlightedDomainRange && highlightedDomainRange[0] === start) ? null : [start, end];
        document.querySelectorAll('.domain-segment').forEach(s => s.classList.remove('active-highlight'));
        if (highlightedDomainRange) seg.classList.add('active-highlight');
      }});
    }});
  }}

  // ------------------------------------------------------------------
  // Show Protein Inspector Modal
  // ------------------------------------------------------------------
  function showProteinModal(protein) {{
    modalTitle.textContent = `${{protein.preferredName}} (${{protein.taxonName || 'Taxon ' + protein.ncbiTaxonId}})`;
    modal.classList.add('active');

    if (molLoadTimer !== null) clearTimeout(molLoadTimer);
    molLoadTimer = setTimeout(() => {{
      molLoadTimer = null;
      loadProtein3D(protein);
    }}, 20);

    // Evidence Tab: direct partner subscores
    const evidenceBox = document.getElementById('evidenceContent');
    const partnerEdges = appData.edges.filter(
      e => e.score >= minConfidenceScore && (e.source === protein.preferredName || e.target === protein.preferredName)
    );
    const edgeParts = [
      `<div style="display:flex;justify-content:space-between;align-items:center;">
        <strong>Direct STRING Interacting Partners (${{partnerEdges.length}})</strong>
        <span class="category-pill">${{escapeHtml(protein.preferredName)}} Ego-Network</span>
      </div>`,
    ];

    if (partnerEdges.length === 0) {{
      edgeParts.push(`<p style="color:var(--text-muted);font-size:0.85rem;">No direct interactions meeting current score threshold.</p>`);
    }} else {{
      edgeParts.push(
        `<div style="max-height:260px;overflow-y:auto;border:1px solid var(--border-color);border-radius:0.375rem;padding:0.5rem;display:flex;flex-direction:column;gap:0.5rem;">`
      );
      partnerEdges.forEach(e => {{
        const neighbor = (e.source === protein.preferredName) ? e.target : e.source;
        edgeParts.push(`
          <div style="display:flex;justify-content:space-between;align-items:center;padding:0.4rem 0.6rem;background:var(--bg-secondary);border-radius:0.375rem;font-size:0.85rem;">
            <strong>${{escapeHtml(neighbor)}}</strong>
            <div style="display:flex;gap:0.6rem;font-family:monospace;font-size:0.75rem;align-items:center;">
              <span title="Combined STRING Confidence Score" style="color:var(--accent-blue);font-weight:700;">Score: ${{e.score.toFixed(3)}}</span>
              <span title="Experimental Evidence" style="color:var(--text-muted);">Exp: ${{e.escore.toFixed(2)}}</span>
              <span title="Curated Database Evidence" style="color:var(--text-muted);">DB: ${{e.dscore.toFixed(2)}}</span>
              <span title="Text Mining Evidence" style="color:var(--text-muted);">Text: ${{e.tscore.toFixed(2)}}</span>
            </div>
          </div>
        `);
      }});
      edgeParts.push(`</div>`);
    }}
    evidenceBox.innerHTML = edgeParts.join('');

    const infoBox = document.getElementById('infoContent');
    const encStringId = escapeHtml(encodeURIComponent(protein.stringId));
    const encPrefName = escapeHtml(encodeURIComponent(protein.preferredName));
    const rcsbReq = escapeHtml(encodeURIComponent(JSON.stringify({{
      query: {{ type: 'terminal', service: 'text', parameters: {{ value: protein.preferredName }} }},
      return_type: 'entry'
    }})));
    infoBox.innerHTML = `
      <p><strong>STRING Protein ID:</strong> <code>${{escapeHtml(protein.stringId)}}</code></p>
      <p style="margin-top:0.35rem;"><strong>Query Item:</strong> ${{escapeHtml(protein.queryItem)}}</p>
      <div style="margin-top:0.75rem;">
        <strong>Functional Description & Molecular Role:</strong>
        <p style="margin-top:0.35rem;line-height:1.6;color:var(--text-secondary);">
          ${{escapeHtml(protein.annotation || 'No detailed functional annotation provided.')}}
        </p>
      </div>
      <div style="margin-top:1.25rem;">
        <strong>External Bioinformatic Resources:</strong>
        <div style="display:flex;gap:0.75rem;margin-top:0.5rem;flex-wrap:wrap;">
          <a href="https://string-db.org/network/${{encStringId}}" target="_blank" rel="noopener noreferrer" class="btn-export" style="text-decoration:none;font-size:0.8rem;">STRING DB &rarr;</a>
          <a href="https://www.uniprot.org/uniprotkb?query=${{encPrefName}}" target="_blank" rel="noopener noreferrer" class="btn-export" style="text-decoration:none;font-size:0.8rem;">UniProt &rarr;</a>
          <a href="https://alphafold.ebi.ac.uk/search/text/${{encPrefName}}" target="_blank" rel="noopener noreferrer" class="btn-export" style="text-decoration:none;font-size:0.8rem;">AlphaFold DB &rarr;</a>
          <a href="https://www.rcsb.org/search?request=${{rcsbReq}}" target="_blank" rel="noopener noreferrer" class="btn-export" style="text-decoration:none;font-size:0.8rem;">RCSB PDB &rarr;</a>
        </div>
      </div>
    `;
  }}

  function hideProteinModal() {{
    modal.classList.remove('active');
    if (molLoadTimer !== null) {{
      clearTimeout(molLoadTimer);
      molLoadTimer = null;
    }}
    stopMolAnimation();
  }}

  closeModal.addEventListener('click', hideProteinModal);
  modal.addEventListener('click', (e) => {{
    if (e.target === modal) hideProteinModal();
  }});

  function escapeHtml(str) {{
    if (str === null || str === undefined) return '';
    return String(str)
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;')
      .replace(/'/g, '&#39;');
  }}

  // Initialize Application
  resizeGraphView();
  filterEdges();
  fitGraphToView();
  renderEnrichmentTable();
  draw();
</script>
</body>
</html>
"""
