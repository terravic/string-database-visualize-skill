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
"""

import argparse
import csv
import io
import json
import os
import sys
import time
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import urlencode

from polite_http.http_client import HttpClient, HttpError

# API Configuration
STRING_BASE_URL = "https://string-db.org/api/"
CALLER_IDENTITY = "science-skills"
RATE_LIMIT_QPS = 1.0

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
        sys.stderr.write(
            f"[NOTICE] License terms available at https://string-db.org/cgi/access. "
            f"Logged to {target_path}\n"
        )
    except Exception as exc:
        sys.stderr.write(f"[WARNING] Could not write license file: {exc}\n")


def get_http_client() -> HttpClient:
    """Initialize rate-limited HTTP client."""
    return HttpClient(
        base_url=STRING_BASE_URL,
        qps=RATE_LIMIT_QPS,
        user_agent=CALLER_IDENTITY,
        max_retries=5,
        timeout=60.0,
    )


def resolve_identifiers(identifiers: List[str]) -> List[str]:
    """Expand identifiers, reading files if argument begins with '@'."""
    expanded: List[str] = []
    for item in identifiers:
        if item.startswith("@"):
            filepath = item[1:]
            if not os.path.isfile(filepath):
                sys.stderr.write(f"[ERROR] Identifier file not found: {filepath}\n")
                sys.exit(1)
            with open(filepath, "r", encoding="utf-8") as f:
                for line in f:
                    stripped = line.strip()
                    if stripped and not stripped.startswith("#"):
                        expanded.append(stripped)
        else:
            tokens = [t.strip() for t in item.replace(",", " ").split()]
            expanded.extend([t for t in tokens if t])
    return expanded


def ensure_output_dir(output_path: str) -> None:
    """Ensure parent directory of output path exists."""
    parent = os.path.dirname(os.path.abspath(output_path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def handle_api_error(exc: Exception, identifiers: Optional[List[str]] = None, species: Optional[int] = None) -> None:
    """Diagnostic error handler with actionable guidance."""
    msg = str(exc)
    sys.stderr.write(f"[API ERROR] Request failed: {msg}\n")
    if "400" in msg or "404" in msg or "not found" in msg.lower():
        if species:
            sys.stderr.write(
                f"[HINT] Check if Taxon ID {species} matches the organism for these identifiers.\n"
                f"Run 'species --query <name>' to find valid Taxon IDs, or 'map' to resolve symbols.\n"
            )
        if identifiers:
            sys.stderr.write(
                f"[HINT] One or more input identifiers ({identifiers[:5]}...) may not exist in STRING.\n"
                f"Try resolving identifiers first using 'map'.\n"
            )
    sys.exit(1)


# ----------------------------------------------------------------------
# Subcommand implementations
# ----------------------------------------------------------------------

def cmd_species(args: argparse.Namespace) -> None:
    """Subcommand: species lookup."""
    query = (args.query or "").strip().lower()
    if query:
        matches = []
        for org in MODEL_ORGANISMS:
            if (
                query in str(org["taxon_id"])
                or query in org["scientific_name"].lower()
                or query in org["common_name"].lower()
            ):
                matches.append(org)

        if not matches:
            sys.stdout.write(f"No built-in match found for query: '{args.query}'.\n")
            sys.stdout.write("Use NCBI Taxonomy browser (https://www.ncbi.nlm.nih.gov/taxonomy) for other species.\n")
            sys.exit(0)

        sys.stdout.write(f"Found {len(matches)} matching model organism(s):\n")
        sys.stdout.write(f"{'Taxon ID':<10} {'Scientific Name':<35} {'Common Name'}\n")
        sys.stdout.write(f"{'-'*10} {'-'*35} {'-'*25}\n")
        for org in matches:
            sys.stdout.write(f"{org['taxon_id']:<10} {org['scientific_name']:<35} {org['common_name']}\n")
    else:
        sys.stdout.write("Common Model Organisms and NCBI Taxon IDs:\n")
        sys.stdout.write(f"{'Taxon ID':<10} {'Scientific Name':<42} {'Common Name'}\n")
        sys.stdout.write(f"{'-'*10} {'-'*42} {'-'*30}\n")
        for org in MODEL_ORGANISMS:
            sys.stdout.write(f"{org['taxon_id']:<10} {org['scientific_name']:<42} {org['common_name']}\n")


def cmd_map(args: argparse.Namespace) -> None:
    """Subcommand: map identifiers to STRING IDs."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "echo_query": args.echo_query,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/get_string_ids"

    try:
        if fmt == "json":
            raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
            data = json.loads(raw_text)
            if args.limit_to_best and isinstance(data, list):
                seen: set = set()
                filtered = []
                for row in data:
                    q = row.get("queryItem") or row.get("queryIndex")
                    if q not in seen:
                        seen.add(q)
                        filtered.append(row)
                data = filtered
            ensure_output_dir(args.output)
            with open(args.output, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)
            sys.stdout.write(f"Mapped {len(data)} identifiers to JSON: {args.output}\n")
        else:
            raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
            lines = [l for l in raw_text.splitlines() if l.strip()]
            if not lines:
                sys.stdout.write("No mapping returned.\n")
                ensure_output_dir(args.output)
                with open(args.output, "w", encoding="utf-8") as f:
                    f.write("")
                return

            header = lines[0]
            data_rows = lines[1:]

            if args.limit_to_best:
                seen_queries: set = set()
                best_rows = []
                header_cols = header.split("\t")
                query_idx = header_cols.index("queryIndex") if "queryIndex" in header_cols else 0
                for row in data_rows:
                    cols = row.split("\t")
                    q_val = cols[query_idx] if len(cols) > query_idx else row
                    if q_val not in seen_queries:
                        seen_queries.add(q_val)
                        best_rows.append(row)
                data_rows = best_rows

            ensure_output_dir(args.output)
            with open(args.output, "w", encoding="utf-8") as f:
                f.write(header + "\n")
                for r in data_rows:
                    f.write(r + "\n")
            sys.stdout.write(f"Mapped {len(data_rows)} matches to TSV: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_network(args: argparse.Namespace) -> None:
    """Subcommand: network interaction query."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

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

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)

        if args.summary:
            if fmt == "json":
                data = json.loads(raw_text)
                if isinstance(data, list):
                    nodes = set()
                    scores = []
                    for edge in data:
                        if "stringId_A" in edge:
                            nodes.add(edge["stringId_A"])
                        if "stringId_B" in edge:
                            nodes.add(edge["stringId_B"])
                        if "score" in edge:
                            try:
                                scores.append(float(edge["score"]))
                            except ValueError:
                                pass
                    avg_score = sum(scores) / len(scores) if scores else 0.0
                    sys.stdout.write(
                        f"Network summary: {len(nodes)} nodes, {len(data)} interactions, "
                        f"average score: {avg_score:.3f}\n"
                    )
            else:
                lines = [l for l in raw_text.splitlines() if l.strip()]
                if len(lines) > 1:
                    header = lines[0].split("\t")
                    rows = lines[1:]
                    nodes = set()
                    scores = []
                    ida_idx = header.index("stringId_A") if "stringId_A" in header else 0
                    idb_idx = header.index("stringId_B") if "stringId_B" in header else 1
                    score_idx = header.index("score") if "score" in header else -1
                    for r in rows:
                        cols = r.split("\t")
                        if len(cols) > ida_idx:
                            nodes.add(cols[ida_idx])
                        if len(cols) > idb_idx:
                            nodes.add(cols[idb_idx])
                        if score_idx >= 0 and len(cols) > score_idx:
                            try:
                                scores.append(float(cols[score_idx]))
                            except ValueError:
                                pass
                    avg_score = sum(scores) / len(scores) if scores else 0.0
                    sys.stdout.write(
                        f"Network summary: {len(nodes)} nodes, {len(rows)} interactions, "
                        f"average score: {avg_score:.3f}\n"
                    )
                else:
                    sys.stdout.write("Network summary: 0 interactions found.\n")

        sys.stdout.write(f"Saved network data to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_partners(args: argparse.Namespace) -> None:
    """Subcommand: interaction partners."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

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

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)
        sys.stdout.write(f"Saved interaction partners to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_ppi_enrichment(args: argparse.Namespace) -> None:
    """Subcommand: PPI enrichment analysis."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "required_score": args.required_score,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/ppi_enrichment"

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)

        # Parse and print statistical summary
        if fmt == "json":
            data = json.loads(raw_text)
            record = data[0] if isinstance(data, list) and data else (data if isinstance(data, dict) else {})
            nodes = record.get("number_of_nodes", "N/A")
            edges = record.get("number_of_edges", "N/A")
            avg_deg = record.get("average_node_degree", "N/A")
            exp_edges = record.get("expected_number_of_edges", "N/A")
            pval = record.get("p_value", "N/A")
        else:
            lines = [l for l in raw_text.splitlines() if l.strip()]
            record = {}
            if len(lines) > 1:
                header = lines[0].split("\t")
                vals = lines[1].split("\t")
                record = dict(zip(header, vals))
            nodes = record.get("number_of_nodes", "N/A")
            edges = record.get("number_of_edges", "N/A")
            avg_deg = record.get("average_node_degree", "N/A")
            exp_edges = record.get("expected_number_of_edges", "N/A")
            pval = record.get("p_value", "N/A")

        sys.stdout.write("PPI Enrichment Statistical Report:\n")
        sys.stdout.write(f"- Nodes: {nodes}\n")
        sys.stdout.write(f"- Observed Edges: {edges}\n")
        sys.stdout.write(f"- Expected Edges: {exp_edges}\n")
        sys.stdout.write(f"- Average Node Degree: {avg_deg}\n")
        sys.stdout.write(f"- Enrichment P-value: {pval}\n")
        sys.stdout.write(f"Full report saved to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_enrichment(args: argparse.Namespace) -> None:
    """Subcommand: functional enrichment with filtering."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/enrichment"

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        
        target_category = args.category.strip().lower() if args.category else None
        fdr_thresh = args.fdr
        limit = args.limit

        if fmt == "json":
            data = json.loads(raw_text)
            if isinstance(data, list):
                if target_category:
                    data = [r for r in data if str(r.get("category", "")).strip().lower() == target_category]
                if fdr_thresh is not None:
                    data = [r for r in data if float(r.get("fdr", 1.0)) <= fdr_thresh]
                data.sort(key=lambda r: float(r.get("fdr", 1.0)))
                if limit and limit > 0:
                    data = data[:limit]

            ensure_output_dir(args.output)
            with open(args.output, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)

            if args.summary and isinstance(data, list):
                sys.stdout.write(f"Top {min(5, len(data))} Enriched Terms:\n")
                sys.stdout.write(f"{'Category':<15} {'Term':<15} {'FDR':<10} {'Description'}\n")
                sys.stdout.write(f"{'-'*15} {'-'*15} {'-'*10} {'-'*40}\n")
                for r in data[:5]:
                    cat = str(r.get("category", ""))[:14]
                    t = str(r.get("term", ""))[:14]
                    fdr_val = f"{float(r.get('fdr', 1.0)):.2e}"
                    desc = str(r.get("description", ""))[:45]
                    sys.stdout.write(f"{cat:<15} {t:<15} {fdr_val:<10} {desc}\n")

            sys.stdout.write(f"Saved {len(data) if isinstance(data, list) else 0} enrichment terms to: {args.output}\n")
        else:
            lines = [l for l in raw_text.splitlines() if l.strip()]
            if not lines:
                ensure_output_dir(args.output)
                with open(args.output, "w", encoding="utf-8") as f:
                    f.write("")
                sys.stdout.write(f"No enrichment terms found. Saved empty file to: {args.output}\n")
                return

            header = lines[0]
            header_cols = header.split("\t")
            rows = lines[1:]

            cat_idx = header_cols.index("category") if "category" in header_cols else -1
            fdr_idx = header_cols.index("fdr") if "fdr" in header_cols else -1
            term_idx = header_cols.index("term") if "term" in header_cols else -1
            desc_idx = header_cols.index("description") if "description" in header_cols else -1

            parsed_rows = []
            for r in rows:
                cols = r.split("\t")
                if target_category and cat_idx >= 0 and len(cols) > cat_idx:
                    if cols[cat_idx].strip().lower() != target_category:
                        continue
                fdr_val = 1.0
                if fdr_idx >= 0 and len(cols) > fdr_idx:
                    try:
                        fdr_val = float(cols[fdr_idx])
                    except ValueError:
                        pass
                if fdr_thresh is not None and fdr_val > fdr_thresh:
                    continue

                parsed_rows.append((fdr_val, cols, r))

            parsed_rows.sort(key=lambda x: x[0])
            if limit and limit > 0:
                parsed_rows = parsed_rows[:limit]

            ensure_output_dir(args.output)
            with open(args.output, "w", encoding="utf-8") as f:
                f.write(header + "\n")
                for _, _, raw_line in parsed_rows:
                    f.write(raw_line + "\n")

            if args.summary:
                sys.stdout.write(f"Top {min(5, len(parsed_rows))} Enriched Terms:\n")
                sys.stdout.write(f"{'Category':<15} {'Term':<15} {'FDR':<10} {'Description'}\n")
                sys.stdout.write(f"{'-'*15} {'-'*15} {'-'*10} {'-'*40}\n")
                for fdr_val, cols, _ in parsed_rows[:5]:
                    cat = cols[cat_idx][:14] if (cat_idx >= 0 and len(cols) > cat_idx) else "N/A"
                    t = cols[term_idx][:14] if (term_idx >= 0 and len(cols) > term_idx) else "N/A"
                    fdr_str = f"{fdr_val:.2e}"
                    d = cols[desc_idx][:45] if (desc_idx >= 0 and len(cols) > desc_idx) else "N/A"
                    sys.stdout.write(f"{cat:<15} {t:<15} {fdr_str:<10} {d}\n")

            sys.stdout.write(f"Saved {len(parsed_rows)} enrichment terms to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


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

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)
        sys.stdout.write(f"Saved functional terms matching '{args.term_text}' to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, species=args.species)


def cmd_functional_annotation(args: argparse.Namespace) -> None:
    """Subcommand: functional annotations for proteins."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "allow_pubmed": args.allow_pubmed,
    }

    fmt = args.format.lower()
    endpoint = f"{fmt}/functional_annotation"

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)
        sys.stdout.write(f"Saved functional annotations to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_homology(args: argparse.Namespace) -> None:
    """Subcommand: homology between species."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
    }
    if args.species_b:
        params["species_b"] = args.species_b

    fmt = args.format.lower()
    endpoint = f"{fmt}/homology"

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)
        sys.stdout.write(f"Saved homology data to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_homology_best(args: argparse.Namespace) -> None:
    """Subcommand: homology best hits."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

    params: Dict[str, Any] = {
        "identifiers": "\r".join(ids),
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
    }
    if args.species_b:
        params["species_b"] = args.species_b

    fmt = args.format.lower()
    endpoint = f"{fmt}/homology_best"

    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)
        sys.stdout.write(f"Saved best homology hits to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_image(args: argparse.Namespace) -> None:
    """Subcommand: generate network visualization image."""
    client = get_http_client()
    ids = resolve_identifiers(args.identifiers)
    if not ids:
        sys.stderr.write("[ERROR] No identifiers specified.\n")
        sys.exit(1)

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

    try:
        data_bytes = client.fetch_bytes(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "wb") as f:
            f.write(data_bytes)
        sys.stdout.write(f"Saved network image ({img_format}) to: {args.output} ({len(data_bytes)} bytes)\n")
    except Exception as exc:
        handle_api_error(exc, identifiers=ids, species=args.species)


def cmd_valuesranks_key(args: argparse.Namespace) -> None:
    """Subcommand: request anonymous API key for valuesranks."""
    client = get_http_client()
    endpoint = "json/api_key"
    try:
        raw_text = client.fetch_text(endpoint, method="GET")
        data = json.loads(raw_text)
        api_key = data.get("api_key") if isinstance(data, dict) else (data[0].get("api_key") if isinstance(data, list) and data else None)
        
        if args.output:
            ensure_output_dir(args.output)
            with open(args.output, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)
            sys.stdout.write(f"Saved API key to: {args.output}\n")
        
        if api_key:
            sys.stdout.write(f"API Key: {api_key}\n")
        else:
            sys.stdout.write(f"Response: {raw_text}\n")
    except Exception as exc:
        handle_api_error(exc)


def cmd_valuesranks_submit(args: argparse.Namespace) -> None:
    """Subcommand: submit ranked dataset for GSEA-style analysis."""
    if not os.path.isfile(args.input_file):
        sys.stderr.write(f"[ERROR] Input file not found: {args.input_file}\n")
        sys.exit(1)

    valid_rows = []
    malformed = []
    with open(args.input_file, "r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        for line_num, row in enumerate(reader, 1):
            if not row:
                continue
            if row[0].startswith("#"):
                continue
            if len(row) < 2:
                malformed.append((line_num, "Fewer than 2 columns"))
                continue
            ident = row[0].strip()
            score_str = row[1].strip()
            try:
                score = float(score_str)
                valid_rows.append(f"{ident}\t{score}")
            except ValueError:
                malformed.append((line_num, f"Non-numeric score '{score_str}'"))

    if malformed:
        sys.stderr.write(f"[WARNING] Encountered {len(malformed)} malformed row(s) in {args.input_file}:\n")
        for lnum, reason in malformed[:5]:
            sys.stderr.write(f"  Line {lnum}: {reason}\n")
        if len(malformed) > 5:
            sys.stderr.write(f"  ... and {len(malformed) - 5} more.\n")

    if not valid_rows:
        sys.stderr.write("[ERROR] No valid data rows found in input file.\n")
        sys.exit(1)

    client = get_http_client()
    payload = "\n".join(valid_rows)
    params: Dict[str, Any] = {
        "species": args.species,
        "caller_identity": CALLER_IDENTITY,
        "api_key": args.api_key,
        "ge_fdr": args.ge_fdr,
        "valuesranks": payload,
    }

    endpoint = "json/valuesranks_submit"
    try:
        raw_text = client.fetch_text(endpoint, method="POST", data=urlencode(params).encode("utf-8"))
        ensure_output_dir(args.output)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(raw_text)
        
        data = json.loads(raw_text)
        job_id = data.get("job_id") if isinstance(data, dict) else (data[0].get("job_id") if isinstance(data, list) and data else None)
        sys.stdout.write(f"Valuesranks job submitted successfully. Job ID: {job_id}\n")
        sys.stdout.write(f"Job metadata saved to: {args.output}\n")
    except Exception as exc:
        handle_api_error(exc, species=args.species)


def cmd_valuesranks_status(args: argparse.Namespace) -> None:
    """Subcommand: check status of valuesranks job."""
    client = get_http_client()
    params: Dict[str, Any] = {
        "job_id": args.job_id,
        "api_key": args.api_key,
        "caller_identity": CALLER_IDENTITY,
    }

    endpoint = "json/valuesranks_status"
    start_time = time.time()
    sleep_interval = 3.0

    while True:
        try:
            raw_text = client.fetch_text(f"{endpoint}?{urlencode(params)}", method="GET")
            data = json.loads(raw_text)
            status_val = data.get("status") if isinstance(data, dict) else (data[0].get("status") if isinstance(data, list) and data else None)
            
            if not args.wait:
                ensure_output_dir(args.output)
                with open(args.output, "w", encoding="utf-8") as f:
                    f.write(raw_text)
                sys.stdout.write(f"Job status: {status_val}. Saved status to: {args.output}\n")
                return

            if status_val == "success" or status_val == "completed":
                sys.stdout.write(f"Job completed successfully: status={status_val}\n")
                results_endpoint = f"tsv/valuesranks_results?{urlencode(params)}"
                try:
                    res_text = client.fetch_text(results_endpoint, method="GET")
                    ensure_output_dir(args.output)
                    with open(args.output, "w", encoding="utf-8") as f:
                        f.write(res_text)
                    sys.stdout.write(f"Saved completed valuesranks results to: {args.output}\n")
                except Exception:
                    ensure_output_dir(args.output)
                    with open(args.output, "w", encoding="utf-8") as f:
                        f.write(raw_text)
                    sys.stdout.write(f"Saved status metadata to: {args.output}\n")
                return
            elif status_val in ("failed", "error"):
                sys.stderr.write(f"[ERROR] Job failed with status: {status_val}\n")
                ensure_output_dir(args.output)
                with open(args.output, "w", encoding="utf-8") as f:
                    f.write(raw_text)
                sys.exit(1)
            else:
                elapsed = time.time() - start_time
                if elapsed > args.timeout:
                    sys.stderr.write(f"[TIMEOUT] Job status '{status_val}' exceeded timeout of {args.timeout}s.\n")
                    sys.exit(1)
                time.sleep(sleep_interval)
                sleep_interval = min(sleep_interval * 1.5, 10.0)
        except Exception as exc:
            handle_api_error(exc)


# ----------------------------------------------------------------------
# CLI parser configuration
# ----------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="string_cli.py",
        description="STRING Database v12.0 Command-Line Interface for PPI and Enrichment Analysis",
    )
    subparsers = parser.add_subparsers(dest="subcommand", required=True, help="Subcommand to execute")

    # 1. species
    p_species = subparsers.add_parser("species", help="Lookup NCBI Taxon ID for model organisms")
    p_species.add_argument("--query", "-q", type=str, help="Search query (common name, scientific name, or taxon ID)")
    p_species.set_defaults(func=cmd_species)

    # 2. map
    p_map = subparsers.add_parser("map", help="Map identifiers to STRING IDs")
    p_map.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_map.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_map.add_argument("--echo_query", type=int, default=1, choices=[0, 1], help="Include query item in output")
    p_map.add_argument("--limit_to_best", action="store_true", help="Keep only best match per query")
    p_map.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_map.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_map.set_defaults(func=cmd_map)

    # 3. network
    p_net = subparsers.add_parser("network", help="Retrieve interaction network for identifiers")
    p_net.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_net.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_net.add_argument("--required_score", type=int, default=400, help="Confidence threshold (0-1000)")
    p_net.add_argument("--network_type", choices=["functional", "physical"], default="functional", help="Network type")
    p_net.add_argument("--add_nodes", type=int, default=0, help="Number of additional interactors to add")
    p_net.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_net.add_argument("--summary", action="store_true", help="Print summary statistics to stdout")
    p_net.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_net.set_defaults(func=cmd_network)

    # 4. partners
    p_part = subparsers.add_parser("partners", help="Retrieve interaction partners for seed proteins")
    p_part.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_part.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_part.add_argument("--limit", type=int, default=10, help="Maximum partners per seed protein")
    p_part.add_argument("--required_score", type=int, default=400, help="Confidence threshold (0-1000)")
    p_part.add_argument("--network_type", choices=["functional", "physical"], default="functional", help="Network type")
    p_part.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_part.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_part.set_defaults(func=cmd_partners)

    # 5. ppi-enrichment
    p_ppi = subparsers.add_parser("ppi-enrichment", help="Calculate PPI network statistical enrichment")
    p_ppi.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_ppi.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_ppi.add_argument("--required_score", type=int, default=400, help="Confidence threshold (0-1000)")
    p_ppi.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_ppi.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_ppi.set_defaults(func=cmd_ppi_enrichment)

    # 6. enrichment
    p_enr = subparsers.add_parser("enrichment", help="Calculate functional enrichment (GO, KEGG, Reactome)")
    p_enr.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_enr.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_enr.add_argument("--category", type=str, help="Filter category (e.g. Process, Component, Function, KEGG, Reactome)")
    p_enr.add_argument("--fdr", type=float, help="FDR significance threshold (e.g. 0.05)")
    p_enr.add_argument("--limit", type=int, help="Limit to top N enriched terms")
    p_enr.add_argument("--summary", action="store_true", help="Print top 5 enriched terms to stdout")
    p_enr.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_enr.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_enr.set_defaults(func=cmd_enrichment)

    # 7. functional-terms
    p_ft = subparsers.add_parser("functional-terms", help="Search functional terms by description or ID")
    p_ft.add_argument("--term_text", required=True, help="Search text (e.g. 'Melanoma' or 'GO:0008543')")
    p_ft.add_argument("--species", "-s", type=int, default=9606, help="NCBI Taxon ID (default: 9606)")
    p_ft.add_argument("--limit", type=int, default=100, help="Maximum terms to return")
    p_ft.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_ft.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_ft.set_defaults(func=cmd_functional_terms)

    # 8. functional-annotation
    p_fa = subparsers.add_parser("functional-annotation", help="Retrieve functional annotations for proteins")
    p_fa.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_fa.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_fa.add_argument("--allow_pubmed", type=int, default=0, choices=[0, 1], help="Include PubMed textmining annotations")
    p_fa.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_fa.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_fa.set_defaults(func=cmd_functional_annotation)

    # 9. homology & homology-best
    p_hom = subparsers.add_parser("homology", help="Retrieve cross-species homology data")
    p_hom.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_hom.add_argument("--species", "-s", type=int, required=True, help="Primary NCBI Taxon ID")
    p_hom.add_argument("--species_b", type=str, help="Target species Taxon ID (or comma-separated IDs)")
    p_hom.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_hom.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_hom.set_defaults(func=cmd_homology)

    p_homb = subparsers.add_parser("homology-best", help="Retrieve best cross-species homology matches")
    p_homb.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_homb.add_argument("--species", "-s", type=int, required=True, help="Primary NCBI Taxon ID")
    p_homb.add_argument("--species_b", type=str, help="Target species Taxon ID (or comma-separated IDs)")
    p_homb.add_argument("--format", "-f", choices=["tsv", "json"], default="tsv", help="Output format")
    p_homb.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_homb.set_defaults(func=cmd_homology_best)

    # 10. image
    p_img = subparsers.add_parser("image", help="Generate network visualization image (PNG or SVG)")
    p_img.add_argument("--identifiers", "-i", nargs="+", required=True, help="List of identifiers or @filepath")
    p_img.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_img.add_argument("--format", "-f", choices=["image", "highres_image", "svg"], default="image", help="Image format")
    p_img.add_argument("--network_flavor", choices=["evidence", "confidence", "actions"], default="evidence", help="Edge style")
    p_img.add_argument("--add_color_nodes", type=int, default=0, help="Number of white neighbor nodes to add")
    p_img.add_argument("--hide_node_labels", action="store_true", help="Hide protein labels on nodes")
    p_img.add_argument("--output", "-o", required=True, help="Destination output file path (.png or .svg)")
    p_img.set_defaults(func=cmd_image)

    # 11. valuesranks workflow
    p_vr_k = subparsers.add_parser("valuesranks-key", help="Fetch anonymous API key for valuesranks analysis")
    p_vr_k.add_argument("--output", "-o", help="Optional output path to save key JSON")
    p_vr_k.set_defaults(func=cmd_valuesranks_key)

    p_vr_s = subparsers.add_parser("valuesranks-submit", help="Submit ranked expression dataset for GSEA-style enrichment")
    p_vr_s.add_argument("--input_file", required=True, help="Path to TSV file with columns: identifier, numeric_score")
    p_vr_s.add_argument("--species", "-s", type=int, required=True, help="NCBI Taxon ID")
    p_vr_s.add_argument("--api_key", required=True, help="API key obtained from valuesranks-key")
    p_vr_s.add_argument("--ge_fdr", type=float, default=0.05, help="Genome-wide FDR threshold (default: 0.05)")
    p_vr_s.add_argument("--output", "-o", required=True, help="Destination output file path for job metadata JSON")
    p_vr_s.set_defaults(func=cmd_valuesranks_submit)

    p_vr_st = subparsers.add_parser("valuesranks-status", help="Check status or wait for valuesranks analysis completion")
    p_vr_st.add_argument("--job_id", required=True, help="Job ID returned from valuesranks-submit")
    p_vr_st.add_argument("--api_key", required=True, help="API key used during job submission")
    p_vr_st.add_argument("--wait", action="store_true", help="Poll until job finishes and download final TSV results")
    p_vr_st.add_argument("--timeout", type=int, default=300, help="Maximum seconds to wait (default: 300)")
    p_vr_st.add_argument("--output", "-o", required=True, help="Destination output file path")
    p_vr_st.set_defaults(func=cmd_valuesranks_status)

    # 12. dashboard
    p_dash = subparsers.add_parser("dashboard", help="Generate standalone interactive HTML dashboard")
    p_dash.add_argument("--title", default="STRING Database Analysis Dashboard", help="Dashboard title")
    p_dash.add_argument("--map_file", help="Path to mapped proteins TSV/JSON")
    p_dash.add_argument("--network_file", help="Path to network edges TSV/JSON")
    p_dash.add_argument("--ppi_file", help="Path to PPI enrichment stats TSV/JSON")
    p_dash.add_argument("--enrichment_file", help="Path to functional enrichment TSV/JSON")
    p_dash.add_argument("--svg_file", help="Path to network SVG image file")
    p_dash.add_argument("--ranked_file", help="Path to ranked expression TSV file")
    p_dash.add_argument("--output", "-o", required=True, help="Destination output HTML file (e.g. dashboard.html)")
    p_dash.set_defaults(func=cmd_dashboard)

    return parser


def cmd_dashboard(args: argparse.Namespace) -> None:
    """Subcommand: generate interactive HTML dashboard."""
    try:
        from dashboard_builder import build_dashboard_html
    except ImportError:
        sys.path.insert(0, os.path.dirname(__file__))
        from dashboard_builder import build_dashboard_html

    html_content = build_dashboard_html(
        title=args.title,
        map_file=args.map_file,
        network_file=args.network_file,
        ppi_file=args.ppi_file,
        enrichment_file=args.enrichment_file,
        svg_file=args.svg_file,
        ranked_file=args.ranked_file,
    )
    ensure_output_dir(args.output)
    with open(args.output, "w", encoding="utf-8") as f:
        f.write(html_content)
    sys.stdout.write(f"Interactive dashboard generated successfully: {args.output}\n")


def main() -> None:
    ensure_license_check()
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
