"""Interactive HTML Dashboard Builder for STRING Database Analysis.

Generates standalone, responsive HTML/JS/CSS dashboards for AI agent harnesses
with HTML / iframe preview panes.
Features:
- Light / Dark theme toggle with clean SVG icons
- Real-time interactive physics-based network visualization with drag, zoom, and live confidence score slider
- Key statistics overview cards
- Functional enrichment table with search, category filtering, and sorting
- Interactive pathway significance bar charts
- Protein inspector modal
- CSV export for tables
- Zero external CDN dependencies (safe and self-contained)
"""

import csv
import html
import json
import os
from typing import Any, Dict, List, Optional, Tuple


def parse_tsv(filepath: str) -> Tuple[List[str], List[Dict[str, str]]]:
    """Parse TSV file into header columns and row dicts."""
    if not filepath or not os.path.isfile(filepath):
        return [], []
    rows = []
    with open(filepath, "r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = None
        for r in reader:
            if not r or (r[0].startswith("#") and header is None):
                continue
            if header is None:
                header = [col.strip() for col in r]
            else:
                row_dict = {}
                for i, col in enumerate(r):
                    key = header[i] if i < len(header) else f"col_{i}"
                    row_dict[key] = col.strip()
                rows.append(row_dict)
    return header or [], rows


def parse_ppi_stats(filepath: str) -> Dict[str, Any]:
    """Parse PPI enrichment stats from TSV or JSON."""
    if not filepath or not os.path.isfile(filepath):
        return {}
    with open(filepath, "r", encoding="utf-8") as f:
        content = f.read().strip()
    if content.startswith("{") or content.startswith("["):
        try:
            data = json.loads(content)
            return data[0] if isinstance(data, list) and data else (data if isinstance(data, dict) else {})
        except Exception:
            pass
    _, rows = parse_tsv(filepath)
    return rows[0] if rows else {}


def build_dashboard_html(
    title: str = "STRING Database Analysis Dashboard",
    map_file: Optional[str] = None,
    network_file: Optional[str] = None,
    ppi_file: Optional[str] = None,
    enrichment_file: Optional[str] = None,
    svg_file: Optional[str] = None,
    ranked_file: Optional[str] = None,
) -> str:
    """Construct complete standalone dashboard HTML."""
    
    # 1. Parse Mapping Data
    _, mapped_rows = parse_tsv(map_file) if map_file else ([], [])
    proteins = []
    for r in mapped_rows:
        proteins.append({
            "queryItem": r.get("queryItem", r.get("preferredName", "N/A")),
            "preferredName": r.get("preferredName", "N/A"),
            "stringId": r.get("stringId", "N/A"),
            "annotation": r.get("annotation", ""),
            "ncbiTaxonId": r.get("ncbiTaxonId", ""),
            "taxonName": r.get("taxonName", ""),
        })

    # 2. Parse PPI Stats
    ppi_data = parse_ppi_stats(ppi_file) if ppi_file else {}
    nodes_count = ppi_data.get("number_of_nodes", len(proteins))
    edges_count = ppi_data.get("number_of_edges", "N/A")
    exp_edges = ppi_data.get("expected_number_of_edges", "N/A")
    avg_degree = ppi_data.get("average_node_degree", "N/A")
    ppi_pval = ppi_data.get("p_value", "N/A")

    # 3. Parse Network Edges
    _, net_rows = parse_tsv(network_file) if network_file else ([], [])
    edges = []
    for r in net_rows:
        try:
            score_val = float(r.get("score", 0.4))
        except ValueError:
            score_val = 0.4
        edges.append({
            "source": r.get("preferredName_A", r.get("stringId_A", "")),
            "target": r.get("preferredName_B", r.get("stringId_B", "")),
            "score": score_val,
            "escore": float(r.get("escore", 0.0) or 0.0),
            "dscore": float(r.get("dscore", 0.0) or 0.0),
            "tscore": float(r.get("tscore", 0.0) or 0.0),
            "ascore": float(r.get("ascore", 0.0) or 0.0),
        })

    # If proteins list is empty but network rows exist, populate from edges
    if not proteins and edges:
        seen_nodes = set()
        for e in edges:
            for n in (e["source"], e["target"]):
                if n and n not in seen_nodes:
                    seen_nodes.add(n)
                    proteins.append({
                        "queryItem": n,
                        "preferredName": n,
                        "stringId": n,
                        "annotation": "Mapped from interaction network",
                        "ncbiTaxonId": "",
                        "taxonName": "",
                    })

    # 4. Parse Functional Enrichment
    _, enrich_rows = parse_tsv(enrichment_file) if enrichment_file else ([], [])
    enrichment_data = []
    categories_set = set()
    for r in enrich_rows:
        cat = r.get("category", "General")
        categories_set.add(cat)
        try:
            fdr_num = float(r.get("fdr", 1.0))
        except ValueError:
            fdr_num = 1.0
        try:
            pval_num = float(r.get("p_value", 1.0))
        except ValueError:
            pval_num = 1.0

        enrichment_data.append({
            "category": cat,
            "term": r.get("term", ""),
            "description": r.get("description", ""),
            "fdr": fdr_num,
            "p_value": pval_num,
            "geneCount": r.get("number_of_genes", ""),
            "inputGenes": r.get("inputGenes", r.get("preferredNames", "")),
        })

    enrichment_data.sort(key=lambda x: x["fdr"])

    # Prepare JSON payloads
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
        "enrichment": enrichment_data[:150],  # Keep top 150 terms for high-performance rendering
        "categories": sorted(list(categories_set)),
    }
    data_json = json.dumps(app_data)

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
    --accent-hover: #1d4ed8;
    --badge-bg: #eff6ff;
    --badge-text: #1d4ed8;
    --card-shadow: 0 1px 3px 0 rgb(0 0 0 / 0.1), 0 1px 2px -1px rgb(0 0 0 / 0.1);
    --table-header: #f1f5f9;
    --table-hover: #f8fafc;
    --bar-bg: #dbeafe;
    --bar-fill: #3b82f6;
    --node-fill: #3b82f6;
    --node-stroke: #1d4ed8;
    --edge-stroke: #94a3b8;
    --graph-bg: #f8fafc;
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
    --accent-hover: #60a5fa;
    --badge-bg: #1e293b;
    --badge-text: #93c5fd;
    --card-shadow: 0 1px 3px 0 rgb(0 0 0 / 0.3), 0 1px 2px -1px rgb(0 0 0 / 0.2);
    --table-header: #1e293b;
    --table-hover: #26334d;
    --bar-bg: #1e3a8a;
    --bar-fill: #60a5fa;
    --node-fill: #60a5fa;
    --node-stroke: #93c5fd;
    --edge-stroke: #475569;
    --graph-bg: #111827;
  }}

  * {{
    box-sizing: border-box;
    margin: 0;
    padding: 0;
  }}

  body {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    background-color: var(--bg-secondary);
    color: var(--text-primary);
    line-height: 1.5;
    padding: 1.5rem;
    transition: background-color 0.2s ease, color 0.2s ease;
  }}

  .dashboard-container {{
    max-width: 1440px;
    margin: 0 auto;
    display: flex;
    flex-direction: column;
    gap: 1.5rem;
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
    font-size: 0.875rem;
    color: var(--text-secondary);
    margin-top: 0.25rem;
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
    width: 2.5rem;
    height: 2.5rem;
  }}

  .theme-toggle-btn:hover {{
    background-color: var(--bg-secondary);
  }}

  .theme-toggle-btn svg {{
    width: 1.25rem;
    height: 1.25rem;
    fill: currentColor;
  }}

  /* Metrics Grid */
  .metrics-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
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
    font-size: 0.8rem;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--text-muted);
  }}

  .metric-value {{
    font-size: 1.6rem;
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
    gap: 1.5rem;
  }}

  @media (min-width: 1024px) {{
    .content-layout {{
      grid-template-columns: 1.15fr 0.85fr;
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
    background: rgba(255, 255, 255, 0.85);
    backdrop-filter: blur(4px);
    padding: 0.5rem 0.75rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    font-size: 0.8rem;
  }}

  [data-theme="dark"] .graph-controls {{
    background: rgba(31, 41, 55, 0.85);
  }}

  .score-slider-group {{
    display: flex;
    align-items: center;
    gap: 0.5rem;
  }}

  .score-slider-group input {{
    width: 100px;
  }}

  /* Protein Chips */
  .protein-chips {{
    display: flex;
    flex-wrap: wrap;
    gap: 0.5rem;
    max-height: 140px;
    overflow-y: auto;
    padding-right: 0.25rem;
  }}

  .protein-chip {{
    background-color: var(--badge-bg);
    color: var(--badge-text);
    border: 1px solid var(--border-color);
    padding: 0.25rem 0.6rem;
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

  /* Table Controls */
  .table-controls {{
    display: flex;
    flex-wrap: wrap;
    gap: 0.75rem;
    justify-content: space-between;
  }}

  .search-input, .category-select {{
    padding: 0.45rem 0.75rem;
    border-radius: 0.375rem;
    border: 1px solid var(--border-color);
    background-color: var(--bg-primary);
    color: var(--text-primary);
    font-size: 0.85rem;
  }}

  .search-input {{
    flex: 1;
    min-width: 180px;
  }}

  .btn-export {{
    padding: 0.45rem 0.75rem;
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

  tr:hover td {{
    background-color: var(--table-hover);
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

  /* Modal */
  .modal-overlay {{
    display: none;
    position: fixed;
    top: 0;
    left: 0;
    right: 0;
    bottom: 0;
    background-color: rgba(0, 0, 0, 0.5);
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
    max-width: 600px;
    width: 100%;
    max-height: 85vh;
    overflow-y: auto;
    padding: 1.5rem;
    display: flex;
    flex-direction: column;
    gap: 1rem;
    box-shadow: 0 20px 25px -5px rgb(0 0 0 / 0.2);
  }}

  .modal-header {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 1px solid var(--border-color);
    padding-bottom: 0.5rem;
  }}

  .close-btn {{
    background: transparent;
    border: none;
    font-size: 1.25rem;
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
      <p>STRING Database API v12.0 Interactive Analysis Suite</p>
    </div>
    <div class="header-controls">
      <button class="theme-toggle-btn" id="themeToggle" title="Toggle Light/Dark Theme" aria-label="Toggle Theme">
        <!-- Sun Icon -->
        <svg id="sunIcon" style="display:none;" viewBox="0 0 24 24">
          <path d="M12 7c-2.76 0-5 2.24-5 5s2.24 5 5 5 5-2.24 5-5-2.24-5-5-5zM2 13h2c.55 0 1-.45 1-1s-.45-1-1-1H2c-.55 0-1 .45-1 1s.45 1 1 1zm18 0h2c.55 0 1-.45 1-1s-.45-1-1-1h-2c-.55 0-1 .45-1 1s.45 1 1 1zM11 2v2c0 .55.45 1 1 1s1-.45 1-1V2c0-.55-.45-1-1-1s-1 .45-1 1zm0 18v2c0 .55.45 1 1 1s1-.45 1-1v-2c0-.55-.45-1-1-1s-1 .45-1 1zM5.99 4.58c-.39-.39-1.03-.39-1.41 0s-.39 1.03 0 1.41l1.06 1.06c.39.39 1.03.39 1.41 0s.39-1.03 0-1.41L5.99 4.58zm12.37 12.37c-.39-.39-1.03-.39-1.41 0s-.39 1.03 0 1.41l1.06 1.06c.39.39 1.03.39 1.41 0s.39-1.03 0-1.41l-1.06-1.06zm1.06-10.96c.39-.39.39-1.03 0-1.41s-1.03-.39-1.41 0l-1.06 1.06c-.39.39-.39 1.03 0 1.41s1.03.39 1.41 0l1.06-1.06zM7.05 18.36l-1.06 1.06c-.39.39-.39 1.03 0 1.41s1.03.39 1.41 0l1.06-1.06c.39-.39.39-1.03 0-1.41s-1.03-.39-1.41 0z"/>
        </svg>
        <!-- Moon Icon -->
        <svg id="moonIcon" viewBox="0 0 24 24">
          <path d="M12.3 2a10 10 0 0 0-.19 20 10.04 10.04 0 0 0 9.95-8.82 1 1 0 0 0-1.16-1.11 8.01 8.01 0 0 1-9.71-9.71 1 1 0 0 0-1.11-1.16A10.08 10.08 0 0 0 12.3 2z"/>
        </svg>
      </button>
    </div>
  </header>

  <!-- Metrics Grid -->
  <section class="metrics-grid">
    <div class="metric-card">
      <div class="metric-label">Mapped Proteins</div>
      <div class="metric-value">{nodes_count}</div>
      <div class="metric-subtext">Input Query Proteins</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Interactions (Edges)</div>
      <div class="metric-value">{edges_count}</div>
      <div class="metric-subtext">Expected: {exp_edges}</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">Average Node Degree</div>
      <div class="metric-value">{avg_degree}</div>
      <div class="metric-subtext">Interactions per protein</div>
    </div>
    <div class="metric-card">
      <div class="metric-label">PPI Enrichment P-Value</div>
      <div class="metric-value">{ppi_pval}</div>
      <div class="metric-subtext">Statistical Significance</div>
    </div>
  </section>

  <!-- Content Layout -->
  <main class="content-layout">
    
    <!-- Left: Interactive Network -->
    <div class="card">
      <div class="card-header">
        <h2>Protein Interaction Network</h2>
        <span class="category-pill" id="edgeCounter">0 Edges Displayed</span>
      </div>
      
      <div class="graph-wrapper">
        <canvas id="networkCanvas"></canvas>
        <div class="graph-controls">
          <div class="score-slider-group">
            <label for="scoreSlider">Min Confidence:</label>
            <input type="range" id="scoreSlider" min="400" max="900" step="50" value="400">
            <span id="scoreVal" style="font-family:monospace;font-weight:600;">0.400</span>
          </div>
          <button class="btn-export" id="btnResetView" style="padding:0.25rem 0.5rem;font-size:0.75rem;">Reset View</button>
        </div>
      </div>

      <div class="card-header" style="border-bottom:none; padding-bottom:0;">
        <h2>Seed Proteins ({len(proteins)})</h2>
      </div>
      <div class="protein-chips" id="proteinChips">
        <!-- Rendered via JS -->
      </div>
    </div>

    <!-- Right: Functional Enrichment -->
    <div class="card">
      <div class="card-header">
        <h2>Functional Enrichment</h2>
        <span class="category-pill" id="enrichmentCount">0 Terms</span>
      </div>

      <div class="table-controls">
        <input type="text" class="search-input" id="tableSearch" placeholder="Search pathways, GO terms...">
        <select class="category-select" id="categoryFilter">
          <option value="ALL">All Categories</option>
          <!-- Categories via JS -->
        </select>
        <button class="btn-export" id="btnExportCSV">Export CSV</button>
      </div>

      <div class="table-wrapper">
        <table id="enrichmentTable">
          <thead>
            <tr>
              <th>Category</th>
              <th>Term / Description</th>
              <th>FDR</th>
              <th>Genes</th>
            </tr>
          </thead>
          <tbody id="enrichmentTbody">
            <!-- Rows via JS -->
          </tbody>
        </table>
      </div>
    </div>

  </main>
</div>

<!-- Protein Detail Modal -->
<div class="modal-overlay" id="proteinModal">
  <div class="modal-content">
    <div class="modal-header">
      <h2 id="modalTitle">Protein Details</h2>
      <button class="close-btn" id="closeModal">&times;</button>
    </div>
    <div id="modalBody">
      <!-- Body via JS -->
    </div>
  </div>
</div>

<script>
  const appData = {data_json};

  // Theme Management
  const themeToggle = document.getElementById('themeToggle');
  const sunIcon = document.getElementById('sunIcon');
  const moonIcon = document.getElementById('moonIcon');

  function initTheme() {{
    const savedTheme = localStorage.getItem('string_theme') || (window.matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light');
    applyTheme(savedTheme);
  }}

  function applyTheme(theme) {{
    if (theme === 'dark') {{
      document.documentElement.setAttribute('data-theme', 'dark');
      sunIcon.style.display = 'block';
      moonIcon.style.display = 'none';
    }} else {{
      document.documentElement.removeAttribute('data-theme');
      sunIcon.style.display = 'none';
      moonIcon.style.display = 'block';
    }}
    localStorage.setItem('string_theme', theme);
  }}

  themeToggle.addEventListener('click', () => {{
    const currentTheme = document.documentElement.getAttribute('data-theme') === 'dark' ? 'dark' : 'light';
    applyTheme(currentTheme === 'dark' ? 'light' : 'dark');
  }});

  initTheme();

  // Render Seed Protein Chips
  const proteinChipsContainer = document.getElementById('proteinChips');
  appData.proteins.forEach(p => {{
    const chip = document.createElement('button');
    chip.className = 'protein-chip';
    chip.textContent = p.preferredName;
    chip.title = p.annotation || p.stringId;
    chip.addEventListener('click', () => showProteinModal(p));
    proteinChipsContainer.appendChild(chip);
  }});

  // Render Categories Dropdown
  const catFilter = document.getElementById('categoryFilter');
  appData.categories.forEach(cat => {{
    const opt = document.createElement('option');
    opt.value = cat;
    opt.textContent = cat;
    catFilter.appendChild(opt);
  }});

  // Render Enrichment Table
  const tbody = document.getElementById('enrichmentTbody');
  const searchInput = document.getElementById('tableSearch');
  const countLabel = document.getElementById('enrichmentCount');
  let currentFilteredTerms = [];

  function renderTable() {{
    const query = searchInput.value.toLowerCase().trim();
    const selectedCat = catFilter.value;

    currentFilteredTerms = appData.enrichment.filter(item => {{
      const matchCat = (selectedCat === 'ALL' || item.category === selectedCat);
      const matchQuery = (!query || 
        item.description.toLowerCase().includes(query) || 
        item.term.toLowerCase().includes(query) ||
        item.inputGenes.toLowerCase().includes(query)
      );
      return matchCat && matchQuery;
    }});

    countLabel.textContent = `${{currentFilteredTerms.length}} Terms`;
    tbody.innerHTML = '';

    if (currentFilteredTerms.length === 0) {{
      tbody.innerHTML = '<tr><td colspan="4" style="text-align:center;color:var(--text-muted);padding:2rem;">No matching enrichment terms found.</td></tr>';
      return;
    }}

    currentFilteredTerms.slice(0, 100).forEach(item => {{
      const tr = document.createElement('tr');
      const fdrVal = item.fdr;
      const fdrStr = fdrVal < 0.001 ? fdrVal.toExponential(2) : fdrVal.toFixed(4);
      const logP = Math.min(Math.max(-Math.log10(fdrVal || 1e-30), 1), 30);
      const barWidth = Math.min((logP / 30) * 100, 100);

      tr.innerHTML = `
        <td><span class="category-pill">${{escapeHtml(item.category)}}</span></td>
        <td>
          <strong>${{escapeHtml(item.description)}}</strong><br>
          <small style="color:var(--text-muted);">${{escapeHtml(item.term)}}</small>
        </td>
        <td>
          <div class="fdr-bar-container">
            <span style="font-family:monospace;min-width:55px;">${{fdrStr}}</span>
            <div class="fdr-bar" style="width:${{barWidth}}px;" title="-log10(FDR): ${{logP.toFixed(1)}}"></div>
          </div>
        </td>
        <td style="font-size:0.8rem;color:var(--text-secondary);max-width:180px;word-break:break-word;">
          ${{escapeHtml(item.inputGenes)}}
        </td>
      `;
      tbody.appendChild(tr);
    }});
  }}

  searchInput.addEventListener('input', renderTable);
  catFilter.addEventListener('change', renderTable);
  renderTable();

  // Export CSV
  document.getElementById('btnExportCSV').addEventListener('click', () => {{
    if (!currentFilteredTerms.length) return;
    let csv = 'Category,Term,Description,FDR,P_Value,Genes\\n';
    currentFilteredTerms.forEach(r => {{
      csv += `"${{r.category}}","${{r.term}}","${{r.description.replace(/"/g, '""')}}",${{r.fdr}},${{r.p_value}},"${{r.inputGenes}}"\\n`;
    }});
    const blob = new Blob([csv], {{ type: 'text/csv;charset=utf-8;' }});
    const url = URL.createObjectURL(blob);
    const link = document.createElement('a');
    link.href = url;
    link.setAttribute('download', 'functional_enrichment.csv');
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
  }});

  // Modal Dialog
  const modal = document.getElementById('proteinModal');
  const modalTitle = document.getElementById('modalTitle');
  const modalBody = document.getElementById('modalBody');
  const closeModal = document.getElementById('closeModal');

  function showProteinModal(protein) {{
    modalTitle.textContent = `${{protein.preferredName}} (${{protein.taxonName || 'Taxon ' + protein.ncbiTaxonId}})`;
    modalBody.innerHTML = `
      <p><strong>STRING ID:</strong> <code>${{escapeHtml(protein.stringId)}}</code></p>
      <p><strong>Query Symbol:</strong> ${{escapeHtml(protein.queryItem)}}</p>
      <div style="margin-top:0.75rem;">
        <strong>Functional Description:</strong>
        <p style="margin-top:0.25rem;color:var(--text-secondary);font-size:0.9rem;line-height:1.6;">
          ${{escapeHtml(protein.annotation || 'No detailed annotation provided.')}}
        </p>
      </div>
    `;
    modal.classList.add('active');
  }}

  closeModal.addEventListener('click', () => modal.classList.remove('active'));
  modal.addEventListener('click', (e) => {{
    if (e.target === modal) modal.classList.remove('active');
  }});

  function escapeHtml(str) {{
    if (!str) return '';
    return String(str).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  }}

  // ------------------------------------------------------------------
  // Interactive Physics-Based Network Graph
  // ------------------------------------------------------------------
  const canvas = document.getElementById('networkCanvas');
  const ctx = canvas.getContext('2d');
  const scoreSlider = document.getElementById('scoreSlider');
  const scoreVal = document.getElementById('scoreVal');
  const edgeCounter = document.getElementById('edgeCounter');
  const btnResetView = document.getElementById('btnResetView');

  let nodes = [];
  let links = [];
  let transform = {{ x: 0, y: 0, scale: 1 }};
  let draggedNode = null;
  let isPanning = false;
  let startPan = {{ x: 0, y: 0 }};

  function resizeGraphView() {{
    const rect = canvas.parentElement.getBoundingClientRect();
    canvas.width = rect.width;
    canvas.height = rect.height;
    if (nodes.length === 0) initGraph();
  }}

  window.addEventListener('resize', resizeGraphView);

  function initGraph() {{
    const w = canvas.width || 700;
    const h = canvas.height || 520;
    transform = {{ x: w / 2, y: h / 2, scale: 0.85 }};

    const nodeMap = new Map();
    const count = appData.proteins.length || 1;
    const initialRadius = Math.min(w, h) * 0.38;

    appData.proteins.forEach((p, idx) => {{
      const angle = (idx / count) * 2 * Math.PI;
      const node = {{
        id: p.preferredName,
        data: p,
        x: Math.cos(angle) * initialRadius + (Math.random() - 0.5) * 30,
        y: Math.sin(angle) * initialRadius + (Math.random() - 0.5) * 30,
        vx: 0,
        vy: 0,
        radius: 22,
      }};
      nodes.push(node);
      nodeMap.set(p.preferredName, node);
    }});

    updateLinks();
  }}

  function updateLinks() {{
    const minScore = parseFloat(scoreSlider.value) / 1000.0;
    scoreVal.textContent = minScore.toFixed(3);

    const nodeMap = new Map(nodes.map(n => [n.id, n]));
    links = [];
    appData.edges.forEach(e => {{
      if (e.score >= minScore) {{
        const source = nodeMap.get(e.source);
        const target = nodeMap.get(e.target);
        if (source && target) {{
          links.push({{ source, target, score: e.score }});
        }}
      }}
    }});
    edgeCounter.textContent = `${{links.length}} Edges Displayed`;
  }}

  scoreSlider.addEventListener('input', updateLinks);
  btnResetView.addEventListener('click', () => {{
    transform = {{ x: canvas.width / 2, y: canvas.height / 2, scale: 0.85 }};
  }});

  // Enhanced Physics Simulation with Anti-Overlap and Open Layout
  function simulate() {{
    const damping = 0.88;
    const repulsion = 14000;
    const springLength = 175;
    const springK = 0.012;
    const minDistance = 50; // Hard minimum separation between node centers

    // Global Coulomb Repulsion
    for (let i = 0; i < nodes.length; i++) {{
      for (let j = i + 1; j < nodes.length; j++) {{
        const dx = nodes[j].x - nodes[i].x;
        const dy = nodes[j].y - nodes[i].y;
        const distSq = dx * dx + dy * dy;
        const dist = Math.sqrt(distSq) || 1;

        // Hard collision resolution
        if (dist < minDistance) {{
          const overlap = (minDistance - dist) * 0.5;
          const nx = (dx / dist) * overlap;
          const ny = (dy / dist) * overlap;
          nodes[i].x -= nx;
          nodes[i].y -= ny;
          nodes[j].x += nx;
          nodes[j].y += ny;
        }}

        // Smooth distance repulsion
        const force = repulsion / Math.max(distSq, 400);
        const fx = (dx / dist) * force;
        const fy = (dy / dist) * force;
        nodes[i].vx -= fx;
        nodes[i].vy -= fy;
        nodes[j].vx += fx;
        nodes[j].vy += fy;
      }}
    }}

    // Spring Attraction along Edges
    links.forEach(link => {{
      const dx = link.target.x - link.source.x;
      const dy = link.target.y - link.source.y;
      const dist = Math.sqrt(dx * dx + dy * dy) || 1;
      const force = (dist - springLength) * springK * link.score;
      const fx = (dx / dist) * force;
      const fy = (dy / dist) * force;
      link.source.vx += fx;
      link.source.vy += fy;
      link.target.vx -= fx;
      link.target.vy -= fy;
    }});

    // Gentle Center Gravity and Velocity Integration
    nodes.forEach(n => {{
      n.vx -= n.x * 0.0012;
      n.vy -= n.y * 0.0012;
      if (n !== draggedNode) {{
        n.x += n.vx;
        n.y += n.vy;
      }}
      n.vx *= damping;
      n.vy *= damping;
    }});
  }}

  // Graph Render Loop
  function draw() {{
    ctx.clearRect(0, 0, canvas.width, canvas.height);

    ctx.save();
    ctx.translate(transform.x, transform.y);
    ctx.scale(transform.scale, transform.scale);

    const isDark = document.documentElement.getAttribute('data-theme') === 'dark';
    const edgeColor = isDark ? 'rgba(148, 163, 184, 0.35)' : 'rgba(100, 116, 139, 0.35)';
    const nodeFill = isDark ? '#3b82f6' : '#2563eb';
    const nodeStroke = isDark ? '#93c5fd' : '#1d4ed8';
    const textColor = isDark ? '#f9fafb' : '#0f172a';

    // Draw links
    links.forEach(link => {{
      ctx.beginPath();
      ctx.moveTo(link.source.x, link.source.y);
      ctx.lineTo(link.target.x, link.target.y);
      ctx.strokeStyle = edgeColor;
      ctx.lineWidth = Math.max(1, (link.score - 0.3) * 3);
      ctx.stroke();
    }});

    // Draw nodes
    nodes.forEach(n => {{
      ctx.beginPath();
      ctx.arc(n.x, n.y, n.radius, 0, Math.PI * 2);
      ctx.fillStyle = nodeFill;
      ctx.fill();
      ctx.strokeStyle = (n === draggedNode) ? '#f59e0b' : nodeStroke;
      ctx.lineWidth = (n === draggedNode) ? 3 : 2;
      ctx.stroke();

      // Centered Label inside Node
      ctx.fillStyle = '#ffffff';
      ctx.font = '700 10.5px -apple-system, BlinkMacSystemFont, sans-serif';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.fillText(n.id, n.x, n.y);
    }});

    ctx.restore();

    simulate();
    requestAnimationFrame(draw);
  }}

  // Mouse / Drag Interactions
  function getMousePos(e) {{
    const rect = canvas.getBoundingClientRect();
    return {{
      x: (e.clientX - rect.left - transform.x) / transform.scale,
      y: (e.clientY - rect.top - transform.y) / transform.scale,
      screenX: e.clientX - rect.left,
      screenY: e.clientY - rect.top,
    }};
  }}

  canvas.addEventListener('mousedown', (e) => {{
    const pos = getMousePos(e);
    draggedNode = nodes.find(n => {{
      const dx = n.x - pos.x;
      const dy = n.y - pos.y;
      return Math.sqrt(dx * dx + dy * dy) <= n.radius;
    }});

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
    transform.scale = Math.min(Math.max(transform.scale * zoomFactor, 0.3), 3.0);
  }}, {{ passive: false }});

  canvas.addEventListener('click', (e) => {{
    const pos = getMousePos(e);
    const clicked = nodes.find(n => {{
      const dx = n.x - pos.x;
      const dy = n.y - pos.y;
      return Math.sqrt(dx * dx + dy * dy) <= n.radius;
    }});
    if (clicked && clicked.data) {{
      showProteinModal(clicked.data);
    }}
  }});

  // Start Application
  resizeGraphView();
  draw();
</script>
</body>
</html>
"""
