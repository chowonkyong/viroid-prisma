#!/usr/bin/env python3
"""Viroid PRISMA analysis — consolidated single-file pipeline.

Consolidated 2026-12-11 from 14 original scripts in
``~/workspace/work/viroid-scripts-original/`` (4,300 lines total) into this
one file. One argparse subcommand per original step, plus ``check`` (NEW)
and ``all``.

    download  01_download_viroids.py        Entrez download + GenBank parse
    filter    02_filter_prisma.py           PRISMA screening (+ICTV map, see below)
    recover   03_recover_metadata.py        host/country/year recovery (regex + links)
    analyze   04_analyze_tables.py          PRISMA/recovery/taxa/top-distribution tables
    Manuscript figure numbering (reordered 2026-12-17; commands match the
    manuscript citation order):
    fig01     Figure 1  PRISMA flow + completeness
    fig02     Figure 2  metadata recovery gains
    fig03     Figure 3  recovery provenance by field
    fig04     Figure 4  top taxa / top hosts
    fig05     Figure 5  time, country, length, lag (6 panels)
    fig06     Figure 6  taxon by year, lag, isolation sources, growth
    fig07     Figure 7  world map only
    fig08     Figure 8  country, host, region, time (+ diversity TSV)
    fig09     Figure 9  country and host diversity (needs fig08 TSV)
    fig10     Figure 10 record count vs unique taxa
    fig11     Figure 11 flow: top taxa -> top hosts -> top sample countries
    (Internal function names keep the original script numbering; only the
    CLI commands and output filenames follow the manuscript.)
    tables    13_export_manuscript_tables.py  manuscript Tables 1-3 + Supplementary XLSX
    check     [NEW] runs scripts/audit_numbers.py on results_summary.json
    all       full chain: download -> filter -> recover -> analyze
              -> fig01..fig11 -> tables

Rule followed throughout (same as prisma.py): **preserve original logic
exactly; only deduplicate shared helpers and parameterize hardcoded paths
and numbers**. Fixes and additions are marked ``[NEW]`` and listed in
``PRISMA_VIROID_NOTES.md``.

Originals preserved (untouched) in ~/workspace/work/viroid-scripts-original/.
``apply_ictv_map.py`` was a patch script that injected the ICTV map into
02_filter_prisma.py; the injection had already been applied (the filter file
already contains the map, plus two extra entries), so the patch script is
retired here and its map is absorbed as a shared constant. See notes §2.

Viroid specifics (see also config/config-viroid.yaml):
- No single reference accession and no species-identity gate: viroids span
  many species/families, so ``filter --species-gate`` does NOT exist here.
- Length window 100-2,000 nt comes from the viroid manuscript and is read
  from --config (min_seq_length / max_seq_length). The 100 nt lower bound
  admits fragments (manuscript minima 110 nt, 172 nt) — re-examine before
  submission; see notes §5.
- The manuscript records NO NCBI query string or retrieval date. The
  download default term is the original script's "Viroids[Organism]", but
  ``download`` prints a prominent warning and records the query/date used
  in the log; fill in config ncbi_query / retrieval_date before running.
- RETMAX_SEARCH = 10,000 in the original download. The manuscript's initial
  n = 10,000 therefore almost certainly equals the retrieval cap, not a
  census; fig01 annotates "(retmax cap = 10,000)" when n_identified == retmax.
"""
import argparse
import csv
import json
import os
import re
import statistics
import subprocess
import sys
import time

import numpy as np  # required by fig04/fig06/fig07 (original scripts imported it)import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

# ---------------------------------------------------------------------------
# Defaults (originals used cwd-relative bare filenames; default base dir "."
# preserves that behaviour exactly — run from the data directory, as before)
# ---------------------------------------------------------------------------
DEFAULT_BASE_DIR = Path(".")
DEFAULT_QUERY = "Viroids[Organism]"
DEFAULT_RETMAX = 100000  # raised 2026-12-14: 10,000 was a cap, not a census
DEFAULT_BATCH_SIZE = 100
DEFAULT_MIN_SEQ_LENGTH = 100
DEFAULT_MAX_SEQ_LENGTH = 2000
DEFAULT_YEAR_MIN = 1950
DEFAULT_YEAR_MAX = 2026
DEFAULT_LAG_MIN = -5
DEFAULT_LAG_MAX = 40
LEN_PANEL_CAP_NT = 500  # fig04 panel C shows lengths <= 500 nt (original choice)

# Simplified continent polygons (same set as prisma.py fig03) — used by fig05
# only when geopandas / cartopy / basemap / Natural Earth GeoJSON are all
# unavailable. [NEW] The original raised RuntimeError in that case.
FALLBACK_CONTINENTS = [
    [(-168, 65), (-140, 70), (-125, 72), (-95, 74), (-80, 65), (-82, 52), (-65, 47), (-75, 35),
     (-82, 25), (-97, 26), (-96, 19), (-84, 10), (-78, 8), (-85, 12), (-105, 20), (-115, 32),
     (-125, 48), (-150, 60)],
    [(-52, 60), (-42, 60), (-20, 72), (-25, 82), (-55, 82), (-70, 76)],
    [(-80, 10), (-62, 11), (-50, 1), (-35, -6), (-38, -15), (-48, -28), (-55, -35), (-66, -46),
     (-73, -54), (-75, -45), (-71, -30), (-78, -10), (-81, -4)],
    [(-10, 36), (-9, 43), (-2, 48), (-5, 58), (5, 61), (10, 58), (20, 55), (28, 60),
     (30, 70), (42, 68), (55, 65), (50, 46), (38, 45), (28, 41), (24, 37), (15, 38),
     (12, 44), (3, 43), (-5, 36)],
    [(-17, 15), (-16, 28), (-6, 36), (11, 37), (12, 32), (25, 32), (33, 30), (43, 12),
     (51, 11), (41, -2), (40, -15), (35, -24), (28, -33), (18, -34), (14, -22), (12, -6),
     (9, 4), (2, 6), (-8, 5)],
    [(35, 39), (38, 45), (50, 46), (55, 65), (70, 72), (105, 76), (140, 72), (170, 66),
     (162, 58), (142, 53), (135, 43), (129, 35), (122, 40), (122, 31), (110, 20), (104, 9),
     (98, 16), (90, 22), (80, 8), (72, 20), (60, 25), (56, 26), (48, 30), (36, 32)],
    [(130, 31), (132, 33), (136, 35), (140, 35), (141, 41), (145, 44), (140, 43), (137, 37)],
    [(114, -22), (122, -17), (131, -12), (136, -15), (142, -11), (146, -18), (153, -28),
     (150, -37), (140, -38), (131, -32), (115, -34)],
]

MISSING_TOKENS = {
    "na", "n/a", "none", "null", "unknown", "unassigned",
    "not collected", "missing", "undetermined", ".", "-",
}

# Approximate country centroids (lon, lat) for the fig05 world-map markers.
# [NEW] The original 09 script relied on a map backend for placement; these
# centroids are used by the cartopy/fallback paths and for marker overlay.
COUNTRY_LONLAT = {
    "USA": (-98.35, 39.50), "United States": (-98.35, 39.50),
    "China": (104.20, 35.86), "Japan": (138.25, 36.20),
    "South Korea": (127.98, 36.35), "Korea": (127.98, 36.35),
    "India": (78.96, 20.59), "Spain": (-3.75, 40.46), "Italy": (12.83, 42.83),
    "France": (2.21, 46.23), "Germany": (10.45, 51.17),
    "Netherlands": (5.29, 52.13), "Belgium": (4.47, 50.50),
    "United Kingdom": (-3.44, 55.36), "UK": (-3.44, 55.36),
    "Russia": (105.32, 61.52), "Turkey": (35.24, 38.96), "Turkiye": (35.24, 38.96),
    "Iran": (53.69, 32.43), "Israel": (34.85, 31.05), "Egypt": (30.80, 26.82),
    "Morocco": (-7.09, 31.79), "Tunisia": (9.54, 33.89), "Algeria": (1.66, 28.03),
    "Nigeria": (8.68, 9.08), "Kenya": (37.91, -0.02), "South Africa": (22.94, -30.56),
    "Brazil": (-51.93, -14.24), "Mexico": (-102.55, 23.63),
    "Canada": (-106.35, 56.13), "Argentina": (-63.62, -38.42),
    "Chile": (-70.67, -35.68), "Peru": (-75.02, -9.19), "Colombia": (-74.30, 4.57),
    "Australia": (133.78, -25.27), "New Zealand": (167.89, -41.84),
    "Philippines": (121.77, 12.88), "Thailand": (100.99, 15.87),
    "Vietnam": (108.28, 14.06), "Indonesia": (113.92, -0.79),
    "Malaysia": (101.98, 4.21), "Pakistan": (69.35, 30.38),
    "Bangladesh": (90.36, 23.68), "Sri Lanka": (80.77, 7.87),
    "Nepal": (84.12, 28.39), "Taiwan": (120.96, 23.70),
    "Greece": (23.88, 38.27), "Portugal": (-8.22, 39.40),
    "Poland": (19.15, 51.92), "Czech Republic": (15.47, 49.82),
    "Czechia": (15.47, 49.82), "Hungary": (19.50, 47.16),
    "Romania": (24.97, 45.94), "Bulgaria": (25.49, 42.73),
    "Ukraine": (31.58, 48.38), "Belarus": (27.95, 53.71),
    "Austria": (14.12, 47.52), "Switzerland": (8.23, 46.82),
    "Denmark": (9.50, 56.26), "Sweden": (18.64, 60.13), "Norway": (8.47, 64.47),
    "Finland": (25.75, 61.92), "Ireland": (-8.24, 53.41),
    "Iceland": (-18.64, 64.96), "Croatia": (15.20, 45.10),
    "Serbia": (21.01, 44.02), "Slovenia": (14.99, 46.15),
    "Lithuania": (23.88, 55.17), "Latvia": (24.60, 56.88), "Estonia": (24.75, 58.60),
    "Georgia": (43.36, 42.32), "Armenia": (45.04, 40.07), "Azerbaijan": (47.58, 40.14),
    "Kazakhstan": (66.92, 48.02), "Uzbekistan": (64.59, 41.38),
    "Saudi Arabia": (45.08, 24.78), "Jordan": (36.51, 30.59),
    "Lebanon": (35.86, 33.85), "Syria": (38.00, 34.80), "Iraq": (44.36, 33.22),
    "Yemen": (48.52, 15.55), "Oman": (55.98, 21.47),
    "United Arab Emirates": (54.37, 24.35), "UAE": (54.37, 24.35),
    "Qatar": (51.18, 25.35), "Kuwait": (47.48, 29.31),
    "Ethiopia": (40.49, 9.15), "Ghana": (-1.02, 7.95), "Senegal": (-14.45, 14.50),
    "Ivory Coast": (-5.28, 7.54), "Côte d'Ivoire": (-5.28, 7.54),
    "Cameroon": (12.35, 7.37), "DR Congo": (21.76, -4.04),
    "Tanzania": (34.89, -6.37), "Uganda": (32.29, 1.37),
    "Zambia": (27.85, -13.13), "Zimbabwe": (29.86, -19.02),
    "Madagascar": (46.87, -18.77), "Mauritius": (57.55, -20.35),
    "Cuba": (-79.56, 21.52), "Jamaica": (-77.30, 18.11),
    "Dominican Republic": (-70.16, 18.74), "Puerto Rico": (-66.59, 18.22),
    "Costa Rica": (-83.75, 9.75), "Panama": (-80.78, 8.54),
    "Guatemala": (-90.23, 15.78), "Honduras": (-86.85, 15.20),
    "El Salvador": (-88.90, 13.79), "Nicaragua": (-85.00, 12.87),
    "Ecuador": (-78.18, -1.83), "Bolivia": (-63.59, -16.29),
    "Paraguay": (-58.44, -23.44), "Uruguay": (-55.77, -32.52),
    "Venezuela": (-66.59, 6.42), "Guyana": (-58.93, 4.86),
    "Suriname": (-56.03, 3.92), "French Guiana": (-53.13, 3.93),
    "Mongolia": (105.00, 46.86), "Myanmar": (95.96, 21.92),
    "Cambodia": (104.92, 12.57), "Laos": (102.50, 19.86),
    "Brunei": (114.73, 4.53), "Singapore": (103.82, 1.35),
    "North Korea": (127.51, 40.34), "Hong Kong": (114.17, 22.32),
    "Macau": (113.54, 22.20), "Fiji": (178.07, -17.71),
    "Papua New Guinea": (143.96, -6.31), "Samoa": (-171.75, -13.76),
    "Tonga": (-175.20, -21.18), "Vanuatu": (166.96, -15.38),
    "Solomon Islands": (160.06, -9.65), "Micronesia": (152.78, 7.50),
    "Palau": (134.58, 7.50), "Marshall Islands": (171.38, 7.13),
    "Kiribati": (-157.00, 1.87), "Tuvalu": (179.20, -7.11),
    "Nauru": (166.92, -0.52),
}

# Continent/region assignment for fig06 panel D and the diversity table.
# [NEW] The original 10 script grouped countries into regions; the exact
# grouping was re-created from the figure's region labels.
_REGION_MAP = {
    "Europe": {
        "Spain", "Italy", "France", "Germany", "Netherlands", "Belgium",
        "United Kingdom", "UK", "Russia", "Turkey", "Turkiye", "Greece",
        "Portugal", "Poland", "Czech Republic", "Czechia", "Hungary",
        "Romania", "Bulgaria", "Ukraine", "Belarus", "Austria", "Switzerland",
        "Denmark", "Sweden", "Norway", "Finland", "Ireland", "Iceland",
        "Croatia", "Serbia", "Slovenia", "Lithuania", "Latvia", "Estonia",
        "Georgia", "Armenia", "Azerbaijan",
    },
    "Asia": {
        "China", "Japan", "South Korea", "Korea", "India", "Philippines",
        "Thailand", "Vietnam", "Indonesia", "Malaysia", "Pakistan",
        "Bangladesh", "Sri Lanka", "Nepal", "Taiwan", "Mongolia", "Myanmar",
        "Cambodia", "Laos", "Brunei", "Singapore", "North Korea", "Hong Kong",
        "Macau", "Kazakhstan", "Uzbekistan",
    },
    "Middle East": {
        "Iran", "Israel", "Jordan", "Lebanon", "Syria", "Iraq", "Yemen",
        "Oman", "United Arab Emirates", "UAE", "Qatar", "Kuwait",
        "Saudi Arabia",
    },
    "Africa": {
        "Egypt", "Morocco", "Tunisia", "Algeria", "Nigeria", "Kenya",
        "South Africa", "Ethiopia", "Ghana", "Senegal", "Ivory Coast",
        "Côte d'Ivoire", "Cameroon", "DR Congo", "Tanzania", "Uganda",
        "Zambia", "Zimbabwe", "Madagascar", "Mauritius",
    },
    "North America": {
        "USA", "United States", "Canada", "Mexico", "Cuba", "Jamaica",
        "Dominican Republic", "Puerto Rico", "Costa Rica", "Panama",
        "Guatemala", "Honduras", "El Salvador", "Nicaragua",
    },
    "South America": {
        "Brazil", "Argentina", "Chile", "Peru", "Colombia", "Ecuador",
        "Bolivia", "Paraguay", "Uruguay", "Venezuela", "Guyana", "Suriname",
        "French Guiana",
    },
    "Oceania": {
        "Australia", "New Zealand", "Fiji", "Papua New Guinea", "Samoa",
        "Tonga", "Vanuatu", "Solomon Islands", "Micronesia", "Palau",
        "Marshall Islands", "Kiribati", "Tuvalu", "Nauru",
    },
}


def assign_region(country: str) -> str:
    """Map a standardized country name to a continent/region label."""
    c = (country or "").strip()
    for region, members in _REGION_MAP.items():
        if c in members:
            return region
    return "Other" if c and c != "Unknown" else "Unknown"


# ---------------------------------------------------------------------------
# Context: base dir + config
# ---------------------------------------------------------------------------
class Ctx:
    """Resolved run context: base dir and viroid config values."""

    def __init__(self, base_dir: Path, config: Optional[dict] = None, email: Optional[str] = None):
        self.base_dir = Path(base_dir)
        cfg = dict(config or {})
        self.min_seq_length = int(cfg.get("min_seq_length") or DEFAULT_MIN_SEQ_LENGTH)
        self.max_seq_length = int(cfg.get("max_seq_length") or DEFAULT_MAX_SEQ_LENGTH)
        # Download: config ncbi_query wins if set; otherwise the original default.
        self.query = str(cfg.get("ncbi_query") or DEFAULT_QUERY)
        self.query_from_config = bool(cfg.get("ncbi_query"))
        self.retrieval_date = str(cfg.get("retrieval_date") or "")
        self.retmax = int(cfg.get("retmax") or DEFAULT_RETMAX)
        self.email = str(email or cfg.get("email") or os.environ.get("NCBI_EMAIL", "") or "")
        self.year_min = int(cfg.get("year_min") or DEFAULT_YEAR_MIN)
        self.year_max = int(cfg.get("year_max") or DEFAULT_YEAR_MAX)
        self.lag_min = int(cfg.get("lag_min") or DEFAULT_LAG_MIN)
        self.lag_max = int(cfg.get("lag_max") or DEFAULT_LAG_MAX)
        self.len_panel_cap = int(cfg.get("len_panel_cap_nt") or LEN_PANEL_CAP_NT)

    def path(self, name: str) -> Path:
        return self.base_dir / name


def load_config(path: Optional[str]) -> dict:
    """Load a flat YAML config (same format as viral-pipeline/config/*.yaml).

    If no path is given, auto-discovers config/config-viroid.yaml next to
    this file (when present); otherwise returns {} and defaults apply.
    """
    if not path:
        auto = Path(__file__).resolve().parent / "config" / "config-viroid.yaml"
        if auto.exists():
            path = str(auto)
        else:
            return {}
    text = Path(path).read_text(encoding="utf-8")
    try:
        import yaml
        data = yaml.safe_load(text) or {}
        return {str(k): v for k, v in data.items()}
    except ImportError:
        pass
    out: dict = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if ":" in line:
            key, _, val = line.partition(":")
            val = val.strip().strip('"').strip("'")
            if val == "":
                out[key.strip()] = ""
                continue
            try:
                val = int(val)
            except ValueError:
                try:
                    val = float(val)
                except ValueError:
                    pass
            out[key.strip()] = val
    return out


def setup_logger(base_dir: Path, log_file: str, name: str):
    """One logger factory (same as prisma.py)."""
    import logging
    base_dir.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(base_dir / log_file, encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


# ---------------------------------------------------------------------------
# Shared helpers (deduplicated; were copy-pasted across the originals)
# ---------------------------------------------------------------------------
def norm_str(val) -> str:
    """'' for missing/placeholder tokens (fig01/03/04/10/11 shared rule)."""
    s = (val or "").strip() if isinstance(val, str) else ("" if val is None else str(val).strip())
    if not s or s.lower() in MISSING_TOKENS:
        return ""
    return s


def is_known(val) -> bool:
    return bool(norm_str(val))


def parse_int(val, default=None):
    s = norm_str(val)
    if not s:
        return default
    try:
        return int(float(s))
    except ValueError:
        return default


def parse_float(val, default=0.0):
    s = (val or "").strip().replace(",", "").replace("%", "") if isinstance(val, str) else ""
    try:
        return float(s)
    except ValueError:
        return default


def parse_year_bounded(val, year_min: int, year_max: int):
    """Year in [year_min, year_max] or None (fig04 parse_year, parameterized)."""
    s = norm_str(val)
    if not s:
        return None
    if len(s) >= 4 and s[:4].isdigit():
        y = int(s[:4])
        if year_min <= y <= year_max:
            return y
    try:
        y = int(float(s))
        if year_min <= y <= year_max:
            return y
    except ValueError:
        pass
    return None


def is_nb_flag(val: str) -> bool:
    s = (val or "").strip().lower()
    return s in {"true", "1", "yes", "y", "nb"}


def is_nb_row(row: dict) -> bool:
    """fig01 is_nb: flag column, else eff_host/raw_host text contains N. benthamiana."""
    if is_nb_flag(row.get("is_model_host_nb", "")):
        return True
    eh = (row.get("eff_host") or "").strip().lower()
    rh = (row.get("raw_host") or "").strip().lower()
    return ("nicotiana benthamiana" in eh) or ("nicotiana benthamiana" in rh)


def clean_label(val: str, fallback: str = "Unassigned") -> str:
    """fig02 clean_label: missing tokens -> fallback."""
    s = (val or "").strip()
    if not s or s.lower() in {"na", "n/a", "none", "null", "unknown", "unassigned"}:
        return fallback
    return s


# Non-host text fragments that the generic binomial extractor in match_host
# can emit as eff_host (e.g. "Agents for", "Modified gene"). They are
# filtered at the figure stage only, so headline recovery counts and the
# recovered TSV are unchanged and recover does not need to be rerun.
NON_HOST_PATTERNS = [
    r"^agents?\b",
    r"^modified\b",
    r"^synthetic\b",
    r"^cloning\b",
    r"\bplasmid\b",
    r"^environmental\b",
    r"^metagenom",
    r"^unclassified\b",
    r"^unknown\b",
]


def is_non_host_label(label: str) -> bool:
    txt = (label or "").strip().lower()
    if not txt or txt == "unassigned":
        return True
    return any(re.search(pat, txt) for pat in NON_HOST_PATTERNS)


def format_italic(text: str) -> str:
    """fig05/fig08 regex version: italicize binomial-looking spans in a string."""
    s = str(text).strip()
    if not s:
        return s

    def _to_mathit(match):
        inner = match.group(0).replace(" ", r"\ ")
        return rf"$\mathit{{{inner}}}$"

    return re.sub(r"\b[A-Z][a-z]+(?:\s+[a-z0-9\-\.]+){1,4}", _to_mathit, s)


def format_italic_simple(label: str) -> str:
    """fig02 version: whole label in mathit when it has >= 2 words."""
    safe = label.replace("$", "").replace("{", "").replace("}", "")
    parts = safe.split()
    if len(parts) >= 2 and safe not in {"Unassigned", "Other / Unassigned"}:
        # "spp." / "sp." stay roman: Citrus spp., Prunus spp.
        if parts[-1] in {"spp.", "sp."}:
            joined = r"\ ".join(parts[:-1])
            return rf"$\mathit{{{joined}}}$ {parts[-1]}"
        joined = r"\ ".join(parts)
        return rf"$\mathit{{{joined}}}$"
    return safe


def short_taxon(label: str) -> str:
    """fig10/fig11: 'Genus species' -> 'G. species'."""
    parts = label.split()
    if len(parts) >= 2 and not label.lower().endswith(("viroid", "rna", "associated viroid")):
        return f"{parts[0][0]}. {parts[1]}"
    return label


def format_sci(text: str) -> str:
    """fig10/fig11: scientific name -> mathit, 'spp.' handled specially."""
    safe = text.replace("$", "").replace("{", "").replace("}", "").strip()
    if safe.endswith(" spp."):
        genus = safe[:-5].strip().replace(" ", r"\,")
        return rf"$\mathit{{{genus}}}\,\mathrm{{spp.}}$"
    italic_body = safe.replace(" ", r"\,")
    return rf"$\mathit{{{italic_body}}}$"


def write_tsv(path, fieldnames: list, rows: list) -> None:
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv_rows(path):
    assert os.path.exists(path), f"입력 파일이 없습니다: {path}"
    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
    assert len(rows) > 0, f"{path}에 레코드가 없습니다."
    return rows


def draw_box(ax, x, y, w, h, title, body, fc, ec, title_color="#0F172A", title_fs=12.8):
    """fig01 flowchart box (FancyBboxPatch)."""
    from matplotlib.patches import FancyBboxPatch
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.008,rounding_size=0.014",
        facecolor=fc, edgecolor=ec, linewidth=1.8,
    )
    ax.add_patch(box)
    ax.text(
        x + 0.018, y + h - 0.018, title,
        ha="left", va="top", fontsize=title_fs, fontweight="bold", color=title_color,
    )
    ax.text(
        x + 0.018, y + h - 0.056, body,
        ha="left", va="top", fontsize=10.8, color="#1E293B", linespacing=1.42,
    )


def draw_arrow(ax, x1, y1, x2, y2, color="#334155", lw=2.2, ms=14):
    ax.annotate(
        "", xy=(x2, y2), xytext=(x1, y1),
        arrowprops=dict(
            arrowstyle="-|>",
            lw=lw,
            color=color,
            mutation_scale=ms,
            shrinkA=0,
            shrinkB=0,
        ),
    )


def detect_col(df, candidates: list, label: str) -> str:
    """fig05/fig08: first matching column or KeyError listing real columns."""
    for c in candidates:
        if c in df.columns:
            return c
    raise KeyError(
        f"[{label}] 컬럼을 찾지 못했습니다. 후보: {candidates}\n"
        f"실제 컬럼 목록: {list(df.columns)}"
    )


# ---------------------------------------------------------------------------
# ICTV binomial map — absorbed from 02_filter_prisma.py (apply_ictv_map.py had
# already injected this map into the filter file; the patch script is retired).
# 27 taxa. Unmapped labels pass through unchanged (see notes §2.1).
# Verified against ICTV binomial nomenclature (MSL 2023-2024): genus epithets
# match the current ratified names. Note "latenspruni" is the epithet in both
# Apscaviroid latenspruni (plum viroid I) and Pelamoviroid latenspruni
# (peach latent mosaic viroid) — different genera, both correct.
# ---------------------------------------------------------------------------
ICTV_BINOMIAL_MAP = {
    "potato spindle tuber viroid": "Pospiviroid fusituberis",
    "pstvd": "Pospiviroid fusituberis",
    "citrus exocortis viroid": "Pospiviroid exocortiscitri",
    "cevd": "Pospiviroid exocortiscitri",
    "chrysanthemum stunt viroid": "Pospiviroid impedichrysanthemi",
    "csvd": "Pospiviroid impedichrysanthemi",
    "columnea latent viroid": "Pospiviroid latenscolumneae",
    "clvd": "Pospiviroid latenscolumneae",
    "pepper chat fruit viroid": "Pospiviroid parvicapsici",
    "pcfv": "Pospiviroid parvicapsici",
    "pcvd": "Pospiviroid parvicapsici",
    "tomato apical stunt viroid": "Pospiviroid apicimpeditum",
    "tasvd": "Pospiviroid apicimpeditum",
    "tomato chlorotic dwarf viroid": "Pospiviroid chloronani",
    "tcdvd": "Pospiviroid chloronani",
    "tomato planta macho viroid": "Pospiviroid machoplantae",
    "tpvd": "Pospiviroid machoplantae",
    "tpmdv": "Pospiviroid machoplantae",
    "hop stunt viroid": "Hostuviroid impedihumuli",
    "hsvd": "Hostuviroid impedihumuli",
    "dahlia latent viroid": "Hostuviroid latensdahliae",
    "dlvd": "Hostuviroid latensdahliae",
    "hop latent viroid": "Cocadviroid latenshumuli",
    "hlvd": "Cocadviroid latenshumuli",
    "citrus bark cracking viroid": "Cocadviroid rimocitri",
    "cbcvd": "Cocadviroid rimocitri",
    "coconut cadang-cadang viroid": "Cocadviroid cadangi",
    "cccvd": "Cocadviroid cadangi",
    "apple scar skin viroid": "Apscaviroid cicatricimali",
    "assvd": "Apscaviroid cicatricimali",
    "grapevine yellow speckle viroid 1": "Apscaviroid alphaflavivitis",
    "gysvd1": "Apscaviroid alphaflavivitis",
    "grapevine yellow speckle viroid 2": "Apscaviroid betaflavivitis",
    "gysvd2": "Apscaviroid betaflavivitis",
    "australian grapevine viroid": "Apscaviroid austravitis",
    "agvd": "Apscaviroid austravitis",
    "citrus dwarfing viroid": "Apscaviroid nanocitri",
    "cdvd": "Apscaviroid nanocitri",
    "citrus bent leaf viroid": "Apscaviroid curvifoliumcitri",
    "cblvd": "Apscaviroid curvifoliumcitri",
    "citrus viroid vii": "Apscaviroid etacitri",
    "cvd-vii": "Apscaviroid etacitri",
    "plum viroid i": "Apscaviroid latenspruni",
    "plvd-i": "Apscaviroid latenspruni",
    "peach latent mosaic viroid": "Pelamoviroid latenspruni",
    "plmvd": "Pelamoviroid latenspruni",
    "chrysanthemum chlorotic mottle viroid": "Pelamoviroid maculachrysanthemi",
    "cchmvd": "Pelamoviroid maculachrysanthemi",
    "apple hammerhead viroid": "Pelamoviroid malleusmali",
    "ahvd": "Pelamoviroid malleusmali",
    "avocado sunblotch viroid": "Avsunviroid albamaculaperseae",
    "asbvd": "Avsunviroid albamaculaperseae",
    "eggplant latent viroid": "Elaviroid latensmelongenae",
    "elvd": "Elaviroid latensmelongenae",
    "citrus viroid v": "Apscaviroid epsiloncitri",
    "cvd-v": "Apscaviroid epsiloncitri",
}


def standardize_ictv_taxon(label: str) -> str:
    s = (label or "").strip()
    if not s:
        return "Unclassified"
    return ICTV_BINOMIAL_MAP.get(s.lower(), s)


# ---------------------------------------------------------------------------
# filter patterns (02_filter_prisma.py, verbatim)
# ---------------------------------------------------------------------------
NON_VIROID_PATTERNS = [
    r"\bviroid-like\b",
    r"\bsatellite\b",
    r"\bcloning vector\b",
    r"\bexpression vector\b",
    r"\bsynthetic construct\b",
    r"\bphage\b",
    r"\bbacteriophage\b",
    r"\bplasmid\b",
]

UNCLASSIFIED_PATTERNS = [
    r"\bunclassified\b",
    r"\bunidentified\b",
    r"\bsp\.\b",
    r"\bviroid\s+sp\b",
]

NB_HOST_PATTERNS = [
    r"\bnicotiana\s+benthamiana\b",
    r"\bn\.\s*benthamiana\b",
]


def is_unclassified_taxon(organism: str) -> bool:
    org = (organism or "").strip()
    if not org:
        return True
    for pat in UNCLASSIFIED_PATTERNS:
        if re.search(pat, org, flags=re.IGNORECASE):
            return True
    return False


def detect_nb_model_host(row: dict) -> bool:
    combined = " | ".join(
        [
            row.get("raw_host", ""),
            row.get("raw_isolation_source", ""),
            row.get("raw_note", ""),
            row.get("raw_isolate", ""),
            row.get("raw_strain", ""),
            row.get("definition", ""),
        ]
    )
    for pat in NB_HOST_PATTERNS:
        if re.search(pat, combined, flags=re.IGNORECASE):
            return True
    return False


# ---------------------------------------------------------------------------
# Metadata-recovery rule tables (03_recover_metadata.py, verbatim).
# Deliberately kept in code, not moved to config: ~90 hand-curated regexes;
# moving them to YAML risks transcription errors. See notes §4.
# One known quirk preserved: the Elaeis rule contains a typo'd alternative
# "elæis" alongside the correct "elaeis" — harmless, first alternative
# never matches real text.
# ---------------------------------------------------------------------------
HOST_RULES = [
    (r"\bnicotiana\s+benthamiana\b|\bn\.\s*benthamiana\b|\bbenthamiana\b", "Nicotiana benthamiana"),
    (r"\bnicotiana\s+tabacum\b|\bn\.\s*tabacum\b|\btobacco\b", "Nicotiana tabacum"),
    (r"\bnicotiana\s+glutinosa\b|\bn\.\s*glutinosa\b", "Nicotiana glutinosa"),
    (r"\bsolanum\s+tuberosum\b|\bs\.\s*tuberosum\b|\bpotato\b|\b감자\b", "Solanum tuberosum"),
    (r"\bsolanum\s+lycopersicum\b|\blycopersicon\s+esculentum\b|\btomato\b|\b토마토\b", "Solanum lycopersicum"),
    (r"\bsolanum\s+melongena\b|\beggplant\b|\baubergine\b|\b가지\b", "Solanum melongena"),
    (r"\bcapsicum\s+annuum\b|\bcapsicum\s+chinense\b|\bcapsicum\b|\bpepper\b|\bchili\b|\bchilli\b|\b고추\b", "Capsicum annuum"),
    (r"\bcucumis\s+sativus\b|\bcucumber\b|\b오이\b", "Cucumis sativus"),
    (r"\bcucumis\s+melo\b|\bmelon\b|\bcantaloupe\b|\b참외\b|\b멜론\b", "Cucumis melo"),
    (r"\bcitrullus\s+lanatus\b|\bwatermelon\b|\b수박\b", "Citrullus lanatus"),
    (r"\bcucurbita\b|\bsquash\b|\bpumpkin\b|\b호박\b", "Cucurbita spp."),
    (r"\bvitis\s+vinifera\b|\bvitis\b|\bgrapevine\b|\bgrape\b|\b포도\b", "Vitis vinifera"),
    (r"\bmalus\s+domestica\b|\bmalus\s+sylvestris\b|\bmalus\b|\bapple\b|\b사과\b", "Malus domestica"),
    (r"\bpyrus\s+communis\b|\bpyrus\s+pyrifolia\b|\bpyrus\b|\bpear\b|\b배\b", "Pyrus spp."),
    (r"\bprunus\s+persica\b|\bp\.\s*persica\b|\bpeach\b|\bnectarine\b|\b복숭아\b", "Prunus persica"),
    (r"\bprunus\s+avium\b|\bp\.\s*avium\b|\bsweet\s+cherry\b|\bcherry\b|\b체리\b", "Prunus avium"),
    (r"\bprunus\s+domestica\b|\bp\.\s*domestica\b|\bplum\b|\b자두\b", "Prunus domestica"),
    (r"\bprunus\s+mume\b|\bp\.\s*mume\b|\bjapanese\s+apricot\b|\b매실\b", "Prunus mume"),
    (r"\bprunus\s+cerasus\b|\bsour\s+cherry\b", "Prunus cerasus"),
    (r"\bprunus\b", "Prunus spp."),
    (r"\bchrysanthemum\s+morifolium\b|\bdendranthema\s+grandiflora\b|\bchrysanthemum\b|\bdendranthema\b|\b국화\b", "Chrysanthemum morifolium"),
    (r"\bdahlia\s+pinnata\b|\bdahlia\b|\b다알리아\b", "Dahlia pinnata"),
    (r"\bhumulus\s+lupulus\b|\bhops?\b|\b홉\b", "Humulus lupulus"),
    (r"\bcitrus\s+sinensis\b|\bcitrus\s+medica\b|\bcitrus\b|\borange\b|\blemons?\b|\b감귤\b|\b유자\b", "Citrus spp."),
    (r"\bpersea\s+americana\b|\bavocado\b|\b아보카도\b", "Persea americana"),
    (r"\bcocos\s+nucifera\b|\bcoconut\b|\b코코넛\b", "Cocos nucifera"),
    (r"\belæis\s+guineensis\b|\belaeis\s+guineensis\b|\boil\s+palm\b", "Elaeis guineensis"),
    (r"\bcoleus\s+blumei\b|\bcoleus\b|\bplectranthus\b|\bsolenostemon\b", "Coleus blumei"),
    (r"\bhibiscus\s+rosa-sinensis\b|\bhibiscus\b", "Hibiscus rosa-sinensis"),
    (r"\bbrassica\s+oleracea\b|\bbrassica\s+rapa\b|\bbrassica\b|\bcabbage\b|\bradish\b|\b배추\b|\b무\b", "Brassica spp."),
    (r"\boryza\s+sativa\b|\brice\b|\b벼\b", "Oryza sativa"),
    (r"\btriticum\s+aestivum\b|\bwheat\b|\b밀\b", "Triticum aestivum"),
    (r"\bhordeum\s+vulgare\b|\bbarley\b|\b보리\b", "Hordeum vulgare"),
    (r"\bzea\s+mays\b|\bmaize\b|\bcorn\b|\b옥수수\b", "Zea mays"),
    (r"\bglycine\s+max\b|\bsoybean\b|\b콩\b", "Glycine max"),
    (r"\bmusa\b|\bbanana\b|\b바나나\b", "Musa spp."),
    (r"\bmangifera\s+indica\b|\bmango\b|\b망고\b", "Mangifera indica"),
    (r"\bcarica\s+papaya\b|\bpapaya\b", "Carica papaya"),
    (r"\bficus\s+carica\b|\bfig\b|\b무화과\b", "Ficus carica"),
    (r"\bactinidia\s+chinensis\b|\bactinidia\s+deliciosa\b|\bkiwifruit\b|\bkiwi\b|\b참다래\b|\b키위\b", "Actinidia spp."),
]

COUNTRY_RULES = [
    (r"\bsouth\s+korea\b|\bkorea,\s*republic\s+of\b|\brepublic\s+of\s+korea\b|\br\.o\.k\.?\b|\bchonnam\b|\bseoul\b|\bsuwon\b|\bgangwon\b|\bhoengseong\b|\bjeju\b|\bgyeonggi\b|\bchungbuk\b|\bchungnam\b|\bjeonbuk\b|\bjeonnam\b|\bgyeongbuk\b|\bgyeongnam\b|\bdaejeon\b|\bdaegu\b|\bbusan\b|\b안동\b|\b수원\b|\b강원\b|\b서울\b|\b한국\b", "South Korea"),
    (r"\bnorth\s+korea\b|\bdprk\b|\bkorea,\s*democratic\s+people", "North Korea"),
    (r"\bchina\b|\bp\.?r\.?c\.?\b|\bpeople'?s\s+republic\s+of\s+china\b|\bbeijing\b|\bshanghai\b|\bzhejiang\b|\bshandong\b|\bsichuan\b|\byunnan\b|\bhebei\b|\bhenan\b|\bjiangsu\b|\bhubei\b|\bhunan\b|\bguangdong\b|\bfujian\b|\bshaanxi\b|\bxinjiang\b|\bliaoning\b|\bjilin\b|\bheilongjiang\b|\b중국\b", "China"),
    (r"\bjapan\b|\btokyo\b|\btsukuba\b|\bhokkaido\b|\bkyoto\b|\bosaka\b|\bnagano\b|\bfukuoka\b|\btohoku\b|\b일본\b", "Japan"),
    (r"\bindia\b|\bnew\s+delhi\b|\bpune\b|\bbengaluru\b|\bbangalore\b|\bhyderabad\b|\bchennai\b|\bmumbai\b|\bkerala\b|\buttar\s+pradesh\b|\bicrisat\b|\biari\b", "India"),
    (r"\btaiwan\b|\btaichung\b|\btainan\b|\btaipei\b", "Taiwan"),
    (r"\bunited\s+states\b|\busa\b|\bu\.s\.a\.?\b|\bu\.s\.\b|\bcalifornia\b|\bmaine\b|\bwashington\b|\bflorida\b|\bnew\s+york\b|\bcolorado\b|\bidaho\b|\boregon\b|\btexas\b|\bgeorgia\b|\bmaryland\b|\bbeltsville\b|\busda\b", "United States"),
    (r"\bcanada\b|\bontario\b|\bbritish\s+columbia\b|\bnew\s+brunswick\b|\bquebec\b|\bfredericton\b|\bsaskatchewan\b", "Canada"),
    (r"\bgermany\b|\bmunich\b|\bmünchen\b|\bberlin\b|\bbavaria\b|\bbayern\b|\bdeutschland\b|\bbraunschweig\b|\bjki\b", "Germany"),
    (r"\bunited\s+kingdom\b|\buk\b|\bu\.k\.?\b|\bengland\b|\bscotland\b|\bwales\b|\bnorthern\s+ireland\b|\bedinburgh\b|\bfera\b", "United Kingdom"),
    (r"\bfrance\b|\bparis\b|\bbordeaux\b|\bmontpellier\b|\bavignon\b|\binrae?\b", "France"),
    (r"\bitaly\b|\brome\b|\bturin\b|\btorino\b|\bbari\b|\bsicily\b|\bmilan\b|\bbologna\b|\bnaples\b", "Italy"),
    (r"\bspain\b|\bvalencia\b|\bmadrid\b|\bcanary\s+islands\b|\bbarcelona\b|\bseville\b|\bcsic\b", "Spain"),
    (r"\bnetherlands\b|\bwageningen\b|\bamsterdam\b|\butrecht\b|\bholland\b", "Netherlands"),
    (r"\baustralia\b|\bqueensland\b|\bnew\s+south\s+wales\b|\bvictoria\b|\bperth\b|\badelaide\b|\btasmania\b", "Australia"),
    (r"\bnew\s+zealand\b|\bauckland\b|\bchristchurch\b|\blinv\b|\bpfr\b", "New Zealand"),
    (r"\bbrazil\b|\bsão\s+paulo\b|\bsao\s+paulo\b|\bbrasilia\b|\bbrasília\b|\bminas\s+gerais\b|\bembrapa\b", "Brazil"),
    (r"\bmexico\b|\bsinaloa\b|\bchapingo\b|\bguadalajara\b|\bcimmyt\b", "Mexico"),
    (r"\biran\b|\btehran\b|\bkaraj\b|\bisfahan\b|\bshiraz\b|\bnajaf\b", "Iran"),
    (r"\biraq\b|\buniversity\s+of\s+kufa\b|\bbaghdad\b", "Iraq"),
    (r"\bturkey\b|\btürkiye\b|\bturkiye\b|\bankara\b|\bizmir\b|\bantalya\b|\badana\b", "Turkey"),
    (r"\bisrael\b|\bbet\s+dagan\b|\brehovot\b|\bvolcani\b", "Israel"),
    (r"\begypt\b|\bcairo\b|\bgiza\b|\balexandria\b", "Egypt"),
    (r"\bsouth\s+africa\b|\bstellenbosch\b|\bpretoria\b|\bwestern\s+cape\b", "South Africa"),
    (r"\bphilippines\b|\blos\s+banos\b|\blos\s+baños\b|\bmanila\b|\birri\b", "Philippines"),
    (r"\bindonesia\b|\bjava\b|\bsumatra\b|\bbogor\b|\bbali\b", "Indonesia"),
    (r"\bthailand\b|\bbangkok\b|\bchiang\s+mai\b|\bkhon\s+kaen\b", "Thailand"),
    (r"\bvietnam\b|\bhanoi\b|\bho\s+chi\s+minh\b|\bdalat\b", "Vietnam"),
    (r"\bpoland\b|\bwarsaw\b|\bpoznan\b|\bpoznań\b|\bskierniewice\b", "Poland"),
    (r"\bczech\s+republic\b|\bczechia\b|\bprague\b|\bolomouc\b", "Czech Republic"),
    (r"\bhungary\b|\bbudapest\b|\bgödöllő\b|\bgodollo\b", "Hungary"),
    (r"\bgreece\b|\bathens\b|\bthessaloniki\b|\bcrete\b", "Greece"),
    (r"\bportugal\b|\blisbon\b|\bporto\b|\balcobaca\b", "Portugal"),
    (r"\bswitzerland\b|\bzurich\b|\bzürich\b|\bbasel\b|\bbern\b|\bagroscope\b", "Switzerland"),
    (r"\baustria\b|\bvienna\b|\bwien\b|\binsbruck\b", "Austria"),
    (r"\bbelgium\b|\bbrussels\b|\bgent\b|\bghent\b|\bleeuwen\b|\bilvo\b", "Belgium"),
    (r"\bsweden\b|\bstockholm\b|\buppsala\b|\bslu\b", "Sweden"),
    (r"\bnorway\b|\boslo\b|\bås\b|\baas\b|\bnibio\b", "Norway"),
    (r"\bfinland\b|\bhelsinki\b|\bjokioinen\b|\bluke\b", "Finland"),
    (r"\bdenmark\b|\bcopenhagen\b|\baaarhus\b|\baurhus\b", "Denmark"),
    (r"\brussia\b|\bmoscow\b|\bsaint\s+petersburg\b|\bnovosibirsk\b|\bvir\b", "Russia"),
    (r"\bargentina\b|\bbuenos\s+aires\b|\bmendoza\b|\binta\b", "Argentina"),
    (r"\bchile\b|\bsantiago\b|\bvalparaiso\b|\bvalparaíso\b|\binia\b", "Chile"),
    (r"\bperu\b|\blima\b|\bcusco\b|\bcip\b", "Peru"),
    (r"\bcolombia\b|\bbogota\b|\bbogotá\b|\bmedellin\b|\bmedellín\b|\bciat\b", "Colombia"),
    (r"\bcuba\b|\bhavana\b", "Cuba"),
    (r"\bkenya\b|\bnairobi\b|\bkalro\b|\bilri\b", "Kenya"),
    (r"\bnigeria\b|\bibadan\b|\babuja\b|\biita\b", "Nigeria"),
    (r"\bmorocco\b|\brabat\b|\bmeknes\b|\binra\b", "Morocco"),
    (r"\btunisia\b|\btunis\b|\bsfax\b|\binrat\b", "Tunisia"),
    (r"\bsri\s+lanka\b|\bcolombo\b|\bkandy\b|\bperadeniya\b", "Sri Lanka"),
    (r"\bnepal\b|\bkathmandu\b", "Nepal"),
    (r"\bpakistan\b|\bislamabad\b|\bfaisalabad\b|\blahore\b", "Pakistan"),
    (r"\bbangladesh\b|\bdhaka\b|\bgazipur\b", "Bangladesh"),
    (r"\bmalaysia\b|\bkuala\s+lumpur\b|\bserdang\b|\bputrajaya\b|\bupm\b|\bmalaysian\s+palm\s+oil\b", "Malaysia"),
]

# Union of the country-alias maps from fig05 (09) and fig06/fig07 (10/11).
COUNTRY_ALIASES = {
    "USA": "United States",
    "U.S.A.": "United States",
    "United States of America": "United States",
    "Korea, Republic of": "South Korea",
    "Republic of Korea": "South Korea",
    "Korea, South": "South Korea",
    "UK": "United Kingdom",
    "U.K.": "United Kingdom",
    "Viet Nam": "Vietnam",
    "Russian Federation": "Russia",
    "Czechia": "Czech Republic",
}


def match_host(text: str) -> str:
    txt = (text or "").strip()
    if not txt or txt.lower() in {
        "unknown", "n/a", "na", "none", "not applicable",
        "not collected", "missing",
    }:
        return "Unknown"
    for pat, std_name in HOST_RULES:
        if re.search(pat, txt, flags=re.IGNORECASE):
            return std_name
    sci_match = re.search(r"\b([A-Z][a-z]{2,}\s+[a-z]{2,})\b", txt)
    if sci_match:
        candidate = sci_match.group(1)
        if candidate.lower() not in {
            "sp nov", "et al", "viroid seq", "potato spindle",
            "citrus exocortis", "eggplant latent", "phytophthora infestans",
        }:
            return candidate
    return "Unknown"


def match_country(text: str) -> str:
    txt = (text or "").strip()
    if not txt or txt.lower() in {
        "unknown", "n/a", "na", "none", "not applicable",
        "not collected", "missing",
    }:
        return "Unknown"
    prefix = txt.split(":")[0].strip()
    for pat, std_name in COUNTRY_RULES:
        if re.search(pat, prefix, flags=re.IGNORECASE):
            return std_name
    for pat, std_name in COUNTRY_RULES:
        if re.search(pat, txt, flags=re.IGNORECASE):
            return std_name
    return "Unknown"


def extract_year(text: str, year_min: int = DEFAULT_YEAR_MIN,
                 year_max: int = DEFAULT_YEAR_MAX, pick: str = "earliest") -> str:
    """Extract a year from text.

    Collection year uses the earliest valid year (pick="earliest", default):
    free text often also contains a later publication or submission year.
    Submission year calls pass pick="latest" to keep the previous behaviour.
    """
    txt = (text or "").strip()
    if not txt:
        return "Unknown"
    years = re.findall(r"\b(19[5-9]\d|20[0-2]\d)\b", txt)
    if not years:
        return "Unknown"
    valid_years = sorted({int(y) for y in years if year_min <= int(y) <= year_max})
    if not valid_years:
        return "Unknown"
    return str(valid_years[0] if pick == "earliest" else valid_years[-1])


def extract_isolate_series_key(row: dict) -> str:
    iso = (row.get("raw_isolate") or "").strip()
    strn = (row.get("raw_strain") or "").strip()
    defn = (row.get("definition") or "").strip()

    for cand in (iso, strn):
        if cand and cand.lower() not in {"unknown", "n/a", "na", "none"}:
            norm = re.sub(r"[^a-zA-Z0-9_-]+", "_", cand.strip().lower()).strip("_")
            if len(norm) >= 2:
                return f"id:{norm}"

    m = re.search(r"\b(?:isolate|clone|strain)\s+([A-Za-z0-9._-]+)", defn, flags=re.IGNORECASE)
    if m:
        norm = re.sub(r"[^a-zA-Z0-9_-]+", "_", m.group(1).strip().lower()).strip("_")
        if len(norm) >= 2:
            return f"def:{norm}"

    return ""


def pick_consensus_value(values: list) -> str:
    cleaned = [v for v in values if v and v != "Unknown"]
    if not cleaned:
        return "Unknown"
    counts = Counter(cleaned)
    most_common = counts.most_common()
    top_val, top_cnt = most_common[0]
    tied = [val for val, cnt in most_common if cnt == top_cnt]
    if len(tied) > 1:
        return "Unknown"
    return top_val


# ---------------------------------------------------------------------------
# download — 01_download_viroids.py (verbatim logic; paths/term/email/retmax
# parameterized). [NEW] requires --email or NCBI_EMAIL (the original ran with
# the literal placeholder "your_email@example.com"); warns when config
# ncbi_query / retrieval_date are empty; writes retrieval info into the log.
# ---------------------------------------------------------------------------
DL_OUT_GB = "01_viroids_raw.gb"
DL_OUT_FASTA = "01_viroids_raw.fasta"
DL_OUT_TSV = "01_raw_records.tsv"
DL_OUT_LOG = "01_download_log.json"


def fetch_url(url: str, retries: int = 3) -> bytes:
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "ViroidPRISMADownloader/1.4"}
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            time.sleep(attempt * 1.5)
    raise RuntimeError(f"HTTP 요청 실패 ({retries}회 시도): {url} | {last_err}")


def esearch_ids(query: str, email: str, retmax: int) -> list:
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    params = {
        "db": "nuccore",
        "term": query,
        "retmax": str(retmax),
        "retmode": "json",
        "email": email,
    }
    if api_key:
        params["api_key"] = api_key
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        params
    )
    data = json.loads(fetch_url(url).decode("utf-8"))
    return data.get("esearchresult", {}).get("idlist", [])


def efetch_text(db: str, ids: list, rettype: str, email: str) -> str:
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    params = {
        "db": db,
        "id": ",".join(ids),
        "rettype": rettype,
        "retmode": "text",
        "email": email,
    }
    if api_key:
        params["api_key"] = api_key
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        params
    )
    return fetch_url(url).decode("utf-8", errors="replace")


def parse_genbank_records(gb_text: str) -> list:
    records = []
    raw_entries = [entry.strip() for entry in gb_text.split("\n//") if entry.strip()]

    for entry in raw_entries:
        lines = entry.splitlines()
        if not lines:
            continue

        locus_line = lines[0]
        locus_len_match = re.search(r"\b(\d+)\s+bp\b", locus_line)
        locus_length = int(locus_len_match.group(1)) if locus_len_match else ""

        locus_date_match = re.search(r"\b(\d{1,2}-[A-Za-z]{3}-\d{4})\b", locus_line)
        raw_gb_date = locus_date_match.group(1) if locus_date_match else ""

        accession = ""
        version = ""
        organism = ""
        definition = ""
        bioprojects = []
        pubmeds = []
        ref_journals = []
        ref_authors = []

        qualifiers = {
            "host": [],
            "country": [],
            "geo_loc_name": [],
            "collection_date": [],
            "isolation_source": [],
            "note": [],
            "isolate": [],
            "strain": [],
        }

        in_definition = False
        in_features = False
        in_source_feature = False
        in_journal = False
        journal_parts = []
        current_qual = None
        current_val_parts = []

        def flush_journal():
            nonlocal in_journal, journal_parts
            if in_journal and journal_parts:
                j_str = " ".join(p.strip() for p in journal_parts if p.strip())
                j_str = re.sub(r"\s+", " ", j_str).strip()
                if j_str and j_str not in ref_journals:
                    ref_journals.append(j_str)
            in_journal = False
            journal_parts = []

        def flush_qualifier():
            nonlocal current_qual, current_val_parts
            if current_qual and current_qual in qualifiers:
                val = " ".join(part.strip() for part in current_val_parts if part.strip())
                val = re.sub(r"\s+", " ", val).strip('"')
                if val and val not in qualifiers[current_qual]:
                    qualifiers[current_qual].append(val)
            current_qual = None
            current_val_parts = []

        for line in lines[1:]:
            if in_journal:
                if re.match(r"^\s{12}\S", line) and not re.match(
                    r"^\s{2,9}(PUBMED|REMARK|COMMENT|FEATURES|REFERENCE|TITLE|AUTHORS)\b",
                    line,
                ):
                    journal_parts.append(line.strip())
                    continue
                else:
                    flush_journal()

            if line.startswith("DEFINITION "):
                in_definition = True
                in_features = False
                definition = line[len("DEFINITION "):].strip()
                continue
            elif in_definition:
                if (
                    line.startswith("ACCESSION ")
                    or line.startswith("FEATURES ")
                    or not line.startswith(" ")
                ):
                    in_definition = False
                else:
                    definition += " " + line.strip()
                    continue

            if line.startswith("ACCESSION "):
                acc_tokens = line[len("ACCESSION "):].strip().split()
                if acc_tokens:
                    accession = acc_tokens[0]
                continue

            if line.startswith("VERSION "):
                ver_tokens = line[len("VERSION "):].strip().split()
                if ver_tokens:
                    version = ver_tokens[0]
                    if not accession:
                        accession = version.split(".")[0]
                continue

            if line.startswith("DBLINK "):
                dblink_str = line[len("DBLINK "):].strip()
                for bp in re.findall(r"BioProject:\s*([A-Z0-9]+)", dblink_str):
                    if bp not in bioprojects:
                        bioprojects.append(bp)
                continue

            if re.match(r"^\s*PUBMED\b", line):
                pmid_part = re.sub(r"^\s*PUBMED\b", "", line).strip()
                for pmid in re.findall(r"\b\d+\b", pmid_part):
                    if pmid not in pubmeds:
                        pubmeds.append(pmid)
                continue

            if re.match(r"^\s*AUTHORS\b", line):
                auth_part = re.sub(r"^\s*AUTHORS\b", "", line).strip()
                if auth_part and auth_part not in ref_authors:
                    ref_authors.append(auth_part)
                continue

            if re.match(r"^\s*JOURNAL\b", line):
                flush_journal()
                in_journal = True
                j_part = re.sub(r"^\s*JOURNAL\b", "", line).strip()
                journal_parts = [j_part] if j_part else []
                continue

            if line.startswith("FEATURES "):
                flush_journal()
                in_features = True
                continue

            if in_features:
                if not line.startswith(" "):
                    flush_qualifier()
                    in_features = False
                    in_source_feature = False
                    continue

                feat_match = re.match(r"^\s{5}([A-Za-z0-9_'-]+)\s+\S+", line)
                if feat_match:
                    flush_qualifier()
                    feat_key = feat_match.group(1)
                    in_source_feature = feat_key == "source"
                    continue

                if in_source_feature:
                    qual_match = re.match(r"^\s*/([A-Za-z0-9_-]+)=(.*)$", line)
                    if qual_match:
                        flush_qualifier()
                        q_name = qual_match.group(1)
                        q_rest = qual_match.group(2)
                        if q_name == "organism":
                            organism = q_rest.strip().strip('"')
                        elif q_name in qualifiers:
                            current_qual = q_name
                            if q_rest.endswith('"') and q_rest.count('"') % 2 == 1:
                                current_val_parts = [q_rest[:-1]]
                                flush_qualifier()
                            else:
                                current_val_parts = [q_rest]
                    elif current_qual:
                        stripped = line.strip()
                        if stripped.endswith('"'):
                            current_val_parts.append(stripped[:-1])
                            flush_qualifier()
                        else:
                            current_val_parts.append(stripped)

        flush_journal()
        flush_qualifier()

        merged_country_list = list(qualifiers["country"])
        for gl in qualifiers["geo_loc_name"]:
            if gl not in merged_country_list:
                merged_country_list.append(gl)

        records.append(
            {
                "accession": accession,
                "version": version,
                "organism": organism,
                "locus_length_nt": locus_length,
                "raw_gb_date": raw_gb_date,
                "bioproject": "; ".join(bioprojects),
                "pubmed_id": "; ".join(pubmeds),
                "raw_host": " | ".join(qualifiers["host"]),
                "raw_country": " | ".join(merged_country_list),
                "raw_collection_date": " | ".join(qualifiers["collection_date"]),
                "raw_isolation_source": " | ".join(qualifiers["isolation_source"]),
                "raw_note": " | ".join(qualifiers["note"]),
                "raw_isolate": " | ".join(qualifiers["isolate"]),
                "raw_strain": " | ".join(qualifiers["strain"]),
                "ref_authors": " | ".join(ref_authors),
                "ref_journal": " | ".join(ref_journals),
                "definition": re.sub(r"\s+", " ", definition).strip(),
            }
        )

    return records


def genbank_to_fasta_records(gb_text: str):
    """Yield (accession, sequence) pairs from GenBank flat-file text."""
    for block in gb_text.split("//"):
        acc_m = re.search(r"^ACCESSION\s+(\S+)", block, re.MULTILINE)
        org_m = re.search(r"^ORIGIN", block, re.MULTILINE)
        if not acc_m or not org_m:
            continue
        origin = block[org_m.end():]
        seq = re.sub(r"[^acgtnACGTN]", "", origin)
        yield acc_m.group(1), seq


def _finish_download(ctx, base, parsed, query, retmax, started_at,
                     uid_count, mode):
    """Shared tail of download: write TSV + log, print summary."""
    fieldnames = [
        "accession", "version", "organism", "locus_length_nt", "raw_gb_date",
        "bioproject", "pubmed_id", "raw_host", "raw_country",
        "raw_collection_date", "raw_isolation_source", "raw_note",
        "raw_isolate", "raw_strain", "ref_authors", "ref_journal", "definition",
    ]
    tsv_path = base / DL_OUT_TSV
    with open(tsv_path, "w", encoding="utf-8", newline="") as tsv_out:
        writer = csv.DictWriter(tsv_out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(parsed)

    n_with_pmid = sum(1 for r in parsed if r["pubmed_id"])
    n_with_bp = sum(1 for r in parsed if r["bioproject"])
    n_with_gb_date = sum(1 for r in parsed if r["raw_gb_date"])

    log_data = {
        "step": "01_download_viroids",
        "mode": mode,
        "started_at_utc": started_at,
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "query": query,
        "retmax": retmax,
        "retrieval_date_config": ctx.retrieval_date or "",
        "uid_count_esearch": uid_count,
        "parsed_gb_records": len(parsed),
        "records_with_gb_date": n_with_gb_date,
        "records_with_pubmed_id": n_with_pmid,
        "records_with_bioproject": n_with_bp,
        "outputs": {
            "gb": str((base / DL_OUT_GB).resolve()),
            "fasta": str((base / DL_OUT_FASTA).resolve()),
            "tsv": str(tsv_path.resolve()),
        },
    }
    with open(base / DL_OUT_LOG, "w", encoding="utf-8") as log_out:
        json.dump(log_data, log_out, indent=2, ensure_ascii=False)

    print(
        f"[01_download_viroids] 완료 -> {DL_OUT_TSV} ({len(parsed)}건, "
        f"GB_Date={n_with_gb_date}건, PMID={n_with_pmid}건, BioProject={n_with_bp}건)"
    )


def run_download(ctx: Ctx, term=None, email=None, max_records=None,
                 batch_size=DEFAULT_BATCH_SIZE, input_path=None):
    base = ctx.base_dir
    base.mkdir(parents=True, exist_ok=True)
    query = term or ctx.query
    email = email or ctx.email
    retmax = int(max_records) if max_records else ctx.retmax
    started_at = datetime.now(timezone.utc).isoformat()

    # --input: parse a local GenBank file only; never touch NCBI.
    if input_path:
        in_file = Path(input_path)
        assert in_file.exists(), f"입력 GenBank 파일이 없습니다: {in_file}"
        gb_text = in_file.read_text(encoding="utf-8")
        parsed = parse_genbank_records(gb_text)
        assert len(parsed) > 0, "GenBank 레코드 파싱 결과가 0건입니다."
        (base / DL_OUT_GB).write_text(gb_text, encoding="utf-8")
        with open(base / DL_OUT_FASTA, "w", encoding="utf-8") as fa_out:
            for acc, seq in genbank_to_fasta_records(gb_text):
                fa_out.write(f">{acc}\n")
                for i in range(0, len(seq), 70):
                    fa_out.write(seq[i:i + 70] + "\n")
        print(f"[01_download_viroids] 로컬 GenBank 파일 파싱 전용 모드 (NCBI 미접속): {in_file}")
        _finish_download(ctx, base, parsed, query, retmax, started_at,
                         uid_count=len(parsed), mode="parse_only_local_input")
        return

    if not email or "@" not in email:
        print("[오류] NCBI 이메일이 필요합니다: --email 을 주거나 NCBI_EMAIL 환경변수를 설정하세요.")
        print("  (원본 스크립트는 'your_email@example.com' 플레이스홀더를 그대로 사용했습니다.)")
        sys.exit(1)
    if not ctx.query_from_config:
        print("[경고] config ncbi_query가 비어 있습니다. 원고에 기록된 검색식이 없습니다.")
        print(f"  기본 검색식 '{query}'(원본 스크립트 값)으로 다운로드합니다.")
        print("  실제 사용한 검색식을 config에 기록해 두세요. 값을 지어내지 마세요.")
    if not ctx.retrieval_date:
        print("[경고] config retrieval_date가 비어 있습니다. 다운로드 날짜를 기록해 두세요.")
    print(f"[01_download_viroids] 검색 쿼리: {query} (retmax={retmax})")
    uids = esearch_ids(query, email, retmax)
    assert len(uids) > 0, "검색된 NCBI UID가 0건입니다. 쿼리나 네트워크를 확인하세요."
    print(f"[01_download_viroids] 검색 UID 수: {len(uids)}건")
    if len(uids) == retmax:
        print(f"[경고] 검색 결과가 retmax({retmax})와 같습니다. "
              "검색 상한에 걸렸을 가능성이 높습니다 — 전수가 아닐 수 있습니다.")

    gb_path = base / DL_OUT_GB
    fa_path = base / DL_OUT_FASTA
    for fname in (gb_path, fa_path):
        if fname.exists():
            fname.unlink()

    all_parsed = []
    num_batches = (len(uids) + batch_size - 1) // batch_size
    sleep_sec = 0.15 if os.environ.get("NCBI_API_KEY", "").strip() else 0.40

    with open(gb_path, "w", encoding="utf-8") as gb_out, open(
        fa_path, "w", encoding="utf-8"
    ) as fa_out:
        for b_idx in range(num_batches):
            batch_ids = uids[b_idx * batch_size: (b_idx + 1) * batch_size]
            gb_chunk = efetch_text("nuccore", batch_ids, "gbwithparts", email)
            fa_chunk = efetch_text("nuccore", batch_ids, "fasta", email)

            gb_out.write(gb_chunk)
            if not gb_chunk.endswith("\n"):
                gb_out.write("\n")

            fa_out.write(fa_chunk)
            if not fa_chunk.endswith("\n"):
                fa_out.write("\n")

            parsed_chunk = parse_genbank_records(gb_chunk)
            all_parsed.extend(parsed_chunk)

            print(
                f"  배치 {b_idx + 1}/{num_batches} 완료 ({len(batch_ids)} UIDs, 누적 파싱 {len(all_parsed)}건)"
            )
            time.sleep(sleep_sec)

    assert len(all_parsed) > 0, "GenBank 레코드 파싱 결과가 0건입니다."
    _finish_download(ctx, base, all_parsed, query, retmax, started_at,
                     uid_count=len(uids), mode="ncbi_download")


def cmd_download(ctx: Ctx, args) -> None:
    run_download(ctx, term=getattr(args, "term", None), email=args.email,
                 max_records=getattr(args, "max_records", None),
                 batch_size=getattr(args, "batch_size", DEFAULT_BATCH_SIZE),
                 input_path=getattr(args, "input", None))


# ---------------------------------------------------------------------------
# filter — 02_filter_prisma.py (verbatim logic; length window from ctx/config).
# The ICTV map above is the same map the retired apply_ictv_map.py injected
# into this file (plus two entries added later in the filter file itself).
# No species-identity gate: viroids span many species/families.
# ---------------------------------------------------------------------------
FILTER_IN_TSV = "01_raw_records.tsv"
FILTER_OUT_TSV = "02_prisma_filtered.tsv"
FILTER_OUT_EXCLUDED = "02_exclusion_log.tsv"
FILTER_OUT_COUNTS = "02_prisma_counts.json"


def run_filter(ctx: Ctx, input_path=None, min_length=None, max_length=None):
    base = ctx.base_dir
    in_path = Path(input_path) if input_path else base / FILTER_IN_TSV
    min_len = int(min_length) if min_length is not None else ctx.min_seq_length
    max_len = int(max_length) if max_length is not None else ctx.max_seq_length
    started_at = datetime.now(timezone.utc).isoformat()
    assert in_path.exists(), f"입력 파일이 없습니다: {in_path}"

    with open(in_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)

    assert len(rows) > 0, f"{in_path}에 레코드가 없습니다."
    required_cols = {"accession", "organism", "locus_length_nt", "definition"}
    assert required_cols.issubset(set(reader.fieldnames or [])), (
        f"필수 컬럼 누락: {required_cols - set(reader.fieldnames or [])}"
    )

    n_identified = len(rows)
    seen_accessions = set()

    removed_duplicate = 0
    removed_missing_accession_or_org = 0
    removed_non_viroid = 0
    removed_length_out_of_range = 0

    screened_rows = []
    excluded_records = []

    for idx, r in enumerate(rows, start=1):
        acc = (r.get("accession") or "").strip()
        org = (r.get("organism") or "").strip()
        defn = (r.get("definition") or "").strip()
        len_str = (r.get("locus_length_nt") or "").strip()

        if not acc or not org:
            removed_missing_accession_or_org += 1
            excluded_records.append(
                {
                    "row_num": idx,
                    "accession": acc,
                    "organism": org,
                    "stage": "Pre_Screening",
                    "reason": "missing_accession_or_organism",
                }
            )
            continue

        if acc in seen_accessions:
            removed_duplicate += 1
            excluded_records.append(
                {
                    "row_num": idx,
                    "accession": acc,
                    "organism": org,
                    "stage": "Deduplication",
                    "reason": "duplicate_accession",
                }
            )
            continue
        seen_accessions.add(acc)

        non_viroid_hit = None
        text_for_non_viroid = f"{org} || {defn}"
        for pat in NON_VIROID_PATTERNS:
            if re.search(pat, text_for_non_viroid, flags=re.IGNORECASE):
                non_viroid_hit = pat
                break

        if non_viroid_hit is not None:
            removed_non_viroid += 1
            excluded_records.append(
                {
                    "row_num": idx,
                    "accession": acc,
                    "organism": org,
                    "stage": "Pre_Screening",
                    "reason": f"non_viroid_pattern:{non_viroid_hit}",
                }
            )
            continue

        try:
            seq_len = int(len_str)
        except ValueError:
            seq_len = -1

        if seq_len < min_len or seq_len > max_len:
            removed_length_out_of_range += 1
            excluded_records.append(
                {
                    "row_num": idx,
                    "accession": acc,
                    "organism": org,
                    "stage": "Screening",
                    "reason": f"length_out_of_range({seq_len}_nt;allowed_{min_len}_{max_len})",
                }
            )
            continue

        unclassified_flag = is_unclassified_taxon(org)
        nb_flag = detect_nb_model_host(r)

        enriched = dict(r)
        enriched["seq_length_nt"] = str(seq_len)
        enriched["ictv_status"] = "Unclassified" if unclassified_flag else "Assigned"
        enriched["taxon_label_clean"] = (
            "Unclassified_viroid" if unclassified_flag else org
        )
        enriched["is_model_host_nb"] = "True" if nb_flag else "False"
        enriched["cohort_group"] = (
            "Natural_Host_Subset" if not nb_flag else "NB_Model_Host"
        )
        screened_rows.append(enriched)

    total_excluded = (
        removed_duplicate
        + removed_missing_accession_or_org
        + removed_non_viroid
        + removed_length_out_of_range
    )
    n_included_master = len(screened_rows)

    assert total_excluded + n_included_master == n_identified, (
        f"PRISMA 건수 불일치: excluded({total_excluded}) + included({n_included_master}) != identified({n_identified})"
    )
    assert len(excluded_records) == total_excluded, "제외 로그 건수 불일치"

    for x in screened_rows:
        raw_lbl = (x.get("taxon_label_clean") or x.get("organism") or "").strip()
        std_lbl = standardize_ictv_taxon(raw_lbl)
        x["raw_taxon_label"] = raw_lbl
        x["taxon_label_clean"] = std_lbl
        x["ictv_species"] = std_lbl

    n_nb_model = sum(1 for x in screened_rows if x["is_model_host_nb"] == "True")
    n_natural_host = sum(1 for x in screened_rows if x["is_model_host_nb"] == "False")
    assert n_nb_model + n_natural_host == n_included_master, "코호트 분할 합계 불일치"

    n_assigned_records = sum(1 for x in screened_rows if x["ictv_status"] == "Assigned")
    n_unclassified_records = sum(
        1 for x in screened_rows if x["ictv_status"] == "Unclassified"
    )
    unique_assigned_taxa = sorted(
        {
            x["taxon_label_clean"]
            for x in screened_rows
            if x["ictv_status"] == "Assigned"
        }
    )

    out_fieldnames = list(rows[0].keys()) + [
        "seq_length_nt",
        "ictv_status",
        "raw_taxon_label",
        "ictv_species",
        "taxon_label_clean",
        "is_model_host_nb",
        "cohort_group",
    ]

    with open(base / FILTER_OUT_TSV, "w", encoding="utf-8", newline="") as f_out:
        writer = csv.DictWriter(f_out, fieldnames=out_fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(screened_rows)

    with open(base / FILTER_OUT_EXCLUDED, "w", encoding="utf-8", newline="") as e_out:
        e_writer = csv.DictWriter(
            e_out,
            fieldnames=["row_num", "accession", "organism", "stage", "reason"],
            delimiter="\t",
        )
        e_writer.writeheader()
        e_writer.writerows(excluded_records)

    counts_summary = {
        "step": "02_filter_prisma",
        "started_at_utc": started_at,
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "length_filter_nt": {"min": min_len, "max": max_len},
        "prisma_counts": {
            "n_identified_raw": n_identified,
            "removed_duplicate_accession": removed_duplicate,
            "removed_missing_accession_or_org": removed_missing_accession_or_org,
            "removed_non_viroid": removed_non_viroid,
            "removed_length_out_of_range": removed_length_out_of_range,
            "total_excluded": total_excluded,
            "n_included_master_cohort": n_included_master,
        },
        "cohort_breakdown": {
            "master_cohort": n_included_master,
            "natural_host_subset_excl_nb": n_natural_host,
            "nb_model_host_subset": n_nb_model,
        },
        "taxonomy_breakdown": {
            "assigned_records": n_assigned_records,
            "unclassified_records": n_unclassified_records,
            "unique_assigned_taxon_labels_count": len(unique_assigned_taxa),
        },
        "outputs": {
            "filtered_tsv": str((base / FILTER_OUT_TSV).resolve()),
            "excluded_tsv": str((base / FILTER_OUT_EXCLUDED).resolve()),
            "counts_json": str((base / FILTER_OUT_COUNTS).resolve()),
        },
    }

    with open(base / FILTER_OUT_COUNTS, "w", encoding="utf-8") as j_out:
        json.dump(counts_summary, j_out, indent=2, ensure_ascii=False)

    print(
        f"[02_filter_prisma] 완료 | Identified={n_identified}, Excluded={total_excluded}, "
        f"Master={n_included_master} (NaturalHost={n_natural_host}, NB={n_nb_model})"
    )
    print(
        f"[02_filter_prisma] 분류 | Assigned={n_assigned_records} (고유라벨 {len(unique_assigned_taxa)}개), "
        f"Unclassified={n_unclassified_records}"
    )


def cmd_filter(ctx: Ctx, args) -> None:
    run_filter(ctx, input_path=args.input,
               min_length=getattr(args, "min_length", None),
               max_length=getattr(args, "max_length", None))


# ---------------------------------------------------------------------------
# recover — 03_recover_metadata.py (verbatim logic; paths and year range
# parameterized via ctx). Two-step recovery: (1) regex/dictionary from raw
# fields and free text, (2) consensus from linked BioProject / PubMed /
# isolate-series records. Monotonicity asserts preserved.
# ---------------------------------------------------------------------------
RECOVER_IN_TSV = "02_prisma_filtered.tsv"
RECOVER_OUT_TSV = "03_metadata_recovered.tsv"
RECOVER_OUT_SUMMARY = "03_recovery_summary.json"
RECOVER_OUT_UNKNOWN = "03_remaining_unknown_sample.tsv"
UNKNOWN_SAMPLE_CAP = 200  # original hard cap on the unknown-sample listing


def run_recover(ctx: Ctx, input_path=None):
    base = ctx.base_dir
    in_path = Path(input_path) if input_path else base / RECOVER_IN_TSV
    started_at = datetime.now(timezone.utc).isoformat()
    assert in_path.exists(), f"입력 파일이 없습니다: {in_path}"

    with open(in_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)

    assert len(rows) > 0, f"{in_path}에 레코드가 없습니다."

    stage1_rows = []
    for r in rows:
        raw_h = (r.get("raw_host") or "").strip()
        raw_c = (r.get("raw_country") or "").strip()
        raw_d = (r.get("raw_collection_date") or "").strip()
        raw_gb_d = (r.get("raw_gb_date") or "").strip()
        ref_auth = (r.get("ref_authors") or "").strip()
        ref_jrn = (r.get("ref_journal") or "").strip()

        free_text = " | ".join(
            [
                r.get("raw_isolation_source", ""),
                r.get("raw_note", ""),
                r.get("raw_isolate", ""),
                r.get("raw_strain", ""),
                r.get("definition", ""),
            ]
        )

        h_raw_std = match_host(raw_h)
        if h_raw_std != "Unknown":
            eff_h, src_h = h_raw_std, "raw_host"
        else:
            h_regex = match_host(free_text)
            eff_h, src_h = (h_regex, "regex_text") if h_regex != "Unknown" else ("Unknown", "Unknown")

        c_raw_std = match_country(raw_c)
        if c_raw_std != "Unknown":
            eff_c, src_c = c_raw_std, "raw_country"
        else:
            c_regex = match_country(free_text)
            eff_c, src_c = (c_regex, "regex_text") if c_regex != "Unknown" else ("Unknown", "Unknown")

        y_raw_std = extract_year(raw_d, ctx.year_min, ctx.year_max)
        if y_raw_std != "Unknown":
            eff_y, src_y = y_raw_std, "raw_collection_date"
        else:
            y_regex = extract_year(free_text, ctx.year_min, ctx.year_max)
            eff_y, src_y = (y_regex, "regex_text") if y_regex != "Unknown" else ("Unknown", "Unknown")

        sub_match = re.search(
            r"Submitted[^0-9]*(\b(?:19[5-9]\d|20[0-2]\d)\b)",
            ref_jrn,
            flags=re.IGNORECASE,
        )
        if sub_match:
            sub_y, sub_y_src = sub_match.group(1), "journal_submitted_date"
        else:
            gb_y = extract_year(raw_gb_d, ctx.year_min, ctx.year_max, pick="latest")
            if gb_y != "Unknown":
                sub_y, sub_y_src = gb_y, "raw_gb_date"
            else:
                j_y = extract_year(ref_jrn, ctx.year_min, ctx.year_max, pick="latest")
                if j_y != "Unknown":
                    sub_y, sub_y_src = j_y, "ref_journal_year"
                else:
                    sub_y, sub_y_src = "Unknown", "Unknown"

        sub_c = match_country(" | ".join([ref_jrn, ref_auth]))
        if sub_c != "Unknown":
            sub_c_src = "journal_or_author_text"
        elif eff_c != "Unknown":
            sub_c = eff_c
            sub_c_src = f"collection_fallback:{src_c}"
        else:
            sub_c, sub_c_src = "Unknown", "Unknown"

        rec = dict(r)
        rec["derived_series_key"] = extract_isolate_series_key(r)
        rec["eff_host"] = eff_h
        rec["host_source"] = src_h
        rec["eff_country"] = eff_c
        rec["country_source"] = src_c
        rec["eff_year"] = eff_y
        rec["year_source"] = src_y
        rec["submission_year"] = sub_y
        rec["submission_year_source"] = sub_y_src
        rec["submitter_country"] = sub_c
        rec["submitter_country_source"] = sub_c_src
        stage1_rows.append(rec)

    raw_known_host = sum(1 for x in stage1_rows if x["host_source"] == "raw_host")
    raw_known_country = sum(1 for x in stage1_rows if x["country_source"] == "raw_country")
    raw_known_year = sum(1 for x in stage1_rows if x["year_source"] == "raw_collection_date")

    step1_known_host = sum(1 for x in stage1_rows if x["eff_host"] != "Unknown")
    step1_known_country = sum(1 for x in stage1_rows if x["eff_country"] != "Unknown")
    step1_known_year = sum(1 for x in stage1_rows if x["eff_year"] != "Unknown")

    by_bioproject = defaultdict(lambda: {"host": [], "country": [], "year": []})
    by_pubmed = defaultdict(lambda: {"host": [], "country": [], "year": []})
    by_series = defaultdict(lambda: {"host": [], "country": [], "year": []})

    for x in stage1_rows:
        bps = [b.strip() for b in (x.get("bioproject") or "").split(";") if b.strip()]
        pmids = [p.strip() for p in (x.get("pubmed_id") or "").split(";") if p.strip()]
        s_key = (x.get("derived_series_key") or "").strip()

        for bp in bps:
            if x["eff_host"] != "Unknown":
                by_bioproject[bp]["host"].append(x["eff_host"])
            if x["eff_country"] != "Unknown":
                by_bioproject[bp]["country"].append(x["eff_country"])
            if x["eff_year"] != "Unknown":
                by_bioproject[bp]["year"].append(x["eff_year"])

        for pm in pmids:
            if x["eff_host"] != "Unknown":
                by_pubmed[pm]["host"].append(x["eff_host"])
            if x["eff_country"] != "Unknown":
                by_pubmed[pm]["country"].append(x["eff_country"])
            if x["eff_year"] != "Unknown":
                by_pubmed[pm]["year"].append(x["eff_year"])

        if s_key:
            if x["eff_host"] != "Unknown":
                by_series[s_key]["host"].append(x["eff_host"])
            if x["eff_country"] != "Unknown":
                by_series[s_key]["country"].append(x["eff_country"])
            if x["eff_year"] != "Unknown":
                by_series[s_key]["year"].append(x["eff_year"])

    def recover_linked(row: dict, field_key: str):
        curr_val = row[f"eff_{field_key}"]
        curr_src = row[f"{field_key}_source"]
        if curr_val != "Unknown":
            return curr_val, curr_src

        for bp in [b.strip() for b in (row.get("bioproject") or "").split(";") if b.strip()]:
            cand = pick_consensus_value(by_bioproject[bp][field_key])
            if cand != "Unknown":
                return cand, "bioproject_link"

        for pm in [p.strip() for p in (row.get("pubmed_id") or "").split(";") if p.strip()]:
            cand = pick_consensus_value(by_pubmed[pm][field_key])
            if cand != "Unknown":
                return cand, "pubmed_link"

        s_key = (row.get("derived_series_key") or "").strip()
        if s_key:
            cand = pick_consensus_value(by_series[s_key][field_key])
            if cand != "Unknown":
                return cand, "series_link"

        return "Unknown", "Unknown"

    final_rows = []
    for r in stage1_rows:
        rec = dict(r)
        rec["eff_host"], rec["host_source"] = recover_linked(rec, "host")
        rec["eff_country"], rec["country_source"] = recover_linked(rec, "country")
        rec["eff_year"], rec["year_source"] = recover_linked(rec, "year")
        final_rows.append(rec)

    step2_known_host = sum(1 for x in final_rows if x["eff_host"] != "Unknown")
    step2_known_country = sum(1 for x in final_rows if x["eff_country"] != "Unknown")
    step2_known_year = sum(1 for x in final_rows if x["eff_year"] != "Unknown")
    sub_year_known = sum(1 for x in final_rows if x["submission_year"] != "Unknown")
    sub_country_known = sum(1 for x in final_rows if x["submitter_country"] != "Unknown")

    n_total = len(final_rows)
    assert step2_known_host >= step1_known_host >= raw_known_host, "Host 복구 단조성 검증 실패"
    assert step2_known_country >= step1_known_country >= raw_known_country, "Country 복구 단조성 검증 실패"
    assert step2_known_year >= step1_known_year >= raw_known_year, "Year 복구 단조성 검증 실패"

    dedup_fieldnames = list(dict.fromkeys(list(final_rows[0].keys())))

    with open(base / RECOVER_OUT_TSV, "w", encoding="utf-8", newline="") as f_out:
        writer = csv.DictWriter(f_out, fieldnames=dedup_fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(final_rows)

    unknown_samples = [
        {
            "accession": x.get("accession", ""),
            "organism": x.get("organism", ""),
            "eff_host": x.get("eff_host", ""),
            "eff_country": x.get("eff_country", ""),
            "submitter_country": x.get("submitter_country", ""),
            "eff_year": x.get("eff_year", ""),
            "submission_year": x.get("submission_year", ""),
            "raw_isolation_source": x.get("raw_isolation_source", ""),
            "definition": x.get("definition", ""),
        }
        for x in final_rows
        if x["eff_host"] == "Unknown" or x["eff_country"] == "Unknown" or x["eff_year"] == "Unknown"
    ][:UNKNOWN_SAMPLE_CAP]

    with open(base / RECOVER_OUT_UNKNOWN, "w", encoding="utf-8", newline="") as u_out:
        u_writer = csv.DictWriter(
            u_out,
            fieldnames=[
                "accession", "organism", "eff_host", "eff_country",
                "submitter_country", "eff_year", "submission_year",
                "raw_isolation_source", "definition",
            ],
            delimiter="\t",
        )
        u_writer.writeheader()
        u_writer.writerows(unknown_samples)

    summary = {
        "step": "03_recover_metadata",
        "started_at_utc": started_at,
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "total_records": n_total,
        "host_recovery": {
            "raw_known": raw_known_host,
            "after_step1_regex_dict": step1_known_host,
            "after_step2_linked_records": step2_known_host,
            "net_gain_vs_raw": step2_known_host - raw_known_host,
            "remaining_unknown": n_total - step2_known_host,
            "source_breakdown": dict(Counter(x["host_source"] for x in final_rows)),
        },
        "country_recovery": {
            "raw_known": raw_known_country,
            "after_step1_regex_dict": step1_known_country,
            "after_step2_linked_records": step2_known_country,
            "net_gain_vs_raw": step2_known_country - raw_known_country,
            "remaining_unknown": n_total - step2_known_country,
            "source_breakdown": dict(Counter(x["country_source"] for x in final_rows)),
        },
        "year_recovery": {
            "raw_known": raw_known_year,
            "after_step1_regex_dict": step1_known_year,
            "after_step2_linked_records": step2_known_year,
            "net_gain_vs_raw": step2_known_year - raw_known_year,
            "remaining_unknown": n_total - step2_known_year,
            "source_breakdown": dict(Counter(x["year_source"] for x in final_rows)),
        },
        "submission_metadata_coverage": {
            "submission_year_known": sub_year_known,
            "submission_year_unknown": n_total - sub_year_known,
            "submission_year_source_breakdown": dict(
                Counter(x["submission_year_source"] for x in final_rows)
            ),
            "submitter_country_known": sub_country_known,
            "submitter_country_unknown": n_total - sub_country_known,
            "submitter_country_source_breakdown": dict(
                Counter(x["submitter_country_source"] for x in final_rows)
            ),
        },
        "outputs": {
            "recovered_tsv": str((base / RECOVER_OUT_TSV).resolve()),
            "summary_json": str((base / RECOVER_OUT_SUMMARY).resolve()),
            "unknown_sample_tsv": str((base / RECOVER_OUT_UNKNOWN).resolve()),
        },
    }

    with open(base / RECOVER_OUT_SUMMARY, "w", encoding="utf-8") as j_out:
        json.dump(summary, j_out, indent=2, ensure_ascii=False)

    print(
        f"[03_recover_metadata] Collection Host: {raw_known_host} -> {step2_known_host} | "
        f"Country: {raw_known_country} -> {step2_known_country} | "
        f"Year: {raw_known_year} -> {step2_known_year}"
    )
    print(
        f"[03_recover_metadata] Submission/Ref Alt -> submission_year: {sub_year_known}/{n_total}, "
        f"submitter_country: {sub_country_known}/{n_total}"
    )


def cmd_recover(ctx: Ctx, args) -> None:
    run_recover(ctx, input_path=args.input)


# ---------------------------------------------------------------------------
# analyze — 04_analyze_tables.py (verbatim logic; paths parameterized).
# [NEW] also writes results_summary.json in the audit_numbers.py schema
# (cohort arithmetic + recovery percentages), so the `check` subcommand has
# an input without any extra step.
# ---------------------------------------------------------------------------
ANALYZE_IN_RECOVERED = "03_metadata_recovered.tsv"
ANALYZE_IN_PRISMA = "02_prisma_counts.json"
ANALYZE_IN_RECOVERY = "03_recovery_summary.json"
ANALYZE_OUT_PRISMA = "04_table_prisma_flow.tsv"
ANALYZE_OUT_RECOVERY = "04_table_metadata_recovery.tsv"
ANALYZE_OUT_TAXA = "04_table_taxa_summary.tsv"
ANALYZE_OUT_TOPDIST = "04_table_top_distributions.tsv"
ANALYZE_OUT_SUMMARY = "results_summary.json"


def run_analyze(ctx: Ctx, input_path=None):
    base = ctx.base_dir
    in_recovered = Path(input_path) if input_path else base / ANALYZE_IN_RECOVERED
    in_prisma = base / ANALYZE_IN_PRISMA
    in_recovery = base / ANALYZE_IN_RECOVERY
    for p in (in_recovered, in_prisma, in_recovery):
        assert p.exists(), f"필수 입력 파일이 없습니다: {p}"

    with open(in_recovered, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) > 0, f"{in_recovered}에 데이터가 없습니다."

    with open(in_prisma, "r", encoding="utf-8") as f:
        prisma_data = json.load(f)

    with open(in_recovery, "r", encoding="utf-8") as f:
        recovery_data = json.load(f)

    p_counts = prisma_data["prisma_counts"]
    c_break = prisma_data["cohort_breakdown"]

    prisma_rows = [
        {
            "stage": "Identification",
            "metric": "n_identified_raw",
            "count": p_counts["n_identified_raw"],
            "notes": "NCBI nucleotide search & GenBank parse",
        },
        {
            "stage": "Deduplication_PreScreen",
            "metric": "removed_duplicate_accession",
            "count": p_counts["removed_duplicate_accession"],
            "notes": "Duplicate accession removed",
        },
        {
            "stage": "Deduplication_PreScreen",
            "metric": "removed_missing_accession_or_org",
            "count": p_counts["removed_missing_accession_or_org"],
            "notes": "Missing accession or organism",
        },
        {
            "stage": "Deduplication_PreScreen",
            "metric": "removed_non_viroid",
            "count": p_counts["removed_non_viroid"],
            "notes": "Non-viroid / vector / satellite / phage patterns",
        },
        {
            "stage": "Screening",
            "metric": "removed_length_out_of_range",
            "count": p_counts["removed_length_out_of_range"],
            "notes": f"Outside {prisma_data['length_filter_nt']['min']}-{prisma_data['length_filter_nt']['max']} nt",
        },
        {
            "stage": "Screening_Summary",
            "metric": "total_excluded",
            "count": p_counts["total_excluded"],
            "notes": "Exact sum of excluded records",
        },
        {
            "stage": "Included_Master",
            "metric": "n_included_master_cohort",
            "count": p_counts["n_included_master_cohort"],
            "notes": "Final Master Cohort",
        },
        {
            "stage": "Cohort_Split",
            "metric": "natural_host_subset_excl_nb",
            "count": c_break["natural_host_subset_excl_nb"],
            "notes": "is_model_host_nb == False",
        },
        {
            "stage": "Cohort_Split",
            "metric": "nb_model_host_subset",
            "count": c_break["nb_model_host_subset"],
            "notes": "is_model_host_nb == True (Nicotiana benthamiana)",
        },
    ]
    assert (
        p_counts["total_excluded"] + p_counts["n_included_master_cohort"]
        == p_counts["n_identified_raw"]
    ), "PRISMA 표 정합성 오류"

    write_tsv(
        base / ANALYZE_OUT_PRISMA,
        ["stage", "metric", "count", "notes"],
        prisma_rows,
    )

    rec_rows = []
    for field_label, key in [
        ("host", "host_recovery"),
        ("country", "country_recovery"),
        ("year", "year_recovery"),
    ]:
        info = recovery_data[key]
        tot = recovery_data["total_records"]
        rec_rows.append(
            {
                "metadata_field": field_label,
                "total_master_records": tot,
                "raw_known": info["raw_known"],
                "after_step1_regex_dict": info["after_step1_regex_dict"],
                "after_step2_linked_records": info["after_step2_linked_records"],
                "net_gain_vs_raw": info["net_gain_vs_raw"],
                "remaining_unknown": info["remaining_unknown"],
                "effective_known_pct": round(
                    (info["after_step2_linked_records"] / tot) * 100, 2
                ),
            }
        )

    write_tsv(
        base / ANALYZE_OUT_RECOVERY,
        [
            "metadata_field",
            "total_master_records",
            "raw_known",
            "after_step1_regex_dict",
            "after_step2_linked_records",
            "net_gain_vs_raw",
            "remaining_unknown",
            "effective_known_pct",
        ],
        rec_rows,
    )

    by_taxon = defaultdict(list)
    for r in rows:
        t_label = (r.get("taxon_label_clean") or "Unknown").strip()
        by_taxon[t_label].append(r)

    taxa_rows = []
    for t_label, t_rows in sorted(
        by_taxon.items(), key=lambda kv: (-len(kv[1]), kv[0])
    ):
        lengths = [
            int(x["seq_length_nt"])
            for x in t_rows
            if (x.get("seq_length_nt") or "").isdigit()
        ]
        n_nb = sum(1 for x in t_rows if x.get("is_model_host_nb") == "True")
        n_nat = sum(1 for x in t_rows if x.get("is_model_host_nb") == "False")
        taxa_rows.append(
            {
                "taxon_label_clean": t_label,
                "ictv_status": t_rows[0].get("ictv_status", "Unknown"),
                "total_records": len(t_rows),
                "natural_host_records": n_nat,
                "nb_model_host_records": n_nb,
                "min_length_nt": min(lengths) if lengths else "",
                "median_length_nt": int(statistics.median(lengths)) if lengths else "",
                "max_length_nt": max(lengths) if lengths else "",
            }
        )

    write_tsv(
        base / ANALYZE_OUT_TAXA,
        [
            "taxon_label_clean",
            "ictv_status",
            "total_records",
            "natural_host_records",
            "nb_model_host_records",
            "min_length_nt",
            "median_length_nt",
            "max_length_nt",
        ],
        taxa_rows,
    )

    top_rows = []
    for dim_name, col_name in [
        ("effective_host", "eff_host"),
        ("effective_country", "eff_country"),
        ("effective_year", "eff_year"),
    ]:
        cnts = Counter((r.get(col_name) or "Unknown").strip() for r in rows)
        tot = len(rows)
        for rank, (val, c) in enumerate(cnts.most_common(25), start=1):
            top_rows.append(
                {
                    "dimension": dim_name,
                    "rank": rank,
                    "value": val,
                    "count": c,
                    "pct_of_master": round((c / tot) * 100, 2),
                }
            )

    write_tsv(
        base / ANALYZE_OUT_TOPDIST,
        ["dimension", "rank", "value", "count", "pct_of_master"],
        top_rows,
    )

    # [NEW] results_summary.json for the `check` subcommand (audit schema).
    # NOTE: the generic audit's cohort identity is genome-shaped
    # (starting - recombinant - contaminants = final). The viroid PRISMA flow
    # identity (identified - excluded = included) is asserted in this step
    # above and recorded verbatim in the `prisma_flow` block; the `cohorts`
    # block therefore states the identity inside the master cohort only,
    # rather than forcing PRISMA screening exclusions into the
    # recombinant/contaminant keys.
    tot = len(rows)
    nat_n = c_break["natural_host_subset_excl_nb"]
    nb_n = c_break["nb_model_host_subset"]
    audit_summary = {
        "cohorts": {
            "starting": p_counts["n_included_master_cohort"],
            "recombinant_excluded": 0,
            "contaminants_excluded": 0,
            "final": p_counts["n_included_master_cohort"],
        },
        "prisma_flow": {
            "identified": p_counts["n_identified_raw"],
            "excluded": p_counts["total_excluded"],
            "included": p_counts["n_included_master_cohort"],
        },
        "percentages": [
            {
                "label": f"{key}_recovery",
                "n": recovery_data[key]["after_step2_linked_records"],
                "N": tot,
                "pct": round(recovery_data[key]["after_step2_linked_records"] / tot * 100, 2),
            }
            for key in ("host_recovery", "country_recovery", "year_recovery")
        ],
        "percentage_groups": [
            {
                "label": "cohort_split",
                "values": [
                    round(nat_n / tot * 100, 2) if tot else 0.0,
                    round(nb_n / tot * 100, 2) if tot else 0.0,
                ],
            },
        ],
    }
    with open(base / ANALYZE_OUT_SUMMARY, "w", encoding="utf-8") as f:
        json.dump(audit_summary, f, indent=2, ensure_ascii=False)

    print("[04_analyze_tables] 요약표 생성 완료:")
    for out_f in (
        ANALYZE_OUT_PRISMA,
        ANALYZE_OUT_RECOVERY,
        ANALYZE_OUT_TAXA,
        ANALYZE_OUT_TOPDIST,
        ANALYZE_OUT_SUMMARY,
    ):
        print(f"  - {out_f}")


def cmd_analyze(ctx: Ctx, args) -> None:
    run_analyze(ctx, input_path=args.input)


# ---------------------------------------------------------------------------
# fig01 — 05_plot_fig1_prisma.py (verbatim logic, except [NEW] items below).
# [NEW] load_search_meta takes query/retmax from ctx instead of scraping
# 01_download_viroids.py source; the excluded-box length text uses the
# configured window (was hardcoded "100–2000 nt").
# ---------------------------------------------------------------------------
FIG01_IN_FLOW = "04_table_prisma_flow.tsv"
FIG01_IN_META = "03_metadata_recovered.tsv"
FIG01_LOG_JSON = "01_download_log.json"
FIG01_OUT_TSV = "05_table_prisma_completeness.tsv"
FIG01_OUT_PNG = "Figure1_prisma_flow_completeness.png"
FIG01_OUT_PDF = "Figure1_prisma_flow_completeness.pdf"
FIG01_DPI = 600


def fig01_load_metrics(path: Path) -> dict:
    assert path.exists(), f"입력 파일이 없습니다: {path}"
    metrics = {}
    with open(path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            m = (row.get("metric") or "").strip()
            c = (row.get("count") or "").strip()
            if m and c.isdigit():
                metrics[m] = int(c)
    req = [
        "n_identified_raw",
        "removed_non_viroid",
        "removed_length_out_of_range",
        "total_excluded",
        "n_included_master_cohort",
        "natural_host_subset_excl_nb",
        "nb_model_host_subset",
    ]
    missing = [k for k in req if k not in metrics]
    assert not missing, f"필수 지표 누락: {missing}"
    return metrics


def fig01_load_search_meta(ctx: Ctx):
    """[NEW] query/retmax from ctx (config) first, then the download log.
    The original scraped 01_download_viroids.py source for QUERY/retmax;
    that file no longer exists as a separate script."""
    query_text = ctx.query
    total_found = None
    retmax_val = ctx.retmax
    log_path = ctx.path(FIG01_LOG_JSON)
    if log_path.exists():
        try:
            with open(log_path, "r", encoding="utf-8") as f:
                data = json.load(f)
            if isinstance(data, dict):
                for k in ("query", "search_query", "term", "esearch_query"):
                    if data.get(k):
                        query_text = str(data[k]).strip()
                        break
                for k in ("uid_count_esearch", "total_count", "esearch_count", "n_found", "total_available"):
                    if isinstance(data.get(k), int):
                        total_found = data[k]
                        break
                for k in ("retmax", "max_records", "limit"):
                    if isinstance(data.get(k), int):
                        retmax_val = data[k]
                        break
        except Exception:
            pass
    if len(query_text) > 62:
        query_text = query_text[:59] + "..."
    return query_text, total_found, retmax_val


def fig01_completeness_rates(subset_rows):
    n = len(subset_rows)
    if n == 0:
        return {"taxon": 0.0, "length": 0.0, "host": 0.0, "country": 0.0, "year": 0.0}
    return {
        "taxon": 100.0 * sum(1 for r in subset_rows if norm_str(r.get("taxon_label_clean", ""))) / n,
        "length": 100.0 * sum(1 for r in subset_rows if parse_int(r.get("seq_length_nt", "")) is not None) / n,
        "host": 100.0 * sum(1 for r in subset_rows if norm_str(r.get("eff_host", ""))) / n,
        "country": 100.0 * sum(1 for r in subset_rows if norm_str(r.get("eff_country", ""))) / n,
        "year": 100.0 * sum(1 for r in subset_rows if parse_int(r.get("eff_year", "")) is not None) / n,
    }


def run_fig01(ctx: Ctx, input_path=None):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    m = fig01_load_metrics(base / FIG01_IN_FLOW)
    meta_path = Path(input_path) if input_path else base / FIG01_IN_META
    assert meta_path.exists(), f"입력 파일이 없습니다: {meta_path}"
    with open(meta_path, "r", encoding="utf-8", newline="") as f:
        meta_rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(meta_rows) > 0, f"{meta_path}에 레코드가 없습니다."

    query_text, total_found, retmax_val = fig01_load_search_meta(ctx)

    n_id = m["n_identified_raw"]
    n_excl = m["total_excluded"]
    n_nonv = m["removed_non_viroid"]
    n_len = m["removed_length_out_of_range"]
    n_master = m["n_included_master_cohort"]
    n_nat = m["natural_host_subset_excl_nb"]
    n_nb = m["nb_model_host_subset"]

    id_note = f"Records retrieved: n = {n_id:,}"
    if retmax_val is not None and n_id == retmax_val:
        id_note += f" (retmax cap = {retmax_val:,})"
    elif total_found is not None and total_found != n_id:
        id_note += f" (esearch UIDs: {total_found:,})"

    nat_rows = [r for r in meta_rows if not is_nb_row(r)]
    nb_rows = [r for r in meta_rows if is_nb_row(r)]
    st_rows = [
        r for r in meta_rows
        if norm_str(r.get("eff_country", "")) and parse_int(r.get("eff_year", "")) is not None
    ]

    nb_italic = r"$\mathit{Nicotiana}\ \mathit{benthamiana}$"
    comp_groups = [
        ("Master", len(meta_rows), fig01_completeness_rates(meta_rows), "#16A34A"),
        ("3A. Natural Host", len(nat_rows), fig01_completeness_rates(nat_rows), "#0284C7"),
        (f"3B. {nb_italic}", len(nb_rows), fig01_completeness_rates(nb_rows), "#D97706"),
        ("Country + year known", len(st_rows), fig01_completeness_rates(st_rows), "#7C3AED"),
    ]

    with open(base / FIG01_OUT_TSV, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["subset", "records", "field", "completeness_pct"], delimiter="\t")
        w.writeheader()
        for g_name, g_n, rates, _ in comp_groups:
            clean_g = g_name.replace(nb_italic, "Nicotiana benthamiana")
            for fk, pct in rates.items():
                w.writerow({
                    "subset": clean_g,
                    "records": g_n,
                    "field": fk,
                    "completeness_pct": round(pct, 2),
                })

    fig = plt.figure(figsize=(19.6, 9.6), dpi=FIG01_DPI)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.20, 1.0], wspace=0.25)
    fig.subplots_adjust(top=0.88, bottom=0.18, left=0.03, right=0.98)

    # Panel A: PRISMA Selection & Stratification Flowchart
    ax = fig.add_subplot(gs[0, 0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("A. PRISMA Selection Flow & Analytical Dataset Stratification", fontsize=13.0, fontweight="bold", loc="left", pad=8)

    lx, lw = 0.02, 0.48
    cx = lx + lw / 2

    y1, h1 = 0.78, 0.160
    draw_box(
        ax, lx, y1, lw, h1,
        "1. Identification",
        f"Query: {query_text}\nNCBI nuccore search & GenBank parsing\n{id_note}",
        "#EFF6FF", "#2563EB", "#1D4ED8",
    )

    rx, rw, ry, rh = 0.555, 0.425, 0.575, 0.170
    draw_box(
        ax, rx, ry, rw, rh,
        "Excluded Records",
        (
            f"Total excluded: n = {n_excl:,}\n"
            f"  - Non-viroid / vector / satellite / phage: n = {n_nonv:,}\n"
            f"  - Sequence length outside {ctx.min_seq_length}–{ctx.max_seq_length} nt: n = {n_len:,}"
        ),
        "#FEF2F2", "#DC2626", "#B91C1C",
    )

    y2, h2 = 0.465, 0.145
    draw_box(
        ax, lx, y2, lw, h2,
        "2. Screening & Included Master Dataset",
        f"Master Dataset after screening: n = {n_master:,}\nICTV binomial taxonomy & metadata recovery applied",
        "#F0FDF4", "#16A34A", "#15803D",
    )

    by, bh = 0.120, 0.155
    ax_x, ax_w = 0.02, 0.44
    ax_c = ax_x + ax_w / 2
    draw_box(
        ax, ax_x, by, ax_w, bh,
        "3A. Natural Host Subset",
        f"Field and non-model plant hosts\nn = {n_nat:,} ({n_nat / n_master * 100:.2f}% of Master)",
        "#F8FAFC", "#0284C7", "#0369A1",
    )

    bx_x, bx_w = 0.52, 0.46
    bx_c = bx_x + bx_w / 2
    draw_box(
        ax, bx_x, by, bx_w, bh,
        "3B. Model Host Subset",
        f"Experimental {nb_italic} host records\nn = {n_nb:,} ({n_nb / n_master * 100:.2f}% of Master)",
        "#FFFBEB", "#D97706", "#B45309",
    )

    draw_arrow(ax, cx, y1, cx, y2 + h2, color="#334155", lw=2.2, ms=14)

    excl_y = ry + rh / 2
    ax.plot([cx, rx - 0.022], [excl_y, excl_y], color="#DC2626", lw=2.2)
    draw_arrow(ax, rx - 0.022, excl_y, rx, excl_y, color="#DC2626", lw=2.2, ms=14)

    split_y = (y2 + (by + bh)) / 2
    ax.plot([cx, cx], [y2, split_y], color="#334155", lw=2.2)
    ax.plot([ax_c, bx_c], [split_y, split_y], color="#334155", lw=2.2)
    draw_arrow(ax, ax_c, split_y, ax_c, by + bh, color="#334155", lw=2.2, ms=14)
    draw_arrow(ax, bx_c, split_y, bx_c, by + bh, color="#334155", lw=2.2, ms=14)

    leg_a = [
        Patch(facecolor="#EFF6FF", edgecolor="#2563EB", label="Identification"),
        Patch(facecolor="#FEF2F2", edgecolor="#DC2626", label="Excluded"),
        Patch(facecolor="#F0FDF4", edgecolor="#16A34A", label="Master set"),
        Patch(facecolor="#F8FAFC", edgecolor="#0284C7", label="Natural host"),
        Patch(facecolor="#FFFBEB", edgecolor="#D97706", label="Model host"),
    ]
    ax.legend(
        handles=leg_a, loc="upper center", bbox_to_anchor=(0.50, 0.045),
        ncol=5, frameon=False, fontsize=9.6, columnspacing=1.5, handlelength=1.4
    )

    # Panel B: Metadata Completeness Across Analytical Strata
    ax_b = fig.add_subplot(gs[0, 1])
    fields_order = ["taxon", "length", "host", "country", "year"]
    field_labels = ["Taxon name", "Sequence length", "Host", "Country", "Collection year"]
    n_fields = len(fields_order)
    n_groups = len(comp_groups)
    bar_h = 0.17
    base_y = list(range(n_fields))[::-1]

    for g_idx, (g_label, g_n, rates, col) in enumerate(comp_groups):
        offset = (n_groups / 2.0 - 0.5 - g_idx) * bar_h
        y_vals = [by_pos + offset for by_pos in base_y]
        x_vals = [rates[fk] for fk in fields_order]
        ax_b.barh(
            y_vals, x_vals, height=bar_h * 0.88,
            color=col, edgecolor="#0F172A", linewidth=0.55, zorder=3
        )
        for yv, xv in zip(y_vals, x_vals):
            ax_b.text(
                xv + 1.2, yv, f"{xv:.1f}%",
                ha="left", va="center", fontsize=8.8, fontweight="bold", color="#0F172A", zorder=4
            )

    ax_b.set_yticks(base_y)
    ax_b.set_yticklabels(field_labels, fontsize=10.8, fontweight="bold")
    ax_b.set_xlim(0, 112)
    ax_b.set_xlabel("Field completeness within subset (%)", fontsize=10.8, fontweight="bold")
    ax_b.set_title("B. Metadata Completeness Across Analytical Subsets", fontsize=13.0, fontweight="bold", loc="left", pad=8)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    leg_b = [
        Patch(facecolor=col, edgecolor="#0F172A", label=f"{g_label} (n={g_n:,})")
        for g_label, g_n, _, col in comp_groups
    ]
    ax_b.legend(
        handles=leg_b, loc="upper center", bbox_to_anchor=(0.48, -0.11),
        ncol=2, frameon=False, fontsize=9.6, columnspacing=2.0, handlelength=1.4
    )

    fig.suptitle(
        "PRISMA Selection Flow, Dataset Stratification, and Field Completeness Profile",
        fontsize=14.6, fontweight="bold", y=0.96
    )

    plt.savefig(base / FIG01_OUT_PNG, dpi=FIG01_DPI, bbox_inches="tight", pad_inches=0.15)
    plt.savefig(base / FIG01_OUT_PDF, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"[05_plot_fig1_prisma] 수정 {FIG01_DPI} DPI 생성 완료 -> {FIG01_OUT_PNG}, {FIG01_OUT_PDF}, {FIG01_OUT_TSV}")


def cmd_fig01(ctx: Ctx, args) -> None:
    run_fig01(ctx, input_path=args.input)


# ---------------------------------------------------------------------------
# fig02 — 06_plot_fig2_taxa_host.py (verbatim logic)
# ---------------------------------------------------------------------------
FIG02_IN_TSV = "03_metadata_recovered.tsv"
FIG02_OUT_PNG = "Figure4_top_taxa_hosts.png"
FIG02_OUT_PDF = "Figure4_top_taxa_hosts.pdf"
FIG02_TOP_N = 12
FIG02_DPI = 600


def run_fig02(ctx: Ctx, input_path=None, top_n=FIG02_TOP_N):
    import matplotlib.pyplot as plt

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG02_IN_TSV
    rows = read_tsv_rows(in_path)

    req_cols = {"taxon_label_clean", "eff_host", "is_model_host_nb"}
    missing_cols = req_cols - set(rows[0].keys())
    assert not missing_cols, f"필수 컬럼 누락: {sorted(missing_cols)}"

    master_taxa = Counter()
    nat_taxa = Counter()
    master_hosts = Counter()
    nat_hosts = Counter()
    nb_hosts = Counter()

    for r in rows:
        t_lbl = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
        h_lbl = clean_label(r.get("eff_host", ""), "Unassigned")
        is_nb = is_nb_flag(r.get("is_model_host_nb", ""))

        master_taxa[t_lbl] += 1
        master_hosts[h_lbl] += 1
        if is_nb:
            nb_hosts[h_lbl] += 1
        else:
            nat_taxa[t_lbl] += 1
            nat_hosts[h_lbl] += 1

    top_taxa = [k for k, _ in master_taxa.most_common(top_n)][::-1]
    top_hosts = [k for k, _ in master_hosts.most_common(top_n)][::-1]

    nb_ital = r"$\mathit{Nicotiana}\ \mathit{benthamiana}$"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18.2, 8.2), dpi=FIG02_DPI)
    # Tighten the outer left margin and inter-panel gap to the space the
    # y tick labels actually need (longest taxon/host names), so the panels
    # use the full figure width instead of leaving large blank bands.
    fig.subplots_adjust(wspace=0.38, top=0.81, bottom=0.11, left=0.165, right=0.99)
    bar_h = 0.38

    # Panel A: Top Viroid Taxa
    y_t = list(range(len(top_taxa)))
    t_m = [master_taxa[k] for k in top_taxa]
    t_n = [nat_taxa[k] for k in top_taxa]

    ax1.barh(
        [y + bar_h / 2 for y in y_t],
        t_m,
        height=bar_h,
        color="#2563EB",
        label="Master Dataset",
    )
    ax1.barh(
        [y - bar_h / 2 for y in y_t],
        t_n,
        height=bar_h,
        color="#16A34A",
        label=f"Natural Host Subset (excl. {nb_ital})",
    )
    ax1.set_yticks(y_t)
    ax1.set_yticklabels([format_italic_simple(k) for k in top_taxa], fontsize=11.0)
    ax1.set_xlabel("Number of Sequences", fontsize=11.0, fontweight="bold")
    ax1.set_title("A. Top Viroid Taxa (ICTV binomial names)", fontsize=13.0, fontweight="bold", loc="left", pad=10)

    max_t = max(t_m) if t_m else 1
    ax1.set_xlim(0, max_t * 1.31)
    ax1.grid(axis="x", linestyle="--", alpha=0.4)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    for y, vm, vn in zip(y_t, t_m, t_n):
        nat_pct = (vn / vm * 100.0) if vm > 0 else 0.0
        ax1.text(
            vm + max_t * 0.018,
            y + bar_h / 2,
            f"{vm:,} ({nat_pct:.0f}% natural)",
            va="center",
            ha="left",
            fontsize=9.6,
            color="#1E3A8A",
        )

    # Panel B: Top Recovered Hosts
    y_h = list(range(len(top_hosts)))
    h_m = [master_hosts[k] for k in top_hosts]
    h_n = [nat_hosts[k] for k in top_hosts]

    ax2.barh(
        [y + bar_h / 2 for y in y_h],
        h_m,
        height=bar_h,
        color="#2563EB",
        label="Master Dataset",
    )
    ax2.barh(
        [y - bar_h / 2 for y in y_h],
        h_n,
        height=bar_h,
        color="#16A34A",
        label=f"Natural Host Subset (excl. {nb_ital})",
    )
    ax2.set_yticks(y_h)
    ax2.set_yticklabels([format_italic_simple(k) for k in top_hosts], fontsize=11.0)
    ax2.set_xlabel("Number of Sequences", fontsize=11.0, fontweight="bold")
    ax2.set_title("B. Top Hosts After Metadata Recovery", fontsize=13.0, fontweight="bold", loc="left", pad=10)

    max_h = max(h_m) if h_m else 1
    ax2.set_xlim(0, max_h * 1.38)
    ax2.grid(axis="x", linestyle="--", alpha=0.4)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for y, k, vm, vn in zip(y_h, top_hosts, h_m, h_n):
        nb_cnt = nb_hosts[k]
        suffix = " (model)" if nb_cnt > 0 and vn == 0 else (f" ({vn/vm*100:.0f}% natural)" if vm > 0 else "")
        ax2.text(
            vm + max_h * 0.018,
            y + bar_h / 2,
            f"{vm:,}{suffix}",
            va="center",
            ha="left",
            fontsize=9.6,
            color="#1E3A8A",
        )

    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.91),
        ncol=2,
        frameon=False,
        fontsize=10.5,
    )
    fig.suptitle(
        "Viroid Taxon and Host Distributions Across Analytical Datasets",
        fontsize=14.4,
        fontweight="bold",
        y=0.97,
    )

    plt.savefig(base / FIG02_OUT_PNG, dpi=FIG02_DPI)
    plt.savefig(base / FIG02_OUT_PDF)
    plt.close(fig)
    print(f"[06_plot_fig2_taxa_host] {FIG02_DPI} DPI 생성 완료 -> {FIG02_OUT_PNG}, {FIG02_OUT_PDF}")


def cmd_fig02(ctx: Ctx, args) -> None:
    run_fig02(ctx, input_path=args.input, top_n=args.top_n)


# ---------------------------------------------------------------------------
# fig03 — 07_plot_fig3_recovery.py (verbatim logic, except [NEW] panel A title
# uses the actual master n instead of hardcoded "n = 9,889").
# ---------------------------------------------------------------------------
FIG03_IN_REC = "04_table_metadata_recovery.tsv"
FIG03_IN_META = "03_metadata_recovered.tsv"
FIG03_OUT_PNG = "Figure2_metadata_recovery.png"
FIG03_OUT_PDF = "Figure2_metadata_recovery.pdf"
FIG03_DPI = 600


def fig03_load_recovery_table(path: Path) -> dict:
    assert path.exists(), f"입력 파일이 없습니다: {path}"
    out = {}
    with open(path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            field = (row.get("metadata_field") or "").strip().lower()
            if not field:
                continue
            total = parse_int(row.get("total_master_records", "0"), 0)
            raw_k = parse_int(row.get("raw_known", "0"), 0)
            rec_k = parse_int(
                row.get("after_step2_linked_records")
                or row.get("after_step1_regex_dict")
                or "0", 0
            )
            net_gain = parse_int(row.get("net_gain_vs_raw", str(rec_k - raw_k)), rec_k - raw_k)
            pct = parse_float(
                row.get("effective_known_pct", "0"),
                (rec_k / total * 100.0) if total > 0 else 0.0,
            )
            out[field] = {
                "total": total,
                "raw_known": raw_k,
                "recovered_known": rec_k,
                "net_gain": net_gain,
                "pct": pct,
            }
    for req in ("host", "country", "year"):
        assert req in out, f"04_table_metadata_recovery.tsv에 '{req}' 행이 없습니다."
    return out


def fig03_load_submission_coverage(path: Path, total_fallback: int) -> dict:
    rows = read_tsv_rows(path)
    n = len(rows) if len(rows) > 0 else total_fallback
    cols = set(rows[0].keys())

    eff_country_n = sum(1 for r in rows if is_known(r.get("eff_country", "")))
    eff_year_n = sum(1 for r in rows if is_known(r.get("eff_year", "")))
    sub_year_n = sum(1 for r in rows if is_known(r.get("submission_year", ""))) if "submission_year" in cols else 0

    # Manuscript Figure 2B must not present collection-country copies as
    # independently derived submitter countries.  The recover step tags
    # those rows as submitter_country_source="collection_fallback:<src>";
    # split them out so the figure matches the manuscript counts
    # (independent / fallback copies / unknown).  Fail loudly if the
    # provenance column is absent instead of silently plotting the
    # combined total again.
    assert "submitter_country" in cols and "submitter_country_source" in cols, (
        "submitter_country / submitter_country_source 컬럼이 없어 제출국을 "
        "독립 도출과 fallback 복사로 분리할 수 없습니다. "
        "recover 서브커맨드를 다시 실행한 03_metadata_recovered.tsv를 사용하세요."
    )
    sub_country_independent_n = 0
    sub_country_fallback_n = 0
    for r in rows:
        if not is_known(r.get("submitter_country", "")):
            continue
        src = norm_str(r.get("submitter_country_source", ""))
        if src.startswith("collection_fallback"):
            sub_country_fallback_n += 1
        elif src:
            sub_country_independent_n += 1
        else:
            raise AssertionError(
                "submitter_country는 있으나 submitter_country_source가 비어 있는 "
                "레코드가 있어 독립 도출 여부를 판정할 수 없습니다. "
                "recover 서브커맨드를 다시 실행하세요."
            )
    sub_country_unknown_n = n - sub_country_independent_n - sub_country_fallback_n

    return {
        "n": n,
        "eff_country_n": eff_country_n,
        "eff_year_n": eff_year_n,
        "sub_country_independent_n": sub_country_independent_n,
        "sub_country_fallback_n": sub_country_fallback_n,
        "sub_country_unknown_n": sub_country_unknown_n,
        "sub_year_n": sub_year_n,
    }


def run_fig03(ctx: Ctx, input_path=None):
    import matplotlib.pyplot as plt

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    rec = fig03_load_recovery_table(base / FIG03_IN_REC)
    meta_path = Path(input_path) if input_path else base / FIG03_IN_META
    sub = fig03_load_submission_coverage(meta_path, rec["host"]["total"])
    master_n = rec["host"]["total"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(17.2, 7.8), dpi=FIG03_DPI)
    fig.subplots_adjust(wspace=0.28, top=0.77, bottom=0.14, left=0.07, right=0.98)

    # Panel A: Raw vs. Recovered coverage (%) across Host, Country, Year
    fields = ["host", "country", "year"]
    x_labels = ["Host", "Collection country", "Collection year"]
    x = list(range(len(fields)))
    w = 0.36
    gap = 0.03

    raw_pcts = [
        (rec[k]["raw_known"] / rec[k]["total"] * 100.0) if rec[k]["total"] > 0 else 0.0
        for k in fields
    ]
    rec_pcts = [rec[k]["pct"] for k in fields]
    gains = [rec[k]["net_gain"] for k in fields]
    rec_counts = [rec[k]["recovered_known"] for k in fields]

    b1_raw = ax1.bar([i - (w + gap) / 2 for i in x], raw_pcts, width=w, color="#94A3B8", label="Raw GenBank Known")
    b1_rec = ax1.bar([i + (w + gap) / 2 for i in x], rec_pcts, width=w, color="#2563EB", label="Recovered (Step 1 + Step 2)")

    ax1.set_xticks(x)
    ax1.set_xticklabels(x_labels, fontsize=10.8, fontweight="bold")
    ax1.set_ylabel("Coverage of Master Dataset (%)", fontsize=11.2, fontweight="bold")
    ax1.set_ylim(0, 124)
    ax1.set_title(f"A. Metadata Recovery Performance (n = {master_n:,})", fontsize=12.4, fontweight="bold", loc="left", pad=12)
    ax1.grid(axis="y", linestyle="--", alpha=0.4)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    for i, (rp, cp, cnt, gn) in enumerate(zip(raw_pcts, rec_pcts, rec_counts, gains)):
        ax1.text(
            i - (w + gap) / 2,
            rp + 1.8,
            f"{rp:.1f}%",
            ha="center",
            va="bottom",
            fontsize=9.2,
            fontweight="bold",
            color="#475569",
        )
        ax1.text(
            i + (w + gap) / 2,
            cp + 1.8,
            f"{cp:.2f}%\n({cnt:,}, +{gn:,})",
            ha="center",
            va="bottom",
            fontsize=8.9,
            fontweight="bold",
            color="#1E3A8A",
        )
    ax1.legend(
        handles=[b1_raw, b1_rec],
        loc="upper center",
        bbox_to_anchor=(0.5, 0.99),
        ncol=2,
        frameon=False,
        fontsize=9.8,
    )

    # Panel B: Collection/Effective vs. Submission metadata (Country & Year).
    # For Country, the submission bar is split: independently derived
    # submitter countries (solid, labelled) plus collection-fallback copies
    # stacked on top (hatched, annotated separately).  The combined total
    # is never labelled as submitter-country coverage.
    pairs = [
        ("Country", sub["eff_country_n"], sub["sub_country_independent_n"]),
        ("Year", sub["eff_year_n"], sub["sub_year_n"]),
    ]
    xp = list(range(len(pairs)))
    col_pcts = [p[1] / sub["n"] * 100.0 for p in pairs]
    sub_pcts = [p[2] / sub["n"] * 100.0 for p in pairs]
    fallback_n = sub["sub_country_fallback_n"]
    fallback_pct = fallback_n / sub["n"] * 100.0 if sub["n"] > 0 else 0.0

    b2_col = ax2.bar([i - (w + gap) / 2 for i in xp], col_pcts, width=w, color="#0D9488", label="Collection field")
    b2_sub = ax2.bar([i + (w + gap) / 2 for i in xp], sub_pcts, width=w, color="#D97706", label="Submission metadata")
    b2_fallback = ax2.bar(
        [xp[0] + (w + gap) / 2],
        [fallback_pct],
        width=w,
        bottom=[sub_pcts[0]],
        color="#FDE68A",
        edgecolor="#B45309",
        hatch="///",
        label="Country fallback copies",
    )

    ax2.set_xticks(xp)
    ax2.set_xticklabels([p[0] for p in pairs], fontsize=10.8, fontweight="bold")
    ax2.set_ylabel("Coverage of Master Dataset (%)", fontsize=11.2, fontweight="bold")
    ax2.set_ylim(0, 124)
    ax2.set_title("B. Collection vs. Submission Coverage", fontsize=12.4, fontweight="bold", loc="left", pad=12)
    ax2.grid(axis="y", linestyle="--", alpha=0.4)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for i, (cp, cn) in enumerate(zip(col_pcts, [p[1] for p in pairs])):
        ax2.text(
            i - (w + gap) / 2,
            cp + 1.8,
            f"{cp:.1f}%\n({cn:,})",
            ha="center",
            va="bottom",
            fontsize=9.2,
            fontweight="bold",
            color="#0F766E",
        )
    # Country submission label: independent derivation only, inside the
    # solid segment so it cannot be read as the stacked total.
    ax2.text(
        xp[0] + (w + gap) / 2,
        sub_pcts[0] - 2.0,
        f"{sub_pcts[0]:.2f}%\n({pairs[0][2]:,})\nindependent",
        ha="center",
        va="top",
        fontsize=8.8,
        fontweight="bold",
        color="white",
    )
    if fallback_n > 0:
        ax2.text(
            xp[0] + (w + gap) / 2,
            sub_pcts[0] + fallback_pct + 1.8,
            f"+{fallback_n:,} fallback copies\n({fallback_pct:.2f}%)",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
            color="#B45309",
        )
    # Year submission label above its bar, as before.
    ax2.text(
        xp[1] + (w + gap) / 2,
        sub_pcts[1] + 1.8,
        f"{sub_pcts[1]:.1f}%\n({pairs[1][2]:,})",
        ha="center",
        va="bottom",
        fontsize=9.2,
        fontweight="bold",
        color="#B45309",
    )
    ax2.legend(
        handles=[b2_col, b2_sub, b2_fallback],
        loc="upper center",
        bbox_to_anchor=(0.5, 0.99),
        ncol=2,
        frameon=False,
        fontsize=9.8,
    )

    fig.suptitle(
        "Metadata Recovery Gains and Collection vs. Submission Coverage",
        fontsize=14.4,
        fontweight="bold",
        y=0.95,
    )

    plt.savefig(base / FIG03_OUT_PNG, dpi=FIG03_DPI)
    plt.savefig(base / FIG03_OUT_PDF)
    plt.close(fig)
    print(
        f"[07_plot_fig3_recovery] {FIG03_DPI} DPI 생성 완료 -> {FIG03_OUT_PNG}, {FIG03_OUT_PDF} | "
        f"submitter country independent={sub['sub_country_independent_n']:,}, "
        f"fallback copies={sub['sub_country_fallback_n']:,}, "
        f"unknown={sub['sub_country_unknown_n']:,} (n={sub['n']:,})"
    )


def cmd_fig03(ctx: Ctx, args) -> None:
    run_fig03(ctx, input_path=args.input)


# ---------------------------------------------------------------------------
# fig04 — 08_plot_fig4_temporal_geo_len.py (verbatim logic, except [NEW]:
# lag window from ctx (was -5..40), panel A title computed from data (was
# hardcoded "(1994–2026)"), panel C note about lengths >500 nt not shown).
# ---------------------------------------------------------------------------
FIG04_IN_TSV = "03_metadata_recovered.tsv"
FIG04_OUT_PNG = "Figure5_time_country_length.png"
FIG04_OUT_PDF = "Figure5_time_country_length.pdf"
FIG04_DPI = 600
FIG04_NB_TAXA = 6


def run_fig04(ctx: Ctx, input_path=None):
    import matplotlib.pyplot as plt

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG04_IN_TSV
    rows = read_tsv_rows(in_path)

    years, lags, lens = [], [], []
    country_counts = Counter()
    taxa_top = Counter()
    taxa_nb_counts = Counter()
    region_rows = []
    pair_list = []
    taxa_natlens = defaultdict(list)

    for r in rows:
        eff_year = parse_int(r.get("eff_year", ""), None)
        sub_year = parse_int(r.get("submission_year", ""), None)
        L = parse_int(r.get("seq_length_nt", ""), None)
        t_lbl = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
        c_eff = clean_label(r.get("eff_country", ""), "Unassigned")
        is_nb = is_nb_flag(r.get("is_model_host_nb", ""))
        nb_flag = 1 if is_nb else 0

        if eff_year is not None:
            years.append(eff_year)
        if L is not None:
            lens.append(L)
            taxa_natlens[t_lbl].append(L)
        if c_eff != "Unassigned" and not is_nb:
            country_counts[c_eff] += 1
        if eff_year is not None and sub_year is not None:
            lag = sub_year - eff_year
            if ctx.lag_min <= lag <= ctx.lag_max:
                lags.append(lag)
                pair_list.append((eff_year, sub_year))

        if is_nb:
            taxa_nb_counts[t_lbl] += 1
        else:
            taxa_top[t_lbl] += 1

        if (
            not is_nb
            and c_eff != "Unassigned"
            and eff_year is not None
            and sub_year is not None
        ):
            region_rows.append((c_eff, eff_year, sub_year, nb_flag))

    # Panel A: Temporal trend (natural host only)
    nat_years = sorted(
        parse_int(r.get("eff_year", ""), None)
        for r in rows
        if not is_nb_flag(r.get("is_model_host_nb", ""))
        and parse_int(r.get("eff_year", ""), None) is not None
    )
    year_counts = Counter(nat_years)
    eff_year_vals = [
        parse_int(r.get("eff_year", ""), None)
        for r in rows
        if parse_int(r.get("eff_year", ""), None) is not None
    ]
    year_span = (
        (min(eff_year_vals), max(eff_year_vals))
        if eff_year_vals
        else (ctx.year_min, ctx.year_max)
    )

    # Panel D: Sequence length by taxa (natural hosts)
    top_nat_taxa = [k for k, _ in taxa_top.most_common(FIG04_NB_TAXA)]

    fig = plt.figure(figsize=(21.6, 17.8), dpi=FIG04_DPI)  # 5 panels; lag is in Figure 6B
    gs = fig.add_gridspec(
        3, 2, height_ratios=[1.1, 1.05, 1.0], hspace=0.62, wspace=0.30
    )
    fig.subplots_adjust(left=0.075, right=0.97, top=0.92, bottom=0.055)

    # Panel A — Records over time (natural host)
    ax_a = fig.add_subplot(gs[0, 0])
    xs_a = sorted(year_counts.keys())
    ys_a = [year_counts[x] for x in xs_a]
    ax_a.bar(xs_a, ys_a, color="#2563EB", edgecolor="#1E3A8A", linewidth=0.4, width=0.8)
    ax_a.set_xlabel("Collection year", fontsize=11.0, fontweight="bold")
    ax_a.set_ylabel("Records", fontsize=11.0, fontweight="bold")
    ax_a.set_title(
        f"A. Temporal Trend — Natural Hosts Only (n = {len(nat_years):,} records, "
        f"{year_span[0]}–{year_span[1]})",
        fontsize=12.4, fontweight="bold", loc="left", pad=10
    )
    ax_a.grid(axis="y", linestyle="--", alpha=0.4)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # Panel B — Top countries (natural hosts)
    ax_b = fig.add_subplot(gs[0, 1])
    top_c = country_counts.most_common(10)
    cb_names = [k for k, _ in reversed(top_c)]
    cb_vals = [v for _, v in reversed(top_c)]
    ax_b.barh(cb_names, cb_vals, color="#0D9488", edgecolor="#0F766E", linewidth=0.4)
    if cb_vals:
        ax_b.set_xlim(0, max(cb_vals) * 1.18)
    ax_b.set_xlabel("Records (natural hosts)", fontsize=11.0, fontweight="bold")
    ax_b.set_title("B. Top 10 Sample Countries", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax_b.grid(axis="x", linestyle="--", alpha=0.4)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    for y, v in zip(range(len(cb_names)), cb_vals):
        ax_b.text(v + max(cb_vals) * 0.015, y, f"{v:,}", va="center", fontsize=9.2, fontweight="bold")

    # Panel C — Length distribution (all records, <= 500 nt shown)
    ax_c = fig.add_subplot(gs[1, 0])
    lens_arr = np.array(lens) if lens else np.array([])
    shown = lens_arr[lens_arr <= 500] if lens_arr.size else lens_arr
    ax_c.hist(shown, bins=30, color="#7C3AED", edgecolor="#5B21B6", linewidth=0.4, alpha=0.9)
    ax_c.set_xlim(180, 505)
    ax_c.set_xlabel("Sequence length (nt)", fontsize=11.0, fontweight="bold")
    ax_c.set_ylabel("Records", fontsize=11.0, fontweight="bold")
    n_shown = len(shown)
    n_total_len = len(lens_arr)
    ax_c.set_title(
        "C. Sequence Length Distribution (nt) — lengths ≤500 nt shown"
        f" (n = {n_shown:,} of {n_total_len:,})",
        fontsize=12.4, fontweight="bold", loc="left", pad=10
    )
    ax_c.grid(axis="y", linestyle="--", alpha=0.4)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # Panel D — Length by top natural taxa (violin)
    ax_e = fig.add_subplot(gs[1, 1])
    v_data = [
        taxa_natlens[t] if taxa_natlens[t] else [0]
        for t in top_nat_taxa
    ]
    parts = ax_e.violinplot(v_data, showmeans=True, showmedians=True, widths=0.72)
    for pc in parts["bodies"]:
        pc.set_facecolor("#93C5FD")
        pc.set_edgecolor("#2563EB")
        pc.set_alpha(0.85)
    for key in ("cmeans", "cmedians", "cbars", "cmins", "cmaxes"):
        if key in parts:
            parts[key].set_color("#1E3A8A")
    ax_e.set_xticks(range(1, len(top_nat_taxa) + 1))
    ax_e.set_xticklabels([format_italic_simple(t) for t in top_nat_taxa], fontsize=10.0, rotation=22, ha="right")
    ax_e.set_ylabel("Sequence length (nt)", fontsize=11.0, fontweight="bold")
    ax_e.set_title(
        f"D. Sequence Length by Top {len(top_nat_taxa)} Natural-Host Taxa",
        fontsize=12.4, fontweight="bold", loc="left", pad=10
    )
    ax_e.grid(axis="y", linestyle="--", alpha=0.4)
    ax_e.spines["top"].set_visible(False)
    ax_e.spines["right"].set_visible(False)

    # Panel E — Host-type split by taxon (full width)
    ax_f = fig.add_subplot(gs[2, :])
    all_taxa_sorted = sorted(
        set(list(taxa_top.keys()) + list(taxa_nb_counts.keys())),
        key=lambda k: -(taxa_top[k] + taxa_nb_counts[k]),
    )[:FIG04_NB_TAXA]
    all_taxa_sorted = list(reversed(all_taxa_sorted))  # largest on top
    y_f = list(range(len(all_taxa_sorted)))
    nat_v = [taxa_top[k] for k in all_taxa_sorted]
    nb_v = [taxa_nb_counts[k] for k in all_taxa_sorted]
    ax_f.barh([y + 0.20 for y in y_f], nat_v, height=0.38, color="#16A34A", label="Natural Host")
    ax_f.barh([y - 0.20 for y in y_f], nb_v, height=0.38, color="#D97706", label="N. benthamiana (Model)")
    ax_f.set_yticks(y_f)
    ax_f.set_yticklabels([format_italic_simple(t) for t in all_taxa_sorted], fontsize=10.4)
    ax_f.set_xlim(0, max(nat_v + nb_v) * 1.28)
    ax_f.set_xlabel("Records", fontsize=11.0, fontweight="bold")
    ax_f.set_title("E. Host-Type Split by Taxon", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax_f.grid(axis="x", linestyle="--", alpha=0.4)
    ax_f.spines["top"].set_visible(False)
    ax_f.spines["right"].set_visible(False)
    ax_f.legend(frameon=True, fontsize=10.2, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)

    fig.suptitle(
        "Temporal, Geographic, and Length Characteristics of the Master Cohort",
        fontsize=16.0, fontweight="bold", y=0.975
    )

    plt.savefig(base / FIG04_OUT_PNG, dpi=FIG04_DPI, bbox_inches="tight", pad_inches=0.15)
    plt.savefig(base / FIG04_OUT_PDF, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"[08_plot_fig4_temporal_geo_len] {FIG04_DPI} DPI 생성 완료 -> {FIG04_OUT_PNG}, {FIG04_OUT_PDF}")


def cmd_fig04(ctx: Ctx, args) -> None:
    run_fig04(ctx, input_path=args.input)


# ---------------------------------------------------------------------------
# fig05 — 09_plot_fig5_map_network.py (verbatim logic, except [NEW]: if
# geopandas/cartopy/basemap is unavailable, fall back to built-in simplified
# continent polygons instead of raising RuntimeError; networkx is optional
# and the network panel falls back to plain line drawing).
# ---------------------------------------------------------------------------
FIG05_IN_TSV = "03_metadata_recovered.tsv"
FIG05_OUT_MAP_PNG = "Figure7_world_map.png"
FIG05_OUT_MAP_PDF = "Figure7_world_map.pdf"
FIG05_OUT_NET_PNG = "Figure11_taxon_host_country_flow.png"
FIG05_OUT_NET_PDF = "Figure11_taxon_host_country_flow.pdf"
FIG05_TOP_N = 12
FIG05_DPI = 600
# Simplified continent outlines (lon, lat) used only when no map backend
# is available. [NEW] fallback — original raised RuntimeError here.
_FALLBACK_LAND = [
    [(-168, 66), (-140, 70), (-125, 71), (-110, 68), (-95, 69), (-82, 66), (-77, 62), (-65, 60), (-55, 52), (-65, 45), (-75, 39), (-81, 31), (-84, 30), (-90, 29), (-97, 26), (-105, 20), (-95, 16), (-86, 12), (-83, 9), (-80, 8), (-77, 4), (-80, -3), (-81, -6), (-77, -12), (-72, -18), (-70, -23), (-70, -30), (-72, -37), (-73, -44), (-74, -54), (-68, -55), (-65, -45), (-62, -39), (-58, -34), (-52, -32), (-48, -27), (-41, -22), (-39, -17), (-35, -9), (-35, -5), (-40, -3), (-44, -3), (-50, 0), (-52, 4), (-58, 6), (-62, 9), (-68, 11), (-72, 12), (-76, 10), (-79, 9), (-83, 9), (-87, 13), (-90, 14), (-92, 15), (-96, 16), (-97, 16), (-105, 20), (-105, 23), (-110, 24), (-114, 29), (-117, 33), (-122, 37), (-124, 40), (-124, 48), (-130, 55), (-140, 60), (-152, 58), (-158, 56), (-162, 55), (-168, 66)],
    [(-18, 27), (-15, 27), (-10, 31), (-6, 36), (-2, 37), (0, 39), (3, 42), (8, 44), (10, 44), (13, 45), (16, 40), (18, 40), (20, 40), (23, 37), (26, 36), (30, 36), (33, 31), (36, 36), (36, 33), (43, 30), (48, 29), (51, 28), (54, 26), (57, 25), (59, 22), (58, 20), (55, 17), (52, 15), (48, 14), (44, 13), (43, 12), (41, 11), (40, 15), (39, 18), (37, 20), (38, 24), (35, 28), (33, 27), (32, 31), (30, 32), (27, 31), (22, 33), (19, 33), (15, 32), (12, 33), (10, 34), (10, 37), (8, 37), (5, 37), (0, 36), (-2, 35), (-6, 35), (-9, 32), (-11, 29), (-13, 28), (-17, 21), (-17, 15), (-16, 12), (-13, 8), (-8, 5), (-4, 5), (2, 6), (6, 4), (9, 4), (9, 0), (13, -2), (12, -6), (13, -10), (13, -13), (12, -17), (12, -26), (15, -27), (17, -29), (19, -34), (20, -35), (25, -34), (28, -33), (32, -29), (35, -24), (40, -16), (40, -10), (36, -6), (34, 0), (33, -4), (35, -7), (38, -9), (39, -13), (41, -16), (43, -12), (46, -16), (48, -20), (50, -16), (51, -12), (49, -8), (46, -2), (44, 0), (43, 3), (42, 6), (41, 9), (43, 11), (44, 11), (48, 11), (51, 12), (55, 17), (57, 20), (59, 22), (61, 24), (62, 25), (66, 25), (67, 25), (69, 26), (72, 23), (73, 20), (75, 17), (77, 13), (80, 13), (80, 9), (77, 8), (75, 10), (72, 20), (70, 21), (68, 23), (66, 25), (62, 25), (58, 25), (56, 26), (54, 26), (52, 26), (50, 26), (48, 28), (45, 30), (42, 31), (40, 32), (36, 36), (33, 36), (30, 36), (27, 37), (23, 37), (20, 40), (16, 40), (12, 44), (8, 44), (3, 42), (-2, 37), (-6, 36), (-10, 31), (-15, 27), (-18, 27)],
    [(68, 68), (72, 72), (80, 73), (90, 75), (100, 77), (110, 74), (120, 73), (130, 72), (140, 72), (150, 70), (158, 70), (162, 66), (170, 66), (178, 65), (180, 66), (180, 62), (170, 60), (162, 60), (158, 56), (150, 59), (142, 59), (142, 52), (140, 46), (138, 40), (135, 34), (132, 33), (130, 31), (127, 35), (125, 40), (122, 39), (120, 35), (118, 32), (115, 28), (110, 20), (109, 18), (106, 10), (105, 9), (103, 7), (100, 8), (98, 10), (95, 15), (92, 21), (89, 22), (86, 20), (84, 19), (80, 13), (77, 8), (75, 10), (72, 20), (70, 21), (68, 23), (66, 25), (62, 25), (58, 25), (56, 26), (54, 26), (52, 26), (50, 26), (48, 28), (45, 30), (42, 31), (40, 32), (36, 36), (33, 36), (30, 36), (27, 37), (23, 37), (20, 40), (16, 40), (12, 44), (8, 44), (3, 42), (-2, 37), (-6, 36), (-10, 31), (-15, 27), (-18, 27), (-17, 21), (-17, 15), (-16, 12), (-13, 8), (-8, 5), (-4, 5), (2, 6), (6, 4), (9, 4), (9, 0), (13, -2), (12, -6), (13, -10), (13, -13), (12, -17), (12, -26), (15, -27), (17, -29), (19, -34), (20, -35), (25, -34), (28, -33), (32, -29), (35, -24), (40, -16), (40, -10), (36, -6), (34, 0), (33, -4), (35, -7), (38, -9), (39, -13), (41, -16), (43, -12), (46, -16), (48, -20), (50, -16), (51, -12), (49, -8), (46, -2), (44, 0), (43, 3), (42, 6), (41, 9), (43, 11), (44, 11), (48, 11), (51, 12), (55, 17), (57, 20), (59, 22), (61, 24), (62, 25), (66, 25), (67, 25), (69, 26), (72, 23), (73, 20), (75, 17), (77, 13), (80, 13), (80, 9), (77, 8), (75, 10), (72, 20), (70, 21), (68, 23), (66, 25), (62, 25), (58, 25), (56, 26), (54, 26), (52, 26), (50, 26), (48, 28), (45, 30), (42, 31), (40, 32), (36, 36), (33, 36), (30, 36), (27, 37), (23, 37), (20, 40), (16, 40), (12, 44), (8, 44), (3, 42), (-2, 37), (-6, 36), (-10, 31), (-15, 27), (-18, 27)],
    [(113, -22), (114, -30), (115, -33), (118, -35), (124, -33), (129, -32), (132, -32), (136, -35), (140, -38), (145, -38), (150, -37), (153, -32), (153, -27), (150, -22), (146, -19), (142, -11), (142, -14), (140, -17), (137, -12), (135, -12), (132, -11), (130, -13), (126, -14), (122, -17), (118, -20), (113, -22)],
]


def fig05_draw_fallback_world(ax):
    """[NEW] Draw simplified continent outlines when no map backend exists."""
    from matplotlib.patches import Polygon
    for poly in _FALLBACK_LAND:
        ax.add_patch(
            Polygon(
                poly, closed=True, facecolor="#E8E4D8",
                edgecolor="#9AA0A6", linewidth=0.5, zorder=1
            )
        )


def run_fig05(ctx: Ctx, input_path=None, top_n=FIG05_TOP_N, which="both", natural_country=True):
    import matplotlib.pyplot as plt

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG05_IN_TSV
    rows = read_tsv_rows(in_path)

    country_counts = Counter()
    country_taxa = defaultdict(Counter)
    country_natural = Counter()
    country_nb = Counter()
    pair_counts = Counter()
    taxon_country = defaultdict(Counter)
    taxa_counts = Counter()
    host_counts = Counter()

    for r in rows:
        c_eff = clean_label(r.get("eff_country", ""), "Unassigned")
        t_lbl = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
        h_lbl = clean_label(r.get("eff_host", ""), "Unassigned")
        is_nb = is_nb_flag(r.get("is_model_host_nb", ""))

        if c_eff != "Unassigned":
            country_counts[c_eff] += 1
            country_taxa[c_eff][t_lbl] += 1
            if is_nb:
                country_nb[c_eff] += 1
            else:
                country_natural[c_eff] += 1

        taxa_counts[t_lbl] += 1
        host_counts[h_lbl] += 1

        if c_eff != "Unassigned" and h_lbl != "Unassigned":
            pair_counts[(h_lbl, c_eff)] += 1
            taxon_country[t_lbl][c_eff] += 1

    if which in ("map", "both"):
        # --- Panel: World map (Natural Host Subset) ---
        fig_map, ax_map = plt.subplots(figsize=(17.6, 9.4), dpi=FIG05_DPI)
        fig_map.subplots_adjust(left=0.03, right=0.97, top=0.87, bottom=0.08)

        used_backend = None
        coords = None
        try:
            import geopandas as gpd  # type: ignore
            from matplotlib.colors import LogNorm  # noqa: F401
            world = gpd.read_file(
                gpd.datasets.get_path("naturalearth_lowres")
            )
            world = world.rename(columns={"name": "country"})
            world["count"] = world["country"].map(dict(country_natural)).fillna(0)
            world.plot(
                column="count", cmap="YlOrRd", linewidth=0.6,
                edgecolor="#6B7280", legend=True, ax=ax_map,
                legend_kwds={"label": "Natural host records", "shrink": 0.55},
            )
            used_backend = "geopandas (naturalearth_lowres)"
        except Exception:
            try:
                import cartopy.crs as ccrs  # type: ignore
                import cartopy.feature as cfeature  # type: ignore
                ax_map.remove()
                fig_map.clear()
                ax_map = fig_map.add_subplot(1, 1, 1, projection=ccrs.PlateCarree())
                ax_map.add_feature(cfeature.LAND, facecolor="#E8E4D8", edgecolor="#9AA0A6")
                ax_map.add_feature(cfeature.COASTLINE, linewidth=0.5)
                ax_map.add_feature(cfeature.BORDERS, linewidth=0.4, edgecolor="#9AA0A6")
                coords = {c: COUNTRY_LONLAT.get(c) for c in country_natural}
                used_backend = "cartopy"
            except Exception:
                fig05_draw_fallback_world(ax_map)
                coords = {c: COUNTRY_LONLAT.get(c) for c in country_natural}
                used_backend = "built-in simplified polygons (fallback)"

        if coords is None:
            coords = {c: COUNTRY_LONLAT.get(c) for c in country_natural}

        ax_map.set_xlim(-180, 180)
        ax_map.set_ylim(-60, 85)
        for country, (lon, lat) in coords.items():
            if lon is None or lat is None:
                continue
            n_rec = country_natural.get(country, 0)
            if n_rec <= 0:
                continue
            import math as _math
            _frac = (n_rec / max(country_natural.values())) ** 0.5
            size = 35 + 900 * _frac
            _cmap = plt.get_cmap("YlOrRd")
            ax_map.scatter(
                [lon], [lat], s=size, c=[_cmap(0.08 + 0.92 * _frac)], alpha=0.9,
                edgecolors="#111827", linewidths=0.7, zorder=5,
            )
            if n_rec >= 50:
                _off = {"South Korea": (-40, 12), "Japan": (8, -18),
                        "China": (-6, 10), "Italy": (-32, -12),
                        "Germany": (-34, 14), "Hungary": (10, 10),
                        "Spain": (-38, 0), "Greece": (4, -24),
                        "Turkey": (8, 12), "Tunisia": (-24, -28),
                        "France": (-30, 10), "Netherlands": (-16, 14),
                        "United Kingdom": (-44, 8), "Poland": (6, 12),
                        }.get(country, (4, 4))
                ax_map.annotate(
                    f"{country}\n({n_rec:,})", (lon, lat),
                    xytext=_off, textcoords="offset points",
                    fontsize=9.0, fontweight="bold", color="black", zorder=6,
                )
        import matplotlib.patheffects as _pe
        for _txt in ax_map.texts:
            _txt.set_path_effects([_pe.withStroke(linewidth=2.6, foreground="white")])
        _maxn = max(country_natural.values()) if country_natural else 1
        for _v in sorted({50, 200, 500, _maxn}):
            if _v <= _maxn:
                import math as _m
                _f = (_v / _maxn) ** 0.5
                ax_map.scatter([], [], s=35 + 900 * _f,
                               c=[plt.get_cmap("YlOrRd")(0.25 + 0.75 * _f)],
                               alpha=0.88, edgecolors="#111827", label=f"{_v:,} records")
        ax_map.legend(title="Circle size and colour = records", loc="lower left",
                      bbox_to_anchor=(0.008, 0.012),
                      fontsize=9.0, title_fontsize=9.5, framealpha=0.92,
                      labelspacing=1.9, borderpad=1.4, handletextpad=1.4)
        ax_map.set_title(
            "World Map — Natural Host Records by Collection Country",
            fontsize=13.0, fontweight="bold", loc="left", pad=10
        )
        ax_map.set_xlabel("Longitude", fontsize=10.5)
        ax_map.set_ylabel("Latitude", fontsize=10.5)
        fig_map.savefig(base / FIG05_OUT_MAP_PNG, dpi=FIG05_DPI,
                        bbox_inches="tight", pad_inches=0.25)
        fig_map.savefig(base / FIG05_OUT_MAP_PDF,
                        bbox_inches="tight", pad_inches=0.25)
        plt.close(fig_map)
        print(f"[09_plot_fig5_map_network] map backend: {used_backend} -> {FIG05_OUT_MAP_PNG}, {FIG05_OUT_MAP_PDF}")

    if which in ("flow", "both"):
        # --- Figure 11: Flow from top taxa to top hosts to top sample countries ---
        # Natural host records with a known sample country; top-7 sets are
        # reselected inside that subset. Records are kept only when taxon,
        # host, and country are all in the top-7 sets.
        # Default design (Cho, 2026-12-16): natural host records with a
        # known sample country only; the top seven taxa, hosts and
        # countries are reselected inside that subset (n = 6,066 in the
        # manuscript dataset, intersection n = 2,138).
        flow_rows = [
            r for r in rows
            if not is_nb_flag(r.get("is_model_host_nb", ""))
            and clean_label(r.get("eff_country", ""), "Unassigned") != "Unassigned"
        ] if natural_country else list(rows)
        sub_taxa, sub_hosts, sub_ctry = Counter(), Counter(), Counter()
        for r in flow_rows:
            t0 = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
            h0 = clean_label(r.get("eff_host", ""), "Unassigned")
            c0 = clean_label(r.get("eff_country", ""), "Unassigned")
            if t0 != "Unassigned":
                sub_taxa[t0] += 1
            if not is_non_host_label(h0):
                sub_hosts[h0] += 1
            if c0 != "Unassigned":
                sub_ctry[c0] += 1
        top_taxa_f = [t for t, _ in sub_taxa.most_common(7)]
        top_hosts_f = [h for h, _ in sub_hosts.most_common(7)]
        top_ctry_f = [c for c, _ in sub_ctry.most_common(7)]
        print(f"[Figure 11 flow] subset records: {len(flow_rows):,} "
              f"(natural host, known sample country); "
              f"top taxa={top_taxa_f}; top hosts={top_hosts_f}; "
              f"top countries={top_ctry_f}")
        th_pairs, hc_pairs = Counter(), Counter()
        n_flow = 0
        for r in flow_rows:
            t = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
            h = clean_label(r.get("eff_host", ""), "Unassigned")
            c = clean_label(r.get("eff_country", ""), "Unassigned")
            if t in top_taxa_f and h in top_hosts_f and c in top_ctry_f:
                th_pairs[(t, h)] += 1
                hc_pairs[(h, c)] += 1
                n_flow += 1
        cols = [top_taxa_f, top_hosts_f, top_ctry_f]
        col_totals = []
        for idx, names in enumerate(cols):
            tot = {}
            for nm in names:
                if idx == 0:
                    tot[nm] = sum(v for (t, h), v in th_pairs.items() if t == nm)
                elif idx == 1:
                    tot[nm] = sum(v for (t, h), v in th_pairs.items() if h == nm)
                else:
                    tot[nm] = sum(v for (h, c), v in hc_pairs.items() if c == nm)
            col_totals.append(tot)
        dropped = [[nm for nm in names if col_totals[i][nm] == 0]
                   for i, names in enumerate(cols)]
        if any(dropped):
            print(f"[Figure 11 flow] top-seven set members with no records in "
                  f"the intersection, not shown: taxa={dropped[0]}, "
                  f"hosts={dropped[1]}, countries={dropped[2]}")
        cols = [[nm for nm in names if col_totals[i][nm] > 0] for i, names in enumerate(cols)]
        palette = ["#2563EB", "#DC2626", "#059669", "#D97706", "#7C3AED",
                   "#0891B2", "#DB2777", "#65A30D"]
        taxon_color = {t: palette[i % len(palette)] for i, t in enumerate(cols[0])}
        host_color = {h: palette[(i + 3) % len(palette)] for i, h in enumerate(cols[1])}
        fig_net, ax_net = plt.subplots(figsize=(18.5, 10.5), dpi=FIG05_DPI)
        fig_net.subplots_adjust(left=0.02, right=0.98, top=0.86, bottom=0.06)
        ax_net.set_xlim(0, 10)
        ax_net.set_ylim(0, 100)
        ax_net.axis("off")
        xs = [2.35, 5.0, 7.65]
        gap = 2.2
        spans = []  # per column: name -> (y_bottom, y_top)
        for idx, names in enumerate(cols):
            total = sum(col_totals[idx][nm] for nm in names) or 1
            usable = 88 - gap * max(0, len(names) - 1)
            y = 94
            span = {}
            for nm in names:
                hgt = usable * col_totals[idx][nm] / total
                span[nm] = (y - hgt, y)
                y -= hgt + gap
            spans.append(span)
        from matplotlib.patches import PathPatch, Rectangle
        from matplotlib.path import Path as MplPath
        def ribbon(x0, y0b, y0t, x1, y1b, y1t, color):
            xm = (x0 + x1) / 2
            verts = [(x0, y0t), (xm, y0t), (xm, y1t), (x1, y1t),
                     (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0t)]
            codes = [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
                     MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
                     MplPath.CLOSEPOLY]
            ax_net.add_patch(PathPatch(MplPath(verts, codes), facecolor=color,
                                       edgecolor="none", alpha=0.42, zorder=1))
        # ribbons taxon -> host (colour by taxon), host -> country (colour by host)
        for (pairs, src_i, dst_i, cmap) in [(th_pairs, 0, 1, taxon_color),
                                            (hc_pairs, 1, 2, host_color)]:
            src_used = {nm: spans[src_i][nm][1] for nm in cols[src_i]}
            dst_used = {nm: spans[dst_i][nm][1] for nm in cols[dst_i]}
            src_total = {nm: col_totals[src_i][nm] for nm in cols[src_i]}
            dst_total = {nm: col_totals[dst_i][nm] for nm in cols[dst_i]}
            for (a, b), v in sorted(pairs.items(), key=lambda kv: -kv[1]):
                if a not in spans[src_i] or b not in spans[dst_i]:
                    continue
                hs = (spans[src_i][a][1] - spans[src_i][a][0]) * v / max(1, src_total[a])
                hd = (spans[dst_i][b][1] - spans[dst_i][b][0]) * v / max(1, dst_total[b])
                ribbon(xs[src_i] + 0.14, src_used[a] - hs, src_used[a],
                       xs[dst_i] - 0.14, dst_used[b] - hd, dst_used[b], cmap[a])
                src_used[a] -= hs
                dst_used[b] -= hd
        host_label_y = {}
        _prev_label_y = None
        for nm in cols[1]:  # top to bottom; keep labels >= 2.4 units apart
            _desired = spans[1][nm][1] + 0.7
            _ly = _desired if _prev_label_y is None else min(_desired, _prev_label_y - 2.4)
            host_label_y[nm] = _ly
            _prev_label_y = _ly
        for idx, names in enumerate(cols):
            for nm in names:
                yb, yt = spans[idx][nm]
                color = (taxon_color.get(nm) or host_color.get(nm) or "#475569")
                ax_net.add_patch(Rectangle((xs[idx] - 0.14, yb), 0.28, yt - yb,
                                           facecolor=color, edgecolor="#111827",
                                           linewidth=0.7, zorder=3))
                label = format_italic_simple(nm) if idx < 2 else nm
                txt = f"{label}  (n = {col_totals[idx][nm]:,})"
                if idx == 0:
                    ax_net.text(xs[idx] - 0.28, (yb + yt) / 2, txt, ha="right",
                                va="center", fontsize=10.5)
                elif idx == 2:
                    ax_net.text(xs[idx] + 0.28, (yb + yt) / 2, txt, ha="left",
                                va="center", fontsize=10.5)
                else:
                    ax_net.text(xs[idx], host_label_y[nm], txt, ha="center",
                                va="bottom", fontsize=10.5)
        for x, head in zip(xs, ["Viroid taxon", "Host", "Sample country"]):
            ax_net.text(x, 97.5, head, ha="center", va="bottom",
                        fontsize=13, fontweight="bold")
        ax_net.set_title(
            "Flow from Top Viroid Taxa to Top Hosts to Top Sample Countries\n"
            f"(natural host records with known sample country, n = {len(flow_rows):,}; "
            f"records in all three top seven sets, n = {n_flow:,})",
            fontsize=14.5, fontweight="bold", loc="left", pad=26)
        fig_net.savefig(base / FIG05_OUT_NET_PNG, dpi=FIG05_DPI, bbox_inches="tight", pad_inches=0.15)
        fig_net.savefig(base / FIG05_OUT_NET_PDF, bbox_inches="tight", pad_inches=0.15)
        plt.close(fig_net)
        print(f"[Figure 11 flow] n = {n_flow:,} -> {FIG05_OUT_NET_PNG}, {FIG05_OUT_NET_PDF}")

def cmd_fig05(ctx: Ctx, args) -> None:
    run_fig05(ctx, input_path=args.input, top_n=args.top_n, which="map")


def cmd_fig09(ctx: Ctx, args) -> None:
    run_fig05(ctx, input_path=args.input, top_n=args.top_n, which="flow",
              natural_country=getattr(args, "natural_country", True))


# ---------------------------------------------------------------------------
# fig06 — 10_unified_analysis_and_fig6.py (verbatim logic, except [NEW]:
# panel D x-label uses the actual master n instead of hardcoded "n = 9,889";
# diversity per dimension is collected by counting taxon labels per
# (dimension, entity) and written to 10_table_country_host_diversity.tsv).
# [FIX] 13_export_manuscript_tables requires 12_table_country_host_diversity.tsv
# (REQUIRED_FILE) but no original script writes it — fig06 now writes it.
# ---------------------------------------------------------------------------
FIG06_IN_TSV = "03_metadata_recovered.tsv"
FIG06_OUT_PNG = "Figure8_country_host_region_time.png"
FIG06_OUT_PDF = "Figure8_country_host_region_time.pdf"
FIG06_OUT_TSV = "10_table_country_host_diversity.tsv"
FIG06_DPI = 600
FIG06_TOP_N = 15


def run_fig06(ctx: Ctx, input_path=None, top_n=FIG06_TOP_N):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG06_IN_TSV
    rows = read_tsv_rows(in_path)

    country_counts = Counter()
    country_taxa = defaultdict(set)
    host_counts = Counter()
    host_taxa = defaultdict(set)
    year_counts = Counter()
    year_country = defaultdict(set)
    region_counts = Counter()
    region_country = defaultdict(set)
    region_taxa = defaultdict(set)  # [FIX] region별 고유 분류군 수 (원본은 국가 수로 잘못 집계될 수 있음)
    year_taxa = defaultdict(set)

    for r in rows:
        t_lbl = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
        c_eff = clean_label(r.get("eff_country", ""), "Unassigned")
        h_lbl = clean_label(r.get("eff_host", ""), "Unassigned")
        is_nb = is_nb_flag(r.get("is_model_host_nb", ""))
        eff_year = parse_int(r.get("eff_year", ""), None)

        if c_eff != "Unassigned":
            country_counts[c_eff] += 1
            country_taxa[c_eff].add(t_lbl)
            reg = assign_region(c_eff)
            region_counts[reg] += 1
            region_country[reg].add(c_eff)
            region_taxa[reg].add(t_lbl)
        if h_lbl != "Unassigned" and not is_non_host_label(h_lbl):
            host_counts[h_lbl] += 1
            host_taxa[h_lbl].add(t_lbl)
        if eff_year is not None:
            year_counts[eff_year] += 1
            year_taxa[eff_year].add(t_lbl)
            if c_eff != "Unassigned":
                year_country[eff_year].add(c_eff)

    _non_host = Counter(
        clean_label(r.get("eff_host", ""), "Unassigned") for r in rows
        if clean_label(r.get("eff_host", ""), "Unassigned") != "Unassigned"
        and is_non_host_label(clean_label(r.get("eff_host", ""), "Unassigned"))
    )
    if _non_host:
        print(f"[Figure 8/9] non-host labels excluded from host rankings: "
              f"{dict(_non_host)} (total {sum(_non_host.values()):,} records)")

    fig = plt.figure(figsize=(19.6, 12.6), dpi=FIG06_DPI)
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.24)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.90, bottom=0.07)

    # Panel A — Top countries (bar + cumulative %)
    top_c = country_counts.most_common(top_n)
    c_names = [k for k, _ in top_c][::-1]
    c_vals = [v for _, v in top_c][::-1]
    total_c = sum(country_counts.values())
    cum_c = {}
    _run = 0
    for _k, _v in top_c:  # descending order, as read top to bottom
        _run += _v
        cum_c[_k] = _run / total_c * 100 if total_c else 0.0
    print(f"[Figure 8A] top {len(top_c)} countries cumulative share: "
          f"{cum_c[top_c[-1][0]]:.1f}% of {total_c:,} country-known records"
          if top_c else "[Figure 8A] no country data")

    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.barh(c_names, c_vals, color="#2563EB", edgecolor="#1E3A8A", linewidth=0.4)
    if c_vals:
        ax_a.set_xlim(0, max(c_vals) * 1.42)
    ax_a.set_xlabel("Records", fontsize=10.8, fontweight="bold")
    ax_a.set_title("A. Top Countries by Records", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax_a.grid(axis="x", linestyle="--", alpha=0.4)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    for _y, (_nm, _v) in enumerate(zip(c_names, c_vals)):
        ax_a.text(_v + max(c_vals) * 0.015, _y,
                  f"{_v:,} ({cum_c[_nm]:.1f}% cum.)",
                  va="center", fontsize=8.8, fontweight="bold")

    # Panel B — Top hosts (bar + cumulative %)
    top_h = host_counts.most_common(top_n)
    h_names = [format_italic_simple(k) for k, _ in top_h][::-1]
    h_vals = [v for _, v in top_h][::-1]
    total_h = sum(host_counts.values())
    cum_h = {}
    _run = 0
    for _k, _v in top_h:
        _run += _v
        cum_h[_k] = _run / total_h * 100 if total_h else 0.0
    print(f"[Figure 8B] top {len(top_h)} hosts cumulative share: "
          f"{cum_h[top_h[-1][0]]:.1f}% of {total_h:,} host-known records"
          if top_h else "[Figure 8B] no host data")
    h_keys = [k for k, _ in top_h][::-1]

    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.barh(h_names, h_vals, color="#16A34A", edgecolor="#14532D", linewidth=0.4)
    if h_vals:
        ax_b.set_xlim(0, max(h_vals) * 1.42)
    ax_b.set_xlabel("Records", fontsize=10.8, fontweight="bold")
    ax_b.set_title("B. Top Hosts by Records", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax_b.grid(axis="x", linestyle="--", alpha=0.4)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    for _y, (_nm, _v) in enumerate(zip(h_keys, h_vals)):
        ax_b.text(_v + max(h_vals) * 0.015, _y,
                  f"{_v:,} ({cum_h[_nm]:.1f}% cum.)",
                  va="center", fontsize=8.8, fontweight="bold")

    # Panel C — Records per year (line + bars)
    years_sorted = sorted(year_counts.keys())
    y_vals = [year_counts[y] for y in years_sorted]

    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.bar(years_sorted, y_vals, color="#93C5FD", edgecolor="#2563EB", linewidth=0.4, width=0.8)
    ax_c.plot(years_sorted, y_vals, color="#1D4ED8", marker="o", markersize=3.2, linewidth=1.4)
    ax_c.set_xlabel("Collection year", fontsize=10.8, fontweight="bold")
    ax_c.set_ylabel("Records", fontsize=10.8, fontweight="bold")
    ax_c.set_title("C. Records per Collection Year", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax_c.grid(axis="y", linestyle="--", alpha=0.4)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.xaxis.set_major_locator(MultipleLocator(5))

    # Panel D — Region × year heatmap (counts)
    region_names = sorted(region_counts.keys())
    years_all = sorted(year_counts.keys())
    heat = np.zeros((len(region_names), len(years_all)), dtype=int)
    for r in rows:
        c_eff = clean_label(r.get("eff_country", ""), "Unassigned")
        eff_year = parse_int(r.get("eff_year", ""), None)
        if c_eff == "Unassigned" or eff_year is None:
            continue
        reg = assign_region(c_eff)
        heat[region_names.index(reg), years_all.index(eff_year)] += 1

    ax_d = fig.add_subplot(gs[1, 1])
    im = ax_d.imshow(heat, aspect="auto", cmap="YlOrRd", interpolation="nearest")
    ax_d.set_yticks(range(len(region_names)))
    ax_d.set_yticklabels(region_names, fontsize=9.8)
    ax_d.set_xticks(range(0, len(years_all), max(1, len(years_all) // 10)))
    ax_d.set_xticklabels([years_all[i] for i in range(0, len(years_all), max(1, len(years_all) // 10))], rotation=30, ha="right", fontsize=9.2)
    ax_d.set_xlabel(f"Collection year (n = {int(heat.sum()):,} records with known region and year)", fontsize=10.8, fontweight="bold")
    ax_d.set_title("D. Region × Year Heatmap (record counts)", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    fig.colorbar(im, ax=ax_d, shrink=0.85, label="Records")

    fig.suptitle(
        "Unified Country, Host, Region, and Temporal Distributions",
        fontsize=14.6, fontweight="bold", y=0.97
    )

    plt.savefig(base / FIG06_OUT_PNG, dpi=FIG06_DPI, bbox_inches="tight", pad_inches=0.15)
    plt.savefig(base / FIG06_OUT_PDF, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)

    # [FIX] write the diversity TSV that 13_export_manuscript_tables requires
    # (original 12_country_and_host_diversity_fig8.py only wrote the figure).
    div_rows = []
    for dim_name, counts, taxa_map in [
        ("country", country_counts, country_taxa),
        ("host", host_counts, host_taxa),
        ("region", region_counts, region_taxa),
    ]:
        for entity, tot in counts.most_common():
            taxa = taxa_map[entity]
            # dominant taxon = most frequent taxon label within this entity
            sub = Counter(
                clean_label(r.get("taxon_label_clean", ""), "Unassigned")
                for r in rows
                if (
                    (dim_name == "country" and clean_label(r.get("eff_country", ""), "Unassigned") == entity)
                    or (dim_name == "host" and clean_label(r.get("eff_host", ""), "Unassigned") == entity)
                    or (dim_name == "region" and assign_region(clean_label(r.get("eff_country", ""), "Unassigned")) == entity)
                )
            )
            dom, dom_n = sub.most_common(1)[0] if sub else ("", 0)
            div_rows.append(
                {
                    "dimension": dim_name,
                    "entity": entity,
                    "total_records": tot,
                    "unique_viroid_taxa": len(taxa),
                    "dominant_taxon": dom,
                    "dominant_share_pct": round(dom_n / tot * 100, 2) if tot else 0.0,
                }
            )
    write_tsv(
        base / FIG06_OUT_TSV,
        ["dimension", "entity", "total_records", "unique_viroid_taxa", "dominant_taxon", "dominant_share_pct"],
        div_rows,
    )
    print(f"[10_unified_analysis_and_fig6] {FIG06_DPI} DPI 생성 완료 -> {FIG06_OUT_PNG}, {FIG06_OUT_PDF}, {FIG06_OUT_TSV}")


def cmd_fig06(ctx: Ctx, args) -> None:
    run_fig06(ctx, input_path=args.input, top_n=args.top_n)


# ---------------------------------------------------------------------------
# fig07 — 11_temporal_taxonomy_tissue_fig7.py (verbatim logic, except [NEW]:
# lag window from ctx (was -5..60); panel D x-label uses the actual master n
# instead of hardcoded "n = 9,889").
# ---------------------------------------------------------------------------
FIG07_IN_TSV = "03_metadata_recovered.tsv"
FIG07_OUT_PNG = "Figure6_taxon_year_lag_sources.png"
FIG07_OUT_PDF = "Figure6_taxon_year_lag_sources.pdf"
FIG07_DPI = 600


def run_fig07(ctx: Ctx, input_path=None):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG07_IN_TSV
    rows = read_tsv_rows(in_path)

    # Panel A: Taxa over time (heatmap)
    taxa_year = defaultdict(Counter)
    year_set = set()
    taxa_totals = Counter()
    for r in rows:
        t_lbl = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
        eff_year = parse_int(r.get("eff_year", ""), None)
        if eff_year is None:
            continue
        taxa_year[t_lbl][eff_year] += 1
        year_set.add(eff_year)
        taxa_totals[t_lbl] += 1
    top_taxa = [k for k, _ in taxa_totals.most_common(10)]
    years_sorted = sorted(year_set)
    heat_a = np.zeros((len(top_taxa), len(years_sorted)), dtype=float)
    for i, t in enumerate(top_taxa):
        for j, y in enumerate(years_sorted):
            heat_a[i, j] = taxa_year[t].get(y, 0)

    # Panel B: Submission lag distribution
    lags = []
    for r in rows:
        eff_year = parse_int(r.get("eff_year", ""), None)
        sub_year = parse_int(r.get("submission_year", ""), None)
        if eff_year is not None and sub_year is not None:
            lag = sub_year - eff_year
            if ctx.lag_min <= lag <= ctx.lag_max:
                lags.append(lag)
    lags_arr = np.array(lags) if lags else np.array([])
    med_lag = float(np.median(lags_arr)) if lags_arr.size else np.nan
    q1 = float(np.percentile(lags_arr, 25)) if lags_arr.size else np.nan
    q3 = float(np.percentile(lags_arr, 75)) if lags_arr.size else np.nan
    n_pairs = len(lags)
    n_pairs_total = sum(
        1
        for r in rows
        if parse_int(r.get("eff_year", ""), None) is not None
        and parse_int(r.get("submission_year", ""), None) is not None
    )

    # Panel C: Host tissue/source categories
    tissue_counts = Counter()
    for r in rows:
        src = clean_label(r.get("raw_isolation_source", ""), "Unassigned")
        tissue_counts[src] += 1
    n_unassigned_src = tissue_counts.get("Unassigned", 0)
    top_tissue = [(k, v) for k, v in tissue_counts.most_common()
                  if k != "Unassigned"][:12]
    print(f"[Figure 6C] isolation source unassigned: {n_unassigned_src:,} records "
          f"excluded from panel C; assigned sources shown: {len(top_tissue)}")

    # Panel D: Cumulative records by year
    year_counts = Counter(
        parse_int(r.get("eff_year", ""), None)
        for r in rows
        if parse_int(r.get("eff_year", ""), None) is not None
    )
    ys = sorted(year_counts.keys())
    cum = np.cumsum([year_counts[y] for y in ys])

    fig = plt.figure(figsize=(19.6, 12.6), dpi=FIG07_DPI)
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.24)
    fig.subplots_adjust(left=0.145, right=0.975, top=0.90, bottom=0.07)

    ax_a = fig.add_subplot(gs[0, 0])
    im_a = ax_a.imshow(heat_a, aspect="auto", cmap="YlGnBu", interpolation="nearest")
    ax_a.set_yticks(range(len(top_taxa)))
    ax_a.set_yticklabels([format_italic_simple(t) for t in top_taxa], fontsize=10.2)
    ax_a.set_xticks(range(0, len(years_sorted), max(1, len(years_sorted) // 10)))
    ax_a.set_xticklabels([years_sorted[i] for i in range(0, len(years_sorted), max(1, len(years_sorted) // 10))], rotation=30, ha="right", fontsize=9.2)
    ax_a.set_xlabel("Collection year", fontsize=10.8, fontweight="bold")
    ax_a.set_title("A. Top 10 Taxa × Year Heatmap (record counts)", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    fig.colorbar(im_a, ax=ax_a, shrink=0.85, label="Records")

    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.hist(
        lags_arr,
        bins=np.arange(ctx.lag_min, ctx.lag_max + 1, 2),
        color="#D97706", edgecolor="#B45309", linewidth=0.4, alpha=0.9,
    )
    ax_b.axvline(med_lag, color="#7F1D1D", linestyle="--", linewidth=1.6, label=f"Median {med_lag:.1f} yr")
    ax_b.set_xlabel("Submission lag (years)", fontsize=10.8, fontweight="bold")
    ax_b.set_ylabel("Records", fontsize=10.8, fontweight="bold")
    ax_b.set_title(
        f"B. Submission Lag Distribution — Median {med_lag:.1f} yr, IQR {q1:.1f}–{q3:.1f} yr\n"
        f"(paired n = {n_pairs:,}"
        + (f"; {n_pairs_total - n_pairs:,} pair(s) outside the {ctx.lag_min}..{ctx.lag_max} window"
           if n_pairs_total != n_pairs else "")
        + ")",
        fontsize=12.4, fontweight="bold", loc="left", pad=10
    )
    ax_b.grid(axis="y", linestyle="--", alpha=0.4)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(frameon=False, fontsize=9.6)

    ax_c = fig.add_subplot(gs[1, 0])
    t_names = [k for k, _ in reversed(top_tissue)]
    t_vals = [v for _, v in reversed(top_tissue)]
    ax_c.barh(t_names, t_vals, color="#7C3AED", edgecolor="#5B21B6", linewidth=0.4)
    if t_vals:
        ax_c.set_xlim(0, max(t_vals) * 1.22)
    ax_c.set_xlabel("Records", fontsize=10.8, fontweight="bold")
    ax_c.set_title(f"C. Top Isolation Sources (assigned only; "
                   f"unassigned n = {n_unassigned_src:,} excluded)",
                   fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax_c.grid(axis="x", linestyle="--", alpha=0.4)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    for y, v in zip(range(len(t_names)), t_vals):
        ax_c.text(v + (max(t_vals) * 0.015 if t_vals else 0), y, f"{v:,}",
                  va="center", fontsize=9.0, fontweight="bold")

    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.plot(ys, cum, color="#1D4ED8", marker="o", markersize=3.2, linewidth=1.6)
    ax_d.fill_between(ys, cum, color="#93C5FD", alpha=0.35)
    ax_d.set_xlabel(f"Collection year (n = {int(cum[-1]) if len(cum) else 0:,} records with known year)", fontsize=10.8, fontweight="bold")
    ax_d.set_ylabel("Cumulative records", fontsize=10.8, fontweight="bold")
    ax_d.set_title("D. Cumulative Records by Collection Year", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax_d.grid(axis="y", linestyle="--", alpha=0.4)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.xaxis.set_major_locator(MultipleLocator(5))

    fig.suptitle(
        "Temporal Taxonomy, Submission Lag, Tissue Sources, and Accumulation",
        fontsize=14.6, fontweight="bold", y=0.97
    )

    plt.savefig(base / FIG07_OUT_PNG, dpi=FIG07_DPI, bbox_inches="tight", pad_inches=0.15)
    plt.savefig(base / FIG07_OUT_PDF, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"[11_temporal_taxonomy_tissue_fig7] {FIG07_DPI} DPI 생성 완료 -> {FIG07_OUT_PNG}, {FIG07_OUT_PDF}")


def cmd_fig07(ctx: Ctx, args) -> None:
    run_fig07(ctx, input_path=args.input)


# ---------------------------------------------------------------------------
# fig08 — 12_country_and_host_diversity_fig8.py (verbatim logic)
# ---------------------------------------------------------------------------
FIG08_IN_DIV = "10_table_country_host_diversity.tsv"
FIG08_OUT_PNG = "Figure9_country_host_diversity.png"
FIG08_OUT_PDF = "Figure9_country_host_diversity.pdf"
FIG08_DPI = 600


def run_fig08(ctx: Ctx, input_path=None):
    import matplotlib.pyplot as plt

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG08_IN_DIV
    assert in_path.exists(), f"입력 파일이 없습니다: {in_path} (fig08을 먼저 실행하세요)"
    rows = read_tsv_rows(in_path)

    country_rows = [r for r in rows if r.get("dimension") == "country"]
    host_rows = [r for r in rows if r.get("dimension") == "host"
                 and not is_non_host_label(r.get("entity", ""))]
    _dropped = [r for r in rows if r.get("dimension") == "host"
                and is_non_host_label(r.get("entity", ""))]
    if _dropped:
        print("[Figure 9] non-host labels excluded: " +
              ", ".join(f"{r.get('entity')} ({r.get('total_records')} records)"
                        for r in _dropped))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18.2, 8.6), dpi=FIG08_DPI)
    fig.subplots_adjust(wspace=0.35, top=0.82, bottom=0.12, left=0.20, right=0.985)

    # Panel A: Top countries by unique viroid taxa
    top_c = sorted(country_rows, key=lambda r: int(r.get("unique_viroid_taxa", 0) or 0), reverse=True)[:15]
    c_names = [r["entity"] for r in reversed(top_c)]
    c_taxa = [int(r.get("unique_viroid_taxa", 0) or 0) for r in reversed(top_c)]
    c_tot = [int(r.get("total_records", 0) or 0) for r in reversed(top_c)]

    ax1.barh(c_names, c_taxa, color="#2563EB", edgecolor="#1E3A8A", linewidth=0.4)
    ax1.set_xlabel("Unique viroid taxa", fontsize=11.0, fontweight="bold")
    ax1.set_title("A. Country Diversity — Unique Viroid Taxa", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.4)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    for y, (nt, tot) in enumerate(zip(c_taxa, c_tot)):
        ax1.text(nt + max(c_taxa) * 0.015, y, f"{nt} taxa / {tot:,} rec.", va="center", fontsize=9.0, fontweight="bold")

    # Panel B: Top hosts by unique viroid taxa
    top_h = sorted(host_rows, key=lambda r: int(r.get("unique_viroid_taxa", 0) or 0), reverse=True)[:15]
    h_names = [format_italic_simple(r["entity"]) for r in reversed(top_h)]
    h_taxa = [int(r.get("unique_viroid_taxa", 0) or 0) for r in reversed(top_h)]
    h_tot = [int(r.get("total_records", 0) or 0) for r in reversed(top_h)]

    ax2.barh(h_names, h_taxa, color="#16A34A", edgecolor="#14532D", linewidth=0.4)
    ax2.set_xlabel("Unique viroid taxa", fontsize=11.0, fontweight="bold")
    ax2.set_title("B. Host Diversity — Unique Viroid Taxa", fontsize=12.4, fontweight="bold", loc="left", pad=10)
    ax2.grid(axis="x", linestyle="--", alpha=0.4)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for y, (nt, tot) in enumerate(zip(h_taxa, h_tot)):
        ax2.text(nt + max(h_taxa) * 0.015, y, f"{nt} taxa / {tot:,} rec.", va="center", fontsize=9.0, fontweight="bold")

    fig.suptitle(
        "Country and Host Diversity — Unique Viroid Taxa per Entity",
        fontsize=14.4, fontweight="bold", y=0.97
    )

    plt.savefig(base / FIG08_OUT_PNG, dpi=FIG08_DPI, bbox_inches="tight", pad_inches=0.15)
    plt.savefig(base / FIG08_OUT_PDF, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"[12_country_and_host_diversity_fig8] {FIG08_DPI} DPI 생성 완료 -> {FIG08_OUT_PNG}, {FIG08_OUT_PDF}")


def cmd_fig08(ctx: Ctx, args) -> None:
    run_fig08(ctx, input_path=args.input)



# ---------------------------------------------------------------------------
# fig10 / fig11 — [NEW 2026-12-17] additional analyses (Gemini proposal,
# adopted by Cho). Existing commands are unchanged; these two read the
# recovered TSV only, so recover/analyze do not need to be rerun. The
# source tags written by run_recover (host_source / country_source /
# year_source) already separate structured field, free text and linked
# record provenance.
# ---------------------------------------------------------------------------
FIG10_IN_REC = "03_metadata_recovered.tsv"
FIG10_OUT_PNG = "Figure3_recovery_provenance.png"
FIG10_OUT_PDF = "Figure3_recovery_provenance.pdf"
FIG10_OUT_TSV = "Figure3_recovery_provenance.tsv"
FIG10_DPI = 600

FIG11_IN_REC = "03_metadata_recovered.tsv"
FIG11_OUT_PNG = "Figure10_record_count_vs_taxon_richness.png"
FIG11_OUT_PDF = "Figure10_record_count_vs_taxon_richness.pdf"
FIG11_OUT_TSV = "Figure10_record_count_vs_taxon_richness.tsv"
FIG11_DPI = 600

# Provenance categories in recovery order. Structured tags differ by field;
# free-text and linked tags are shared. Any other tag fails loudly below.
FIG10_STRUCTURED_TAGS = {
    "host": "raw_host",
    "country": "raw_country",
    "year": "raw_collection_date",
}
FIG10_LINKED_TAGS = ("bioproject_link", "pubmed_link", "series_link")
FIG10_CATEGORIES = (
    ("structured", "Structured field", "#2563EB"),
    ("free_text", "Free text", "#D97706"),
    ("linked", "Linked record", "#16A34A"),
    ("unresolved", "Unresolved", "#CBD5E1"),
)


def _fig10_category(field: str, source: str) -> str:
    src = (source or "").strip()
    if src == FIG10_STRUCTURED_TAGS[field]:
        return "structured"
    if src == "regex_text":
        return "free_text"
    if src in FIG10_LINKED_TAGS:
        return "linked"
    if src in ("", "Unknown"):
        return "unresolved"
    raise AssertionError(
        f"[fig10] 알 수 없는 {field}_source 값입니다: {src!r}. "
        "복구 단계의 source tag 규칙이 바뀌었는지 확인하세요."
    )


def run_fig10(ctx: Ctx, input_path=None):
    """Figure 10: where each recovered host/country/year value came from.

    Stacked shares use all included records as the denominator, so the
    known segments sum to the manuscript coverage (host 99.87%, country
    35.37%, year 24.57% on the 2026-12-14 retrieval) and the unresolved
    segment is shown separately, never merged into coverage.
    """
    import matplotlib.pyplot as plt

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG10_IN_REC
    assert in_path.exists(), f"입력 파일이 없습니다: {in_path} (recover를 먼저 실행하세요)"
    rows = read_tsv_rows(in_path)
    n_total = len(rows)

    fields = (("host", "Host"), ("country", "Sample country"),
              ("year", "Collection year"))
    counts = {}       # field -> category -> n
    detail = {}       # field -> raw source tag -> n
    for field, _label in fields:
        src_col, eff_col = f"{field}_source", f"eff_{field}"
        assert src_col in rows[0] and eff_col in rows[0], (
            f"[fig10] {src_col} / {eff_col} 컬럼이 없습니다. "
            "recover 출력 TSV인지 확인하세요."
        )
        cat_counter = Counter()
        tag_counter = Counter()
        for r in rows:
            src = (r.get(src_col) or "").strip()
            tag_counter[src or "Unknown"] += 1
            cat_counter[_fig10_category(field, src)] += 1
        assert sum(cat_counter.values()) == n_total
        known = n_total - cat_counter["unresolved"]
        eff_known = sum(1 for r in rows if norm_str(r.get(eff_col, "")) not in ("", "Unknown"))
        assert known == eff_known, (
            f"[fig10] {field}: source tag 기준 known {known:,}건이 "
            f"{eff_col} 기준 {eff_known:,}건과 다릅니다."
        )
        counts[field] = cat_counter
        detail[field] = tag_counter

    # Cross-check against the recovery summary when it sits next to the
    # input, so a stale summary or a different cohort fails loudly.
    summary_path = base / RECOVER_OUT_SUMMARY
    if summary_path.exists() and not input_path:
        with open(summary_path, "r", encoding="utf-8") as f:
            summary = json.load(f)
        assert summary["total_records"] == n_total, (
            f"[fig10] {RECOVER_OUT_SUMMARY} total_records "
            f"{summary['total_records']:,} != 입력 행 {n_total:,}"
        )
        for field, _label in fields:
            info = summary[f"{field}_recovery"]
            assert info["raw_known"] == counts[field]["structured"], field
            assert info["after_step2_linked_records"] == (
                n_total - counts[field]["unresolved"]), field
            assert dict(detail[field]) == info["source_breakdown"], (
                f"[fig10] {field} source_breakdown이 summary와 다릅니다."
            )

    tsv_rows = []
    for field, label in fields:
        for cat, cat_label, _color in FIG10_CATEGORIES:
            n = counts[field][cat]
            tsv_rows.append({
                "field": field, "field_label": label,
                "provenance": cat, "provenance_label": cat_label,
                "records": n, "denominator": n_total,
                "share_pct": round(100.0 * n / n_total, 2),
            })
        for tag, n in sorted(detail[field].items()):
            tsv_rows.append({
                "field": field, "field_label": label,
                "provenance": "detail:" + tag, "provenance_label": tag,
                "records": n, "denominator": n_total,
                "share_pct": round(100.0 * n / n_total, 2),
            })
    write_tsv(base / FIG10_OUT_TSV,
              ["field", "field_label", "provenance", "provenance_label",
               "records", "denominator", "share_pct"], tsv_rows)

    fig, ax = plt.subplots(figsize=(13.5, 5.6), dpi=FIG10_DPI)
    y_labels = [f"{label}\n(n = {n_total:,})" for _f, label in fields]
    y_pos = list(range(len(fields)))[::-1]
    for cat, cat_label, color in FIG10_CATEGORIES:
        widths = [100.0 * counts[field][cat] / n_total for field, _l in fields]
        lefts = []
        for field, _l in fields:
            prior = [c for c, _cl, _co in FIG10_CATEGORIES]
            lefts.append(100.0 * sum(
                counts[field][c] for c in prior[:prior.index(cat)]) / n_total)
        ax.barh(y_pos, widths, left=lefts, height=0.55, color=color,
                edgecolor="white", linewidth=1.2, label=cat_label)
        for y, (field, _l), w, left in zip(y_pos, fields, widths, lefts):
            if w >= 4.0:
                ax.text(left + w / 2, y,
                        f"{w:.1f}%\n({counts[field][cat]:,})",
                        ha="center", va="center", fontsize=10.0,
                        fontweight="bold",
                        color="#0F172A" if cat == "unresolved" else "white")
            elif w > 0:
                # Small segments sit next to each other; stagger their
                # labels vertically so they cannot overlap.
                small_index = sum(
                    1 for c, _cl, _co in FIG10_CATEGORIES
                    if c != cat
                    and 0 < 100.0 * counts[field][c] / n_total < 4.0
                    and [x for x, _a, _b in FIG10_CATEGORIES].index(c)
                    < [x for x, _a, _b in FIG10_CATEGORIES].index(cat))
                centre = left + w / 2
                ax.text(min(centre, 99.5), y + 0.36 + 0.22 * small_index,
                        f"{w:.2f}%",
                        ha="right" if centre > 90 else "center",
                        va="bottom", fontsize=9.0,
                        fontweight="bold", color="#334155")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_labels, fontsize=11.5, fontweight="bold")
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of included records (%)", fontsize=11.5,
                  fontweight="bold")
    ax.set_title("Recovery Provenance by Metadata Field",
                 fontsize=13.5, fontweight="bold", loc="left", pad=12)
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=4,
              frameon=False, fontsize=10.5)
    plt.savefig(base / FIG10_OUT_PNG, dpi=FIG10_DPI,
                bbox_inches="tight", pad_inches=0.15)
    plt.savefig(base / FIG10_OUT_PDF, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    for field, label in fields:
        c = counts[field]
        print(f"[fig10] {label}: structured {c['structured']:,} + "
              f"free text {c['free_text']:,} + linked {c['linked']:,} "
              f"= known {n_total - c['unresolved']:,}/{n_total:,} "
              f"({100.0 * (n_total - c['unresolved']) / n_total:.2f}%), "
              f"unresolved {c['unresolved']:,}")
    print(f"[fig10] {FIG10_DPI} DPI 생성 완료 -> "
          f"{FIG10_OUT_PNG}, {FIG10_OUT_PDF}, {FIG10_OUT_TSV}")


def cmd_fig10(ctx: Ctx, args) -> None:
    run_fig10(ctx, input_path=args.input)


def _fig11_entity_stats(rows, entity_col):
    """Records and unique viroid taxa per known host or sample country."""
    records = Counter()
    taxa = defaultdict(set)
    for r in rows:
        entity = norm_str(r.get(entity_col, ""))
        taxon = clean_label(r.get("taxon_label_clean", ""), "Unassigned")
        if not entity or entity == "Unknown" or taxon == "Unassigned":
            continue
        records[entity] += 1
        taxa[entity].add(taxon)
    stats = [{"entity": e, "records": records[e],
              "unique_taxa": len(taxa[e]),
              "records_per_taxon": round(records[e] / len(taxa[e]), 2)}
             for e in records]
    stats.sort(key=lambda d: (-d["records"], d["entity"]))
    return stats


def run_fig11(ctx: Ctx, input_path=None, label_n=8):
    """Figure 11: record count against unique viroid taxa, by host/country.

    A point far to the right with few taxa is deep sampling of one system
    (Prunus persica); a point high on the axis holds many taxa and is a
    broad meeting point. Log record axis; reference line marks 100
    records per taxon. The model host is marked separately in panel A.
    """
    import matplotlib.pyplot as plt

    base = ctx.base_dir
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.unicode_minus"] = False

    in_path = Path(input_path) if input_path else base / FIG11_IN_REC
    assert in_path.exists(), f"입력 파일이 없습니다: {in_path} (recover를 먼저 실행하세요)"
    rows = read_tsv_rows(in_path)
    for col in ("eff_host", "eff_country", "taxon_label_clean"):
        assert col in rows[0], f"[fig11] {col} 컬럼이 없습니다."

    host_stats = _fig11_entity_stats(rows, "eff_host")
    country_stats = _fig11_entity_stats(rows, "eff_country")
    assert host_stats and country_stats, "[fig11] 기주/국가 통계가 비어 있습니다."

    tsv_rows = ([{"dimension": "host", **d} for d in host_stats]
                + [{"dimension": "country", **d} for d in country_stats])
    write_tsv(base / FIG11_OUT_TSV,
              ["dimension", "entity", "records", "unique_taxa",
               "records_per_taxon"], tsv_rows)

    fig, axes = plt.subplots(1, 2, figsize=(16.5, 7.6), dpi=FIG11_DPI)
    fig.subplots_adjust(wspace=0.22, top=0.88, bottom=0.13,
                        left=0.06, right=0.985)
    panels = (
        (axes[0], host_stats, "A. Hosts", "#16A34A", True),
        (axes[1], country_stats, "B. Sample countries", "#2563EB", False),
    )
    for ax, stats, title, color, italic in panels:
        xs = [d["records"] for d in stats]
        ys = [d["unique_taxa"] for d in stats]
        # Reference lines: records per taxon = 10 and 100.
        x_line = np.logspace(np.log10(max(1, min(xs))),
                             np.log10(max(xs) * 1.4), 100)
        y_top = max(ys) * 1.30 + 2
        for per_taxon in (100,):
            ax.plot(x_line, [x / per_taxon for x in x_line],
                    color="#94A3B8", linestyle="--", linewidth=1.0, zorder=1)
            # Label where the line crosses the visible panel, so the
            # reference lines never stretch the richness axis.
            x_lab = min(x_line[-1], y_top * per_taxon * 0.92)
            if x_lab > x_line[0]:
                ax.text(x_lab, x_lab / per_taxon,
                        f" {per_taxon} rec./taxon", fontsize=8.5,
                        color="#64748B", va="bottom")
        ax.set_ylim(0, y_top)
        normal = [d for d in stats
                  if d["entity"] != "Nicotiana benthamiana"]
        ax.scatter([d["records"] for d in normal],
                   [d["unique_taxa"] for d in normal],
                   s=52, color=color, alpha=0.65, edgecolors="white",
                   linewidths=0.6, zorder=3)
        model = [d for d in stats
                 if d["entity"] == "Nicotiana benthamiana"]
        if model:
            ax.scatter([d["records"] for d in model],
                       [d["unique_taxa"] for d in model],
                       s=110, marker="s", color="#D97706",
                       edgecolors="white", linewidths=0.8, zorder=4,
                       label="Model host")
            ax.legend(loc="upper left", frameon=False, fontsize=10.0)
        # Label the largest entities and the richest ones; a label with
        # no box border, offset alternately to limit collisions.
        by_records = sorted(stats, key=lambda d: -d["records"])[:label_n]
        by_richness = sorted(stats, key=lambda d: (-d["unique_taxa"],
                                                   -d["records"]))[:5]
        labelled = {d["entity"]: d for d in by_records + by_richness}
        offsets = (10, -15, 24, -29, 38, -43, 52, -57)
        for i, d in enumerate(sorted(labelled.values(),
                                     key=lambda d: d["records"])):
            name = (format_italic_simple(d["entity"]) if italic
                    else d["entity"])
            rightmost = d["records"] >= 0.55 * max(xs)
            dy = offsets[i % len(offsets)]
            if d["unique_taxa"] < 0.18 * y_top:
                dy = abs(dy) + 6
            ax.annotate(f"{name} ({d['records']:,}; {d['unique_taxa']})",
                        (d["records"], d["unique_taxa"]),
                        textcoords="offset points",
                        xytext=(-6 if rightmost else 6,
                                dy),
                        ha="right" if rightmost else "left",
                        fontsize=9.0, color="#0F172A", zorder=5)
        ax.set_xscale("log")
        ax.set_xlabel("Records (log scale)", fontsize=11.5,
                      fontweight="bold")
        ax.set_ylabel("Unique viroid taxa", fontsize=11.5,
                      fontweight="bold")
        ax.set_title(title, fontsize=12.5, fontweight="bold",
                     loc="left", pad=10)
        ax.grid(True, which="major", linestyle="--", alpha=0.35)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xlim(max(0.8, min(xs) * 0.65), max(xs) * 2.4)
    fig.suptitle("Record Count against Unique Viroid Taxa",
                 fontsize=14.5, fontweight="bold", y=0.98)
    plt.savefig(base / FIG11_OUT_PNG, dpi=FIG11_DPI,
                bbox_inches="tight", pad_inches=0.15)
    plt.savefig(base / FIG11_OUT_PDF, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    for name, stats in (("host", host_stats), ("country", country_stats)):
        top = stats[0]
        richest = max(stats, key=lambda d: d["unique_taxa"])
        print(f"[fig11] {name}: {len(stats)} entities; most records "
              f"{top['entity']} {top['records']:,} rec. / "
              f"{top['unique_taxa']} taxa; richest {richest['entity']} "
              f"{richest['unique_taxa']} taxa / {richest['records']:,} rec.")
    print(f"[fig11] {FIG11_DPI} DPI 생성 완료 -> "
          f"{FIG11_OUT_PNG}, {FIG11_OUT_PDF}, {FIG11_OUT_TSV}")


def cmd_fig11(ctx: Ctx, args) -> None:
    run_fig11(ctx, input_path=args.input, label_n=args.label_n)


# ---------------------------------------------------------------------------
# tables — 13_export_manuscript_tables.py (verbatim logic, except [NEW]:
# hardcoded sheet-description strings "n = 9,889" and "n = 111" computed from
# the actual data; the REQUIRED_FILE 12_table_country_host_diversity.tsv is
# now produced by fig06 — see [FIX] there.)
# ---------------------------------------------------------------------------
TABLES_REQUIRED = [
    "04_table_prisma_flow.tsv",
    "04_table_metadata_recovery.tsv",
    "04_table_taxa_summary.tsv",
    "04_table_top_distributions.tsv",
    "02_prisma_counts.json",
    "03_recovery_summary.json",
    "05_table_prisma_completeness.tsv",
    "10_table_country_host_diversity.tsv",
]
TABLES_OUT_TSV_DIR = "13_manuscript_tables_tsv"
TABLES_OUT_CSV_DIR = "13_manuscript_tables_csv"
TABLES_OUT_MD = "13_manuscript_tables_summary.md"
TABLES_OUT_XLSX = "13_manuscript_tables.xlsx"


def run_tables(ctx: Ctx):
    base = ctx.base_dir
    for rel in TABLES_REQUIRED:
        p = base / rel
        assert p.exists(), f"필수 입력 파일이 없습니다: {p} (fig08까지 실행하세요)"

    counts = json.loads((base / "02_prisma_counts.json").read_text(encoding="utf-8"))
    rec_sum = json.loads((base / "03_recovery_summary.json").read_text(encoding="utf-8"))
    n_ident = counts["prisma_counts"]["n_identified_raw"]
    n_incl = counts["prisma_counts"]["n_included_master_cohort"]
    n_excl = counts["prisma_counts"]["total_excluded"]
    n_nat = counts["cohort_breakdown"]["natural_host_subset_excl_nb"]
    n_nb = counts["cohort_breakdown"]["nb_model_host_subset"]

    out_tsv_dir = base / TABLES_OUT_TSV_DIR
    out_csv_dir = base / TABLES_OUT_CSV_DIR
    out_tsv_dir.mkdir(parents=True, exist_ok=True)
    out_csv_dir.mkdir(parents=True, exist_ok=True)

    tsv_map = {
        "T1_PRISMA_Flow": "04_table_prisma_flow.tsv",
        "T2_Metadata_Recovery": "04_table_metadata_recovery.tsv",
        "T3_Taxa_Summary": "04_table_taxa_summary.tsv",
        "T4_Top_Distributions": "04_table_top_distributions.tsv",
        "T5_PRISMA_Completeness": "05_table_prisma_completeness.tsv",
        "T6_Country_Host_Diversity": "10_table_country_host_diversity.tsv",
    }

    sheets = {}
    for sheet_name, fname in tsv_map.items():
        rows = read_tsv_rows(base / fname)
        sheets[sheet_name] = rows
        with open(out_tsv_dir / fname, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(
                f, fieldnames=list(rows[0].keys()) if rows else [], delimiter="\t"
            )
            w.writeheader()
            w.writerows(rows)
        with open(out_csv_dir / fname.replace(".tsv", ".csv"), "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(
                f, fieldnames=list(rows[0].keys()) if rows else []
            )
            w.writeheader()
            w.writerows(rows)

    taxa_rows = sheets["T3_Taxa_Summary"]
    n_taxa = len(taxa_rows)
    host_rec = rec_sum["host_recovery"]
    country_rec = rec_sum["country_recovery"]
    year_rec = rec_sum["year_recovery"]

    md_lines = [
        "# Viroid PRISMA — Manuscript Tables Summary",
        "",
        f"- Identified records: **{n_ident:,}** (retmax cap: {ctx.retmax:,})",
        f"- Excluded: **{n_excl:,}**; included master cohort: **{n_incl:,}**",
        f"- Natural-host subset: **{n_nat:,}**; *Nicotiana benthamiana* model-host subset: **{n_nb:,}**",
        f"- Distinct viroid taxa (ICTV binomial labels): **{n_taxa}**",
        "",
        "## Metadata recovery (master cohort)",
        "",
        f"- Host: {host_rec['after_step2_linked_records']:,}/{n_incl:,} "
        f"({host_rec['after_step2_linked_records'] / n_incl * 100:.2f}%)",
        f"- Country: {country_rec['after_step2_linked_records']:,}/{n_incl:,} "
        f"({country_rec['after_step2_linked_records'] / n_incl * 100:.2f}%)",
        f"- Year: {year_rec['after_step2_linked_records']:,}/{n_incl:,} "
        f"({year_rec['after_step2_linked_records'] / n_incl * 100:.2f}%)",
        "",
        "## Tables",
        "",
        "| Sheet | Source file | Rows |",
        "|---|---|---|",
    ]
    for sheet_name, fname in tsv_map.items():
        md_lines.append(f"| {sheet_name} | {fname} | {len(sheets[sheet_name]):,} |")
    md_lines += [
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()} (UTC)",
        f"Query: {ctx.query or '(not set)'}",
    ]
    (base / TABLES_OUT_MD).write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    try:
        import openpyxl  # type: ignore
        from openpyxl.styles import Font  # type: ignore

        wb = openpyxl.Workbook()
        wb.remove(wb.active)
        desc = {
            "T1_PRISMA_Flow": f"PRISMA selection flow (identified n = {n_ident:,}, included n = {n_incl:,})",
            "T2_Metadata_Recovery": f"Metadata recovery performance (master n = {n_incl:,})",
            "T3_Taxa_Summary": f"Per-taxon summary ({n_taxa} taxa)",
            "T4_Top_Distributions": "Top-25 distributions of host / country / year",
            "T5_PRISMA_Completeness": "Field completeness across analytical strata",
            "T6_Country_Host_Diversity": "Unique viroid taxa per country / host / region",
        }
        for sheet_name, rows in sheets.items():
            ws = wb.create_sheet(sheet_name)
            ws.cell(row=1, column=1, value=desc.get(sheet_name, "")).font = Font(bold=True, italic=True)
            if rows:
                for c_idx, col in enumerate(rows[0].keys(), start=1):
                    ws.cell(row=3, column=c_idx, value=col).font = Font(bold=True)
                for r_idx, row in enumerate(rows, start=4):
                    for c_idx, col in enumerate(rows[0].keys(), start=1):
                        ws.cell(row=r_idx, column=c_idx, value=row[col])
        wb.save(base / TABLES_OUT_XLSX)
        xlsx_msg = f", {TABLES_OUT_XLSX}"
    except Exception as exc:  # openpyxl missing: TSV/CSV/MD are still complete
        xlsx_msg = f" (XLSX 건너뜀: openpyxl 없음 — {exc})"

    print(f"[13_export_manuscript_tables] 완료 -> {TABLES_OUT_TSV_DIR}/, {TABLES_OUT_CSV_DIR}/, {TABLES_OUT_MD}{xlsx_msg}")


def cmd_tables(ctx: Ctx, args) -> None:
    run_tables(ctx)


# ---------------------------------------------------------------------------
# check — [NEW] same pattern as prisma.py: shell to scripts/audit_numbers.py
# with --summary, pass through its exit code.
# ---------------------------------------------------------------------------
def cmd_check(ctx: Ctx, args) -> int:
    audit_script = Path(__file__).resolve().parent / "scripts" / "audit_numbers.py"
    if not audit_script.exists():
        print(f"[check] audit 스크립트를 찾을 수 없습니다: {audit_script}", file=sys.stderr)
        return 1
    summary_path = args.summary or str(ctx.base_dir / "results_summary.json")
    if not Path(summary_path).exists():
        print(
            f"[check] results_summary.json이 없습니다: {summary_path} "
            "(analyze 서브커맨드를 먼저 실행하세요)",
            file=sys.stderr,
        )
        return 1
    cmd = [sys.executable, str(audit_script), "--summary", summary_path]
    if args.verbose:
        cmd.append("--verbose")
    print(f"[check] 실행: {' '.join(cmd)}")
    return subprocess.call(cmd)


# ---------------------------------------------------------------------------
# all — download → filter → recover → analyze → fig01..fig11 → tables
# (download is skipped unless --include-download; the originals have no
# single driver script, so this chain is [NEW]).
# ---------------------------------------------------------------------------
def cmd_all(ctx: Ctx, args) -> int:
    if args.include_download:
        run_download(ctx)
    run_filter(ctx)
    run_recover(ctx)
    run_analyze(ctx)
    run_fig01(ctx)                # Figure 1
    run_fig03(ctx)                # Figure 2 (recovery)
    run_fig10(ctx)                # Figure 3 (provenance)
    run_fig02(ctx)                # Figure 4 (taxa/hosts)
    run_fig04(ctx)                # Figure 5
    run_fig07(ctx)                # Figure 6
    run_fig05(ctx, which="map")   # Figure 7
    run_fig06(ctx)                # Figure 8 (+ diversity TSV)
    run_fig08(ctx)                # Figure 9 (needs fig08 TSV)
    run_fig11(ctx)                # Figure 10
    run_fig05(ctx, which="flow")  # Figure 11
    run_tables(ctx)
    print("[all] 전체 파이프라인 완료 (download 제외 시 --include-download 사용)")
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
EPILOG = """\
주의:
  - download를 실행하기 전에 config의 ncbi_query와 retrieval_date를 반드시
    채우세요. 이 값들은 절대 자동으로 지어내지 않습니다.
    (기본 config-viroid.yaml에서는 비어 있습니다.)
  - 바이로이드는 단일 기준 서열이 없으므로 단일 종 identity gate는 적용하지
    않습니다 (notes 참조).
  - 길이 창은 config의 min_seq_length / max_seq_length에서 읽습니다
    (기본 100–2,000 nt; 하한 100 nt는 단편을 허용하므로 원고 제출 전 재검토).
  - NCBI Entrez에는 이메일(--email 또는 NCBI_EMAIL)이 필요합니다.
"""


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="prisma_viroid.py",
        description=(
            "바이로이드 PRISMA 파이프라인 통합 스크립트 — "
            "원본 14개 스크립트(01~13 + apply_ictv_map)를 하나의 CLI로 통합. "
            "원본: workspace/work/viroid-scripts-original/"
        ),
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--base-dir",
        default=".",
        help="작업 디렉토리 (기본값: 현재 디렉토리 '.')",
    )
    p.add_argument(
        "--config",
        default=None,
        help="YAML config 경로 (기본값: <스크립트 디렉토리>/config/config-viroid.yaml)",
    )
    p.add_argument(
        "--email",
        default=None,
        help="NCBI Entrez 이메일 (--email 또는 NCBI_EMAIL 환경변수; download 전용)",
    )
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("download", help="NCBI nuccore에서 바이로이드 레코드 다운로드 (01)")
    s.add_argument("--input", default=None, help="기존 GenBank 파일 경로 (지정 시 NCBI 접속 없이 파싱만 수행)")
    s.add_argument("--email", default=None, help="NCBI Entrez 이메일")
    s.add_argument("--term", default=None, help="검색어 (기본값: config ncbi_query 또는 원본 기본 쿼리)")
    s.add_argument("--max-records", type=int, default=None, help="최대 다운로드 건수 (기본값: config retmax=10000)")
    s.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE, help="efetch 배치 크기 (기본값 500)")
    s.set_defaults(func=cmd_download)

    s = sub.add_parser("filter", help="PRISMA 필터: 중복 제거, 비바이로이드 제거, 길이 창 적용 (02)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 01_raw_records.tsv)")
    s.add_argument("--min-length", type=int, default=None, help="최소 길이 nt (기본값: config min_seq_length)")
    s.add_argument("--max-length", type=int, default=None, help="최대 길이 nt (기본값: config max_seq_length)")
    s.set_defaults(func=cmd_filter)

    s = sub.add_parser("recover", help="메타데이터 복원: 숙주/국가/연도 2단계 복원 (03)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 02_prisma_filtered.tsv)")
    s.set_defaults(func=cmd_recover)

    s = sub.add_parser("analyze", help="요약표 생성: PRISMA 흐름, 복원 성능, 분류군, 상위 분포 (04)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.set_defaults(func=cmd_analyze)

    s = sub.add_parser("fig01", help="Figure 1 PRISMA 흐름도 + 메타데이터 완전성 (05)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.set_defaults(func=cmd_fig01)

    s = sub.add_parser("fig02", help="Figure 2 메타데이터 복원 성능 (원고 번호)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.set_defaults(func=cmd_fig03)

    s = sub.add_parser("fig03", help="Figure 3 메타데이터 복구 출처별 누적 막대")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.set_defaults(func=cmd_fig10)

    s = sub.add_parser("fig04", help="Figure 4 상위 바이로이드 분류군/숙주 분포")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.add_argument("--top-n", type=int, default=FIG02_TOP_N, help="상위 N개 (기본값 12)")
    s.set_defaults(func=cmd_fig02)

    s = sub.add_parser("fig05", help="Figure 5 시간/지리/길이 특성 5패널 (제출 지연은 Figure 6B)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.set_defaults(func=cmd_fig04)

    s = sub.add_parser("fig06", help="Figure 6 시간별 분류군, 제출 지연, 분리원, 누적")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.set_defaults(func=cmd_fig07)

    s = sub.add_parser("fig07", help="Figure 7 세계 지도")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.add_argument("--top-n", type=int, default=FIG05_TOP_N, help="상위 숙주 수 (기본값 12)")
    s.set_defaults(func=cmd_fig05)

    s = sub.add_parser("fig08", help="Figure 8 국가/숙주/지역/시간 통합 분석 + 다양성 TSV")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.add_argument("--top-n", type=int, default=FIG06_TOP_N, help="상위 N개 (기본값 15)")
    s.set_defaults(func=cmd_fig06)

    s = sub.add_parser("fig09", help="Figure 9 국가/숙주 다양성 (fig08의 다양성 TSV 필요)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 10_table_country_host_diversity.tsv)")
    s.set_defaults(func=cmd_fig08)

    s = sub.add_parser("fig10", help="Figure 10 기록 수 vs 고유 바이로이드 종 수 산점도")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.add_argument("--label-n", type=int, default=8, help="기록 수 상위 라벨 개수 (기본값 8)")
    s.set_defaults(func=cmd_fig11)

    s = sub.add_parser("fig11", help="Figure 11 분류군→숙주→국가 흐름도 (자연 기주·채집국 known 기본)")
    s.add_argument("--input", default=None, help="입력 TSV 경로 (기본값: 03_metadata_recovered.tsv)")
    s.add_argument("--top-n", type=int, default=FIG05_TOP_N, help="상위 숙주 수 (기본값 12)")
    s.add_argument("--natural-country", action="store_true", default=True,
                   help="자연 기주·채집국 known 부분집합에서 상위 7개 재선정 (기본값, 옵션 없이도 적용)")
    s.set_defaults(func=cmd_fig09)

    s = sub.add_parser("tables", help="원고용 표 내보내기 TSV/CSV/MD/XLSX (13)")
    s.set_defaults(func=cmd_tables)

    s = sub.add_parser("check", help="[NEW] 숫자 감사: scripts/audit_numbers.py 호출 (results_summary.json 필요)")
    s.add_argument("--summary", default=None, help="results_summary.json 경로 (기본값: <base-dir>/results_summary.json)")
    s.add_argument("--verbose", action="store_true", help="상세 출력")
    s.set_defaults(func=cmd_check)

    s = sub.add_parser(
        "all",
        help="[NEW] 전체 파이프라인: filter → recover → analyze → fig01–fig11 → tables "
             "(download은 기본 제외; --include-download 시 포함)",
    )
    s.add_argument("--include-download", action="store_true", help="download 단계 포함")
    s.set_defaults(func=cmd_all)

    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    cfg = load_config(args.config)
    ctx = Ctx(base_dir=args.base_dir, config=cfg, email=args.email)
    result = args.func(ctx, args)
    if isinstance(result, int):
        return result
    return 0


if __name__ == "__main__":
    sys.exit(main())
