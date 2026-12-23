#!/usr/bin/env python3
"""Fresh consolidated figures for the viroid PRISMA manuscript.

Redraws every panel from the released supplementary source tables
(03_metadata_recovered.tsv etc.) and groups all panels by topic into
6 main figures (no supplementary figures) + graphical abstract.
Figure 4A is a Natural Earth country-boundary choropleth.
Numbers and the Zenodo DOI are preserved and asserted.
"""
import importlib.util
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Polygon as MplPolygon, FancyBboxPatch
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "viroid-prisma-release-20261221" / "viroid-prisma" / "supplementary"
OUT = HERE / "consolidated_figures"
SUPP = HERE / "supplementary_figures"
OUT.mkdir(exist_ok=True)
SUPP.mkdir(exist_ok=True)
DOI = "10.5281/zenodo.25468779"

# country centroids / continent outlines / region map from the pipeline script
spec = importlib.util.spec_from_file_location("prisma_viroid", HERE / "prisma_viroid.py")
pv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pv)
LONLAT, CONTINENTS, REGION_MAP = pv.COUNTRY_LONLAT, pv.FALLBACK_CONTINENTS, pv._REGION_MAP
REGION_OF = {c: r for r, cs in REGION_MAP.items() for c in cs}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.titlesize": 10, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 200,
})
BLUE, GREEN, ORANGE, GREY, RED, PURPLE, TEAL = (
    "#2c6fbb", "#3a9e6e", "#e08a2e", "#9aa3ab", "#c0392b", "#7d5ba6", "#1f9e9a")
PALETTE = [BLUE, GREEN, ORANGE, PURPLE, TEAL, RED, "#b5892e", "#5b7a99",
           "#8a9e3a", "#b05a7a", "#4a6fa5", "#6e8b6e"]

df = pd.read_csv(DATA / "03_metadata_recovered.tsv", sep="\t", low_memory=False)
df["year"] = pd.to_numeric(df["eff_year"], errors="coerce")
df["sub_year"] = pd.to_numeric(df["submission_year"], errors="coerce")
nat = df[df.cohort_group == "Natural_Host_Subset"].copy()
mod = df[df.cohort_group == "NB_Model_Host"].copy()
known_country = df[df.eff_country != "Unknown"]
nat_country = nat[nat.eff_country != "Unknown"]

# ---- audit: preserve headline numbers ----
assert len(df) == 17154 and len(nat) == 14828 and len(mod) == 2326
assert (df.eff_host != "Unknown").sum() == 17132
assert len(known_country) == 6067 and len(nat_country) == 6066
assert df.year.notna().sum() == 4215 and nat.year.notna().sum() == 4214
assert df.taxon_label_clean.value_counts().iloc[0] == 7274
assert df.eff_host.value_counts().iloc[0] == 7279


def panel(ax, letter, title):
    ax.text(-0.07, 1.07, letter, transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="bottom", ha="left")
    ax.set_title(title, fontsize=10, pad=14, loc="left")


def ital(name):
    name = str(name)
    if name.endswith(" spp."):
        return "$" + name[:-5] + "$ spp."
    return "$" + name.replace(" ", r"\ ") + "$"


def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path.name)


def hbar(ax, labels, values, color=BLUE, xlabel="Records", fmt="{:,.0f}"):
    y = np.arange(len(labels))[::-1]
    ax.barh(y, values, color=color, height=0.68)
    ax.set_yticks(y, labels)
    ax.set_xlabel(xlabel)
    for yi, v in zip(y, values):
        ax.text(v, yi, " " + fmt.format(v), va="center", fontsize=8)
    ax.set_xlim(0, max(values) * 1.22)


# ================= Figure 1: PRISMA flow + selection + metadata recovery =================
fig = plt.figure(figsize=(15, 15.5))
gs1 = fig.add_gridspec(4, 3, height_ratios=[1.05, 1, 1, 1])
# --- A: PRISMA 2020 flowchart ---
ax = fig.add_subplot(gs1[0, :]); panel(ax, "A", "PRISMA 2020 flow diagram")
ax.axis("off"); ax.set_xlim(0, 15); ax.set_ylim(0, 4.2)
flow_boxes = [
    (0.25, "Identification", "Records identified from\nNCBI nuccore\nViroids [Organism]", "n = 17,285", "#eef4fb", BLUE),
    (3.95, "Screening", "Records screened\n(accession, organism,\nduplicates, length)", "n = 17,285", "#eef7f0", GREEN),
    (7.65, "Eligibility", "Records assessed\nfor inclusion as\nviroid records", "n = 17,154", "#fdf3e7", ORANGE),
    (11.35, "Included", "Records included\nin curation\nNatural 14,828 · Model 2,326", "n = 17,154", "#f1eaf7", PURPLE),
]
for x, head, body, n, face, edge in flow_boxes:
    ax.add_patch(FancyBboxPatch((x, 1.55), 3.35, 2.25,
                 boxstyle="round,pad=0.02,rounding_size=0.16",
                 facecolor=face, edgecolor=edge, lw=1.8))
    ax.add_patch(FancyBboxPatch((x, 3.28), 3.35, 0.52,
                 boxstyle="round,pad=0.02,rounding_size=0.16",
                 facecolor=edge, edgecolor=edge, lw=1.8))
    ax.text(x + 1.675, 3.54, head, ha="center", va="center", fontsize=12,
            fontweight="bold", color="white")
    ax.text(x + 1.675, 2.72, body, ha="center", va="center", fontsize=10.5,
            color="#24313d", linespacing=1.45)
    ax.text(x + 1.675, 1.86, n, ha="center", va="center", fontsize=13,
            fontweight="bold", color=edge)
for x in [3.62, 7.32, 11.02]:
    ax.annotate("", xy=(x + 0.30, 2.68), xytext=(x, 2.68),
                arrowprops=dict(arrowstyle="-|>", color="#44515c", lw=2.4))
# exclusion side box under Screening -> Eligibility
ax.add_patch(FancyBboxPatch((4.95, 0.18), 5.4, 1.05,
             boxstyle="round,pad=0.02,rounding_size=0.16",
             facecolor="#fbeeee", edgecolor=RED, lw=1.6))
ax.text(7.65, 1.02, "Excluded  n = 131  (0.76%)", ha="center", va="center",
        fontsize=11.5, fontweight="bold", color=RED)
ax.text(7.65, 0.58, "103 non-viroid / vector / satellite / phage  ·  28 outside 100–2,000 nt",
        ha="center", va="center", fontsize=9.5, color="#5a2d2d")
ax.annotate("", xy=(7.65, 1.26), xytext=(7.65, 1.52),
            arrowprops=dict(arrowstyle="-|>", color=RED, lw=2.0))
axes = np.array([[fig.add_subplot(gs1[r + 1, c]) for c in range(3)]
                 for r in range(3)])
ax = axes[0, 0]; panel(ax, "B", "Record selection")
stages = ["Retrieved", "Excluded", "Included"]
vals = [17285, 131, 17154]
ax.bar(stages, vals, color=[GREY, RED, BLUE])
for i, v in enumerate(vals):
    ax.text(i, v + 400, f"{v:,}", ha="center", fontsize=9)
ax.set_ylabel("Records"); ax.set_ylim(0, 19500)
ax.text(1, 4500, "103 non-viroid\n28 length", ha="center", fontsize=8, color=RED)

ax = axes[0, 1]; panel(ax, "C", "Host groups")
ax.pie([14828, 2326], colors=[GREEN, ORANGE], startangle=90,
       wedgeprops=dict(width=0.48, edgecolor="white"),
       autopct=lambda p: f"{p:.1f}%", pctdistance=0.8, textprops={"fontsize": 9})
ax.legend(["Natural hosts\n14,828", "N. benthamiana\n2,326"], loc="center",
          frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.08), ncol=2)

ax = axes[0, 2]; panel(ax, "D", "Completeness by group (%)")
fields = ["Taxon", "Length", "Host", "Country", "Year"]
def comp(d):
    return [100, 100, 100 * (d.eff_host != "Unknown").mean(),
            100 * (d.eff_country != "Unknown").mean(), 100 * d.year.notna().mean()]
x = np.arange(len(fields)); w = 0.38
ax.bar(x - w/2, comp(nat), w, color=GREEN, label="Natural")
ax.bar(x + w/2, comp(mod), w, color=ORANGE, label="Model")
ax.set_xticks(x, fields); ax.set_ylabel("% known"); ax.set_ylim(0, 112)
ax.legend(frameon=False, fontsize=8)

ax = axes[1, 0]; panel(ax, "E", "Recovery: before and after")
labels = ["Host", "Country", "Year"]
before = [10898, 5826, 4108]; after = [17132, 6067, 4215]
x = np.arange(3)
ax.bar(x - 0.2, np.array(before) / 17154 * 100, 0.4, color=GREY, label="Before")
ax.bar(x + 0.2, np.array(after) / 17154 * 100, 0.4, color=BLUE, label="After")
for i, (b, a) in enumerate(zip(before, after)):
    ax.text(i - 0.2, b / 17154 * 100 + 2, f"{b/17154*100:.1f}", ha="center", fontsize=8)
    ax.text(i + 0.2, a / 17154 * 100 + 2, f"{a/17154*100:.1f}", ha="center", fontsize=8)
ax.set_xticks(x, labels); ax.set_ylabel("% known"); ax.set_ylim(0, 115)
ax.legend(frameon=False, fontsize=8)

ax = axes[1, 1]; panel(ax, "F", "Source of final values")
src = {
    "Host": [10898, 6234, 0, 22],
    "Country": [5826, 84, 157, 11087],
    "Year": [4108, 39, 68, 12939],
}
cats = ["Structured", "Free text", "Linked", "Unresolved"]
cols = [BLUE, TEAL, ORANGE, "#d5d9dc"]
bottom = np.zeros(3)
for j, cat in enumerate(cats):
    v = np.array([src[k][j] for k in src]) / 17154 * 100
    ax.bar(list(src), v, bottom=bottom, color=cols[j], label=cat)
    bottom += v
ax.set_ylabel("% of 17,154"); ax.set_ylim(0, 100)
ax.legend(frameon=False, fontsize=7.5, ncol=2, loc="upper center",
          bbox_to_anchor=(0.5, -0.14))

ax = axes[1, 2]; panel(ax, "G", "Collection vs submission")
items = ["Collection\ncountry", "Collection\nyear", "Submitter\ncountry*", "Submission\nyear"]
vals = [6067, 4215, 16460, 17154]
ax.bar(items, np.array(vals) / 17154 * 100, color=[BLUE, BLUE, PURPLE, PURPLE])
for i, v in enumerate(vals):
    ax.text(i, v / 17154 * 100 + 2, f"{v:,}", ha="center", fontsize=8)
ax.set_ylabel("% known"); ax.set_ylim(0, 115)
ax.text(0.02, 0.88, "*86 fallback copies flagged, excluded", transform=ax.transAxes,
        ha="left", fontsize=7.5, color="#44515c")

ax = axes[2, 0]; panel(ax, "H", "Recovery gain by field")
gains = [6234, 241, 107]
ax.bar(["Host", "Country", "Year"], gains, color=[GREEN, BLUE, PURPLE])
for i, v in enumerate(gains):
    ax.text(i, v + 150, f"+{v:,}", ha="center", fontsize=9)
ax.set_ylabel("Records gained"); ax.set_ylim(0, 7000)

ax = axes[2, 1]; panel(ax, "I", "Unresolved by host group")
nat_un = [(nat.eff_host == "Unknown").mean() * 100,
          (nat.eff_country == "Unknown").mean() * 100,
          nat.year.isna().mean() * 100]
mod_un = [(mod.eff_host == "Unknown").mean() * 100,
          (mod.eff_country == "Unknown").mean() * 100,
          mod.year.isna().mean() * 100]
x = np.arange(3)
ax.bar(x - 0.2, nat_un, 0.4, color=GREEN, label="Natural")
ax.bar(x + 0.2, mod_un, 0.4, color=ORANGE, label="Model")
ax.set_xticks(x, ["Host", "Country", "Year"])
ax.set_ylabel("% unresolved"); ax.set_ylim(0, 112)
ax.legend(frameon=False, fontsize=8)

ax = axes[2, 2]; panel(ax, "J", "Country source detail")
cs = df.country_source.value_counts()
hbar(ax, list(cs.index), cs.values, TEAL)
save(fig, OUT / "Figure1_selection_metadata.png")

# ================= Figure 2: taxa, hosts, length =================
top_taxa = df.taxon_label_clean.value_counts().head(12)
top_hosts = df.eff_host[df.eff_host != "Unknown"].value_counts().head(12)
fig, axes = plt.subplots(3, 3, figsize=(15, 12.5))
ax = axes[0, 0]; panel(ax, "A", "Most frequent taxa")
nat_taxa = nat.taxon_label_clean.value_counts()
hbar(ax, [ital(t) for t in top_taxa.index], top_taxa.values, BLUE)
ax.barh(np.arange(len(top_taxa))[::-1],
        [nat_taxa.get(t, 0) for t in top_taxa.index], color=GREEN, height=0.68)
ax.legend(["All", "Natural host"], frameon=False, fontsize=8, loc="lower right")

ax = axes[0, 1]; panel(ax, "B", "Most frequent hosts")
cols = [ORANGE if h == "Nicotiana benthamiana" else GREEN for h in top_hosts.index]
y = np.arange(len(top_hosts))[::-1]
ax.barh(y, top_hosts.values, color=cols, height=0.68)
ax.set_yticks(y, [ital(h) for h in top_hosts.index]); ax.set_xlabel("Records")
for yi, v in zip(y, top_hosts.values):
    ax.text(v, yi, f" {v:,}", va="center", fontsize=8)
ax.set_xlim(0, top_hosts.max() * 1.22)

ax = axes[0, 2]; panel(ax, "C", "Top taxa by host group")
t6 = df.taxon_label_clean.value_counts().head(6).index
nat_c = [int((nat.taxon_label_clean == t).sum()) for t in t6]
mod_c = [int((mod.taxon_label_clean == t).sum()) for t in t6]
y = np.arange(len(t6))[::-1]
ax.barh(y, nat_c, color=GREEN, label="Natural")
ax.barh(y, mod_c, left=nat_c, color=ORANGE, label="Model")
ax.set_yticks(y, [ital(t) for t in t6]); ax.set_xlabel("Records")
ax.legend(frameon=False, fontsize=8, loc="lower right")

ax = axes[1, 0]; panel(ax, "D", "Cumulative share")
for series, lab, col in [
        (df.eff_host[df.eff_host != "Unknown"].value_counts(), "Hosts", GREEN),
        (known_country.eff_country.value_counts(), "Countries", BLUE),
        (df.taxon_label_clean.value_counts(), "Taxa", PURPLE)]:
    cum = series.cumsum() / series.sum() * 100
    ax.plot(np.arange(1, min(30, len(cum)) + 1), cum.head(30), marker="o",
            ms=3, color=col, label=lab)
ax.set_xlabel("Rank"); ax.set_ylabel("Cumulative %"); ax.set_ylim(0, 105)
ax.legend(frameon=False, fontsize=8)

ax = axes[1, 1]; panel(ax, "E", "Sequence length")
lens = df.seq_length_nt[df.seq_length_nt <= 500]
ax.hist(lens, bins=np.arange(100, 505, 10), color=BLUE, edgecolor="white", lw=0.3)
ax.axvline(337, color=RED, ls="--", lw=1)
ax.text(343, ax.get_ylim()[1] * 0.9, "median 337 nt", color=RED, fontsize=8)
ax.set_xlabel("Length (nt), ≤500 shown (n = 17,153)"); ax.set_ylabel("Records")

ax = axes[1, 2]; panel(ax, "F", "Length by top taxon")
data = [df[df.taxon_label_clean == t].seq_length_nt.clip(upper=500) for t in t6]
bp = ax.boxplot(data, vert=False, patch_artist=True, widths=0.55,
                medianprops=dict(color="black"), flierprops=dict(ms=2))
for patch, col in zip(bp["boxes"], PALETTE):
    patch.set_facecolor(col); patch.set_alpha(0.75)
ax.set_yticks(np.arange(1, len(t6) + 1), [ital(t) for t in t6])
ax.invert_yaxis(); ax.set_xlabel("Length (nt)")

ax = axes[2, 0]; panel(ax, "G", "Top 25 taxa")
s25 = df.taxon_label_clean.value_counts().head(25)
hbar(ax, [ital(t) for t in s25.index], s25.values, BLUE)
ax.tick_params(axis="y", labelsize=6.5)
ax = axes[2, 1]; panel(ax, "H", "Top 25 hosts")
s25 = df.eff_host[df.eff_host != "Unknown"].value_counts().head(25)
hbar(ax, [ital(h) for h in s25.index], s25.values, GREEN)
ax.tick_params(axis="y", labelsize=6.5)
ax = axes[2, 2]; panel(ax, "I", "Length by top 15 taxa")
t15 = df.taxon_label_clean.value_counts().head(15).index
data = [df[df.taxon_label_clean == t].seq_length_nt.clip(upper=500) for t in t15]
bp = ax.boxplot(data, vert=False, patch_artist=True, widths=0.55,
                medianprops=dict(color="black"), flierprops=dict(ms=2))
for patch, col in zip(bp["boxes"], PALETTE * 2):
    patch.set_facecolor(col); patch.set_alpha(0.7)
ax.set_yticks(np.arange(1, 16), [ital(t) for t in t15], fontsize=7)
ax.invert_yaxis(); ax.set_xlabel("Length (nt)")
save(fig, OUT / "Figure2_taxa_hosts_length.png")

# ================= Figure 3: time =================
reg = df[df.eff_country != "Unknown"].copy()
reg["region"] = reg.eff_country.map(REGION_OF)
reg = reg[reg.region.notna() & reg.year.notna()]
regions = ["Asia", "Europe", "North America", "Africa", "Middle East",
           "Oceania", "South America"]
fig, axes = plt.subplots(3, 3, figsize=(15, 12))
ax = axes[0, 0]; panel(ax, "A", "Records by collection year")
yc = nat.year.value_counts().sort_index()
yc = yc[(yc.index >= 1978) & (yc.index <= 2026)]
ax.bar(yc.index, yc.values, color=BLUE, width=0.85)
ax.set_xlabel("Collection year (natural hosts, n = 4,214)"); ax.set_ylabel("Records")

ax = axes[0, 1]; panel(ax, "B", "Cumulative dated records")
all_y = df.year.value_counts().sort_index()
all_y = all_y[(all_y.index >= 1978) & (all_y.index <= 2026)]
ax.plot(all_y.index, all_y.cumsum(), color=BLUE, lw=2)
ax.fill_between(all_y.index, all_y.cumsum(), color=BLUE, alpha=0.15)
ax.set_xlabel("Collection year"); ax.set_ylabel("Cumulative records")
ax.annotate("4,215", (2026, 4215), xytext=(-42, -4), textcoords="offset points", fontsize=9)

ax = axes[0, 2]; panel(ax, "C", "Top 10 taxa by collection year")
t10 = df.taxon_label_clean.value_counts().head(10).index
years = np.arange(2000, 2027)
mat = np.array([[int(((df.taxon_label_clean == t) & (df.year == y)).sum())
                 for y in years] for t in t10], dtype=float)
im = ax.imshow(np.log1p(mat), aspect="auto", cmap="YlOrBr")
ax.set_xticks(range(0, len(years), 5), years[::5])
ax.set_yticks(range(len(t10)), [ital(t) for t in t10], fontsize=7.5)
ax.set_xlabel("Collection year")
fig.colorbar(im, ax=ax, shrink=0.85, label="log(1 + records)")

ax = axes[1, 0]; panel(ax, "D", "Submission lag")
lag = (df.sub_year - df.year).dropna()
lag_in = lag[(lag >= -5) & (lag <= 40)]
assert len(lag) == 4215 and len(lag) - len(lag_in) == 32
ax.hist(lag_in, bins=np.arange(-5.5, 41.5, 1), color=PURPLE, edgecolor="white", lw=0.3)
ax.axvline(2, color=RED, ls="--", lw=1)
ax.text(3, ax.get_ylim()[1] * 0.9, "median 2.0 yr\nIQR 1–4 yr", color=RED, fontsize=8)
ax.set_xlabel("Submission − collection year (n = 4,183 shown)")
ax.set_ylabel("Records")

ax = axes[1, 1]; panel(ax, "E", "Isolation sources (assigned)")
iso = df.raw_isolation_source.dropna().value_counts().head(10)
iso_labels = {"leaves displaying PYM (peach yellow mosaic)": "leaves, peach yellow mosaic",
              "symptomatic (chlorotic) leaf tissues": "symptomatic leaf tissues"}
hbar(ax, [iso_labels.get(str(s), str(s)) for s in iso.index], iso.values, TEAL)
ax.text(0.98, 0.06, "15,119 unassigned", transform=ax.transAxes,
        ha="right", fontsize=8, color=GREY)

ax = axes[1, 2]; panel(ax, "F", "Records by submission year")
sc = df.sub_year.value_counts().sort_index()
sc = sc[(sc.index >= 1985) & (sc.index <= 2026)]
ax.bar(sc.index, sc.values, color=GREY, width=0.85)
ax.set_xlabel("Submission year (n = 17,154)"); ax.set_ylabel("Records")

ax = axes[2, 0]; panel(ax, "G", "Dated records by region")
for r, col in zip(regions, PALETTE):
    s_ = reg[reg.region == r].year.value_counts().sort_index()
    s_ = s_.reindex(range(2000, 2027), fill_value=0)
    ax.plot(s_.index, s_.values, label=r, color=col, lw=1.6)
ax.set_xlabel("Collection year"); ax.set_ylabel("Records")
ax.legend(frameon=True, facecolor="white", framealpha=0.85, fontsize=7, ncol=2, loc="upper left")
ax = axes[2, 1]; panel(ax, "H", "Lag by top 10 taxa")
lag_df = df.assign(lag=df.sub_year - df.year)
data = [lag_df[(lag_df.taxon_label_clean == t) & lag_df.lag.between(-5, 40)].lag
        for t in t10]
bp = ax.boxplot(data, vert=False, patch_artist=True, widths=0.55,
                medianprops=dict(color="black"), flierprops=dict(ms=2))
for patch, col in zip(bp["boxes"], PALETTE):
    patch.set_facecolor(col); patch.set_alpha(0.7)
ax.set_yticks(np.arange(1, 11), [ital(t) for t in t10], fontsize=7.5)
ax.invert_yaxis(); ax.set_xlabel("Submission lag (years)")
ax = axes[2, 2]; panel(ax, "I", "Submission year by host group")
for d, lab, col in [(nat, "Natural", GREEN), (mod, "Model", ORANGE)]:
    s_ = d.sub_year.value_counts().sort_index()
    s_ = s_.reindex(range(1990, 2027), fill_value=0)
    ax.plot(s_.index, s_.values, label=lab, color=col, lw=1.8)
ax.set_xlabel("Submission year"); ax.set_ylabel("Records")
ax.legend(frameon=False, fontsize=8)
save(fig, OUT / "Figure3_time.png")

# ================= Figure 4: geography (Natural Earth) =================
import urllib.request
NE_PATH = OUT / "ne_110m_admin_0_countries.geojson"
if not NE_PATH.exists():
    urllib.request.urlretrieve(
        "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/"
        "master/geojson/ne_110m_admin_0_countries.geojson", NE_PATH)
ne = json.loads(NE_PATH.read_text())
NE_ALIAS = {"United States": "United States of America",
            "South Korea": "South Korea", "Russia": "Russia",
            "Turkey": "Turkey", "Iran": "Iran", "Vietnam": "Vietnam",
            "Czech Republic": "Czechia", "Syria": "Syria"}
cc = nat_country.eff_country.value_counts()
cc_ne = {}
for country, n in cc.items():
    cc_ne[NE_ALIAS.get(country, country)] = cc_ne.get(NE_ALIAS.get(country, country), 0) + int(n)

fig = plt.figure(figsize=(15, 12))
gs = fig.add_gridspec(3, 3, height_ratios=[1.25, 1, 1])
ax = fig.add_subplot(gs[0, :])
panel(ax, "A", "Natural host records by sample country (n = 6,066)")
from matplotlib.colors import LogNorm
cmap = plt.get_cmap("YlGnBu")
norm = LogNorm(vmin=1, vmax=max(cc_ne.values()))
matched = set()
for feat in ne["features"]:
    name = feat["properties"].get("NAME") or feat["properties"].get("ADMIN")
    geom = feat["geometry"]
    if geom is None:
        continue
    polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
    n = cc_ne.get(name, 0)
    if n:
        matched.add(name)
    face = cmap(norm(n)) if n else "#eef1f3"
    for poly in polys:
        ring = np.array(poly[0], dtype=float)
        if len(ring) < 3:
            continue
        # skip antimeridian-spanning rings (Russia/Fiji artefacts)
        if np.max(np.abs(np.diff(ring[:, 0]))) > 180:
            continue
        ax.add_patch(MplPolygon(ring, closed=True, facecolor=face,
                                edgecolor="white", lw=0.45, zorder=2 if n else 1))
print("NE matched countries", len(matched), "of", len(cc_ne),
      "unmatched", sorted(set(cc_ne) - matched))
for country, off, ha in [("China", (0, -26), "center"),
                         ("South Korea", (14, 20), "left"),
                         ("Japan", (8, -4), "left"), ("Russia", (6, 6), "left"),
                         ("United States", (6, 6), "left"),
                         ("South Africa", (6, 6), "left")]:
    lon, lat = LONLAT[country]
    ax.annotate(f"{country} {cc[country]:,}", (lon, lat), xytext=off, ha=ha,
                textcoords="offset points", fontsize=9, zorder=5,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                          edgecolor="none", alpha=0.75))
ax.set_xlim(-168, 188); ax.set_ylim(-58, 84); ax.axis("off")
ax.set_aspect(1.25)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
cb = fig.colorbar(sm, ax=ax, shrink=0.75, pad=0.01,
                  ticks=[1, 10, 100, 1000])
cb.set_label("Records (log scale)", fontsize=9)
cb.ax.set_yticklabels(["1", "10", "100", "1,000"])

ax = fig.add_subplot(gs[1, 0]); panel(ax, "B", "Top 25 sample countries")
s25 = known_country.eff_country.value_counts().head(25)
hbar(ax, list(s25.index), s25.values, TEAL)
ax.tick_params(axis="y", labelsize=6.5)

ax = fig.add_subplot(gs[1, 1]); panel(ax, "C", "Region by collection year")
years = np.arange(2000, 2027)
mat = np.array([[int(((reg.region == r) & (reg.year == y)).sum())
                 for y in years] for r in regions], dtype=float)
im = ax.imshow(np.log1p(mat), aspect="auto", cmap="Blues")
ax.set_xticks(range(0, len(years), 5), years[::5])
ax.set_yticks(range(len(regions)), regions, fontsize=8)
ax.set_xlabel(f"Collection year (n = {len(reg):,})")
fig.colorbar(im, ax=ax, shrink=0.85, label="log(1 + records)")

ax = fig.add_subplot(gs[1, 2]); panel(ax, "D", "Known place and time")
both = int((df.year.notna() & (df.eff_country != "Unknown")).sum())
items = ["Country\nknown", "Year\nknown", "Both\nknown", "Neither"]
vals = [6067, 4215, both, 17154 - 6067 - 4215 + both]
ax.bar(items, vals, color=[BLUE, TEAL, GREEN, GREY])
for i, v in enumerate(vals):
    ax.text(i, v + 250, f"{v:,}", ha="center", fontsize=8.5)
ax.set_ylabel("Records"); ax.set_ylim(0, max(vals) * 1.18)

ax = fig.add_subplot(gs[2, 0]); panel(ax, "E", "Top submitter countries")
sub_c = df[df.submitter_country != "Unknown"].submitter_country.value_counts().head(12)
hbar(ax, list(sub_c.index), sub_c.values, PURPLE)

ax = fig.add_subplot(gs[2, 1:]); panel(ax, "F", "Records by region")
reg_counts = (df[df.eff_country != "Unknown"].eff_country.map(REGION_OF)
              .value_counts())
order = [r for r in regions if r in reg_counts.index]
hbar(ax, order, [reg_counts[r] for r in order], ORANGE)
save(fig, OUT / "Figure4_geography.png")
print("both known", both, "region-year n", len(reg))

# ================= Figure 5: richness =================
def richness(group_col, data):
    g = data.groupby(group_col).agg(
        records=("accession", "size"), taxa=("taxon_label_clean", "nunique"))
    dom = (data.groupby([group_col, "taxon_label_clean"]).size()
           .groupby(level=0).max() / g.records * 100)
    g["dominant_share"] = dom
    return g.sort_values("taxa", ascending=False)

rc = richness("eff_country", known_country)
NONHOST = {"Unknown", "Agents for", "Modified gene", "Method of", "Sui on",
           "Champion on", "Persimmon viroid", "Homo sapiens", "Apis mellifera",
           "Phorodon cannabis", "Trichoderma spirale"}
rh = richness("eff_host", df[~df.eff_host.isin(NONHOST)])
fig, axes = plt.subplots(2, 4, figsize=(18, 8.5))
axes = axes.ravel()
ax = axes[0]; panel(ax, "A", "Taxa per country")
top = rc.head(12)
hbar(ax, list(top.index), top.taxa.values, BLUE, xlabel="Unique taxa", fmt="{:.0f}")
for yi, (_, r) in zip(np.arange(len(top))[::-1], top.iterrows()):
    ax.text(top.taxa.max() * 1.13, yi, f"{int(r.records):,} rec", va="center", fontsize=7.5)

ax = axes[1]; panel(ax, "B", "Taxa per host")
top = rh.head(12)
hbar(ax, [ital(h) for h in top.index], top.taxa.values, GREEN,
     xlabel="Unique taxa", fmt="{:.0f}")
for yi, (_, r) in zip(np.arange(len(top))[::-1], top.iterrows()):
    ax.text(top.taxa.max() * 1.13, yi, f"{int(r.records):,} rec", va="center", fontsize=7.5)

for ax, g, letter, title, labels in [
        (axes[2], rh, "C", "Hosts: records vs taxa",
         ["Prunus persica", "Citrus spp.", "Solanum lycopersicum", "Coleus blumei"]),
        (axes[3], rc, "D", "Countries: records vs taxa",
         ["China", "United States", "South Korea", "Russia"])]:
    panel(ax, letter, title)
    ax.scatter(g.records, g.taxa, s=34, color=BLUE, alpha=0.7, edgecolor="white")
    xs = np.array([5, 10000]); ax.plot(xs, xs / 100, ls="--", color=GREY, lw=1)
    ax.text(0.97, 0.08, "100 records / taxon", transform=ax.transAxes,
            ha="right", fontsize=7.5, color=GREY)
    for lab in labels:
        if lab in g.index:
            r = g.loc[lab]
            off = {"Citrus spp.": (5, 8), "Solanum lycopersicum": (-132, 10),
                   "Coleus blumei": (8, -2), "Prunus persica": (5, 5)}.get(lab, (5, 5))
            ax.annotate(lab, (r.records, r.taxa), xytext=off,
                        textcoords="offset points", fontsize=8)
    if letter == "C" and "Nicotiana benthamiana" in g.index:
        r = g.loc["Nicotiana benthamiana"]
        ax.scatter([r.records], [r.taxa], s=90, marker="s", color=ORANGE,
                   edgecolor="black", zorder=5)
        ax.annotate("N. benthamiana", (r.records, r.taxa), xytext=(-96, 16),
                    textcoords="offset points", fontsize=8)
    ax.set_xscale("log"); ax.set_xlabel("Records (log scale)")
    ax.set_ylabel("Unique taxa"); ax.set_ylim(-2, 52)

ax = axes[4]; panel(ax, "E", "Dominant taxon share, countries")
top = rc[rc.records >= 100].sort_values("dominant_share").tail(10)
hbar(ax, list(top.index), top.dominant_share.values, PURPLE,
     xlabel="Dominant taxon share (%)", fmt="{:.0f}%")

ax = axes[5]; panel(ax, "F", "Dominant taxon share, hosts")
top = rh[rh.records >= 100].sort_values("dominant_share").tail(10)
hbar(ax, [ital(h) for h in top.index], top.dominant_share.values, TEAL,
     xlabel="Dominant taxon share (%)", fmt="{:.0f}%")

for ax, g, letter, title in [
        (axes[6], rc, "G", "Countries: richness vs dominance"),
        (axes[7], rh, "H", "Hosts: richness vs dominance")]:
    panel(ax, letter, title)
    sc_ = ax.scatter(g.records, g.taxa, c=g.dominant_share, cmap="viridis",
                     s=44, alpha=0.8, edgecolor="white")
    ax.set_xscale("log"); ax.set_xlabel("Records (log scale)")
    ax.set_ylabel("Unique taxa"); ax.set_ylim(-2, 52)
    fig.colorbar(sc_, ax=ax, shrink=0.85, label="Dominant share (%)")
save(fig, OUT / "Figure5_richness.png")

# ================= Figure 6: taxon-host-country flow =================
sub = nat_country.copy()
t7 = sub.taxon_label_clean.value_counts().head(7).index.tolist()
h7 = sub.eff_host.value_counts().head(7).index.tolist()
c7 = sub.eff_country.value_counts().head(7).index.tolist()
flow = sub[sub.taxon_label_clean.isin(t7) & sub.eff_host.isin(h7)
           & sub.eff_country.isin(c7)]
print("flow intersection", len(flow))
assert len(flow) == 2138

fig = plt.figure(figsize=(15, 8.5))
gs = fig.add_gridspec(2, 3, height_ratios=[1.5, 1])
ax = fig.add_subplot(gs[0, :]); panel(ax, "A", "Taxon to host to country flow (2,138 records)")
ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10.6)
cols_x = [0.4, 4.6, 8.8]
node_w = 0.22

def node_positions(order, counts):
    total = sum(counts[o] for o in order)
    pos, y = {}, 9.6
    for o in order:
        h = counts[o] / total * 8.6
        pos[o] = (y - h, y, counts[o])
        y -= h + 0.14
    return pos

t_counts = flow.taxon_label_clean.value_counts()
h_counts = flow.eff_host.value_counts()
c_counts = flow.eff_country.value_counts()
# order nodes by flow-subset count, descending, to match panels B-D
t7 = list(t_counts.index); h7 = list(h_counts.index); c7 = list(c_counts.index)
t_pos = node_positions(t7, t_counts)
h_pos = node_positions(h7, h_counts)
c_pos = node_positions(c7, c_counts)
color_of = {t: PALETTE[i % len(PALETTE)] for i, t in enumerate(t7)}

def ribbon(x0, y0a, y0b, x1, y1a, y1b, color):
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a),
             (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
             MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
             MplPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=color,
                           alpha=0.38, edgecolor="none"))

# taxon -> host
t_off = {t: t_pos[t][1] for t in t7}
h_off = {h: h_pos[h][1] for h in h7}
th = flow.groupby(["taxon_label_clean", "eff_host"]).size().reset_index(name="n")
th = th.sort_values("n", ascending=False)
scale_t = 8.6 / len(flow)
for _, r in th.iterrows():
    hgt = r.n * scale_t
    ribbon(cols_x[0] + node_w, t_off[r.taxon_label_clean] - hgt, t_off[r.taxon_label_clean],
           cols_x[1], h_off[r.eff_host] - hgt, h_off[r.eff_host],
           color_of[r.taxon_label_clean])
    t_off[r.taxon_label_clean] -= hgt
    h_off[r.eff_host] -= hgt
# host -> country, coloured by dominant taxon of the path records
h_off = {h: h_pos[h][1] for h in h7}
c_off = {c: c_pos[c][1] for c in c7}
hc = flow.groupby(["eff_host", "eff_country"]).size().reset_index(name="n")
hc = hc.sort_values("n", ascending=False)
for _, r in hc.iterrows():
    hgt = r.n * scale_t
    dom = (flow[(flow.eff_host == r.eff_host) & (flow.eff_country == r.eff_country)]
           .taxon_label_clean.value_counts().idxmax())
    ribbon(cols_x[1] + node_w, h_off[r.eff_host] - hgt, h_off[r.eff_host],
           cols_x[2], c_off[r.eff_country] - hgt, c_off[r.eff_country],
           color_of[dom])
    h_off[r.eff_host] -= hgt
    c_off[r.eff_country] -= hgt

for x, order, pos, italic in [(cols_x[0], t7, t_pos, True),
                             (cols_x[1], h7, h_pos, True),
                             (cols_x[2], c7, c_pos, False)]:
    for o in order:
        y0, y1, n = pos[o]
        ax.add_patch(plt.Rectangle((x, y0), node_w, y1 - y0,
                                   facecolor="#44515c", edgecolor="none"))
        lab = ital(o) if italic else o
        if x == cols_x[0]:
            ax.text(x - 0.12, (y0 + y1) / 2, f"{lab}  {n:,}", ha="right",
                    va="center", fontsize=8.5)
        elif x == cols_x[2]:
            ax.text(x + node_w + 0.12, (y0 + y1) / 2, f"{lab}  {n:,}",
                    ha="left", va="center", fontsize=8.5)
        else:
            ax.text(x + node_w / 2, (y0 + y1) / 2 + (-0.38 if o == "Malus domestica" else 0.18 if o == "Solanum lycopersicum" else 0), f"{lab}  {n:,}", ha="center",
                    va="center", fontsize=7.5, zorder=6,
                    bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                              edgecolor="none", alpha=0.85))
ax.text(cols_x[0], 10.25, "Taxon", ha="center", fontsize=10, fontweight="bold")
ax.text(cols_x[1] + node_w / 2, 10.25, "Host", ha="center", fontsize=10, fontweight="bold")
ax.text(cols_x[2] + node_w / 2, 10.25, "Country", ha="center", fontsize=10, fontweight="bold")

ax = fig.add_subplot(gs[1, 0]); panel(ax, "B", "Taxa in flow subset")
hbar(ax, [ital(t) for t in t_counts.index], t_counts.values, BLUE)
ax = fig.add_subplot(gs[1, 1]); panel(ax, "C", "Hosts in flow subset")
hbar(ax, [ital(h) for h in h_counts.index], h_counts.values, GREEN)
ax = fig.add_subplot(gs[1, 2]); panel(ax, "D", "Countries in flow subset")
hbar(ax, list(c_counts.index), c_counts.values, PURPLE)
save(fig, OUT / "Figure6_flow.png")

# ================= Graphical abstract =================
fig = plt.figure(figsize=(15, 6.2))
ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
ax.set_xlim(0, 15); ax.set_ylim(0, 6.2)
# header band
ax.add_patch(FancyBboxPatch((0.15, 5.05), 14.7, 1.0,
             boxstyle="round,pad=0.02,rounding_size=0.18",
             facecolor="#173f6e", edgecolor="none"))
ax.text(7.5, 5.72, "PRISMA guided curation of global viroid sequence records",
        ha="center", va="center", fontsize=17, fontweight="bold", color="white")
ax.text(7.5, 5.28, "NCBI nuccore  ·  retrieved 14 December 2026  ·  89 taxon labels",
        ha="center", va="center", fontsize=11, color="#cfe1f5")
# three cards
cards = [(0.15, "#eef4fb", BLUE, "A  Design"),
         (5.15, "#eef7f0", GREEN, "B  Metadata recovery"),
         (10.15, "#fdf3e7", ORANGE, "C  Key results")]
for x, face, edge, title in cards:
    ax.add_patch(FancyBboxPatch((x, 0.75), 4.7, 4.05,
                 boxstyle="round,pad=0.02,rounding_size=0.18",
                 facecolor=face, edgecolor=edge, lw=1.6))
    ax.text(x + 0.25, 4.48, title, fontsize=13, fontweight="bold", color=edge)
# card A: flow numbers
ax.text(2.5, 3.95, "17,285", ha="center", fontsize=26, fontweight="bold", color="#173f6e")
ax.text(2.5, 3.58, "retrieved records", ha="center", fontsize=11, color="#44515c")
ax.annotate("", xy=(2.5, 3.02), xytext=(2.5, 3.38),
            arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=2.2))
ax.text(2.5, 2.68, "17,154 included", ha="center", fontsize=17,
        fontweight="bold", color=BLUE)
ax.text(2.5, 2.28, "131 excluded", ha="center", fontsize=10.5, color=RED)
ax.text(2.5, 1.72, "Natural hosts  14,828  (86.4%)", ha="center", fontsize=11.5)
ax.text(2.5, 1.32, "Model host  2,326  (13.6%)", ha="center", fontsize=11.5)
ax.text(2.5, 0.98, "Nicotiana benthamiana", ha="center", fontsize=10,
        style="italic", color="#44515c")
# card B: recovery bars drawn in axes coords
for i, (lab, v, col) in enumerate([("Host", 99.87, GREEN),
                                   ("Country", 35.37, BLUE),
                                   ("Year", 24.57, PURPLE)]):
    y = 3.75 - i * 1.02
    ax.text(5.45, y + 0.34, lab, fontsize=11.5, fontweight="bold")
    ax.text(9.55, y + 0.34, f"{v:.1f}%", fontsize=11.5, ha="right",
            fontweight="bold", color=col)
    ax.add_patch(FancyBboxPatch((5.45, y - 0.16), 4.1, 0.34,
                 boxstyle="round,pad=0.01,rounding_size=0.08",
                 facecolor="#dde3e8", edgecolor="none"))
    ax.add_patch(FancyBboxPatch((5.45, y - 0.16), 4.1 * v / 100, 0.34,
                 boxstyle="round,pad=0.01,rounding_size=0.08",
                 facecolor=col, edgecolor="none"))
ax.text(7.5, 0.98, "% known after recovery", ha="center", fontsize=10.5,
        color="#44515c")
# card C: key results with big numbers
ax.text(10.45, 3.92, "42.4%", fontsize=20, fontweight="bold", color=ORANGE)
ax.text(12.15, 3.92, "of records in one taxon\nand one host", fontsize=11,
        va="center")
ax.text(10.45, 3.05, "China + South Korea", fontsize=13.5, fontweight="bold")
ax.text(10.45, 2.68, "lead known-country records", fontsize=11, color="#44515c")
ax.text(10.45, 2.05, "2.0 yr", fontsize=20, fontweight="bold", color=ORANGE)
ax.text(12.15, 2.05, "median submission lag", fontsize=11, va="center")
ax.text(10.45, 1.28, "Data + code archived at Zenodo", fontsize=11)
ax.text(10.45, 0.95, f"DOI {DOI}", fontsize=11, fontweight="bold", color=BLUE)
fig.savefig(HERE / "Graphical_Abstract_viroid.png", dpi=200,
            bbox_inches="tight")
plt.close(fig)
print("wrote Graphical_Abstract_viroid.png")

audit = {"included": 17154, "natural": 14828, "model": 2326,
         "host_known": 17132, "country_known": 6067, "year_known": 4215,
         "both_known": both, "flow_intersection": int(len(flow)), "doi": DOI}
(HERE / "consolidated_figures" / "audit.json").write_text(json.dumps(audit, indent=2))
print(json.dumps(audit, indent=2))
