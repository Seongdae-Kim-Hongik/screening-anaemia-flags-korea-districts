#!/usr/bin/env python3
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, unicodedata
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap
from labels_anem import _cov_label
SHP = os.environ["ST_SHP"]; RES = os.environ["ST_RES"]; NUMF = os.environ["ST_NUMBERS"]; FIGOUT = os.environ["ST_FIGOUT"]
_NUM = json.load(open(NUMF, encoding="utf-8")); NV = lambda k: _NUM[k]
NFC = lambda s: unicodedata.normalize("NFC", str(s))
plt.rcParams.update({"font.family": "Arial", "font.size": 9})
# Figure 1 — screening flags vs haemoglobin below threshold, national, by sex (G09)
G9 = pd.read_csv(os.environ.get("ST_G09", "04_분석/ANEM/gate/tables/G09_judgement_composition.csv"), encoding="utf-8-sig"); G9 = G9[G9.sido == "계"].sort_values("year")
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.2))
for sex, c, lab in (("남자", "#2471a3", "Men"), ("여자", "#c0392b", "Women")):
    d = G9[G9.sex == sex]
    ax[0].plot(d.year, 100 * d.flagged / d.hb_measured, "-o", color=c, ms=3.5, label=f"{lab}, flagged")
    ax[0].plot(d.year, d.below_pct, "--", color=c, lw=1.2, label=f"{lab}, below threshold")
    ax[1].plot(d.year, d.ratio_flag_to_below, "-o", color=c, ms=3.5, label=lab)
ax[0].set_ylabel("Attendees (%)"); ax[0].legend(frameon=False, fontsize=7); ax[1].axhline(1, color="k", lw=0.7, ls=":")
ax[1].set_ylabel("Flagged / below threshold"); ax[1].legend(frameon=False, fontsize=8)
for a, l in zip(ax, "AB"):
    a.set_xlabel("Year"); a.set_xticks(range(2011, 2025, 2)); a.text(-0.16, 1.02, l, transform=a.transAxes, fontsize=12, fontweight="bold", va="bottom")
plt.tight_layout(); os.makedirs(FIGOUT, exist_ok=True)
for ext, dpi in (("tif", 600), ("png", 200)):
    fig.savefig(os.path.join(FIGOUT, f"Figure1.{ext}"), dpi=dpi, pil_kwargs={"compression": "tiff_lzw"} if ext == "tif" else None)
plt.close(fig)
G = gpd.read_file(SHP); G["region"] = G["region"].map(NFC)
if G.crs is None: G = G.set_crs(5179, allow_override=True)
R = pd.read_csv(os.path.join(RES, "S6_spatial_RR.csv")); R["fbd_region"] = R.fbd_region.map(NFC)
M = G.merge(R, left_on="region", right_on="fbd_region", how="left"); assert M.RR.notna().all()
fig, ax = plt.subplots(1, 2, figsize=(7.2, 4.6))
norm = TwoSlopeNorm(vmin=M.RR.min(), vcenter=1.0, vmax=M.RR.max())
M.plot(column="RR", cmap="RdBu_r", norm=norm, linewidth=0.15, edgecolor="#555555", ax=ax[0])
sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=norm); cb = fig.colorbar(sm, ax=ax[0], fraction=0.04, pad=0.01); cb.set_label("Relative risk")
col = {"hotspot": "#c0392b", "coldspot": "#2471a3", "neutral": "#e5e5e5"}
M.plot(color=M["class"].map(col), linewidth=0.15, edgecolor="#555555", ax=ax[1])
from matplotlib.patches import Patch
ax[1].legend(handles=[Patch(color=col["hotspot"], label="Hotspot"), Patch(color=col["coldspot"], label="Coldspot"), Patch(color=col["neutral"], label="Neither")], loc="lower right", frameon=False, fontsize=8)
for a, l in zip(ax, "AB"):
    a.set_axis_off(); a.text(0.02, 0.98, l, transform=a.transAxes, fontsize=12, fontweight="bold", va="top")
x0, y0, x1, y1 = M.total_bounds; SCALE_M = 100000
for a in ax:
    sx, sy = x0 + 0.04 * (x1 - x0), y0 + 0.04 * (y1 - y0)
    a.plot([sx, sx + SCALE_M], [sy, sy], color="k", lw=2); a.text(sx + SCALE_M / 2, sy + 0.012 * (y1 - y0), "100 km", ha="center", va="bottom", fontsize=7)
    a.annotate("N", xy=(0.93, 0.97), xytext=(0.93, 0.88), xycoords="axes fraction", ha="center", va="center", fontsize=9, fontweight="bold", arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2))
plt.tight_layout()
os.makedirs(FIGOUT, exist_ok=True)
for ext, dpi in (("tif", 600), ("png", 200)):
    fig.savefig(os.path.join(FIGOUT, f"Figure2.{ext}"), dpi=dpi, pil_kwargs={"compression": "tiff_lzw"} if ext == "tif" else None)
plt.close(fig)
# Figure 2
rows = [(r["cov"], r["IRR"], r["lo"], r["hi"], bool(r["cred_main"]), "Hypothesis") for r in NV("hypothesis")] + [(r["cov"], r["IRR"], r["lo"], r["hi"], bool(r["cred"]), "Confounder") for r in NV("forced")]
fig, ax = plt.subplots(figsize=(6.6, 4.4)); y = np.arange(len(rows))[::-1]
for yi, (c, m, lo, hi, cr, role) in zip(y, rows):
    colr = "#c0392b" if role == "Hypothesis" else "#7f8c8d"
    ax.plot([lo, hi], [yi, yi], color=colr, lw=1.4); ax.plot(m, yi, "o", color=colr, mfc=colr if cr else "white", ms=6)
ax.axvline(1, color="k", lw=0.8, ls="--"); ax.set_yticks(y); ax.set_yticklabels([_cov_label(r[0]) for r in rows])
ax.set_xlabel("Rate ratio per 1 SD (95% credible interval)")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color="#c0392b", marker="o", label="Hypothesis covariate"), Line2D([], [], color="#7f8c8d", marker="o", label="Structural confounder")], loc="upper center", bbox_to_anchor=(0.35, -0.12), ncol=2, frameon=False, fontsize=8)
plt.tight_layout()
for ext, dpi in (("tif", 600), ("png", 200)):
    fig.savefig(os.path.join(FIGOUT, f"Figure3.{ext}"), dpi=dpi, pil_kwargs={"compression": "tiff_lzw"} if ext == "tif" else None)
from PIL import Image
for k in (1, 2, 3):
    fp = os.path.join(FIGOUT, f"Figure{k}.tif"); im = Image.open(fp)
    if im.mode != "RGB": im.convert("RGB").save(fp, compression="tiff_lzw", dpi=(600, 600))
print("figs ok")
