#!/usr/bin/env python3
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import json, glob, re
from pathlib import Path
import numpy as np, pandas as pd
H = Path(__file__).resolve().parents[1]; ROOT = Path(__file__).resolve().parents[6]
RAW = ROOT / "01_데이터" / "kosis_raw"; T = H / "tables"; T.mkdir(exist_ok=True)
rows = []
for f in sorted(glob.glob(str(RAW / "DT_35007_N066" / "*.json"))): rows += json.load(open(f))
h = pd.DataFrame(rows); h["v"] = pd.to_numeric(h.DT, errors="coerce"); h["year"] = h.PRD_DE.astype(int)
SD = {"강원특별자치도": "강원도", "전북특별자치도": "전라북도", "제주특별자치도": "제주도"}
h["sido"] = h.C1_NM.replace(SD)
low = {"남자": ["10.0g/dL 미만", "10.0-10.9g/dL", "11.0-11.9g/dL"], "여자": ["10.0g/dL 미만"]}
B = []
for (y, s, sex), g in h[h.C2_NM.isin(["남자", "여자"])].groupby(["year", "sido", "C2_NM"]):
    tot = g.loc[g.C3_NM.eq("계"), "v"].sum(); below = g.loc[g.C3_NM.isin(low[sex]), "v"].sum(); bins = g.loc[~g.C3_NM.eq("계"), "v"].sum()
    B.append(dict(year=y, sido=s, sex=sex, hb_measured=tot, hb_bins_sum=bins, below_threshold=below))
B = pd.DataFrame(B)
d = pd.read_csv(RAW / "DT_35007_N103.csv", dtype=str, encoding="utf-8-sig"); d = d[d.C3.eq("00307") & d.C2_NM.isin(["남자", "여자"])].copy()
d["v"] = pd.to_numeric(d.DT, errors="coerce"); d["year"] = d.PRD_DE.astype(int)
SH = {"서울": "서울특별시", "부산": "부산광역시", "대구": "대구광역시", "인천": "인천광역시", "광주": "광주광역시", "대전": "대전광역시", "울산": "울산광역시", "경기": "경기도", "강원": "강원도", "충북": "충청북도", "충남": "충청남도", "전북": "전라북도", "전남": "전라남도", "경북": "경상북도", "경남": "경상남도", "제주": "제주도", "세종": "세종특별자치시", "계": "계"}
hd = d[d.C1_NM.isin(SH.keys())].copy(); hd["sido"] = hd.C1_NM.map(SH)
J = hd.groupby(["year", "sido", "C2_NM"], as_index=False).v.sum().rename(columns={"C2_NM": "sex", "v": "flagged"})
X = B.merge(J, on=["year", "sido", "sex"], how="outer", indicator=True)
miss = X[X._merge != "both"]; X = X[X._merge == "both"].drop(columns="_merge")
X["ratio_flag_to_below"] = X.flagged / X.below_threshold; X["below_pct"] = 100 * X.below_threshold / X.hb_measured
X.to_csv(T / "G09_judgement_composition.csv", index=False, encoding="utf-8-sig")
nat = X[X.sido.eq("계")]; reg = X[~X.sido.eq("계")]
S = {"criterion_rows": "Hb 질환의심 남<12.0 여<10.0 g/dL, 2012/2014/2016/2019 시행판 동일",
     "unmatched_rows": miss[["year", "sido", "sex", "_merge"]].astype(str).values.tolist(),
     "bins_sum_equals_total": bool(np.allclose(X.hb_bins_sum, X.hb_measured)),
     "national_ratio": {f"{r.sex}_{r.year}": round(r.ratio_flag_to_below, 3) for r in nat.itertuples()},
     "national_below_pct": {f"{r.sex}_{r.year}": round(r.below_pct, 2) for r in nat.itertuples()},
     "sido_ratio_cv_by_year_sex": {f"{s}_{y}": round(g.ratio_flag_to_below.std() / g.ratio_flag_to_below.mean(), 3) for (y, s), g in reg.groupby(["year", "sex"])},
     "sido_corr_flag_vs_below": {f"{s}_{y}": round(np.corrcoef(g.flagged / g.hb_measured, g.below_pct)[0, 1], 3) for (y, s), g in reg.groupby(["year", "sex"])}}
json.dump(S, open(T / "G09_judgement_summary.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(S, ensure_ascii=False)[:3000])
