#!/usr/bin/env python3
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, pandas as pd, unicodedata
NFC = lambda s: unicodedata.normalize("NFC", str(s))
L = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); PAN = os.path.join(os.path.dirname(os.path.dirname(L)), "02_패널")
E = pd.read_csv(os.path.join(PAN, "ANEM_Estd3.csv")); E["fbd_region"] = E.fbd_region.map(NFC); E["sir"] = E.cases / E.E_std
E["r"] = E.sir / E.groupby("fbd_region").sir.transform("median"); O = E[(E.r > 1.5) | (E.r < 1 / 1.5)][["fbd_region", "year", "cases", "E_std", "sir", "r"]]
O.to_csv(os.path.join(L, "gate", "tables", "G03_ratio_self_median.csv"), index=False, encoding="utf-8-sig")
key = set(zip(O.fbd_region, O.year)); log = [f"G03 칸 {len(O)}"]
for v in ["soutl", "v2soutl"]:
    fp = os.path.join(L, f"panel_ANEM_{v}.csv"); P = pd.read_csv(fp, encoding="utf-8-sig"); m = [(NFC(a), b) in key for a, b in zip(P.fbd_region, P.year)]
    P.loc[m, "cases"] = float("nan"); P.to_csv(fp, index=False, encoding="utf-8-sig"); log.append(f"{v}: NA {sum(m)}칸, 행 {len(P)}")
open(os.path.join(L, "gate", "tables", "G03_soutl_log.txt"), "w").write("\n".join(log) + "\n"); print("\n".join(log))
