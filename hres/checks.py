"""`python run.py check`: rebuild the key designs from data/ and compare with the shipped results (results/tables/table_key_designs.csv)."""
import os
import numpy as np
import pandas as pd
from . import cost as hc
from . import optimize as opt

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ref = pd.read_csv(os.path.join(HERE, "..", "results", "tables", "table_key_designs.csv"))
    names = {"Dhaka": "Dhaka", "Cox's Bazar": "CoxsBazar"}
    ok = True
    cache = {}
    for _, r in ref.iterrows():
        s = names[r.site]
        if s not in cache:
            cache[s] = opt.make(s)
        site, rs = cache[s]
        xi = np.array([r.pv / 50, r.bio / 100, r.batt_kwh / 100, r.dg / 100]).round().astype(int)
        f = hc.evaluate(site, "S6", xi)
        cri = rs.score(hc.decode("S6", xi))
        good = abs(f[0] - r.npc_MBDT) < 0.06 and abs(cri - r.CRI) < 0.0006 and abs(f[1] - r.co2_t) < 1.0
        ok &= good
        print(f"{'OK ' if good else 'DIFF'} {r.site:12s} {r.design:22s} NPC {f[0]:8.1f} (ref {r.npc_MBDT})  CRI {cri:.3f} (ref {r.CRI})  CO2 {f[1]:6.0f} (ref {r.co2_t})")
    print("ALL MATCH" if ok else "DIFFERENCES FOUND (expected if you changed data/)")
    return 0 if ok else 1
