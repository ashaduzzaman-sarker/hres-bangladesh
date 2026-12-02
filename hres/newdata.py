"""Checks that use the author-supplied files that the main pipeline does not consume directly.

  python run.py newdata        (runs the two event catalogues in separate processes, then the feeder-burden test)

1. Dense design surface (data/candidate_designs_dense.csv, 83 designs) scored under BOTH event sets:
   evidence (events.csv, default) and catalogue (events_catalogue.csv, mapped by hres.data.events()).
2. Feeder-burden test: replaces the feeder log (data/feeder_outages.csv, 6-20 h/yr) by synthetic outages that match the yearly counts and
   mean durations in data/feeder_outages_summary.csv (274-448 h/yr), seed fixed.
"""
import os
import subprocess
import sys
import numpy as np
import pandas as pd
from . import cost as hc
from . import data
from . import optimize as opt

hc.CONFIG["ALL"] = ("pv", "wt", "bat", "bio", "dg")
KEY = {"Grid only": "reference", "Cheapest: PV 1,950": "cheapest", "hybrid": "cri095", "PV + 900 biomass + 800 diesel": "topsis"}


def _xi(r):
    return np.array([r.pv_kw / 50, r.wind_kw / 100, r.battery_kwh / 100, r.biomass_kw / 100, r.diesel_kw / 100])


def score_designs(D, site, rs, label):
    rows = []
    fr = data.frequencies(site.name)
    for _, r in D.iterrows():
        xi = _xi(r)
        f, det = hc.evaluate(site, "ALL", xi, detail=True)
        cri, ev = rs.score(hc.decode("ALL", xi), detail=True)
        eau = det["eens"] / 1000.0 + sum(fr.get(k, 0.0) * v["U_mean"] for k, v in ev.items() if k in fr) / 1000.0
        rows.append(dict(site=site.name, design=r["name"], role=r.role if isinstance(r.role, str) else "", pv_kw=r.pv_kw, wind_kw=r.wind_kw, battery_kwh=r.battery_kwh,
                         biomass_kw=r.biomass_kw, diesel_kw=r.diesel_kw, feasible=bool(hc.re_excess(site, "ALL", xi) <= 1e-6),
                         npc_mbdt=f[0], co2_t=f[1], eens_mwh=f[2] / 1000.0, cri=cri, eau_mwh=eau, worst_event=min(v["R"] for v in ev.values()), events=label))
    return pd.DataFrame(rows)


def dense(out):
    mode = data.EVENT_MODE
    D = pd.read_csv(os.path.join(data.DATA, "candidate_designs_dense.csv"))
    res = []
    for nm in opt.SITES:
        site, rs = opt.make(nm)
        res.append(score_designs(D[D.site == nm], site, rs, mode))
    pd.concat(res).to_csv(os.path.join(out, f"table_dense_{mode}.csv"), index=False)


def synth_overlay(summary):
    def f(site, years):
        rng = np.random.default_rng(2025)
        out = {}
        for y in years:
            r = summary[(summary.site == site) & (summary.year == y)].iloc[0]
            a = np.zeros(8760)
            for _ in range(int(r.n_outages)):
                dur = float(np.clip(rng.exponential(r.mean_duration_h), 0.25, r.max_duration_h))
                s = rng.uniform(0, 8760 - dur)
                for h in range(int(s), min(int(np.ceil(s + dur)), 8760)):
                    a[h] += max(0.0, min(s + dur, h + 1) - max(s, h))
            out[y] = np.minimum(a, 1.0)
        return out
    return f


def feeder(out):
    S = pd.read_csv(os.path.join(data.DATA, "feeder_outages_summary.csv"))
    D = pd.read_csv(os.path.join(data.DATA, "candidate_designs.csv"))
    D = D[D.role.isin(["cheapest", "hybrid"]) | D.name.isin(["Grid only", "PV + 900 biomass + 800 diesel"])]
    orig = data.feeder_overlay
    rows = []
    for tag, fn in (("feeder log", orig), ("summary burden", synth_overlay(S))):
        data.feeder_overlay = fn
        for nm in opt.SITES:
            site, rs = opt.make(nm)
            t = score_designs(D[D.site == nm], site, rs, tag)
            t["grid_outage_h_per_yr"] = float(np.mean([(1 - a).sum() for a in site.avail.values()]))
            rows.append(t)
    data.feeder_overlay = orig
    pd.concat(rows).to_csv(os.path.join(out, "table_feeder_burden.csv"), index=False)


def main(out="results_new"):
    os.makedirs(out, exist_ok=True)
    for mode in ("evidence", "catalogue"):
        subprocess.run([sys.executable, "-m", "hres.newdata", mode, out], check=True, env=dict(os.environ, HRES_EVENTS=mode),
                       cwd=os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    feeder(out)


if __name__ == "__main__":
    if len(sys.argv) == 3:
        dense(sys.argv[2])
    else:
        main()
