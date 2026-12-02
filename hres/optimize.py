"""NSGA-II sizing with four objectives: NPC, CO2, mean EENS and 1 - CRI. One run per site x configuration (S1..S6) x seed."""
import os
import glob
import time
import numpy as np
import pandas as pd
from . import cost as hc
from . import resilience as hr
from . import data

CONFIGS = ("S1", "S2", "S3", "S4", "S5", "S6")
SITES = ("Dhaka", "CoxsBazar")


def make(name, **kw):
    """Site and its Resilience object. kw: case, wind, growth, costs, scale."""
    site = hc.build_site(name, **{k: v for k, v in kw.items() if k in ("case", "wind", "growth", "costs")})
    rs = hr.Resilience(site, site.avail[2025], scale=kw.get("scale", 1.0))
    return site, rs


def evaluate9(site, rs, cfg, xi):
    f = hc.evaluate(site, cfg, xi).copy()
    f[3] = 1.0 - rs.score(hc.decode(cfg, xi))
    return f


def run(site, rs, cfg, pop=100, gen=200, seed=1, ub=None):
    from pymoo.core.problem import ElementwiseProblem
    from pymoo.algorithms.moo.nsga2 import NSGA2
    from pymoo.operators.crossover.sbx import SBX
    from pymoo.operators.mutation.pm import PM
    from pymoo.operators.sampling.rnd import IntegerRandomSampling
    from pymoo.operators.repair.rounding import RoundingRepair
    from pymoo.optimize import minimize
    comps = hc.CONFIG[cfg]
    ubd = ub or hc.UB
    ubv = np.array([ubd[k] for k in comps])

    class P(ElementwiseProblem):
        def __init__(self):
            super().__init__(n_var=len(comps), n_obj=4, n_ieq_constr=1, xl=np.zeros(len(comps)), xu=ubv, vtype=int)

        def _evaluate(self, x, out, *a, **k):
            xi = x.astype(int)
            out["F"] = evaluate9(site, rs, cfg, xi)
            out["G"] = [hc.re_excess(site, cfg, xi)]

    alg = NSGA2(pop_size=pop, sampling=IntegerRandomSampling(), crossover=SBX(prob=0.9, eta=15, vtype=float, repair=RoundingRepair()),
                mutation=PM(eta=20, vtype=float, repair=RoundingRepair()), eliminate_duplicates=True)
    res = minimize(P(), alg, ("n_gen", gen), seed=seed, verbose=False)
    return res.X.astype(int), res.F


def rows_for(site, rs, cfg, X, seed):
    rows = []
    for x in X:
        f, det = hc.evaluate(site, cfg, x, detail=True)
        cri, ev = rs.score(det["d"], detail=True)
        d = det["d"]
        r = dict(site=site.name, cfg=cfg, seed=seed, pv_kwp=d["pv"], wt_kw=d["wt"], bat_kwh=d["bat"], bio_kw=d["bio"], dg_kw=d["dg"],
                 npc_mbdt=f[0], co2_t=f[1], eens_kwh=f[2], f4_kwh=f[3], cri=cri)
        for k, v in ev.items():
            r[f"R_{k}"] = v["R"]
            r[f"U_{k}_kwh"] = v["U_mean"]
        rows.append(r)
    return rows


def exhaustive(site, rs, pv_vals, bio_max=15, dg_max=20, seed=0):
    """Exact enumeration of S6 designs without battery (PV in pv_vals steps, biomass 0..bio_max, diesel 0..dg_max steps).
    NSGA-II samples this two-dimensional region (the cheapest design with CRI >= 0.95 lives here) only sparsely, so the grid is added to the fronts."""
    X = np.array([(p, b, 0, d) for p in pv_vals for b in range(bio_max + 1) for d in range(dg_max + 1)])
    X = X[[hc.re_excess(site, "S6", x) <= 1e-6 for x in X]]
    return rows_for(site, rs, "S6", X, seed)


def pv_top(site, n=3):
    """PV steps at and just below the net-metering cap."""
    t = int(site.re_cap / hc.STEPS["pv"] + 1e-9)
    return list(range(max(t - n + 1, 0), t + 1))


def _job(a):
    name, cfg, pop, gen, seed, work = a
    out = f"{work}/pareto_{name}_{cfg}_s{seed}.csv"
    marker = out + ".sha256"
    expected = data.fingerprint()
    if os.path.exists(out) and os.path.exists(marker):
        try:
            if open(marker, "r", encoding="ascii").read().strip() == expected:
                return name, cfg, seed, "skip"
        except OSError:
            pass
    if os.path.exists(out):
        os.remove(out)
    if os.path.exists(marker):
        os.remove(marker)
    t = time.time()
    site, rs = make(name)
    X, F = run(site, rs, cfg, pop, gen, seed)
    pd.DataFrame(rows_for(site, rs, cfg, X, seed)).to_csv(out, index=False)
    open(marker, "w", encoding="ascii").write(expected)
    return name, cfg, seed, f"{len(X)} designs, {time.time() - t:.0f} s"


def _front(g):
    A = np.c_[g[["npc_mbdt", "co2_t", "eens_kwh"]].values, -g.cri.values]
    return g[[not np.any(np.all(A <= A[i], 1) & np.any(A < A[i], 1)) for i in range(len(A))]]


def optimize(out, pop=100, gen=200, seeds=(1, 2, 3), workers=2):
    """Run all jobs (resumable), write pareto_all.csv.gz and pareto_merged_front.csv in `out`."""
    from multiprocessing import Pool
    work = os.path.join(out, "_work")
    os.makedirs(work, exist_ok=True)
    jobs = [(n, c, pop, gen, s, work) for s in seeds for n in SITES for c in CONFIGS]
    with Pool(workers) as p:
        for r in p.imap_unordered(_job, jobs):
            print(r, flush=True)
    df = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{work}/pareto_*.csv"))]).reset_index(drop=True)
    df.to_csv(f"{out}/pareto_all.csv.gz", index=False)
    ex = []
    for n in SITES:                       # exact grid of S6 designs without battery, added to the merged front only (not to the per-seed fronts)
        site, rs = make(n)
        ex.append(pd.DataFrame(exhaustive(site, rs, range(0, int(site.re_cap / hc.STEPS["pv"] + 1e-9) + 1))))
    ex = pd.concat(ex).reset_index(drop=True)
    ex.to_csv(f"{out}/pareto_exhaustive.csv.gz", index=False)
    df = pd.concat([df, ex]).reset_index(drop=True)
    m = df.drop_duplicates(["site", "cfg", "pv_kwp", "wt_kw", "bat_kwh", "bio_kw", "dg_kw"])
    m = pd.concat([_front(g) for _, g in m.groupby(["site", "cfg"])]).reset_index(drop=True)
    m.to_csv(f"{out}/pareto_merged_front.csv", index=False)
    print(len(m), "non-dominated designs per configuration kept")
    return m
