"""Monte Carlo and Sobol sensitivity for fixed candidate designs, and climate-growth scenarios re-optimised with NSGA-II.

Inputs are sampled from triangular(low, central, high) via a scrambled Sobol sequence (ranges in data/parameters.csv, column `sampled`).
Resilience windows are built once for three event-duration levels (x1, x1.5, x2).
"""
import os
import json
import math
import numpy as np
import pandas as pd
from scipy.stats import qmc
from . import cost as hc
from . import resilience as hr
from . import data
from . import optimize as opt

_P = data.parameters()
# sampled input -> row of parameters.csv ('export' is the site's export credit)
NAMES = ["pv_capex", "pv_om", "bat_capex", "bat_repl", "bio_capex", "bio_fuel", "dg_capex", "diesel", "tariff", "export",
         "r_real", "ef_grid", "irr", "event_len", "crit", "w_au"]
_ROW = {"bat_repl": "bat_repl_ratio", "bio_fuel": "bio_fuel_straw", "tariff": "tariff_mt2"}
LABEL = {"pv_capex": "PV cost", "pv_om": "PV O&M", "bat_capex": "Battery cost", "bat_repl": "Battery replacement price", "bio_capex": "Biomass plant cost",
         "bio_fuel": "Straw price", "dg_capex": "Diesel set cost", "diesel": "Diesel price", "tariff": "Import tariff", "export": "Export credit",
         "r_real": "Discount rate", "ef_grid": "Grid CO2 factor", "irr": "Irradiance (+-5 %)", "event_len": "Event duration (x1 to x2)",
         "crit": "Critical load share", "w_au": "Autonomy weight"}


def bounds(name, site):
    r = _P.loc["export_credit_" + site] if name == "export" else _P.loc[_ROW.get(name, name)]
    return float(r.low), float(r.central), float(r.high)


def tri(u, lo, c, hi):
    if hi == lo:
        return lo
    Fc = (c - lo) / (hi - lo)
    return lo + np.sqrt(u * (hi - lo) * (c - lo)) if u < Fc else hi - np.sqrt((1 - u) * (hi - lo) * (hi - c))


def design(pv=0, bio=0, dg=0, bat=0, wt=0):
    return dict(pv=float(pv), wt=float(wt), bat=float(bat), bio=float(bio), dg=float(dg))


class Model:
    def __init__(self, name):
        self.name = name
        self.s = hc.build_site(name)
        self.rs = {k: hr.Resilience(self.s, self.s.avail[2025], scale=k) for k in (1.0, 1.5, 2.0)}
        self.pv0 = self.s.pv_unit.copy()
        self.c0 = dict(self.s.c)
        self.cr0 = self.s.credit
        self.ef0 = hc.EF_GRID

    def values(self, u):
        return {n: tri(ui, *bounds(n, self.name)) for n, ui in zip(NAMES, u)}

    def apply(self, v):
        s = self.s
        c = dict(self.c0)
        c.update(pv_capex=v["pv_capex"], pv_om=v["pv_om"], bat_capex=v["bat_capex"], bat_repl_ratio=v["bat_repl"], bio_capex=v["bio_capex"],
                 bio_fuel=v["bio_fuel"], dg_capex=v["dg_capex"], diesel=v["diesel"], tariff=v["tariff"], r_real=v["r_real"])
        s.c = c
        s.credit = v["export"]
        hc.EF_GRID = v["ef_grid"]
        s.pv_unit = self.pv0 * v["irr"]
        el = v["event_len"]
        self.lev = 1.0 if el < 0.5 else (1.5 if el < 0.8 else 2.0)
        wa = v["w_au"]
        self.w = ((1 - wa) / 2, (1 - wa) / 2, wa)
        self.crit = v["crit"]

    def run(self, u, designs):
        """array (n_designs, 4): npc, co2, eens, cri for one unit-cube row u."""
        v = self.values(u)
        self.apply(v)
        out = np.zeros((len(designs), 4))
        for i, d in enumerate(designs):
            xi = np.array([d["pv"] / 50, d["bio"] / 100, d["bat"] / 100, d["dg"] / 100]).round().astype(int)
            f = hc.evaluate(self.s, "S6", xi)
            dd = dict(d)
            dd["pv"] = d["pv"] * v["irr"]
            out[i] = (f[0], f[1], f[2], self.rs[self.lev].score(dd, weights=self.w, crit=self.crit))
        return out

    def reset(self):
        self.s.c = dict(self.c0)
        self.s.credit = self.cr0
        hc.EF_GRID = self.ef0
        self.s.pv_unit = self.pv0.copy()


def sobol_indices(f, k, n, seed=0):
    """Saltelli (2010) first-order and Jansen total-order estimators. f maps a unit-cube row to an array of outputs."""
    S = qmc.Sobol(2 * k, scramble=True, seed=seed).random(n)
    A, B = S[:, :k], S[:, k:]
    fA = np.array([f(x) for x in A])
    fB = np.array([f(x) for x in B])
    var = np.var(np.r_[fA, fB], axis=0, ddof=1)
    S1 = np.zeros((k,) + fA.shape[1:])
    ST = np.zeros_like(S1)
    for i in range(k):
        ABi = A.copy()
        ABi[:, i] = B[:, i]
        fAB = np.array([f(x) for x in ABi])
        S1[i] = np.mean(fB * (fAB - fA), axis=0) / var
        ST[i] = 0.5 * np.mean((fA - fAB) ** 2, axis=0) / var
    return S1, ST, var


def _mc_job(a):
    site, out, n_draws, n_sobol = a
    m = Model(site)
    D = data.candidate_designs(site)
    names = list(D.name)
    dl = [design(pv=r.pv_kw, wt=r.wind_kw, bat=r.battery_kwh, bio=r.biomass_kw, dg=r.diesel_kw) for _, r in D.iterrows()]
    k = len(NAMES)
    X = qmc.Sobol(k, scramble=True, seed=11).random(n_draws)
    rows = []
    for u in X:
        r = m.run(u, dl)
        v = m.values(u)
        for i, nm in enumerate(names):
            rows.append(dict(design=nm, npc=r[i, 0], co2=r[i, 1], eens=r[i, 2], cri=r[i, 3], draw=len(rows) // len(names), **v))
    pd.DataFrame(rows).to_csv(f"{out}/mc_{site}.csv.gz", index=False)
    dc = dl[list(D.role).index("cheapest")]
    dh = dl[list(D.role).index("hybrid")]

    def f(u):
        r = m.run(u, [dc, dh])
        return np.array([r[1, 0], r[1, 3], r[1, 0] - r[0, 0], r[0, 3], r[0, 0]])
    S1, ST, var = sobol_indices(f, k, n_sobol, seed=3)
    json.dump(dict(names=NAMES, outputs=["npc_hybrid", "cri_hybrid", "extra_cost_hybrid_vs_cheapest", "cri_cheapest", "npc_cheapest"],
                   S1=S1.tolist(), ST=ST.tolist(), var=var.tolist()), open(f"{out}/sobol_{site}.json", "w"))
    return site


def monte_carlo(out, n_draws=2048, n_sobol=1024, workers=2):
    from multiprocessing import Pool
    os.makedirs(out, exist_ok=True)
    with Pool(min(workers, 2)) as p:
        print(p.map(_mc_job, [(s, out, n_draws, n_sobol) for s in opt.SITES]))


def _scen_job(a):
    site_name, case, g, cfg, work, pop, gen = a
    path = f"{work}/scen_{site_name}_{case}_g{g}_{cfg}.csv"
    marker = path + ".sha256"
    expected = data.fingerprint()
    if os.path.exists(path) and os.path.exists(marker):
        try:
            if open(marker, "r", encoding="ascii").read().strip() == expected:
                return a[:4], "skip"
        except OSError:
            pass
    if os.path.exists(path):
        os.remove(path)
    if os.path.exists(marker):
        os.remove(marker)
    s = hc.build_site(site_name, case=case, growth=g)
    rs = hr.Resilience(s, s.avail[2025])
    f = math.ceil(g)
    ub = dict(pv=int(s.re_cap / 50) + 1, wt=20 * f, bat=200 * f, bio=15 * f, dg=20 * f)     # bounds scale with load
    X, F = opt.run(s, rs, cfg, pop, gen, 1, ub=ub)
    rows = opt.rows_for(s, rs, cfg, X, 1)
    rows += opt.exhaustive(s, rs, opt.pv_top(s), bio_max=15 * f, dg_max=20 * f)     # exact grid near the PV cap, no battery
    pd.DataFrame(rows).assign(case=case, growth=g, peak_kw=float(s.load.max())).to_csv(path, index=False)
    open(marker, "w", encoding="ascii").write(expected)
    return a[:4], "done"


def scenarios(out, pop=100, gen=150, workers=2):
    """NSGA-II per climate state x demand growth (data/scenarios.csv), S5 and S6, both sites; writes scenario_fronts.csv.gz."""
    import glob
    from multiprocessing import Pool
    work = os.path.join(out, "_work")
    os.makedirs(work, exist_ok=True)
    jobs = [(n, c, g, cfg, work, pop, gen) for (c, g) in data.scenarios() for n in opt.SITES for cfg in ("S5", "S6")]
    with Pool(workers) as p:
        for r in p.imap_unordered(_scen_job, jobs):
            print(r, flush=True)
    df = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{work}/scen_*.csv"))]).sort_values(["site", "case", "growth", "cfg"]).reset_index(drop=True)
    df.to_csv(f"{out}/scenario_fronts.csv.gz", index=False)
    return df
