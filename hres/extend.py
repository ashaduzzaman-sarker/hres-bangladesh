"""Robustness checks added for the journal version (run with `python run.py extend`).

1. sensitivity : net-metering cap x battery price x a 2050 cost case, re-optimised (S5, S6) for both sites.
2. voll        : monetise unserved energy (value of lost load) on the merged Pareto fronts; break-even VoLL.
3. hypervolume : hypervolume of NSGA-II fronts per seed, and NSGA-II vs NSGA-III on S6.
4. lp_check    : perfect-foresight linear-programming dispatch vs the rule-based dispatch for key designs.
5. prices      : price scenarios N1-N3 (delivered straw, biomass plant, diesel set), re-optimised on S6.
Outputs go to <out>/extend/.
"""
import os
import numpy as np
import pandas as pd
from . import cost as hc
from . import core as m
from . import data
from . import optimize as ho

COST_2050 = dict(pv_capex=0.70, bat_capex=0.50, tariff=1.25, diesel=1.20)    # ASSUMED multipliers for a 2050 cost case
CAPS = (1.0, 1.5, 2.0)
BATS = (1.0, 0.6, 0.4)


def _costs(bat_mult=1.0, c2050=False):
    c = {k: v[0] for k, v in hc.COST.items()}
    c["bat_capex"] *= bat_mult
    if c2050:
        for k, f in COST_2050.items():
            c[k] *= f
    return c


def _sens_job(a):
    name, cfg, cap_m, bat_m, c2050, pop, gen = a
    site, rs = ho.make(name, costs=_costs(bat_m, c2050))
    site.re_cap *= cap_m
    X, _ = ho.run(site, rs, cfg, pop, gen, 1)
    df = pd.DataFrame(ho.rows_for(site, rs, cfg, X, 1) + ho.exhaustive(site, rs, ho.pv_top(site, 8)))
    df["cap_mult"], df["bat_price_mult"], df["cost2050"] = cap_m, bat_m, c2050
    return df


def sensitivity(out, pop=60, gen=100, workers=2):
    from multiprocessing import Pool
    jobs = [(n, c, cm, bm, False, pop, gen) for n in ho.SITES for c in ("S5", "S6") for cm in CAPS for bm in BATS]
    jobs += [(n, c, 1.0, 1.0, True, pop, gen) for n in ho.SITES for c in ("S5", "S6")]
    with Pool(workers) as p:
        dfs = p.map(_sens_job, jobs)
    allf = pd.concat(dfs, ignore_index=True)
    rows = []
    for (site, cm, bm, c50), g in allf.groupby(["site", "cap_mult", "bat_price_mult", "cost2050"]):
        ch = g.loc[g.npc_mbdt.idxmin()]
        ok = g[g.cri >= 0.95]
        r = dict(site=site, cap_mult=cm, bat_price_mult=bm, cost2050=c50, cheapest_npc=ch.npc_mbdt, cheapest_cri=ch.cri,
                 cheapest_pv=ch.pv_kwp, cheapest_wt=ch.wt_kw, cheapest_bat=ch.bat_kwh)
        if len(ok):
            o = ok.loc[ok.npc_mbdt.idxmin()]
            r.update(cri95_npc=o.npc_mbdt, premium_pct=100 * (o.npc_mbdt / ch.npc_mbdt - 1), cri95_pv=o.pv_kwp, cri95_wt=o.wt_kw,
                     cri95_bat=o.bat_kwh, cri95_bio=o.bio_kw, cri95_dg=o.dg_kw, share_cri95_with_battery=float((ok.bat_kwh > 0).mean()),
                     share_cri95_with_wind=float((ok.wt_kw > 0).mean()))
        rows.append(r)
    os.makedirs(out, exist_ok=True)
    allf.to_csv(f"{out}/sensitivity_fronts.csv.gz", index=False)
    t = pd.DataFrame(rows).round(3)
    t.to_csv(f"{out}/table_sensitivity.csv", index=False)
    return t


def _eau(df, site):
    """Expected annual unserved energy: normal operation + sum(event frequency x mean unserved energy per event)."""
    e = df.eens_kwh.copy()
    for ev, per_year in data.frequencies(site).items():
        col = f"U_{ev}_kwh"
        if col in df:
            e = e + per_year * df[col].fillna(0)
    return e


def voll(out, vollvals=(0, 10, 25, 50, 100, 200, 400, 800)):
    fr = pd.read_csv(os.path.join(os.path.dirname(out), "pareto_merged_front.csv"))
    pw = hc.pv_factor(hc.COST["r_real"][0], hc.Y)
    rows = []
    for site, g in fr.groupby("site"):
        g = g.copy()
        g["eau_kwh"] = _eau(g, site)
        for v in vollvals:
            tot = g.npc_mbdt + v * g.eau_kwh * pw / 1e6
            b = g.loc[tot.idxmin()]
            rows.append(dict(site=site, voll_bdt_per_kwh=v, total_cost_mbdt=tot.min(), design=f"PV {b.pv_kwp:.0f} + wind {b.wt_kw:.0f} + bat {b.bat_kwh:.0f} + bio {b.bio_kw:.0f} + dg {b.dg_kw:.0f}",
                             npc=b.npc_mbdt, cri=b.cri, eau_kwh=b.eau_kwh))
        c = g.loc[g.npc_mbdt.idxmin()]
        ok = g[(g.cri >= 0.95)]
        if len(ok):
            o = ok.loc[ok.npc_mbdt.idxmin()]
            d_npc = (o.npc_mbdt - c.npc_mbdt) * 1e6
            d_eau = (c.eau_kwh - o.eau_kwh) * pw
            rows.append(dict(site=site, voll_bdt_per_kwh=d_npc / d_eau if d_eau > 0 else np.nan, design="BREAK-EVEN VoLL: cheapest -> cheapest CRI>=0.95",
                             npc=o.npc_mbdt, cri=o.cri, eau_kwh=o.eau_kwh))
    t = pd.DataFrame(rows).round(3)
    t.to_csv(f"{out}/table_voll.csv", index=False)
    return t


def _hv(F, ref):
    from pymoo.indicators.hv import HV
    return float(HV(ref_point=ref)(F))


def _nsga3_job(a):
    name, seed, pop, gen = a
    from pymoo.core.problem import ElementwiseProblem
    from pymoo.algorithms.moo.nsga3 import NSGA3
    from pymoo.util.ref_dirs import get_reference_directions
    from pymoo.operators.crossover.sbx import SBX
    from pymoo.operators.mutation.pm import PM
    from pymoo.operators.sampling.rnd import IntegerRandomSampling
    from pymoo.operators.repair.rounding import RoundingRepair
    from pymoo.optimize import minimize
    site, rs = ho.make(name)
    comps = hc.CONFIG["S6"]
    ubv = np.array([hc.UB[k] for k in comps])

    class P(ElementwiseProblem):
        def __init__(self):
            super().__init__(n_var=len(comps), n_obj=4, n_ieq_constr=1, xl=np.zeros(len(comps)), xu=ubv, vtype=int)

        def _evaluate(self, x, out, *a, **k):
            xi = x.astype(int)
            out["F"] = ho.evaluate9(site, rs, "S6", xi)
            out["G"] = [hc.re_excess(site, "S6", xi)]

    rd = get_reference_directions("das-dennis", 4, n_partitions=6)
    alg = NSGA3(ref_dirs=rd, pop_size=pop, sampling=IntegerRandomSampling(), crossover=SBX(prob=0.9, eta=15, vtype=float, repair=RoundingRepair()),
                mutation=PM(eta=20, vtype=float, repair=RoundingRepair()), eliminate_duplicates=True)
    res = minimize(P(), alg, ("n_gen", gen), seed=seed, verbose=False)
    df = pd.DataFrame(ho.rows_for(site, rs, "S6", res.X.astype(int), seed))
    df["site"] = name
    return df


def hypervolume(out, pop=100, gen=200, seeds=(1, 2, 3), workers=2):
    from multiprocessing import Pool
    base = os.path.dirname(out)
    pa = pd.read_csv(f"{base}/pareto_all.csv.gz")
    with Pool(workers) as p:
        n3 = pd.concat(p.map(_nsga3_job, [(n, s, pop, gen) for n in ho.SITES for s in seeds]), ignore_index=True)
    n3.to_csv(f"{out}/nsga3_S6_fronts.csv.gz", index=False)
    rows = []
    obj = lambda d: np.c_[d.npc_mbdt, d.co2_t, d.eens_kwh, 1 - d.cri]
    for (site, cfg), g in pa.groupby(["site", "cfg"]):
        pool = obj(g) if cfg != "S6" else np.r_[obj(g), obj(n3[n3.site == site])]
        lo, hi = pool.min(0), pool.max(0)
        norm = lambda F: (F - lo) / np.where(hi > lo, hi - lo, 1.0)
        ref = np.full(4, 1.1)
        for algo, d in (("NSGA-II", g),) + ((("NSGA-III", n3[n3.site == site]),) if cfg == "S6" else ()):
            for s, gs in d.groupby("seed"):
                rows.append(dict(site=site, cfg=cfg, algo=algo, seed=s, n_designs=len(gs), hv=_hv(norm(obj(gs)), ref)))
    t = pd.DataFrame(rows)
    t.to_csv(f"{out}/table_hypervolume_by_seed.csv", index=False)
    s = t.groupby(["site", "cfg", "algo"]).hv.agg(["mean", "std", "min", "max"]).round(4).reset_index()
    s.to_csv(f"{out}/table_hypervolume.csv", index=False)
    return s


def _lp(site, d, avail, voll_pen=2000.0):
    """Perfect-foresight dispatch for one year, minimising operating cost + a large penalty on unserved energy."""
    from scipy.optimize import linprog
    import scipy.sparse as sp
    c = site.c
    T = len(site.load)
    p_pv = site.pv_unit * d["pv"]; p_wt = site.wt_unit * d["wt"]
    eta = np.sqrt(site.bp[0]); crate, smin, smax = site.bp[1], site.bp[2], site.bp[3]
    bat = d["bat"]; pmax = bat * crate
    bio_mc = c["bio_fuel"] * hc.BIO_T_PER_MWH / 1000.0
    dg_mc = m.PARAMS["dg_b"] * c["diesel"]
    # variable blocks (T each): 0 ch, 1 ds, 2 E, 3 bio, 4 dg, 5 imp, 6 ex, 7 cur, 8 U
    n = 9 * T
    idx = lambda b: np.arange(b * T, (b + 1) * T)
    cost = np.zeros(n)
    cost[idx(3)] = bio_mc; cost[idx(4)] = dg_mc; cost[idx(5)] = c["tariff"]; cost[idx(6)] = -site.credit; cost[idx(8)] = voll_pen
    imp_ub = np.where(avail >= 1.0, site.import_cap, avail * site.load)
    ub = np.zeros(n)
    ub[idx(0)] = pmax; ub[idx(1)] = pmax; ub[idx(2)] = bat * smax; ub[idx(3)] = d["bio"]; ub[idx(4)] = d["dg"]
    ub[idx(5)] = imp_ub; ub[idx(6)] = site.export_cap; ub[idx(7)] = 1e9; ub[idx(8)] = site.load
    lb = np.zeros(n); lb[idx(2)] = bat * smin
    I = sp.identity(T, format="csr")
    # balance: ds + bio + dg + imp + U - ch - ex - cur = load - pv - wt
    Abal = sp.hstack([-I, I, 0 * I, I, I, I, -I, -I, I], format="csr")
    bbal = site.load - p_pv - p_wt
    # soc: E[t+1] - E[t] - eta*ch[t] + ds[t]/eta = 0 (cyclic)
    S = sp.diags([np.ones(T - 1)], [1], shape=(T, T)) - I
    S = S.tolil(); S[T - 1, 0] = 1.0; S = S.tocsr()
    Asoc = sp.hstack([-eta * I, I / eta, S, 0 * I, 0 * I, 0 * I, 0 * I, 0 * I, 0 * I], format="csr")
    A = sp.vstack([Abal, Asoc], format="csr"); b = np.r_[bbal, np.zeros(T)]
    r = linprog(cost, A_eq=A, b_eq=b, bounds=np.c_[lb, ub], method="highs")
    if r.status != 0:
        return None
    x = r.x
    g = lambda k: x[k * T:(k + 1) * T]
    return dict(op_cost=float(cost[:7 * T] @ x[:7 * T]), eens=float(g(8).sum()), imp=float(g(5).sum()))


def lp_check(out, workers=1):
    base = os.path.dirname(out)
    key = pd.read_csv(f"{base}/tables/table_key_designs.csv")
    fr = pd.read_csv(f"{base}/pareto_merged_front.csv")
    rows = []
    for name, sname in (("Dhaka", "Dhaka"), ("CoxsBazar", "Cox's Bazar")):
        site, rs = ho.make(name)
        designs = [(r.design, dict(pv=r.pv, wt=r.wind, bat=r.batt_kwh, bio=r.bio, dg=r.dg)) for r in key[key.site == sname].itertuples()]
        b = fr[(fr.site == name) & (fr.bat_kwh > 0) & (fr.cri >= 0.9)]
        if len(b):
            x = b.loc[b.npc_mbdt.idxmin()]
            designs.append(("cheapest front design with battery, CRI>=0.9", dict(pv=x.pv_kwp, wt=x.wt_kw, bat=x.bat_kwh, bio=x.bio_kw, dg=x.dg_kw)))
        av = site.avail[2025]
        for label, d in designs:
            p_pv, p_wt, (ch, ds, bi, dg, im, ex, cu, U, gch) = hc.run_year(site, d, av)
            bio_mc = site.c["bio_fuel"] * hc.BIO_T_PER_MWH / 1000.0
            rule = im.sum() * site.c["tariff"] + bi.sum() * bio_mc + dg.sum() * m.PARAMS["dg_b"] * site.c["diesel"] - ex.sum() * site.credit
            lp = _lp(site, d, av)
            if lp is None:
                continue
            rows.append(dict(site=name, design=label, pv=d["pv"], wt=d["wt"], bat=d["bat"], bio=d["bio"], dg=d["dg"],
                             rule_op_cost_mbdt=rule / 1e6, lp_op_cost_mbdt=lp["op_cost"] / 1e6,
                             saving_pct=100 * (1 - lp["op_cost"] / rule) if rule else np.nan, rule_eens_kwh=U.sum(), lp_eens_kwh=lp["eens"]))
    t = pd.DataFrame(rows).round(3)
    t.to_csv(f"{out}/table_lp_dispatch_check.csv", index=False)
    return t


PRICE_CASES = {"central": {}, "N1 straw 18,700": dict(bio_fuel=18700.0),
               "N2 = N1 + plant 216k": dict(bio_fuel=18700.0, bio_capex=216000.0),
               "N3 = N2 + diesel set 75k": dict(bio_fuel=18700.0, bio_capex=216000.0, dg_capex=75000.0)}


def _price_job(a):
    name, case, pop, gen = a
    c = _costs()
    c.update(PRICE_CASES[case])
    site, rs = ho.make(name, costs=c)
    X, _ = ho.run(site, rs, "S6", pop, gen, 1)
    df = pd.DataFrame(ho.rows_for(site, rs, "S6", X, 1) + ho.exhaustive(site, rs, ho.pv_top(site, 8)))
    df["price_case"] = case
    return df


def prices(out, pop=100, gen=120, workers=2):
    from multiprocessing import Pool
    jobs = [(n, c, pop, gen) for n in ho.SITES for c in PRICE_CASES]
    with Pool(workers) as p:
        allf = pd.concat(p.map(_price_job, jobs), ignore_index=True)
    allf.to_csv(f"{out}/price_fronts.csv.gz", index=False)
    rows = []
    for (site, case), g in allf.groupby(["site", "price_case"]):
        ch = g.loc[g.npc_mbdt.idxmin()]
        o = g[g.cri >= 0.95].sort_values("npc_mbdt").iloc[0]
        rows.append(dict(site=site, price_case=case, cheapest_npc=ch.npc_mbdt, cheapest_pv=ch.pv_kwp, cri95_npc=o.npc_mbdt,
                         cri95_bio=o.bio_kw, cri95_dg=o.dg_kw, premium_pct=100 * (o.npc_mbdt / ch.npc_mbdt - 1), cri95_co2_t=o.co2_t))
    t = pd.DataFrame(rows).round(2)
    t.to_csv(f"{out}/table_prices.csv", index=False)
    return t


def extend(out, quick=False, workers=2):
    d = os.path.join(out, "extend")
    os.makedirs(d, exist_ok=True)
    print("-- sensitivity", flush=True)
    print(sensitivity(d, pop=30 if quick else 60, gen=20 if quick else 100, workers=workers).to_string(), flush=True)
    print("-- voll", flush=True)
    print(voll(d).to_string(), flush=True)
    print("-- lp_check", flush=True)
    print(lp_check(d).to_string(), flush=True)
    print("-- prices", flush=True)
    print(prices(d, pop=30 if quick else 100, gen=20 if quick else 120, workers=workers).to_string(), flush=True)
    print("-- hypervolume", flush=True)
    print(hypervolume(d, pop=30 if quick else 100, gen=20 if quick else 200, seeds=(1,) if quick else (1, 2, 3), workers=workers).to_string(), flush=True)
