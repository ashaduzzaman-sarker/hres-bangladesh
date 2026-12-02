"""Decision analysis: alternatives (non-dominated designs), CRITIC weights, TOPSIS ranking and its stability tests.

Inputs (in the results folder): pareto_merged_front.csv, mc_<site>.csv.gz, scenario_fronts.csv.gz.
Outputs (results/decision): alternatives_<site>.csv, ranking_<site>.csv, decision_summary.json, scenario_top_designs.csv.
"""
import os
import json
import numpy as np
import pandas as pd
from . import cost as hc
from . import data
from . import mcdm as M
from . import optimize as opt

RES = "results"      # set by run.py
OUT = "results/decision"

CAP = dict(pv="pv_capex", wt="wt_capex", bat="bat_capex", bio="bio_capex", dg="dg_capex")


def nondominated(F):
    n = len(F)
    return np.array([not np.any(np.all(F <= F[i], 1) & np.any(F < F[i], 1)) for i in range(n)])


def build(name):
    d = pd.read_csv(os.path.join(RES, "pareto_merged_front.csv"))
    d = d[d.site == name].drop_duplicates(["pv_kwp", "wt_kw", "bat_kwh", "bio_kw", "dg_kw"]).reset_index(drop=True)
    F = np.c_[d.npc_mbdt, d.co2_t, d.eens_kwh, 1 - d.cri]
    d = d[nondominated(F)].reset_index(drop=True)
    site, rs = opt.make(name)
    rows = []
    for _, r in d.iterrows():
        comps = hc.CONFIG[r.cfg]
        xi = np.array([int(round(r[{"pv": "pv_kwp", "wt": "wt_kw", "bat": "bat_kwh", "bio": "bio_kw", "dg": "dg_kw"}[k]] / hc.STEPS[k])) for k in comps])
        f, det = hc.evaluate(site, r.cfg, xi, detail=True)
        assert abs(f[0] - r.npc_mbdt) < 1e-6 * r.npc_mbdt, (name, r.cfg, xi, f[0], r.npc_mbdt)
        dd = det["d"]
        capex = sum(dd[k] * site.c[CAP[k]] for k in CAP) / 1e6
        served = site.load.sum() - det["eens"]
        bio_kwh = det["bio_t"] / hc.BIO_T_PER_MWH * 1000.0
        core = [c for c in data.site_events(name) if c != "E1_Sidr"]
        worst = min(r["R_" + c] for c in core)
        fr = data.frequencies(name)
        eau = sum(fr[e] * r["U_" + e + "_kwh"] for e in fr if ("U_" + e + "_kwh") in r.index and not np.isnan(r["U_" + e + "_kwh"])) / 1000.0   # expected annual unserved energy in events, MWh/yr
        rows.append(dict(site=name, cfg=r.cfg, pv_kwp=dd["pv"], wt_kw=dd["wt"], bat_kwh=dd["bat"], bio_kw=dd["bio"], dg_kw=dd["dg"],
                         npc=f[0], capex=capex, co2=f[1], eens=f[2], cri=r.cri, cri_sidr=r.R_E1_Sidr, re_frac=det["re_frac"] + bio_kwh / served, worst_event=worst,
                         grid_share=det["grid_kwh"] / site.load.sum(), lcoe=det["lcoe"], curtail=det["curtail_kwh"], eau=eau))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, f"alternatives_{name}.csv"), index=False)
    return out


CRIT8 = ["npc", "capex", "co2", "grid_share", "eens", "cri", "worst_event", "cri_sidr", "eau"]
BEN8 = np.array([False, False, False, False, False, True, True, True, False])
CRIT4 = ["npc", "co2", "eens", "cri"]
BEN4 = np.array([False, False, False, True])
RNG = np.random.default_rng(20261125)
N = 10000


def label(r):
    s = f"PV {r.pv_kwp:,.0f}"
    if r.wt_kw: s += f" + wind {r.wt_kw:,.0f}"
    if r.bat_kwh: s += f" + batt {r.bat_kwh:,.0f}"
    s += f" + bio {r.bio_kw:,.0f}"
    if r.dg_kw: s += f" + dg {r.dg_kw:,.0f}"
    return s


def top_overlap(a, b, k):
    return len(set(np.argsort(-a)[:k]) & set(np.argsort(-b)[:k])) / k


def perturb_stats(X, ben, w0, base, kind, n=None):
    n = n or N
    taus, top1, ov = [], [], []
    b_top = np.argmax(base)
    for _ in range(n):
        if kind == "pm20":
            w = w0 * RNG.uniform(0.8, 1.2, len(w0))
        else:
            w = RNG.dirichlet(np.ones(len(w0)))
        w = w / w.sum()
        c = M.topsis(X, w, ben)
        taus.append(M.tau(base, c)); top1.append(np.argmax(c)); ov.append(top_overlap(base, c, 5))
    taus = np.array(taus); top1 = np.array(top1)
    vals, cnt = np.unique(top1, return_counts=True)
    order = np.argsort(-cnt)
    return dict(tau_median=float(np.median(taus)), tau_p5=float(np.percentile(taus, 5)), tau_min=float(taus.min()),
                share_tau_ge_08=float((taus >= 0.8).mean()), same_top1=float((top1 == b_top).mean()),
                top5_overlap=float(np.mean(ov)), n_distinct_top1=int(len(vals)),
                top1_ids=[int(vals[i]) for i in order[:5]], top1_share=[float(cnt[i] / n) for i in order[:5]])


def analyse_site(name):
    A = pd.read_csv(os.path.join(OUT, f"alternatives_{name}.csv"))
    A["label"] = A.apply(label, axis=1)
    X = A[CRIT8].values
    res = dict(site=name, n_alt=len(A))
    # --- weights
    w_c = M.critic(X, BEN8); w_e = M.entropy_weights(X, BEN8); w_eq = np.ones(len(CRIT8)) / len(CRIT8)
    res["weights"] = {k: dict(zip(CRIT8, map(float, w))) for k, w in [("critic", w_c), ("entropy", w_e), ("equal", w_eq)]}
    # --- main ranking
    c = M.topsis(X, w_c, BEN8)
    A["closeness"] = c
    A["rank"] = M.ranks(c).astype(int)
    A.sort_values("rank").to_csv(os.path.join(OUT, f"ranking_{name}.csv"), index=False)
    res["top10"] = A.sort_values("rank").head(10)[["rank", "label", "closeness", "npc", "capex", "co2", "grid_share", "cri", "worst_event", "cri_sidr"]].to_dict("records")
    # --- profiles
    prof = {
        "Cost first": [.35, .35, .05, .05, 0, .06, .07, .07],
        "Climate first": [.10, .05, .35, .30, 0, .07, .07, .06],
        "Resilience first": [.06, .04, .05, .05, 0, .30, .30, .20],
        "Equal": list(w_eq), "CRITIC": list(w_c), "Entropy": list(w_e)}
    P = []
    for k, w in prof.items():
        w = np.array(list(w) + [0.05] * (len(CRIT8) - len(w)), float); w = w / w.sum()   # extra criterion (expected event energy) gets 5 % in the three assumed profiles
        cc = M.topsis(X, w, BEN8); i = int(np.argmax(cc))
        P.append(dict(profile=k, design=A.label[i], npc=A.npc[i], co2=A.co2[i], cri=A.cri[i], tau_vs_critic=M.tau(c, cc), idx=i))
    res["profiles"] = P
    # --- one-at-a-time +-20 %
    oat = []
    for j in range(len(CRIT8)):
        for f in (0.8, 1.2):
            w = w_c.copy(); w[j] *= f; w /= w.sum()
            cc = M.topsis(X, w, BEN8)
            oat.append(dict(criterion=CRIT8[j], factor=f, tau=M.tau(c, cc), same_top1=bool(np.argmax(cc) == np.argmax(c))))
    res["oat"] = oat
    res["pm20"] = perturb_stats(X, BEN8, w_c, c, "pm20")
    res["dirichlet"] = perturb_stats(X, BEN8, w_c, c, "dir")
    res["dirichlet"]["top1_labels"] = [A.label[i] for i in res["dirichlet"]["top1_ids"]]
    res["pm20"]["top1_labels"] = [A.label[i] for i in res["pm20"]["top1_ids"]]
    # --- methods
    meth = {}
    alt = {"TOPSIS min-max": M.topsis(X, w_c, BEN8, "minmax"), "WSM": M.wsm(X, w_c, BEN8), "VIKOR": M.vikor(X, w_c, BEN8)}
    for k, s in alt.items():
        meth[k] = dict(tau=M.tau(c, s), same_top1=bool(np.argmax(s) == np.argmax(c)), top5_overlap=top_overlap(c, s, 5), top1=A.label[int(np.argmax(s))])
    res["methods"] = meth
    # --- weighting schemes
    sch = {}
    for k, w in [("Equal weights", w_eq), ("Entropy weights", w_e)]:
        s = M.topsis(X, w, BEN8)
        sch[k] = dict(tau=M.tau(c, s), same_top1=bool(np.argmax(s) == np.argmax(c)), top5_overlap=top_overlap(c, s, 5), top1=A.label[int(np.argmax(s))])
    X4 = A[CRIT4].values
    w4 = M.critic(X4, BEN4); s4 = M.topsis(X4, w4, BEN4)
    sch["Four core objectives only"] = dict(tau=M.tau(c, s4), same_top1=bool(np.argmax(s4) == np.argmax(c)), top5_overlap=top_overlap(c, s4, 5), top1=A.label[int(np.argmax(s4))], weights=dict(zip(CRIT4, map(float, w4))))
    c6 = ["npc", "capex", "co2", "grid_share", "eens", "cri"]; b6 = np.array([0, 0, 0, 0, 0, 1], bool)
    X6 = A[c6].values; w6 = M.critic(X6, b6); s6 = M.topsis(X6, w6, b6)
    sch["Without stress criteria (6)"] = dict(tau=M.tau(c, s6), same_top1=bool(np.argmax(s6) == np.argmax(c)), top5_overlap=top_overlap(c, s6, 5),
                                              top1=A.label[int(np.argmax(s6))], weights=dict(zip(c6, map(float, w6))), top1_npc=float(A.npc[int(np.argmax(s6))]), top1_cri=float(A.cri[int(np.argmax(s6))]))
    res["schemes"] = sch
    # consensus of four aggregation methods (mean rank), key designs, plateau
    allm = [c] + list(alt.values())
    Rm = np.mean([M.ranks(x) for x in allm], 0)
    A["consensus_rank"] = M.ranks(-Rm).astype(int)
    A.sort_values("rank").to_csv(os.path.join(OUT, f"ranking_{name}.csv"), index=False)
    o = np.argsort(Rm)[:5]
    res["consensus_top5"] = [dict(design=A.label[i], mean_rank=float(Rm[i]), npc=float(A.npc[i]), cri=float(A.cri[i]), co2=float(A.co2[i])) for i in o]
    rk = M.ranks(c)
    ic = int(A.npc.idxmin()); i95 = int(A[A.cri >= 0.95].npc.idxmin()); imx = int(A.cri.idxmax())
    res["key"] = {k: dict(design=A.label[i], rank=float(rk[i]), npc=float(A.npc[i]), cri=float(A.cri[i]), co2=float(A.co2[i]), grid_share=float(A.grid_share[i]), cri_sidr=float(A.cri_sidr[i]))
                  for k, i in [("cheapest", ic), ("cheapest_cri95", i95), ("max_cri", imx), ("topsis_top", int(np.argmax(c)))]}
    res["plateau"] = dict(within_001=int((c >= c.max() - 0.01).sum()), within_002=int((c >= c.max() - 0.02).sum()))
    # --- rank reversal: leave-one-out and 20 % removal
    top = int(np.argmax(c)); loo = 0
    for i in range(len(A)):
        if i == top: continue
        keep = np.ones(len(A), bool); keep[i] = False
        wk = M.critic(X[keep], BEN8); ck = M.topsis(X[keep], wk, BEN8)
        loo += int(np.flatnonzero(keep)[np.argmax(ck)] != top)
    res["loo_top1_changes"] = int(loo)
    taus, same = [], 0
    for _ in range(300):
        keep = RNG.random(len(A)) > 0.2
        if not keep[top]: keep[top] = True
        wk = M.critic(X[keep], BEN8); ck = M.topsis(X[keep], wk, BEN8)
        taus.append(M.tau(c[keep], ck)); same += int(np.flatnonzero(keep)[np.argmax(ck)] == top)
    res["remove20"] = dict(tau_median=float(np.median(taus)), tau_p5=float(np.percentile(taus, 5)), same_top1=same / 300)
    # --- index weights (D-15): recompute CRI under other weights for the same alternatives
    site, rs = opt.make(name)
    core = [e for e in data.site_events(name) if e != "E1_Sidr"]
    cfgs = {"Equal (1/3 each)": (1 / 3, 1 / 3, 1 / 3), "Robustness-heavy (.5,.3,.2)": (.5, .3, .2), "Robustness + service (.5,.5,0)": (.5, .5, 0.0),
            "Service-heavy (.2,.6,.2)": (.2, .6, .2), "Autonomy-heavy (.2,.3,.5)": (.2, .3, .5), "Autonomy only (0,0,1)": (0, 0, 1.0)}
    ix = {}
    for k, wt in cfgs.items():
        cri_l, wor_l, sid_l = [], [], []
        for _, r in A.iterrows():
            d = dict(pv=r.pv_kwp, wt=r.wt_kw, bat=r.bat_kwh, bio=r.bio_kw, dg=r.dg_kw)
            cri, ev = rs.score(d, weights=wt, detail=True)
            cri_l.append(cri); wor_l.append(min(ev[e]["R"] for e in core)); sid_l.append(ev["E1_Sidr"]["R"])
        B = A.copy(); B["cri"] = cri_l; B["worst_event"] = wor_l; B["cri_sidr"] = sid_l
        Xb = B[CRIT8].values
        wb = M.critic(Xb, BEN8); cb = M.topsis(Xb, wb, BEN8)
        ix[k] = dict(tau=M.tau(c, cb), same_top1=bool(np.argmax(cb) == top), top5_overlap=top_overlap(c, cb, 5), top1=A.label[int(np.argmax(cb))],
                     top1_cri=float(B.cri[int(np.argmax(cb))]), w_resilience=float(wb[5] + wb[6] + wb[7]))
    res["cri_weights"] = ix
    # --- stochastic MCDM over the Monte Carlo draws (ten fixed designs, four core criteria)
    mc = pd.read_csv(os.path.join(RES, f"mc_{name}.csv.gz"))
    names = list(mc.design.unique())
    cnt = {n: 0 for n in names}; rk = {n: [] for n in names}
    cnt_eq = {n: 0 for n in names}
    for dr, g in mc.groupby("draw"):
        g = g.set_index("design").loc[names]
        Xm = g[["npc", "co2", "eens", "cri"]].values
        wm = M.critic(Xm, BEN4); sm = M.topsis(Xm, wm, BEN4); rr = M.ranks(sm)
        cnt[names[int(np.argmax(sm))]] += 1
        for n_, r_ in zip(names, rr): rk[n_].append(r_)
        se = M.topsis(Xm, np.array([.25, .25, .25, .25]), BEN4)
        cnt_eq[names[int(np.argmax(se))]] += 1
    nd = mc.draw.nunique()
    res["mc"] = [dict(design=n, p_top1_critic=cnt[n] / nd, p_top1_equal=cnt_eq[n] / nd, rank_p5=float(np.percentile(rk[n], 5)), rank_med=float(np.median(rk[n])), rank_p95=float(np.percentile(rk[n], 95))) for n in names]
    res["mc_draws"] = int(nd)
    return res


def scenarios():
    """CRITIC-TOPSIS winner of every climate-growth scenario front (six criteria)."""
    rows = []
    cr = ["npc", "co2", "eens", "cri", "worst_event", "cri_sidr"]
    ben = np.array([False, False, False, True, True, True])
    SF = pd.read_csv(os.path.join(RES, "scenario_fronts.csv.gz"))
    for site in opt.SITES:
        core = [e for e in data.site_events(site) if e != "E1_Sidr"]
        for case, g in data.scenarios():
            d = SF[(SF.site == site) & (SF.case == case) & np.isclose(SF.growth, g)].sort_values("cfg", kind="stable")
            d = d.drop_duplicates(["pv_kwp", "wt_kw", "bat_kwh", "bio_kw", "dg_kw"]).reset_index(drop=True)
            d["npc"] = d.npc_mbdt; d["co2"] = d.co2_t; d["eens"] = d.eens_kwh
            d["cri_sidr"] = d.R_E1_Sidr
            d["worst_event"] = d[["R_" + e for e in core]].min(axis=1)
            F = np.c_[d.npc, d.co2, d.eens, 1 - d.cri]
            nd = np.array([not np.any(np.all(F <= F[i], 1) & np.any(F < F[i], 1)) for i in range(len(F))])
            d = d[nd].reset_index(drop=True)
            X = d[cr].values
            w = M.critic(X, ben); c = M.topsis(X, w, ben)
            i = int(np.argmax(c)); peak = d.peak_kw.iloc[0]
            rows.append(dict(site=site, case=case, growth=float(g), n_alt=len(d), peak_kw=peak, pv=d.pv_kwp[i], wt=d.wt_kw[i], bat=d.bat_kwh[i], bio=d.bio_kw[i], dg=d.dg_kw[i],
                             bio_pct_peak=100 * d.bio_kw[i] / peak, cri=d.cri[i], npc=d.npc[i], npc_min=d.npc.min(), cri_max=d.cri.max(),
                             w_npc=w[0], w_co2=w[1], w_cri=w[3], w_worst=w[4], w_sidr=w[5]))
    return pd.DataFrame(rows)


def decide(res="results", n_perturb=10000):
    """Build alternatives, rank, test stability; write results/decision/*. Returns the summary dict."""
    global RES, OUT, N
    RES, OUT, N = res, os.path.join(res, "decision"), n_perturb
    os.makedirs(OUT, exist_ok=True)
    for nm in opt.SITES:
        build(nm)
    out = {nm: analyse_site(nm) for nm in opt.SITES}
    json.dump(out, open(os.path.join(OUT, "decision_summary.json"), "w"), indent=1, default=float)
    S = scenarios()
    S.to_csv(os.path.join(OUT, "scenario_top_designs.csv"), index=False)
    return out
