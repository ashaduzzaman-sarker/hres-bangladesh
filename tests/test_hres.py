"""Run with: python -m pytest -q."""
import os
import sys
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hres import core, cost as hc, data, mcdm as M, optimize as opt, uncertainty as U


# ---------- inputs ----------
def test_parameters_ordered_and_flagged():
    P = data.parameters()
    assert (P.low <= P.central + 1e-12).all() and (P.central <= P.high + 1e-12).all()
    assert set(P.provenance) <= {"EVIDENCE", "LOCAL_LISTING", "LITERATURE", "ASSUMED", "ASSUMPTION", "SYNTHETIC"}


def test_every_input_file_has_provenance_or_source():
    for f in ("sanctioned_load.csv", "feeder_outages.csv", "climate_model_B.csv", "event_frequencies.csv", "events_catalogue.csv"):
        d = pd.read_csv(os.path.join(data.DATA, f))
        assert {"provenance", "Provenance", "notes", "description", "note"} & set(d.columns), f


def test_sanctioned_load_row_per_site_and_cap():
    d = pd.read_csv(os.path.join(data.DATA, "sanctioned_load.csv"))
    peak = float(data.load_pu("Dhaka", "baseline").max()) * 1000.0
    for site in data.SITES:
        assert (d.site == site).sum() == 1                       # *_alt rows are sensitivity cases and are not selected
        cap = float(d[d.site == site].netmeter_cap_kw.iloc[0])
        assert np.isclose(data.sanction_factor(site) * peak, cap)


def test_cap_is_exactly_1950_for_pv_steps():
    from hres import optimize as ho
    site, _ = ho.make("Dhaka")
    assert site.re_cap == 1950.0 and cost_ok(site)


def cost_ok(site):
    return hc.re_excess(site, "S1", np.array([39])) <= 0 and hc.re_excess(site, "S1", np.array([40])) > 0


def test_event_catalogue_adapter():
    data.events.cache_clear()
    data.EVENT_MODE = "catalogue"
    try:
        ev = data.events()
        cat = pd.read_csv(os.path.join(data.DATA, "events_catalogue.csv"))
        assert len(ev) == len(cat) and all(e["core"] for e in ev.values())
        fq = pd.read_csv(os.path.join(data.DATA, "event_frequencies_catalogue.csv"))
        for site in data.SITES:
            for t, g in cat[cat.site == site].groupby("event_type"):
                tot = sum(v for k, v in data.frequencies(site).items() if int(k[1:]) in set(g.event_id))
                assert np.isclose(tot, float(fq[(fq.site == site) & (fq.event_type == t)].prob_per_year.iloc[0]))
    finally:
        data.EVENT_MODE = "evidence"
        data.events.cache_clear()


# ---------- dispatch ----------
def dispatch_reference(load, pv, wt, avail, bat, nb, nd, icap, ecap, order, eta_rt, c, smin, smax, sres):
    """Plain-Python version of core.dispatch_fast (same rules), used to check the compiled code."""
    n = len(load); eta = np.sqrt(eta_rt); pmax = bat * c; emin, emax, eres = bat * smin, bat * smax, bat * sres
    E = 0.5 * emax if bat > 0 else 0.0
    U = np.zeros(n); imp = np.zeros(n); bio = np.zeros(n); dg = np.zeros(n); dis = np.zeros(n); ch = np.zeros(n); ex = np.zeros(n); cur = np.zeros(n)
    for t in range(n):
        net = pv[t] + wt[t] - load[t]
        if net >= 0:
            cc = min(net, pmax, (emax - E) / eta) if bat > 0 else 0.0
            E += cc * eta; rest = net - cc; e_ = min(rest, ecap); ch[t] = cc; ex[t] = e_; cur[t] = rest - e_
        else:
            d = -net
            ds = min(d, pmax, (E - emin) * eta) if bat > 0 else 0.0
            E -= ds / eta; d -= ds; dis[t] = ds
            seq = (0, 1, 2) if order == 0 else (1, 0, 2)
            for s in seq:
                if d <= 1e-12:
                    break
                if s == 0:
                    g = min(d, nb); bio[t] = g
                elif s == 1:
                    g = min(d, icap if avail[t] >= 1 else avail[t] * load[t]); imp[t] = g
                else:
                    g = min(d, nd); dg[t] = g
                d -= g
            U[t] = max(d, 0.0)
        if bat > 0 and E < eres and avail[t] >= 1 and dis[t] == 0:
            g2 = max(min((eres - E) / eta, pmax - ch[t], max(icap - imp[t], 0.0)), 0.0)
            E += g2 * eta; imp[t] += g2
    return U, imp, bio, dg, ch, dis, ex, cur


@pytest.fixture(scope="module")
def dhaka():
    return opt.make("Dhaka")


def test_compiled_dispatch_equals_reference_and_balance(dhaka):
    site, _ = dhaka
    d = dict(pv=1950.0, wt=0.0, bat=4000.0, bio=700.0, dg=500.0)
    av = site.avail[2025]
    p_pv = site.pv_unit * d["pv"]; p_wt = site.wt_unit * 0
    out = core.dispatch_fast(site.load, p_pv, p_wt, av, d["bat"], d["bio"], d["dg"], site.import_cap, site.export_cap, 0, *site.bp)
    ch, dis, bio, dg, imp, ex, cu, U, gch = out
    ref = dispatch_reference(site.load, p_pv, p_wt, av, d["bat"], d["bio"], d["dg"], site.import_cap, site.export_cap, 0,
                             site.bp[0], site.bp[1], site.bp[2], site.bp[3], site.bp[4])
    assert np.allclose(U, ref[0]) and np.allclose(imp, ref[1]) and np.allclose(bio, ref[2]) and np.allclose(dg, ref[3])
    # energy balance per hour: supply + battery discharge + imports + biomass + diesel = load - unserved + charge + export + curtail
    lhs = p_pv + dis + bio + dg + (imp - gch)
    rhs = site.load - U + ch + ex + cu
    assert np.max(np.abs(lhs - rhs)) < 1e-8


def test_grid_only_unserved_equals_shed_energy(dhaka):
    site, _ = dhaka
    f = hc.evaluate(site, "S1", np.array([0]))
    shed = np.mean([((1 - a) * site.load).sum() for a in site.avail.values()])
    assert abs(f[2] - shed) / shed < 1e-9


def test_enough_diesel_closes_gap(dhaka):
    site, _ = dhaka
    f = hc.evaluate(site, "S6", np.array([0, 0, 0, 17]))     # 1,700 kW diesel for a 1,653 kW peak
    assert f[2] < 1e-6


# ---------- regression against the shipped results ----------
def test_key_designs_reproduce():
    from hres import checks
    assert checks.main() == 0


# ---------- MCDM ----------
def test_topsis_hand_example():
    X = np.array([[1, 1], [2, 2], [3, 3]], float)
    assert np.allclose(M.topsis(X, [.5, .5], np.array([True, True])), [0, .5, 1])
    assert np.allclose(M.topsis(X, [.5, .5], np.array([False, False])), [1, .5, 0])


def test_critic_matches_loop_implementation():
    rng = np.random.default_rng(1)
    X = rng.random((40, 5)) * [1, 100, 1e4, 5, 0.1]
    ben = np.array([True, False, True, False, True])
    Z = np.zeros_like(X)
    for j in range(5):
        lo, hi = X[:, j].min(), X[:, j].max()
        Z[:, j] = (X[:, j] - lo) / (hi - lo) if ben[j] else (hi - X[:, j]) / (hi - lo)
    C = np.zeros(5)
    for j in range(5):
        sd = np.sqrt(((Z[:, j] - Z[:, j].mean()) ** 2).sum() / 39)
        conf = sum(1 - np.corrcoef(Z[:, j], Z[:, k])[0, 1] for k in range(5))
        C[j] = sd * conf
    assert np.allclose(M.critic(X, ben), C / C.sum())
    w = M.critic(X, ben)
    assert np.allclose(M.critic(X * [1000, .001, 1, 7, 100], ben), w)                       # unit invariance
    p = rng.permutation(40)
    assert np.allclose(M.topsis(X[p], w, ben), M.topsis(X, w, ben)[p])                       # permutation invariance


def test_critic_limits():
    a = np.linspace(0, 1, 11)
    X = np.c_[a, np.ones(11), 1 - a]
    w = M.critic(X, np.array([True, True, True]))
    assert abs(w.sum() - 1) < 1e-12 and w[1] == 0.0


def test_kendall_and_ranks():
    s = np.array([0.1, 0.9, 0.5])
    assert M.tau(s, s) == 1.0 and abs(M.tau(s, -s) + 1) < 1e-12 and M.ranks(s)[1] == 1


# ---------- Sobol ----------
def test_sobol_estimator_on_ishigami():
    a, b = 7.0, 0.1
    f = lambda u: (lambda x: np.array([np.sin(x[0]) + a * np.sin(x[1]) ** 2 + b * x[2] ** 4 * np.sin(x[0])]))((u * 2 - 1) * np.pi)
    S1, ST, var = U.sobol_indices(f, 3, 4096, seed=1)
    assert abs(var[0] - 13.84) < 0.4
    assert np.allclose(S1[:, 0], [0.314, 0.442, 0.0], atol=0.03) and np.allclose(ST[:, 0], [0.558, 0.442, 0.244], atol=0.03)


def test_other_climate_models_build():
    for case in ("gcmB_ssp245_2050", "gcmC_ssp585_2050", "gcmJ_ssp585_2050", "ensemble_ssp245_2050"):
        for site in data.SITES:
            from hres import cost
            assert cost.build_site(site, case) is not None


def test_feeder_log_parses():
    import pandas as pd
    f = pd.read_csv(os.path.join(data.DATA, "feeder_outages.csv"))
    t = pd.to_datetime(f.Start, format="mixed"); e = pd.to_datetime(f.End, format="mixed")
    assert (e > t).all() and t.dt.year.between(2023, 2025).all()


def test_lp_dispatch_not_worse_than_rule_based():
    from hres import extend, cost as hc, optimize as ho
    site, _ = ho.make("Dhaka")
    d = dict(pv=1950.0, wt=0.0, bat=0.0, bio=900.0, dg=800.0)
    U = hc.run_year(site, d, site.avail[2025])[2][7]
    lp = extend._lp(site, d, site.avail[2025])
    assert lp is not None and lp["eens"] <= U.sum() + 1e-6
