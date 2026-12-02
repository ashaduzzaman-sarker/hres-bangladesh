"""Component models and the hourly dispatch (compiled with numba).

One representative year of 8,760 hours. Technical parameters are in PARAMS; prices are in data/parameters.csv.
Dispatch rule: renewables serve the load; surplus charges the battery, then is exported (up to export_cap), then curtailed.
A deficit is met by the battery, then by biomass / grid / diesel (order code 0: biomass first, 1: grid first); the rest is unserved.
The grid tops the battery up to a reserve only in hours with a normal grid.
"""
import numpy as np
from numba import njit

PARAMS = dict(
    pv_derate=0.86, pv_gamma=-0.004, pv_cell_rise_per_wm2=25.0 / 800.0,      # PV on a horizontal plane
    wt_cut_in=3.0, wt_rated=11.0, wt_cut_out=25.0,                           # generic turbine at 100 m
    bat_eta_rt=0.90, bat_c_rate=0.5, soc_min=0.10, soc_max=1.00, soc_reserve=0.30,   # battery (assumed)
    bio_lhv_gj_t=14.0, bio_eff=0.25,                                         # biomass: straw LHV and plant efficiency (assumed)
    dg_a=0.08145, dg_b=0.246,                                                # diesel: litres/h = a * rated kW + b * kW output
)


def pv_power(ghi, t2m, n_kwp, p=PARAMS):
    tcell = t2m + p["pv_cell_rise_per_wm2"] * ghi
    return n_kwp * ghi / 1000.0 * (1.0 + p["pv_gamma"] * (tcell - 25.0)) * p["pv_derate"]


def wt_power(v, n_kw, p=PARAMS):
    ci, r, co = p["wt_cut_in"], p["wt_rated"], p["wt_cut_out"]
    frac = np.where(v < ci, 0.0, np.where(v < r, (v ** 3 - ci ** 3) / (r ** 3 - ci ** 3), np.where(v <= co, 1.0, 0.0)))
    return n_kw * frac


@njit(cache=True)
def dispatch_fast(load, p_pv, p_wt, avail, bat, n_bio, n_dg, import_cap, export_cap, order,
                  eta_rt, c_rate, soc_min, soc_max, soc_res):
    """Returns (charge, discharge, biomass, diesel, import, export, curtailed, unserved, grid_charge), each an hourly array (kW)."""
    n = load.shape[0]
    ch = np.zeros(n); dis = np.zeros(n); bio = np.zeros(n); dg = np.zeros(n)
    imp = np.zeros(n); exp_ = np.zeros(n); cur = np.zeros(n); U = np.zeros(n); gch = np.zeros(n)
    eta = np.sqrt(eta_rt)
    pmax = bat * c_rate
    emin = bat * soc_min; emax = bat * soc_max; eres = bat * soc_res
    E = 0.5 * emax if bat > 0 else 0.0
    for t in range(n):
        net = p_pv[t] + p_wt[t] - load[t]
        if net >= 0:
            c = 0.0
            if bat > 0:
                c = min(net, pmax, (emax - E) / eta)
            E += c * eta
            rest = net - c
            ex = min(rest, export_cap)
            ch[t] = c; exp_[t] = ex; cur[t] = rest - ex
        else:
            d = -net
            ds = 0.0
            if bat > 0:
                ds = min(d, pmax, (E - emin) * eta)
            E -= ds / eta
            d -= ds
            dis[t] = ds
            for k in range(3):
                if d <= 1e-12:
                    break
                if order == 0:
                    src = k            # 0 biomass, 1 grid, 2 diesel
                else:
                    src = 1 if k == 0 else (0 if k == 1 else 2)
                if src == 0:
                    g = min(d, n_bio); bio[t] = g
                elif src == 1:
                    lim = import_cap if avail[t] >= 1.0 else avail[t] * load[t]
                    g = min(d, lim); imp[t] = g
                else:
                    g = min(d, n_dg); dg[t] = g
                d -= g
            U[t] = max(d, 0.0)
        if bat > 0 and E < eres and avail[t] >= 1.0 and dis[t] == 0.0:
            room = max(import_cap - imp[t], 0.0)
            g2 = max(min((eres - E) / eta, pmax - ch[t], room), 0.0)
            E += g2 * eta
            gch[t] = g2
            imp[t] += g2
    return ch, dis, bio, dg, imp, exp_, cur, U, gch
