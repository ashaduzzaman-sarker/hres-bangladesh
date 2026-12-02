"""Costs, emissions and the design evaluation (constant 2024 prices, BDT).

Prices come from data/parameters.csv. NPC is returned in million BDT.
evaluate() returns [NPC, CO2, mean EENS, f4]; f4 (largest 24 h blackout loss) is replaced by 1 - CRI in the optimiser (see optimize.py).
"""
import numpy as np
import pandas as pd
from . import core as m
from . import data
from .core import dispatch_fast

FX = 122.0   # BDT/USD
Y = 25       # project life, years

_P = data.parameters()
ROW = {"bio_fuel": "bio_fuel_straw", "tariff": "tariff_mt2"}   # model key -> row of parameters.csv when the names differ
COST = {k: (float(_P.central[ROW.get(k, k)]), float(_P.low[ROW.get(k, k)]), float(_P.high[ROW.get(k, k)])) for k in (
    "pv_capex", "pv_om", "wt_capex", "wt_om", "bat_capex", "bat_om", "bat_repl_ratio", "bat_life_cal", "bat_cycles",
    "bio_capex", "bio_om", "bio_fuel", "dg_capex", "dg_om_frac", "diesel", "tariff", "demand_chg", "r_real")}   # (central, low, high)
LIFE = dict(pv=25, wt=25, bio=20, dg=15)
EXPORT_CREDIT = {s: float(_P.central["export_credit_" + s]) for s in data.SITES}
EF_GRID = float(_P.central["ef_grid"])       # tCO2/MWh
EF_DIESEL = float(_P.central["ef_diesel"])   # kgCO2/L
BIO_T_PER_MWH = 3.6 / (m.PARAMS["bio_eff"] * m.PARAMS["bio_lhv_gj_t"])
PV_DEG_MID = 1.0 - 0.005 * (Y - 1) / 2.0     # mean PV degradation over life

STEPS = dict(pv=50.0, wt=100.0, bat=100.0, bio=100.0, dg=100.0)          # kW or kWh per step
UB = dict(pv=100, wt=20, bat=200, bio=15, dg=20)                          # upper bounds in steps
CONFIG = {"S0": (), "S1": ("pv",), "S2": ("pv", "bat"), "S3": ("pv", "wt", "bat"), "S4": ("pv", "bio", "bat"),
          "S5": ("pv", "wt", "bio", "bat"), "S6": ("pv", "bio", "bat", "dg")}


def pv_factor(r, n):
    return n if r == 0 else (1 - (1 + r) ** -n) / r


def comp_cost(capex, om_yr, life, r, repl=1.0, Y=Y):
    """Present cost of one component: purchase + O&M + replacements (priced at repl x initial) - straight-line salvage."""
    pw = pv_factor(r, Y)
    npc = capex + om_yr * pw
    k = 1
    last = 0.0
    while k * life < Y:
        npc += capex * repl / (1 + r) ** (k * life)
        last = k * life
        k += 1
    rem = max(1.0 - (Y - last) / life, 0.0)
    npc -= capex * (repl if last > 0 else 1.0) * rem / (1 + r) ** Y
    return npc


class Site:
    def __init__(self, name, load, ghi, t2m, wind, avail_by_year, blackout_avail, costs=None):
        self.name = name
        self.load = load
        self.pv_unit = m.pv_power(ghi, t2m, 1.0) * PV_DEG_MID
        self.wt_unit = m.wt_power(wind, 1.0)
        self.avail = avail_by_year            # dict year -> array(8760): share of demand the grid can deliver
        self.blackout = blackout_avail        # array(8760) with twelve 24 h blackouts (used for f4)
        self.import_cap = 1.2 * load.max()
        self.export_cap = 0.8 * self.import_cap
        self.re_cap = round(float(load.max()) * data.sanction_factor(name), 6)   # net-metering cap on PV + wind (kW); rounded so 1,950.000 kW is not 1,949.9999999
        self.credit = EXPORT_CREDIT[name]
        self.c = {k: v[0] for k, v in COST.items()} if costs is None else costs
        p = m.PARAMS
        self.bp = (p["bat_eta_rt"], p["bat_c_rate"], p["soc_min"], p["soc_max"], p["soc_reserve"])
        self.windows = []                     # 24 h windows starting 18:00 on the 15th of each month
        for mo in range(12):
            start = int((np.cumsum([0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30])[mo] + 14) * 24 + 18)
            self.windows.append((start, start + 24))


def build_site(name, case="baseline", wind="era5", years=(2023, 2024, 2025), growth=1.0, costs=None):
    """Assemble a Site from the CSVs. case: baseline | ssp245_2050 | ssp585_2050 | gcm<X>_<pathway>_2050 | ensemble_<pathway>_2050 (rows in data/climate_model_B.csv)."""
    gb = case.startswith(("gcm", "ensemble"))                   # gcmB_*, ..., ensemble_*: other climate models (data/climate_model_B.csv)
    lcase = case.split("_", 1)[1] if gb else case              # other-model states reuse the load of the same pathway
    w = data.weather(name, "baseline" if gb else case).copy()
    if gb:
        g = data.climate_b(name, case)
        w["ghi_wm2"] = w.ghi_wm2 * g.ghi_ratio
        w["t2m_c"] = w.t2m_c + g.dT_c
        w["ws100_era5_ms"] = w.ws100_era5_ms * g.wind_ratio
        w["ws50_nasa_ms"] = w.ws50_nasa_ms * g.wind_ratio
    load = data.load_pu(name, lcase) * 1000.0 * growth       # per unit x 1 MW average x growth factor
    pg = data.shedding()
    ov = data.feeder_overlay(name, years)
    av = {}
    for y in years:
        d = pg[pg.datetime.dt.year == y]
        d = d[~((d.datetime.dt.month == 2) & (d.datetime.dt.day == 29))]
        a = 1 - d.shed_frac.fillna(0).values
        av[y] = np.resize(a, 8760) * (1 - ov[y])              # national shedding replay x feeder outages
    site = Site(name, load, w.ghi_wm2.values, w.t2m_c.values, w.ws100_era5_ms.values if wind == "era5" else w.ws50_nasa_ms.values,
                av, None, costs=costs)
    b = av[years[-1]].copy()
    for s0, s1 in site.windows:
        b[s0:s1] = 0.0
    site.blackout = b
    return site


def decode(cfg, xi):
    d = dict(pv=0.0, wt=0.0, bat=0.0, bio=0.0, dg=0.0)
    for k, v in zip(CONFIG[cfg], xi):
        d[k] = float(v) * STEPS[k]
    return d


def run_year(site, d, avail):
    c = site.c
    p_pv = site.pv_unit * d["pv"]
    p_wt = site.wt_unit * d["wt"]
    bio_mc = c["bio_fuel"] * BIO_T_PER_MWH / 1000.0   # BDT/kWh of straw cost
    order = 0 if bio_mc < c["tariff"] else 1          # biomass before grid only when cheaper
    out = dispatch_fast(site.load, p_pv, p_wt, avail, d["bat"], d["bio"], d["dg"], site.import_cap, site.export_cap, order, *site.bp)
    return p_pv, p_wt, out


def re_excess(site, cfg, xi):
    """Net-metering cap: PV + wind capacity may not exceed the sanctioned load. Returns kW over the cap (<= 0 is feasible)."""
    d = decode(cfg, xi)
    return d["pv"] + d["wt"] - site.re_cap


def evaluate(site, cfg, xi, detail=False):
    c = site.c
    d = decode(cfg, xi)
    r = c["r_real"]
    rh = []; eens = []; imp = []; exp_ = []; dgk = []; bio = []; cur = []; pk = []; dis = []; re_ = []
    for yr, av in site.avail.items():
        p_pv, p_wt, (ch, ds, bi, dg, im, ex, cu, U, gch) = run_year(site, d, av)
        rh.append((dg > 0).sum()); eens.append(U.sum()); imp.append(im.sum()); exp_.append(ex.sum()); dgk.append(dg.sum())
        bio.append(bi.sum()); cur.append(cu.sum()); pk.append(im.max()); dis.append(ds.sum())
        served = site.load.sum() - U.sum()
        re_.append((p_pv.sum() + p_wt.sum() - cu.sum() - ex.sum()) / served)
    mean = lambda a: float(np.mean(a))
    _, _, (ch, ds, bi, dg, im, ex, cu, U, gch) = run_year(site, d, site.blackout)
    f4 = max(U[a:b].sum() for a, b in site.windows)
    pw = pv_factor(r, Y)
    parts = {}
    parts["pv"] = comp_cost(d["pv"] * c["pv_capex"], d["pv"] * c["pv_om"], LIFE["pv"], r)
    parts["wt"] = comp_cost(d["wt"] * c["wt_capex"], d["wt"] * c["wt_om"], LIFE["wt"], r)
    cyc = mean(dis) / (0.9 * d["bat"]) if d["bat"] > 0 else 0.0
    life_b = min(c["bat_life_cal"], c["bat_cycles"] / cyc) if cyc > 0 else c["bat_life_cal"]
    life_b = max(life_b, 3.0)
    parts["bat"] = comp_cost(d["bat"] * c["bat_capex"], d["bat"] * c["bat_om"], life_b, r, repl=c["bat_repl_ratio"]) if d["bat"] > 0 else 0.0
    parts["bio"] = comp_cost(d["bio"] * c["bio_capex"], d["bio"] * c["bio_om"], LIFE["bio"], r)
    parts["dg"] = comp_cost(d["dg"] * c["dg_capex"], d["dg"] * c["dg_capex"] * c["dg_om_frac"], LIFE["dg"], r)
    fuel_t = mean(bio) / 1000.0 * BIO_T_PER_MWH
    diesel_l = mean(dgk) * m.PARAMS["dg_b"] + m.PARAMS["dg_a"] * d["dg"] * mean(rh)
    ann_energy = mean(imp) * c["tariff"] + np.mean(pk) * c["demand_chg"] * 12 - mean(exp_) * site.credit
    ann_fuel = fuel_t * c["bio_fuel"] + diesel_l * c["diesel"]
    parts["energy"] = ann_energy * pw
    parts["fuel"] = ann_fuel * pw
    npc = sum(parts.values())
    co2 = (mean(imp) / 1000.0 * EF_GRID) + diesel_l * EF_DIESEL / 1000.0   # t/yr
    f = np.array([npc / 1e6, co2, mean(eens), f4])
    if not detail:
        return f
    served = site.load.sum() - mean(eens)
    crf = r * (1 + r) ** Y / ((1 + r) ** Y - 1)
    return f, dict(d=d, parts={k: v / 1e6 for k, v in parts.items()}, eens=mean(eens), lpsp=mean(eens) / site.load.sum(),
                   grid_kwh=mean(imp), export_kwh=mean(exp_), curtail_kwh=mean(cur), diesel_l=diesel_l, bio_t=fuel_t,
                   re_frac=mean(re_), bat_life=life_b, f4=f4, crf=crf, lcoe=crf * npc / served)
