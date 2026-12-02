"""Event-based Climate Resilience Index (CRI).

An event is a window of hours in which grid availability, PV and wind output and fuel access change (data/events.csv). The design is simulated
through the window from many start times, with the battery at its grid-fed reserve and the fuel stores full (no fuel arrives).
Per start: robustness Rb = 1 - unserved/demand; critical service Cs = share of hours with >= CRIT of demand served; autonomy Au = time to the
first unserved hour / window. Event score = weighted mean (equal weights by default); CRI = mean over the events flagged in_index.
"""
import numpy as np
from numba import njit
from . import core as m
from . import data
from . import cost as hc

CUM = np.cumsum([0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30])
CRIT = float(data.parameters().central["crit"])   # share of demand that is critical
BIO_STOCK_H = 168.0    # biomass store, hours of rated output (7 days)
DG_STOCK_H = 24.0      # diesel tank, hours of rated output


@njit(cache=True)
def dispatch_win(load, p_pv, p_wt, avail, bat, n_bio, n_dg, bio_cap, dg_cap, import_cap, export_cap, order,
                 eta_rt, c_rate, soc_min, soc_max, soc_res, e0frac):
    """Same rules as core.dispatch_fast, but the battery starts at e0frac*capacity and biomass/diesel energy is limited to bio_cap/dg_cap (kWh)."""
    n = load.shape[0]
    U = np.zeros(n); imp = np.zeros(n); bio = np.zeros(n); dg = np.zeros(n); dis = np.zeros(n)
    ch = np.zeros(n); exp_ = np.zeros(n); cur = np.zeros(n); gch = np.zeros(n)
    eta = np.sqrt(eta_rt)
    pmax = bat * c_rate
    emin = bat * soc_min; emax = bat * soc_max; eres = bat * soc_res
    E = e0frac * bat if bat > 0 else 0.0
    bused = 0.0; dused = 0.0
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
                    src = k
                else:
                    src = 1 if k == 0 else (0 if k == 1 else 2)
                if src == 0:
                    g = max(min(d, n_bio, bio_cap - bused), 0.0); bio[t] = g; bused += g
                elif src == 1:
                    lim = import_cap if avail[t] >= 1.0 else avail[t] * load[t]
                    g = min(d, lim); imp[t] = g
                else:
                    g = max(min(d, n_dg, dg_cap - dused), 0.0); dg[t] = g; dused += g
                d -= g
            U[t] = max(d, 0.0)
        if bat > 0 and E < eres and avail[t] >= 1.0 and dis[t] == 0.0:
            room = max(import_cap - imp[t], 0.0)
            g2 = max(min((eres - E) / eta, pmax - ch[t], room), 0.0)
            E += g2 * eta
            gch[t] = g2
            imp[t] += g2
    return ch, dis, bio, dg, imp, exp_, cur, U, gch


@njit(cache=True)
def score_event(load_w, pvu_w, wtu_w, av_w, pv_kw, wt_kw, bat, n_bio, n_dg, bio_cap, dg_cap, import_cap, export_cap, order,
                eta_rt, c_rate, soc_min, soc_max, soc_res, crit):
    ns, T = load_w.shape
    out = np.zeros((ns, 4))   # robustness, critical service, autonomy, unserved kWh
    for i in range(ns):
        ch, dis, bio, dg, imp, ex, cu, U, gch = dispatch_win(load_w[i], pvu_w[i] * pv_kw, wtu_w[i] * wt_kw, av_w[i], bat, n_bio, n_dg,
                                                         bio_cap, dg_cap, import_cap, export_cap, order, eta_rt, c_rate, soc_min,
                                                         soc_max, soc_res, soc_res)
        L = load_w[i].sum()
        out[i, 3] = U.sum()
        out[i, 0] = 1.0 - U.sum() / L
        okc = 0
        first = T
        for t in range(T):
            if (load_w[i, t] - U[t]) >= crit * load_w[i, t] - 1e-9:
                okc += 1
            if U[t] > 1e-9 and first == T:
                first = t
        out[i, 1] = okc / T
        out[i, 2] = first / T
    return out


class Resilience:
    """Pre-builds the event windows for one site (a cost.Site) and scores designs."""

    def __init__(self, site, bg_avail, scale=1.0, events=None, days=(5, 15, 25), hours=(0, 6, 12, 18), pv_damage=0.0):
        self.site = site
        ALL = data.events()
        self.ev = {}
        for nm in (events or data.site_events(site.name)):
            e = ALL[nm]
            T = int(round(sum(h for h, _ in e["segs"]) * scale))
            ev_av = np.concatenate([np.full(int(round(h * scale)), a) for h, a in e["segs"]])[:T]
            T = len(ev_av)
            storm = int(round(e["storm"] * scale))
            starts = [(int(CUM[mo - 1]) + d - 1) * 24 + h for mo in e["months"] for d in days for h in hours]
            starts = [s for s in starts if s + T <= 8760]
            L = np.stack([site.load[s:s + T] for s in starts])
            pvu = np.stack([site.pv_unit[s:s + T].copy() for s in starts])
            wtu = np.stack([site.wt_unit[s:s + T].copy() for s in starts])
            av = np.stack([np.minimum(bg_avail[s:s + T], ev_av) for s in starts])
            if storm > 0:
                pvu[:, :storm] *= e["pv_f"]
                wtu[:, :storm] *= e["wt_f"]
            if pv_damage > 0 and e["storm"] > 0:
                pvu *= (1 - pv_damage)
            self.ev[nm] = dict(L=np.ascontiguousarray(L), pvu=np.ascontiguousarray(pvu), wtu=np.ascontiguousarray(wtu),
                               av=np.ascontiguousarray(av), core=e["core"], T=T, n=len(starts))
        p = m.PARAMS
        self.bp = (p["bat_eta_rt"], p["bat_c_rate"], p["soc_min"], p["soc_max"], p["soc_reserve"])

    def score(self, d, bio_stock_h=BIO_STOCK_H, dg_stock_h=DG_STOCK_H, weights=(1 / 3, 1 / 3, 1 / 3), crit=CRIT, detail=False):
        s = self.site
        order = 0 if s.c["bio_fuel"] * hc.BIO_T_PER_MWH / 1000.0 < s.c["tariff"] else 1
        res = {}
        for nm, e in self.ev.items():
            o = score_event(e["L"], e["pvu"], e["wtu"], e["av"], d["pv"], d["wt"], d["bat"], d["bio"], d["dg"],
                            d["bio"] * bio_stock_h, d["dg"] * dg_stock_h, s.import_cap, s.export_cap, order, *self.bp, crit)
            r = o[:, 0] * weights[0] + o[:, 1] * weights[1] + o[:, 2] * weights[2]
            res[nm] = dict(R=float(r.mean()), Rb=float(o[:, 0].mean()), Cs=float(o[:, 1].mean()), Au=float(o[:, 2].mean()),
                           worst=float(np.sort(r)[: max(1, len(r) // 10)].mean()), U_mean=float(o[:, 3].mean()),
                           U_max=float(o[:, 3].max()), core=e["core"])
        core = [v["R"] for v in res.values() if v["core"]]
        cri = float(np.mean(core))
        return (cri, res) if detail else cri
