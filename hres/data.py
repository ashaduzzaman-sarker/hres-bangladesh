"""Input loaders. Every input is a CSV in data/ (override the folder with the HRES_DATA environment variable).
To use your own data, overwrite the CSV (same columns) and rerun; see data/README.md."""
import os
import hashlib
import glob
from functools import lru_cache
import numpy as np
import pandas as pd

DATA = os.environ.get("HRES_DATA", os.path.join(os.path.dirname(__file__), "..", "data"))
SITES = ("Dhaka", "CoxsBazar")


def fingerprint():
    """SHA-256 of all data files; used to invalidate resumable pipeline work."""
    h = hashlib.sha256()
    for path in sorted(glob.glob(os.path.join(DATA, "*"))):
        if os.path.isfile(path):
            h.update(os.path.basename(path).encode("utf-8"))
            h.update(b"\0")
            with open(path, "rb") as f:
                h.update(f.read())
    return h.hexdigest()


def _p(name):
    return os.path.join(DATA, name)


@lru_cache(None)
def parameters():
    """parameters.csv indexed by name: columns low, central, high, unit, provenance, source."""
    return pd.read_csv(_p("parameters.csv")).set_index("name")


def sanction_factor(site):
    """Net-metering cap as a multiple of the modelled peak load (cap kW / peak of load_pu x 1 MW), so the cap scales with demand growth.
    New schema: column netmeter_cap_kw of the row whose site equals `site` (rows such as Dhaka_alt are sensitivity cases and are ignored).
    Old schema (factor_on_peak + provenance) is still read."""
    s = pd.read_csv(_p("sanctioned_load.csv"))
    if "netmeter_cap_kw" in s.columns:
        r = s[s.site == site]
        if len(r) != 1:
            raise ValueError(f"Expected exactly one sanctioned-load row for {site}, found {len(r)}")
        peak = float(load_pu(site, "baseline").max()) * 1000.0
        return float(r.netmeter_cap_kw.iloc[0]) / peak
    r = s[(s.site == site) & (s.provenance == "MODELED_BASELINE")]
    if len(r) == 0:
        r = s[s.site == site]
    if len(r) != 1:
        raise ValueError(f"Expected exactly one baseline sanctioned-load row for {site}, found {len(r)}")
    return float(r.factor_on_peak.iloc[0])


# Event catalogue: HRES_EVENTS=evidence (default) reads events.csv + event_frequencies.csv (evidence-based, replay segments);
# HRES_EVENTS=catalogue reads events_catalogue.csv + event_frequencies_catalogue.csv (author's synthetic catalogue) through the adapter below.
EVENT_MODE = os.environ.get("HRES_EVENTS", "evidence")
_STORM = {"cyclone": (24, 0.2, 0.0), "combined": (24, 0.2, 0.0), "flood": (48, 0.4, 1.0), "grid_fault": (0, 1.0, 1.0), "heatwave": (0, 1.0, 1.0)}  # max storm hours, PV factor, wind factor
_CUM = np.cumsum([0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30])


def frequencies(site):
    if EVENT_MODE == "catalogue":
        e, f = pd.read_csv(_p("events_catalogue.csv")), pd.read_csv(_p("event_frequencies_catalogue.csv"))
        e = e[e.site == site]
        n = e.groupby("event_type").size()
        fr = f[f.site == site].set_index("event_type").prob_per_year
        return {f"C{int(r.event_id)}": float(fr[r.event_type] / n[r.event_type]) for _, r in e.iterrows()}   # type frequency shared by the events of that type
    f = pd.read_csv(_p("event_frequencies.csv"))
    f = f[f.site == site]
    return dict(zip(f.event, f.per_year))


def climate_b(site, case):
    g = pd.read_csv(_p("climate_model_B.csv"))
    return g[(g.site == site) & (g.case == case)].iloc[0]


def feeder_overlay(site, years):
    """dict year -> array(8760): fraction of each hour in which the feeder is out (from feeder_outages.csv)."""
    L = pd.read_csv(_p("feeder_outages.csv"), parse_dates=["Start", "End"])
    L = L[L.Site == site]
    out = {}
    for y in years:
        a = np.zeros(8760)
        t0 = pd.Timestamp(y, 1, 1)
        for _, r in L[L.Start.dt.year == y].iterrows():
            s = (r.Start - t0).total_seconds() / 3600.0
            e = (r.End - t0).total_seconds() / 3600.0
            if s >= 8760:
                continue
            for h in range(int(s), min(int(np.ceil(e)), 8760)):
                a[h] += max(0.0, min(e, h + 1) - max(s, h))
        out[y] = np.minimum(a, 1.0)
    return out


@lru_cache(None)
def events():
    """Events as a dict: name -> dict(segs, storm, pv_f, wt_f, months, core, sites, label, source, conf), in file order."""
    out = {}
    if EVENT_MODE == "catalogue":
        for _, r in pd.read_csv(_p("events_catalogue.csv")).iterrows():
            st, pvf, wtf = _STORM[r.event_type]
            mo = int(np.searchsorted(_CUM, r.start_hour // 24, side="right"))
            out[f"C{int(r.event_id)}"] = dict(label=r.description, segs=[(int(r.duration_h), float(r.grid_available))], storm=min(int(r.duration_h), st),
                                              pv_f=pvf, wt_f=wtf, months=(mo,), core=True, sites=(r.site,), src="events_catalogue.csv", conf="catalogue")
        return out
    d = pd.read_csv(_p("events.csv"))
    for _, r in d.iterrows():
        segs = [(float(a), float(b)) for a, b in (x.split(":") for x in str(r.segments_hours_availability).split(";"))]
        out[r.event] = dict(label=r.label, segs=[(int(h), a) for h, a in segs], storm=int(r.storm_hours), pv_f=float(r.pv_factor_in_storm),
                            wt_f=float(r.wind_factor_in_storm), months=tuple(int(m) for m in str(r.start_months).split(";")),
                            core=bool(r.in_index), sites=tuple(str(r.sites).split(";")), src=r.source, conf=r.confidence)
    return out


def site_events(site):
    return [k for k, e in events().items() if site in e["sites"]]


def candidate_designs(site):
    d = pd.read_csv(_p("candidate_designs.csv"))
    return d[d.site == site].reset_index(drop=True)


def scenarios():
    d = pd.read_csv(_p("scenarios.csv"))
    return [(r.case, float(r.growth)) for _, r in d.iterrows()]


def weather(site, case):
    w = pd.read_csv(_p(f"weather_tmy_{site}.csv.gz"))
    return w[w.case == case].sort_values("hour_of_year")


def load_pu(site, case):
    l = pd.read_csv(_p(f"load_pu_{site}.csv.gz"))
    return l[l.case == case].sort_values("hour_of_year").load_pu.values


@lru_cache(None)
def shedding():
    return pd.read_csv(_p("grid_shedding_2023_2025.csv.gz"), parse_dates=["datetime"])
