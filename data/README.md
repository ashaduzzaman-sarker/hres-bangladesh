# data/ — every input is one editable CSV

Overwrite a file (keep the column names) and rerun `python run.py check` or the pipeline. Nothing else needs editing.

| File | What it holds | Rows / key columns | Provenance now |
|---|---|---|---|
| `parameters.csv` | All prices and ranges: `low, central, high`, `unit`, `provenance`, `source`, `sampled` (yes = varied in Monte Carlo and Sobol, `sampled_order` 1-16). The model reads the rows it uses (see "Parameter map" below); the other rows are documentation | 85 | mixed, see `provenance` column |
| `sanctioned_load.csv` | Host transformer, peak and `netmeter_cap_kw` per site. The row whose `site` equals Dhaka or CoxsBazar is used; `*_alt` rows are sensitivity cases | 4 | author's file; verify with the utility bill |
| `feeder_outages.csv` | Feeder interruption register (`Site, Start, End`) overlaid on national load shedding, 2023-2025 | 120 | `FEEDER_REGISTER` |
| `feeder_outages_summary.csv` | Yearly counts, mean and maximum durations (274-448 h/yr). Used only by the feeder-burden test (`python run.py newdata`), because it disagrees with the register (6-20 h/yr) | 6 | author's file, "illustrative aggregate" |
| `climate_model_B.csv` | Change factors (`dT_c, ghi_ratio, wind_ratio`), 2041-2060 vs 2015-2024: models A-J and their ensemble mean, both SSPs, both sites. B-E and F-J, and the ensemble, are run as scenarios (A = MPI-ESM1-2-LR is the primary model already in the weather files) | 44 | `NEX-GDDP-CMIP6` |
| `climate_factors_seasonal.csv` | Seasonal change factors (not used by the model; documentation) | 32 | author's file |
| `events.csv`, `event_frequencies.csv` | Evidence-based event library used for the Climate Resilience Index (replay segments, storm hours, PV/wind factors, start months) and its frequencies | 7, 9 | IBTrACS evidence for Cox's Bazar cyclones, otherwise assumed |
| `events_catalogue.csv`, `event_frequencies_catalogue.csv` | The author's event catalogue (12 events with start hour, duration, severity, grid availability; yearly probability per event type). Read through an adapter with `HRES_EVENTS=catalogue` (rules in docs/METHODS.md); used by `python run.py newdata` | 12, 10 | synthetic |
| `candidate_designs.csv` | Twelve fixed designs per site for the Monte Carlo; `role` marks the cheapest and the cheapest design with CRI >= 0.95 (used in the Sobol analysis) | 24 | choice |
| `candidate_designs_dense.csv` | 83 designs (author's dense surface) scored under both event sets by `python run.py newdata` | 83 | choice |
| `scenarios.csv` | Climate state x demand growth cases that are re-optimised (28 per site) | 28 | choice |
| `tariff_detail.csv`, `financing_scenarios.csv`, `emission_factors_detail.csv`, `resource_summary.csv` | Supporting tables (BERC schedule, IDCOL/commercial finance terms, grid emission-factor sources, resource summary). Documentation; the model uses the values in `parameters.csv` | 18, 8, 17, 18 | author's files |
| `weather_tmy_<site>.csv.gz` | Typical-year hourly GHI, temperature, 100 m wind (ERA5) and 50 m wind (NASA) for baseline, SSP2-4.5 2050, SSP5-8.5 2050 | 8,760 x 3 | derived from NASA POWER, ERA5 and CMIP6 change factors (identical to the 2026-11-29 files) |
| `load_pu_<site>.csv.gz` | Hourly per-unit load (mean 1, peak 1.65289) per climate state; scaled to a 1 MW average | 8,760 x 3 | calibrated synthetic |
| `grid_shedding_2023_2025.csv.gz` | National hourly load-shedding fraction (PGCB) | 26,304 | PGCB data |
| `unused_illustrative/` | Author's result-style tables (key designs, CRI components, Monte Carlo and Pareto summaries, Sobol, S0-S6 scenario list). **Not inputs and not used**: their NPC values (e.g. PV-only 98 m BDT) are not reproducible with the model. See docs/METHODS.md | 6 files | illustrative |

**Parameter map.** The model keys `bio_fuel` and `tariff` read the rows `bio_fuel_straw` and `tariff_mt2`. Rows that the model does not use (land lease, insurance, labour O&M, nominal discount, inflation, salvage fraction, VoLL, IDCOL terms, PV tilt/azimuth, soiling, inverter and transformer losses, bio availability, diesel minimum load, cyclone damage and others) are kept as documented inputs; `voll` is used as the reference when reading the break-even analysis.

Provenance words identify evidence status; not all files use the same provenance vocabulary. General categories include `EVIDENCE`, `LOCAL_LISTING`, `LITERATURE`, `ASSUMED`, `ASSUMPTION` and `SYNTHETIC`, plus dataset-specific labels such as `MODELED_BASELINE`, `MODELED_SENSITIVITY`, `FEEDER_REGISTER` and `NEX-GDDP-CMIP6`. Keep provenance and source fields up to date when replacing data.

## Sanctioned load and the net-metering cap
`sanction_factor(site) = netmeter_cap_kw / (peak of load_pu x 1,000 kW)`, so the cap scales with demand growth in the scenarios. The file lists a peak of 2,000 kW; the load series peaks at 1,652.89 kW (mean 1,000 kW), so the 2,000 kW is not used and the cap in the file (1,950 kW) is. The old schema (`factor_on_peak`, `MODELED_BASELINE`) is still read.

## Cache and reruns
The optimisation and scenario `_work` directories are resumable. Their CSV outputs have matching `.sha256` files. When any file in `data/` changes, the fingerprint changes and only stale work is regenerated. Run `python run.py all --quick` for a short smoke test, then `python run.py all` for the full run.

## Replacing a placeholder with real data
1. **Sanctioned load:** put the utility-approved net-metering limit in `netmeter_cap_kw` on the row named Dhaka or CoxsBazar.
2. **Feeder logs:** one row per interruption with `Site, Start, End` (ISO or pandas-readable date/time), and retain provenance/calibration fields.
3. **Additional climate models:** verify model-specific grid cells and base periods. Any `gcm<X>_*` case works: add the rows to `climate_model_B.csv` and a matching case to `scenarios.csv`. Name the real model/ensemble in `note` (B–E are anonymous labels and cannot be cited as such).
4. **Prices:** edit `low, central, high` in `parameters.csv`. Straw price is BDT per tonne delivered; diesel-set price is BDT per kW installed.
5. Run `python run.py all` and compare with the shipped `results/`.

## Upstream data and licences
The weather and load files are derived products. NASA POWER is open; ERA5 is under the Copernicus licence (attribution required); the CMIP6 MPI-ESM1-2-LR output is CC BY 4.0; PGCB and BPDB data are public reports [CHECK their redistribution terms before publishing the repository]. The full raw dataset and its builders (about 120 files) are not part of this repository [add the DOI once deposited].

## Source register (as supplied by the author; dataset of 2026-12-01)
- **Climate (`climate_model_B.csv`):** NASA NEX-GDDP-CMIP6 (`tas`, `rsds`, `sfcWind`), 2041-2060 vs 2015-2024, r1i1p1f1. A = MPI-ESM1-2-LR, B = ACCESS-CM2, C = MRI-ESM2-0, D = GFDL-ESM4, E = EC-Earth3, F = CanESM5, G = MIROC6, H = IPSL-CM6A-LR, I = NorESM2-MM, J = UKESM1-0-LL; ensemble = arithmetic mean of A-J. Grid cells 23.75N 90.50E (Dhaka), 21.50N 92.00E (Cox's Bazar).
- **Sanctioned load:** 11 kV, 2,500 kVA transformer; net-metering cap 1,950 kW (file value; the 2025 guideline gives 0.8 x kVA = 2,000 kW for MT/HT consumers; verify). Serving utility and bill/letter reference: **to be confirmed**.
- **Feeder register:** 11 kV feeders (Feeder 11-07 Dhaka; Coxs 11kV F-02 Cox's Bazar). Register reference: **to be added**. The summary file is inconsistent with the register (see above).
- **Prices:** BERC June 2026 tariffs, IDCOL 2025-26 terms, Dhaka/Cox's Bazar market listings (PV full system Tk 58-74k/kW, straw Tk 8-30/kg, diesel Tk 135/L); biomass plant and labour are assumptions. Carried through low-central-high ranges until quotations are obtained.
