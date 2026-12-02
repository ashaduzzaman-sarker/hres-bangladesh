# Changelog

## v3 (2026-12-01) - author's updated dataset
Data
- parameters.csv: new central prices (PV 58,000 BDT/kW, biomass plant 200,000, straw 12,000 delivered, diesel set 18,000, biomass O&M 20,000), grid emission factor 0.62 t/MWh, 85 rows (the model reads 18; names `bio_fuel_straw`, `tariff_mt2`).
- sanctioned_load.csv: new schema; net-metering cap 1,950 kW (was 2,000).
- climate_model_B.csv: models A-J and ensemble mean (44 rows); 12 new scenario cases per site (F-J, ensemble x two pathways).
- Added: events_catalogue.csv, event_frequencies_catalogue.csv, candidate_designs_dense.csv, feeder_outages_summary.csv, tariff/financing/emission-factor/resource tables.
- Unchanged: weather, load, shedding series (identical to v2), feeder register, evidence-based events.
Code
- Loaders read the new schemas; `sanction_factor` from `netmeter_cap_kw`; cap rounded (1,950.000 kW) so the 1,950 kW PV step is feasible.
- Exact S6 grid (no battery) added to the merged fronts, scenario runs, cap/battery sensitivity and price scenarios.
- New step `run.py newdata` and module `hres/newdata.py`; `HRES_EVENTS` switch; 17 tests.
Results: all regenerated. See README for the numbers.
