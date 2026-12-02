# Methods in one page

**Units.** Costs in constant 2024 BDT (1 USD = 122 BDT); NPC in million BDT; real discount rate 5.5 % (3–10 % sampled); 25-year life; reference system with 1 MW average load (baseline peak 1,652.89 kW).

**Data version.** Dataset of 2026-12-01 (see `CHANGELOG.md`). `climate_model_B.csv` holds factors for models A-J and their ensemble mean; any `gcm<X>_<pathway>_2050` or `ensemble_<pathway>_2050` case listed in `scenarios.csv` is built automatically (shipped: B-J and ensemble; A = MPI-ESM1-2-LR is the primary model in the weather files, and its row in the file (+1.35 °C Dhaka SSP2-4.5) disagrees with the primary change factors (+0.5 °C), so row A is not used).

## Model (`core.py`, `cost.py`)
Hourly simulation of one typical year (8,760 h) per site, climate state, growth factor and replayed shedding year (2023–2025). Load scaled from per-unit profile × 1 MW × growth.
- PV: T_c = T + (25/800)·G; P = N·G/1000·[1 + γ(T_c − 25)]·η, γ = −0.004/°C, η = 0.86; mean degradation 0.5 %/yr over life.
- Wind: cut-in 3, rated 11, cut-out 25 m/s, cubic ramp, 100 m wind (ERA5; NASA 50 m available).
- Biomass: 25 % efficiency, 14 GJ/t straw (1.03 t/MWh). Diesel: 0.08145 L/h per rated kW + 0.246 L/kWh. Battery: round-trip 0.90, 0.5 C, SOC 10–100 %, grid-fed reserve 30 %, life min(12 y, 3,000 cycles).
- Dispatch order: renewables → battery charge / export (≤ 0.8 × import cap) / curtail; deficit → battery → biomass (before the grid only when its fuel cost per kWh is below the tariff) → grid → diesel → unserved.
- Grid availability = replayed national shedding share × feeder outage overlay; import cap 1.2 × peak.
- Net-metering cap: PV + wind ≤ `netmeter_cap_kw` (1,950 kW at growth 1; scaled with demand growth), a constraint in NSGA-II.
- NPC = purchase + O&M + replacements − salvage for each component + energy (tariff + demand charge − export credit) + fuel, over 25 years. CO₂ = 0.62 t/MWh × imports + 2.68 kg/L × diesel; biomass is biogenic.
- Size grid (kW or kWh per step): PV 0–5,000 (50), wind 0–2,000 (100), battery 0–20,000 (100), biomass 0–1,500 (100), diesel 0–2,000 (100).

## Climate Resilience Index (`resilience.py`)
Events in `data/events.csv` are replayed as windows of reduced grid availability and (for storms) reduced PV and wind, from 48–144 start times (days 5, 15, 25 of the event months, four start hours). Battery starts at its reserve, biomass store 168 h, diesel tank 24 h of rated output, no fuel arrives, demand is not cut. Per start: robustness 1 − U/L; critical service = share of hours with ≥ `crit` of demand served; autonomy = time to first unserved hour / window. Event score = equal-weight mean; **CRI = mean over events with `in_index = True`** (Sidr-type is a stress test, reported separately).

## Optimisation (`optimize.py`)
NSGA-II, integer variables, objectives [NPC, CO₂, mean EENS over 2023–2025 shedding, 1 − CRI], population 100, 200 generations, SBX (η 15) + polynomial mutation (η 20), 3 seeds, S1–S6 × 2 sites; per-seed fronts are merged with an exact grid of S6 designs without battery (PV 0-cap, biomass 0-1,500, diesel 0-2,000 kW) and filtered for non-dominance. The grid is added because NSGA-II samples this region sparsely and can miss the cheapest design with CRI ≥ 0.95. Scenario runs add the same grid near the PV cap.

## Uncertainty (`uncertainty.py`)
16 inputs, triangular(low, central, high), scrambled Sobol sampling, 2,048 draws on twelve fixed designs; Sobol first (Saltelli) and total (Jansen) indices with 1,024 base samples on the cheapest and the hybrid design; scenarios (28 per site) re-optimised with NSGA-II (S5, S6; pop 100, 150 generations, bounds scaled with load) plus the exact grid.

## Decision analysis (`mcdm.py`, `decision.py`)
Alternatives = non-dominated designs of the merged fronts. Nine criteria: NPC, capex, CO₂, grid share, EENS, CRI, worst core-event score, Sidr stress score, expected annual unserved energy in events (event frequency × energy unserved). CRITIC weights on min–max data; TOPSIS with vector normalisation. Stability: ±20 % weights (one at a time and random), Dirichlet weights, equal and entropy weights, min–max TOPSIS, WSM, VIKOR, leave-one-out, removing 20 % of alternatives, six index-weight variants, and Monte Carlo rank probabilities; Kendall τ throughout.

## Assumptions and limitations
The dispatch rule is checked against a perfect-foresight LP and the optimiser against NSGA-III (`python run.py extend`); the 2050 cost multipliers in `hres/extend.py` are assumptions. Fixed dispatch order (understates smart storage control); one typical year per state; one typical year per state, with the multi-model spread from four CMIP6 models (change factors only, no bias-correction of variability); synthetic calibrated site load; event shapes and many frequencies assumed or limited by evidence; the index weights are a choice (autonomy weight dominates its variance); triangular ranges are judgements, so output percentiles are not probabilities; Dhaka wind from ERA5 differs from NASA by about 2×; biomass plant and straw prices require stronger local evidence.


## Author-supplied files outside the main chain (`python run.py newdata`)
- **Event catalogue** (`events_catalogue.csv`, `event_frequencies_catalogue.csv`, `HRES_EVENTS=catalogue`). Adapter rules: one replay segment (duration, grid availability); storm hours = min(duration, 24) for cyclone and combined, min(duration, 48) for flood, none otherwise; PV/wind factors 0.2/0.0 (cyclone, combined), 0.4/1.0 (flood), 1/1 otherwise (the file has no physical factors); start month from `start_hour`; `severity` and `grid_loss_prob` are not used; the type frequency is shared equally by the events of that type. The evidence-based set stays primary because the catalogue has no storm factors or provenance and marks its events synthetic.
- **Feeder summary** (`feeder_outages_summary.csv`): replaces the register by random outages with the stated yearly counts and mean durations (seed 2025). It is 20-50 times heavier than the register and is used only as a stress test.
- **Not used:** `unused_illustrative/` (result-style tables that the model cannot reproduce), the S0-S6 scenario list (its names clash with the configurations S0-S7), parameter rows that the model has no mechanism for (insurance, labour O&M, land lease, nominal rate, inflation, salvage fraction, tilt, soiling, losses).
