# HRES-Bangladesh

**Climate-resilient hybrid renewable energy system (HRES) planning for contrasting climatic regions of Bangladesh under future climate pathways**

Open code, data and results for a two-site study: **Dhaka** (urban) and **Cox's Bazar** (coastal). Grid-connected systems of solar PV, wind, biomass, battery and diesel are sized for a 1 MW average load with a four-objective NSGA-II search (cost, CO₂, unserved energy, an event-based **Climate Resilience Index**). Uncertainty is quantified with Monte Carlo, Sobol indices and 28 climate × demand-growth scenarios per site, and the non-dominated designs are ranked with CRITIC–TOPSIS plus stability tests.

> **Status: provisional research code.** Inputs are the author's dataset of 2026-12-01 (v3), treated as real. The site load is a calibrated synthetic profile, event frequencies are assumed, straw/plant/diesel-set prices are preliminary and each state uses one typical year. Results are suitable for method demonstration and sensitivity analysis, not for investment decisions, until validated with utility and field records. See [Limitations](#limitations-and-open-issues).

---

## Contents
1. [Key findings](#key-findings)
2. [Study design](#study-design)
3. [Data](#data)
4. [Methods in brief](#methods-in-brief)
5. [Results](#results)
6. [Robustness checks](#robustness-checks)
7. [Limitations and open issues](#limitations-and-open-issues)
8. [Quick start](#quick-start)
9. [Repository layout](#repository-layout)
10. [Typical edits](#typical-edits)
11. [Reproducibility and verification](#reproducibility-and-verification)
12. [Citation, licence, contact](#citation-licence-contact)

---

## Key findings

1. **Cost-optimal and resilience-optimal designs differ.** At both sites the cheapest design is PV at the net-metering cap (1,950 kW) with no storage or backup. Its Climate Resilience Index (CRI) is only **0.37 (Dhaka)** and **0.47 (Cox's Bazar)**.
2. **Resilience costs about 9–10 % more.** The cheapest design with CRI ≥ 0.95 adds 200 kW biomass and 1,200–1,400 kW diesel: **+9.3 % (Dhaka)** and **+10.4 % (Cox's Bazar)** NPC.
3. **Firm local capacity, not batteries or wind, delivers resilience.** Wind and batteries never enter the cheapest or the cheapest-resilient design, even with the net-metering cap doubled and battery prices cut by 60 %.
4. **The premium does not depend on the climate model.** Across 28 scenarios per site (ten CMIP6 models and their mean, SSP2-4.5 and SSP5-8.5, demand growth 1.0–3.10) it stays within +8.6 to +9.3 % (Dhaka) and +9.9 to +10.4 % (Cox's Bazar). Climate model choice moves it by less than 0.2 points.
5. **The price of firm capacity decides the trade-off.** Straw price explains 82–85 % of the variance of the extra cost of resilience (Sobol total index). Under higher straw, plant and diesel-set prices the premium rises to +12 to +25 %.
6. **Break-even value of lost load** (VoLL) is about 98 BDT/kWh (Dhaka) and 85 BDT/kWh (Cox's Bazar), six to seven times the tariff. Above it the resilient design is cost-optimal.
7. **Rule-based dispatch is near-optimal.** A perfect-foresight LP dispatch saves at most 0.24 % of operating cost on the key designs.
8. **The compromise ranking is stable, its top design is not.** CRITIC–TOPSIS gives PV 1,950 + biomass 900 + diesel 800 at both sites. Rankings keep Kendall τ ≈ 0.94 under ±20 % weight changes, but the top design depends on the weighting and MCDM method (see [Decision analysis](#decision-analysis-critic-topsis)).

---

## Study design

| Item | Setting |
|---|---|
| Sites | Dhaka (CMIP6 grid cell 23.75°N, 90.50°E), Cox's Bazar (21.50°N, 92.00°E) |
| Reference load | 1 MW average, baseline peak 1,652.89 kW, synthetic hourly profile calibrated to the sites |
| Configurations | S1 grid + PV; S2 + wind; S3 + battery; S4 + biomass; S5 + diesel variants; S6 full hybrid (S7, hydrogen, optional and not run) |
| Size grid | PV 0–5,000 kW (50), wind 0–2,000 kW (100), battery 0–20,000 kWh (100), biomass 0–1,500 kW (100), diesel 0–2,000 kW (100) |
| Grid supply | Replayed national shedding 2023–2025 with a feeder-outage overlay; import cap 1.2 × peak |
| Net metering | PV + wind ≤ 1,950 kW at growth 1 (scales with demand growth) |
| Economics | 25 years, 5.5 % real discount rate (3–10 % sampled), constant 2024 BDT, 122 BDT/USD |
| Climate | Monthly CMIP6 change factors for 2050 applied to observed hourly weather (one typical year per state) |
| Pathways | SSP2-4.5, SSP5-8.5; models MPI-ESM1-2-LR plus nine NEX-GDDP-CMIP6 models and their mean |
| Growth cases | 1.0, 1.74, 2.51, 3.10 (demand multiplier) |

Pipeline: `data/` → hourly simulation → NSGA-II fronts → Monte Carlo and Sobol → 28 re-optimised scenarios → CRITIC–TOPSIS → robustness checks → figures and tables.

---

## Data

Every input is an editable CSV in `data/` (full column documentation in [`data/README.md`](data/README.md)).

| File | Content |
|---|---|
| `weather_tmy_*.csv.gz` | Hourly typical-year weather per site (NASA POWER / ERA5, validated against ground records) |
| `load_pu_*.csv.gz` | Per-unit hourly load profile per site (synthetic, calibrated) |
| `grid_shedding_2023_2025.csv.gz` | National load-shedding series |
| `feeder_outages.csv` | Replayed feeder-interruption register (6–20 h/yr) |
| `parameters.csv` | Costs and technical values with low / central / high ranges (16 sampled inputs) |
| `sanctioned_load.csv` | Net-metering cap per site |
| `climate_model_B.csv`, `climate_factors_seasonal.csv` | Change factors for models A–J and the ensemble mean |
| `scenarios.csv` | 28 growth × climate cases |
| `events.csv`, `event_frequencies.csv` | Evidence-based extreme-event library and frequencies (primary) |
| `events_catalogue.csv`, `event_frequencies_catalogue.csv` | Author's synthetic event catalogue (sensitivity) |
| `candidate_designs.csv`, `candidate_designs_dense.csv` | Fixed designs for Monte Carlo and dense scoring |
| `feeder_outages_summary.csv` | Heavier outage summary (stress test) |
| `tariff_detail.csv`, `financing_scenarios.csv`, `emission_factors_detail.csv`, `resource_summary.csv` | Supporting documentation tables |
| `unused_illustrative/` | Files not used by the model (see below) |

**Dataset-integrity decisions.** Result-style tables in the supplied dataset were not used because the model cannot reproduce them. Its S0–S6 scenario list was not used (names clash with the configurations S1–S7). Parameter rows the model has no mechanism for (insurance, labour O&M, land lease, nominal rate, inflation, salvage fraction, tilt, soiling, losses) are kept as documentation only.

**Row A of `climate_model_B.csv` is not used.** It gives +1.35 °C for MPI-ESM1-2-LR at Dhaka (SSP2-4.5, 2041–2060), but the raw MPI-ESM1-2-LR output gives +0.48 °C (Dhaka) and +0.51 °C (Cox's Bazar) against 2015–2024, consistent with the weather files' own factors (~0.5 °C).

---

## Methods in brief

Equations, assumptions and the event library are in [`docs/METHODS.md`](docs/METHODS.md).

- **Simulation.** Hourly (8,760 h) energy balance compiled with numba. Dispatch order: renewables → battery charge / export / curtail; deficit → battery → biomass (only if its fuel cost per kWh is below the tariff) → grid → diesel → unserved.
- **PV.** T_c = T + (25/800)·G; γ = −0.004/°C; η = 0.86; 0.5 %/yr degradation. **Wind.** 3 / 11 / 25 m/s curve at 100 m. **Biomass.** 25 % efficiency, 14 GJ/t. **Battery.** Round-trip 0.90, 0.5 C, SOC 10–100 %.
- **Costs and emissions.** NPC = capital + O&M + replacements − salvage + energy (tariff, demand charge, export credit) + fuel. CO₂ = 0.62 t/MWh × imports + 2.68 kg/L × diesel; biomass is treated as biogenic.
- **Climate Resilience Index.** For each core event (cyclone, flood, supply shortfall, feeder fault) the model replays reduced grid availability and, for storms, reduced PV and wind, from 48–144 start times. It scores robustness, critical-service continuity and autonomy; The CRI averages these scores over the core events. The Sidr-type 11-day outage is a stress test and is not in the index.
- **Optimisation.** NSGA-II (pymoo), four objectives, population 100, 200 generations, 3 seeds, S1–S6. The merged front is augmented with an exact grid of 13,440 S6 designs without battery, because NSGA-II alone sometimes missed the exact cheapest CRI ≥ 0.95 design (by up to 5 points of premium in single runs).
- **Uncertainty.** 16 triangular inputs, scrambled Sobol sampling, 2,048 draws on 12 fixed designs; Sobol first and total indices (Saltelli and Jansen, 1,024 base samples).
- **Decision analysis.** CRITIC weights, TOPSIS ranking on 9 criteria, with ±20 % weights, Dirichlet weights, equal and entropy weights, min-max TOPSIS, WSM, VIKOR, leave-one-out, alternative CRI weights and Monte Carlo rank probabilities.

---

## Results

All costs are NPC in million BDT (constant 2024 prices). Source tables are in `results/`.

### Key designs

![Cost versus resilience](results/figures/fig1_cost_vs_cri.png)

*Figure 1. Non-dominated designs (S1–S6 merged), NPC against CRI, coloured by annual CO₂. The red star is the CRITIC–TOPSIS compromise. (`results/figures/fig1_cost_vs_cri.png`)*

| Site | Design | PV | Biomass | Diesel | NPC | Capex | CO₂ (t/yr) | EENS (MWh/yr) | CRI | Sidr-type stress | Grid share |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Dhaka | Cheapest | 1,950 | 0 | 0 | 1,351.7 | 113.1 | 3,979 | 88.5 | 0.373 | 0.19 | 0.73 |
| Dhaka | Cheapest, CRI ≥ 0.95 | 1,950 | 200 | 1,200 | 1,477.3 | 174.7 | 3,074 | 0 | 0.966 | 0.36 | 0.56 |
| Dhaka | CRITIC–TOPSIS | 1,950 | 900 | 800 | 1,711.0 | 307.5 | 603 | 0 | 1.000 | 0.79 | 0.11 |
| Cox's Bazar | Cheapest | 1,950 | 0 | 0 | 1,317.6 | 113.1 | 3,916 | 93.8 | 0.473 | 0.20 | 0.72 |
| Cox's Bazar | Cheapest, CRI ≥ 0.95 | 1,950 | 200 | 1,400 | 1,455.1 | 178.3 | 3,074 | 0 | 0.975 | 0.40 | 0.56 |
| Cox's Bazar | CRITIC–TOPSIS | 1,950 | 900 | 800 | 1,683.9 | 307.5 | 715 | 0 | 1.000 | 0.76 | 0.13 |

(`results/tables/table_key_designs.csv`.) Grid-only NPC is 1,631.0 (Dhaka, CRI 0.316) and 1,630.2 (Cox's Bazar, CRI 0.418). Sizes in kW; wind and battery are zero in every key design.

Merged non-dominated designs per configuration (`results/pareto_merged_front.csv`):

| Site | S1 | S2 | S3 | S4 | S5 | S6 |
|---|---:|---:|---:|---:|---:|---:|
| Dhaka | 1 | 152 | 225 | 94 | 122 | 162 |
| Cox's Bazar | 1 | 158 | 213 | 106 | 137 | 170 |

### Monte Carlo (2,048 draws, 16 uncertain inputs)

![Monte Carlo NPC](results/figures/fig3_mc_npc.png)

*Figure 2. Distribution of NPC under input uncertainty for the fixed candidate designs. (`results/figures/fig3_mc_npc.png`; draws in `results/mc_*.csv.gz`)*

| Design | Dhaka NPC P5 / median / P95 | Dhaka CRI median | Cox's Bazar NPC P5 / median / P95 | Cox's Bazar CRI median |
|---|---|---:|---|---:|
| Grid only | 1,210 / 1,551 / 1,934 | 0.34 | 1,210 / 1,550 / 1,933 | 0.45 |
| Cheapest (PV 1,950) | 1,039 / 1,297 / 1,591 | 0.40 | 1,013 / 1,265 / 1,552 | 0.50 |
| PV + 200 bio + 1,200 diesel (Dhaka) / 1,400 (Cox's Bazar) | 1,151 / 1,432 / 1,748 | 0.96 | 1,136 / 1,411 / 1,724 | 0.96 |
| PV + 900 bio + 800 diesel | 1,259 / 1,666 / 2,087 | 1.00 | 1,252 / 1,639 / 2,050 | 1.00 |
| PV + 16.5 MWh battery | 1,703 / 2,058 / 2,465 | 0.57 | 1,671 / 2,016 / 2,419 | 0.54 |

NPC ranges overlap heavily, so cost alone cannot separate the designs under input uncertainty. CRI is much less sensitive to the inputs than NPC.

### Sobol sensitivity

![Sobol indices](results/figures/fig2_sobol.png)

*Figure 3. First-order and total Sobol indices. (`results/figures/fig2_sobol.png`; raw values in `results/sobol_*.json`)*

For the extra cost of the resilient hybrid over the cheapest design:

| Input | Dhaka S1 / ST | Cox's Bazar S1 / ST |
|---|---|---|
| Straw price (`bio_fuel`) | 0.83 / 0.85 | 0.80 / 0.82 |
| Diesel-set capex (`dg_capex`) | 0.06 / 0.05 | 0.08 / 0.07 |
| Real discount rate (`r_real`) | 0.04 / 0.06 | 0.05 / 0.07 |
| Biomass-plant capex (`bio_capex`) | 0.04 / 0.04 | 0.04 / 0.04 |

The cost of firm capacity, mainly straw, is the single lever that decides how expensive resilience is.

### Climate and growth scenarios (28 per site)

![Scenario premium](results/figures/fig4_scenarios.png)

*Figure 4. Cost premium of the cheapest CRI ≥ 0.95 design over the cheapest design in every scenario. (`results/figures/fig4_scenarios.png`; table `results/tables/table_scenarios.csv`)*

| Quantity | Dhaka | Cox's Bazar |
|---|---|---|
| Baseline (growth 1.0) premium | 9.30 % | 10.43 % |
| Premium range over all 28 scenarios | 8.63–9.30 % | 9.88–10.43 % |
| Cheapest NPC, growth 2.51, SSP2-4.5 ensemble | 3,462.9 | 3,375.2 |
| Cheapest NPC, growth 2.51, SSP5-8.5 ensemble | 3,478.7 | 3,382.6 |

Climate adds roughly 2 % to cost at growth 2.51 (baseline 3,398.8 / 3,313.5), and the resilience premium is flat across scenarios. Demand growth changes absolute costs and design size far more than climate does.

### Decision analysis (CRITIC–TOPSIS)

195 alternatives (Dhaka) and 212 (Cox's Bazar) were ranked on 9 criteria. Per-site rankings are in `results/decision/ranking_*.csv`, stability results in `results/decision/decision_summary.json`.

| Test (Dhaka; Cox's Bazar similar) | Result |
|---|---|
| ±20 % random weight perturbation | τ median 0.94 (P5 0.86); same top design in 64 % of draws |
| One-at-a-time ±20 % | τ 0.89–1.00; top design changes only when capex (Dhaka) or capex, CO₂ or grid share (Cox's Bazar) is perturbed |
| Removing 20 % of alternatives | τ median 0.99; same top design in 100 % (Dhaka) |
| Leave-one-criterion-out | top design unchanged |
| Dirichlet random weights | τ median 0.68; top design changes (123 distinct winners) |
| Equal / entropy weights | τ 0.80 / 0.67; top design moves to PV 1,950 + bio 1,100 + dg 600 / bio 1,300 + dg 400 |
| Alternative MCDM methods | WSM τ 0.75, VIKOR τ 0.88, min-max TOPSIS τ ≈ 0.05 (picks a wind-heavy design) |
| Plateau | 14 designs within 0.01 of the top closeness (Dhaka), 10 (Cox's Bazar) |

Reading: every method agrees that PV 1,950 with 800–1,300 kW biomass and a few hundred kW of diesel is the efficient region. The exact top design depends on the weighting, so the repository reports the consensus top five instead of a single winner.

Consensus top five (mean rank across schemes):

| Rank | Dhaka | Cox's Bazar |
|---|---|---|
| 1 | bio 1,000 + dg 700 | bio 900 + dg 800 |
| 2 | bio 1,100 + dg 600 | bio 1,000 + dg 700 |
| 3 | bio 900 + dg 800 | bio 800 + dg 900 |
| 4 | bio 1,000 + dg 600 | bio 1,100 + dg 600 |
| 5 | bio 1,100 + dg 500 | bio 1,000 + dg 600 |

All with PV 1,950 kW.

---

## Robustness checks

Run with `python run.py extend --out results` and `python run.py newdata --out results`.

| Check | Outcome | File |
|---|---|---|
| **Net-metering cap (×1, 1.5, 2) × battery price (100, 60, 40 %)** | Wind and batteries stay out of the cheapest and the cheapest-resilient design. Premium +9.3 to +11.7 % (Dhaka), +10.4 to +12.7 % (Cox's Bazar). | `extend/table_sensitivity.csv` |
| **2050 cost case** (assumed: PV −30 %, battery −50 %, tariff +25 %, diesel +20 %) | Premium falls to +2.9 % (Dhaka), +4.0 % (Cox's Bazar). The resilient design shifts to 400 kW biomass. | `extend/table_sensitivity.csv` |
| **Value of lost load** | Resilient design is cost-optimal above 98.1 (Dhaka) and 84.5 (Cox's Bazar) BDT/kWh. The file's central VoLL is 150. | `extend/table_voll.csv` |
| **Perfect-foresight LP dispatch** | Maximum saving 0.24 % of operating cost (battery designs only). | `extend/table_lp_dispatch_check.csv` |
| **Price scenarios** N1 straw 18,700; N2 + plant 216k; N3 + diesel set 75k | Premium +12.0 / +12.2 / +21.6 % (Dhaka); +13.5 / +13.8 / +24.5 % (Cox's Bazar). | `extend/table_prices.csv` |
| **Algorithm** NSGA-II vs NSGA-III on S6 (hypervolume) | NSGA-II higher: 1.011 vs 0.969 (Dhaka); 0.981 vs 0.932 (Cox's Bazar). | `extend/table_hypervolume.csv` |
| **Author's event catalogue** instead of evidence-based events | CRI correlation 0.98 (Dhaka) / 0.96 (Cox's Bazar) across designs, but levels are much lower (PV-only 0.27 / 0.16). Cheapest CRI ≥ 0.95 on the coarse set: biomass 500 + diesel 1,500 (+17.1 / +18.0 %). | `table_dense_catalogue.csv`, `table_dense_evidence.csv` |
| **Feeder-burden stress** (summary file 274–448 h/yr vs register 6–20 h/yr) | PV-only unserved energy rises from 89 / 94 to 304 / 360 MWh/yr. Premium of the resilient design over PV-only rises to +19 % / +24 %. | `table_feeder_burden.csv` |

Value-of-lost-load ladder (cheapest total cost including unserved energy), Dhaka:

| VoLL (BDT/kWh) | Cost-minimising design | CRI |
|---:|---|---:|
| 0–25 | PV 1,950 only | 0.37 |
| 50 | + 100 kW biomass | 0.42 |
| 100–200 | + 100 kW biomass, 100 kW diesel | 0.53 |
| 400 | + 100 bio, 400 diesel | 0.73 |
| 800 | + 200 bio, 800 diesel | 0.86 |
| ≥ 98 (break-even) | PV 1,950 + 200 bio + 1,200 diesel | 0.97 |

---

## Limitations and open issues

Scientific limits:
- **Synthetic load.** The hourly load is calibrated, not measured. Measured feeder or substation data would be the most valuable validation.
- **Assumed event frequencies.** Frequencies are not tied to climate; climate-conditioned hazard is a stated extension.
- **One typical year per state.** Change factors shift the mean state only. Interannual variability and bias-correction of variability are not represented.
- **Preliminary prices.** Straw, biomass-plant and diesel-set prices drive the premium (Sobol).
- **Fixed dispatch order.** The LP check bounds the loss at 0.24 %, but smart storage control is not modelled.
- **Ranking depends on the MCDM method.** The top design is not stable; the efficient region is.
- **Emission factor.** 0.62 t/MWh (range 0.55–0.70) applies to all grid imports.

Data conflicts flagged, not resolved:
- Feeder summary (274–448 h/yr) against the register (6–20 h/yr). The register drives the main results, the summary is a stress test.
- Net-metering cap 1,950 kW (file) against 0.8 × 2,500 kVA = 2,000 kW (guideline).
- The author's event catalogue has no storm factors; the adapter rules in `docs/METHODS.md` supply them.

To do before submission: confirm the net-metering rule with the utility, confirm the feeder record, add measured-load validation or a third site, and re-run after any input change.

---

## Quick start

```bash
git clone https://github.com/[USER]/hres-bangladesh && cd hres-bangladesh
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python run.py check            # rebuilds six key designs from data/ and compares with results/
python -m pytest -q             # dispatch, energy balance, MCDM, Sobol and regression tests
python run.py all --quick       # smoke test of every step -> results_quick/
python run.py all               # full reproduction -> results_new/ (about 1.5 h on 2 cores)
python run.py newdata --out results  # event-catalogue and feeder-summary stress tests
python run.py extend --out results   # robustness checks (cap, battery price, 2050 costs, VoLL, LP dispatch, hypervolume)
```

Python 3.10+; tested on 3.12 and 3.13 with numpy 2, pandas 3, numba 0.68, pymoo 0.6. Each step is resumable; finished jobs are kept in `<out>/_work/` with SHA-256 fingerprints of `data/`, so changed inputs invalidate stale results automatically. Run steps individually with `python run.py optimize | uncertainty | scenarios | decision | figures`.

---

## Repository layout

```
data/            every input as one editable CSV (README.md documents each file)
hres/
  core.py        PV, wind and the compiled hourly dispatch
  cost.py        costs, CO2, NPC, design evaluation, build_site() (assembles a site from data/)
  resilience.py  Climate Resilience Index (event windows)
  optimize.py    NSGA-II (pymoo), fronts per site x configuration x seed, exact-grid augmentation
  uncertainty.py Monte Carlo, Sobol indices, scenario re-optimisation
  mcdm.py        CRITIC, TOPSIS, WSM, VIKOR, entropy weights
  decision.py    alternatives table, ranking, stability tests
  extend.py      robustness package (cap, battery price, 2050 costs, VoLL, LP dispatch, NSGA-III)
  newdata.py     event-catalogue overlay, dense design scoring, feeder-burden stress test
  figures.py     figures and tables
  checks.py      reproduction check behind `run.py check`
run.py           command line: optimize | uncertainty | scenarios | decision | figures | extend | newdata | all | check
tests/           pytest suite (17 tests)
results/         shipped outputs of the full run
  figures/         fig1-fig4 PNG
  tables/          table_key_designs.csv, table_scenarios.csv
  decision/        rankings, alternatives, decision_summary.json
  extend/          robustness tables
  pareto_*.csv*    fronts; mc_*.csv.gz Monte Carlo draws; sobol_*.json
docs/METHODS.md  equations, event library, assumptions
CHANGELOG.md     what changed from v2 to v3
```

`results/scenario_fronts.csv.gz` (35 MB) and `results/extend/*_fronts.csv.gz` are large; they are omitted from the slim distribution and are regenerated by `python run.py scenarios` and `python run.py extend`.

---

## Typical edits

| I want to… | Edit |
|---|---|
| change a price or its range | `data/parameters.csv` (`low, central, high`) |
| change the baseline net-metering cap | `data/sanctioned_load.csv` (`netmeter_cap_kw`) |
| run the author's event catalogue instead of the evidence-based one | `HRES_EVENTS=catalogue` (see `docs/METHODS.md`) |
| add or change an extreme event | `data/events.csv` (`segments_hours_availability` is `hours:availability;…`) |
| change which designs the Monte Carlo evaluates | `data/candidate_designs.csv` |
| add a climate or growth scenario | `data/scenarios.csv` (`baseline`, `ssp245_2050`, `ssp585_2050`, `gcm<X>_<pathway>_2050`) |
| change the optimiser budget or seeds | `python run.py optimize --seeds 1 2 3 4 5` (population and generations in `run.py`) |
| change battery, PV or turbine technical values | `PARAMS` in `hres/core.py` |
| change index weights or critical-load share | `w_au` and `crit` in `parameters.csv`; per-event weights in `resilience.Resilience.score` |

---

## Reproducibility and verification

- `python run.py check` rebuilds the six key designs from `data/` and reports "ALL MATCH" against `results/tables/table_key_designs.csv`.
- `python -m pytest -q` runs 17 tests: dispatch and energy balance, CRITIC/TOPSIS, Sobol, data-derived regression checks.
- Optimiser seeds are fixed (three seeds, 1–3; feeder-summary seed 2025). The exact-grid augmentation removes NSGA-II search noise from the headline premiums.
- Re-run both commands after changing inputs or model logic.

---

## Citation, licence, contact

Code: MIT (`LICENSE`). Data in `data/`: CC BY 4.0 for the derived files, subject to the upstream terms in `data/README.md`. Cite with `CITATION.cff`.

Contact: [name, email]. Paper: [title, journal, DOI when available]. Zenodo archive: [DOI when available].
