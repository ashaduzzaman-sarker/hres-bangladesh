# HRES-Bangladesh

Climate-resilient hybrid renewable energy system (HRES) planning for two contrasting sites in Bangladesh — **Dhaka** (urban) and **Cox's Bazar** (coastal) — under future climate pathways.

The code sizes grid-connected systems of solar PV, wind, biomass, battery and diesel (configurations S1–S6) for a 1 MW average load with **NSGA-II** over four objectives (cost, CO₂, unserved energy, an event-based **Climate Resilience Index**), quantifies uncertainty (Monte Carlo, Sobol indices, climate × demand-growth scenarios) and ranks the non-dominated designs with **CRITIC–TOPSIS** plus stability tests.

> **Current data status (v3, dataset of 2026-12-01).** Inputs are the author's files, treated as real. Weather, load and shedding series are unchanged from v2; prices, tariff, emission factor, climate models (A-J and their mean), sanctioned load and event catalogue are new. Straw, plant and diesel-set prices, event frequencies and the synthetic site load remain evidence-limited, so results are provisional until validated with utility and field records. `CHANGELOG.md` lists every change from v2.

## Quick start
```bash
git clone https://github.com/[USER]/hres-bangladesh && cd hres-bangladesh
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python run.py check            # rebuilds six key designs from data/ and compares with results/
python -m pytest -q             # dispatch, energy balance, MCDM, Sobol and regression tests
python run.py all --quick       # smoke test of every step -> results_quick/
python run.py all               # full reproduction -> results_new/ (about 1.5 h on 2 cores)
python run.py newdata --out results  # author's event catalogue and feeder-summary stress tests -> results/
python run.py extend --out results   # robustness checks (cap, battery price, 2050 costs, VoLL, LP dispatch, hypervolume) -> results/extend/
```
Python 3.10+; tested on 3.12/3.13 with numpy 2, pandas 3, numba 0.68, pymoo 0.6.

## What is where
```
data/            every input as one editable CSV (README.md explains each file and how to replace placeholders)
hres/
  core.py        PV, wind and the compiled hourly dispatch
  cost.py        costs, CO2, NPC, design evaluation, build_site() (assembles a site from data/)
  resilience.py  Climate Resilience Index (event windows)
  optimize.py    NSGA-II (pymoo), Pareto fronts per site x configuration x seed
  uncertainty.py Monte Carlo, Sobol indices, scenario re-optimisation
  mcdm.py        CRITIC, TOPSIS, WSM, VIKOR, entropy weights
  decision.py    alternatives table, ranking, stability tests (weights, methods, leave-one-out, Monte Carlo)
  figures.py     figures and tables
  checks.py      reproduction check used by `run.py check`
run.py           command line: optimize | uncertainty | scenarios | decision | figures | extend | newdata | all | check
tests/           pytest
results/         shipped outputs of the full run (fronts, Monte Carlo, Sobol, scenarios, ranking, figures, tables)
docs/METHODS.md  equations, event library, assumptions and limitations
```

## Typical edits
| I want to… | Edit |
|---|---|
| change a price or its range | `data/parameters.csv` (`low, central, high`) |
| change the baseline net-metering cap | `data/sanctioned_load.csv` (`netmeter_cap_kw` on the row named Dhaka / CoxsBazar) |
| run the author's event catalogue instead of the evidence-based one | `HRES_EVENTS=catalogue` (see `docs/METHODS.md`) |
| add or change an extreme event | `data/events.csv` (`segments_hours_availability` is `hours:availability;…`) |
| change which designs the Monte Carlo evaluates | `data/candidate_designs.csv` |
| add a climate/growth scenario | `data/scenarios.csv` (cases: `baseline`, `ssp245_2050`, `ssp585_2050`, `gcm<X>_<pathway>_2050` for each model in `climate_model_B.csv`) |
| change the optimiser budget or seeds | `python run.py optimize --seeds 1 2 3 4 5` (population and generations are in `run.py`) |
| change battery, PV or turbine technical values | `PARAMS` in `hres/core.py` |
| change index weights or critical-load share | `w_au` and `crit` in `parameters.csv`; per-event weights in `resilience.Resilience.score` |

Every optimisation step is resumable: finished jobs are kept in `<out>/_work/`. Work files carry SHA-256 fingerprints of the input `data/` directory, so changed inputs invalidate stale optimization and scenario results automatically.

## Results shipped in `results/` (provisional)
| | Dhaka | Cox's Bazar |
|---|---|---|
| Grid only | NPC 1,631.0 M BDT, index 0.316 | NPC 1,630.2 M BDT, index 0.418 |
| Cheapest design (PV 1,950 kW) | NPC 1,351.7 M BDT, index 0.373 | NPC 1,317.6 M BDT, index 0.473 |
| Cheapest with index ≥ 0.95 | 1,477.3 M BDT, +9.3 % (200 kW biomass + 1,200 kW diesel) | 1,455.1 M BDT, +10.4 % (200 + 1,400) |
| CRITIC–TOPSIS compromise | PV 1,950 + biomass 900 + diesel 800, NPC 1,711.0 M BDT, CO₂ 603 t | same design, NPC 1,683.9 M BDT, CO₂ 715 t |

Across 28 climate-growth cases per site (MPI-ESM1-2-LR, models B-J and their mean, both pathways, growth 1.0-3.10) the cost of reaching index ≥ 0.95 stays at +8.6 to +9.3 % (Dhaka) and +9.9 to +10.4 % (Cox's Bazar): the choice of climate model moves the premium by less than 0.2 points. The NSGA-II fronts are supplemented by an exact grid of PV/biomass/diesel designs, because NSGA-II alone sometimes missed the exact cheapest design with index ≥ 0.95 (up to 5 points of premium in single scenario runs).

Robustness checks (`results/extend/`):
- **Net-metering cap and battery price.** With the cap at 1.0, 1.5 and 2.0 times the baseline and battery prices at 100, 60 and 40 %, wind and batteries never enter the cheapest design or the cheapest design with index ≥ 0.95. The premium stays between +9.3 and +11.7 % (Dhaka) and +10.4 and +12.7 % (Cox's Bazar).
- **2050 cost case** (assumed: PV −30 %, battery −50 %, tariff +25 %, diesel +20 %). The premium falls to +2.9 % (Dhaka) and +4.0 % (Cox's Bazar).
- **Value of lost load.** The index ≥ 0.95 design becomes cost-optimal above about 98 (Dhaka) and 85 (Cox's Bazar) BDT/kWh; the file's central VoLL is 150.
- **Dispatch rule.** A perfect-foresight LP saves at most 0.24 % of operating cost on the key designs.
- **Price scenarios** (straw Tk 18,700/t; + plant Tk 216k/kW; + diesel set Tk 75k/kW): the premium rises to +12.0 / +12.2 / +21.6 % (Dhaka) and +13.5 / +13.8 / +24.5 % (Cox's Bazar).
- **Algorithm.** NSGA-II reaches a higher hypervolume than NSGA-III on S6 (1.011 vs 0.969 Dhaka; 0.981 vs 0.932 Cox's Bazar).
- **Author's event catalogue** (`results/table_dense_*.csv`): index values correlate 0.98 / 0.96 with the evidence-based ones across the feasible dense designs, but are much lower (PV-only 0.27 / 0.16) and the cheapest index ≥ 0.95 design on that coarse set is biomass 500 + diesel 1,500 (+17.1 / +18.0 %).
- **Feeder-burden stress test** (`results/table_feeder_burden.csv`): with outages at the summary file's 274-448 h/yr instead of the register's 6-20 h/yr, PV-only unserved energy rises from 89 / 94 to 304 / 360 MWh/yr and the index ≥ 0.95 design's cost premium over PV-only to +19 % / +24 %.

NPC: million BDT, constant 2024 prices, 5.5 % real discount rate, 25 years. See `results/figures/` and `results/tables/`. The large front files (`results/scenario_fronts.csv.gz`, `results/extend/*_fronts.csv.gz`) are omitted from this zip; regenerate them with `python run.py scenarios` and `python run.py extend`.

## How the repository was verified
`python run.py check` validates the current key designs against the shipped reference table. `python -m pytest -q` currently covers dispatch, energy balance, CRITIC/TOPSIS, Sobol and the data-derived regression checks. Re-run both after changing inputs or model logic.

## Citation, licence, contact
Code: MIT (`LICENSE`). Data in `data/`: CC BY 4.0 for the derived files, subject to the upstream terms in `data/README.md`. Cite with `CITATION.cff`. Contact: [name, email]. Paper: [title, journal, DOI when available].
