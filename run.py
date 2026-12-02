#!/usr/bin/env python3
"""Run the pipeline. Examples:
    python run.py check                 # 1 minute: reproduce key designs from data/ and compare with the shipped results
    python run.py all --quick           # smoke test of every step (minutes), writes to results_quick/
    python run.py all                   # full reproduction (about 1.5 h on 2 cores), writes to results_new/
    python run.py optimize --out my_results --seeds 1 2 3
Steps: optimize -> uncertainty -> scenarios -> decision -> figures (each step reads what the previous one wrote in --out).
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["check", "optimize", "uncertainty", "scenarios", "decision", "figures", "extend", "newdata", "all"])
    ap.add_argument("--out", default=None, help="results folder (default results_new, or results_quick with --quick)")
    ap.add_argument("--quick", action="store_true", help="small run for testing: pop 40, 30 generations, 1 seed, 128 draws")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seeds", type=int, nargs="+", default=None)
    a = ap.parse_args()
    out = a.out or ("results_quick" if a.quick else "results_new")
    q = a.quick
    t0 = time.time()
    if a.step == "check":
        from hres import checks
        return checks.main()
    os.makedirs(out, exist_ok=True)
    steps = ["optimize", "uncertainty", "scenarios", "decision", "figures"] if a.step == "all" else [a.step]
    for s in steps:
        print(f"== {s}", flush=True)
        if s == "optimize":
            from hres import optimize
            optimize.optimize(out, pop=40 if q else 100, gen=30 if q else 200, seeds=tuple(a.seeds or ((1,) if q else (1, 2, 3))), workers=a.workers)
        elif s == "uncertainty":
            from hres import uncertainty
            uncertainty.monte_carlo(out, n_draws=128 if q else 2048, n_sobol=32 if q else 1024, workers=a.workers)
        elif s == "scenarios":
            from hres import uncertainty
            uncertainty.scenarios(out, pop=40 if q else 100, gen=30 if q else 150, workers=a.workers)
        elif s == "decision":
            from hres import decision
            decision.decide(out, n_perturb=500 if q else 10000)
        elif s == "extend":
            from hres import extend
            extend.extend(out, quick=q, workers=a.workers)
        elif s == "newdata":
            from hres import newdata
            newdata.main(out)
        elif s == "figures":
            from hres import figures
            figures.make(out)
    print(f"done in {time.time() - t0:.0f} s; results in {out}/")


if __name__ == "__main__":
    main()
