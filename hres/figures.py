"""Figures and tables from the results folder: cost vs resilience, Sobol indices, Monte Carlo NPC, scenario premiums, key designs."""
import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LAB = {"Dhaka": "Dhaka", "CoxsBazar": "Cox's Bazar"}


def make(res):
    fig_dir, tab_dir = os.path.join(res, "figures"), os.path.join(res, "tables")
    os.makedirs(fig_dir, exist_ok=True)
    os.makedirs(tab_dir, exist_ok=True)
    A = {s: pd.read_csv(f"{res}/decision/alternatives_{s}.csv") for s in LAB}
    R = {s: pd.read_csv(f"{res}/decision/ranking_{s}.csv") for s in LAB}
    # Table: key designs
    T = []
    for s, a in A.items():
        ch = a.loc[a.npc.idxmin()]
        c95 = a[a.cri >= 0.95].sort_values("npc")
        rows = [("cheapest", ch)] + ([("cheapest CRI>=0.95", c95.iloc[0])] if len(c95) else []) + [("CRITIC-TOPSIS winner", R[s].iloc[0])]
        for n, r in rows:
            T.append(dict(site=LAB[s], design=n, pv=r.pv_kwp, wind=r.wt_kw, batt_kwh=r.bat_kwh, bio=r.bio_kw, dg=r.dg_kw, npc_MBDT=round(r.npc, 1),
                          capex_MBDT=round(r.capex, 1), co2_t=round(r.co2), eens_kwh=round(r.eens), CRI=round(r.cri, 3), sidr_stress=round(r.cri_sidr, 3),
                          grid_share=round(r.grid_share, 3)))
    pd.DataFrame(T).to_csv(f"{tab_dir}/table_key_designs.csv", index=False)
    # Fig 1: cost vs CRI
    fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for i, (s, a) in enumerate(A.items()):
        sc = ax[i].scatter(a.npc, a.cri, c=a.co2, cmap="viridis_r", s=18)
        ax[i].set_title(LAB[s])
        ax[i].set_xlabel("NPC (million BDT)")
        k = R[s].iloc[0]
        ax[i].scatter([k.npc], [k.cri], marker="*", s=200, c="red", label="CRITIC-TOPSIS winner")
        ax[i].legend(loc="lower right")
    ax[0].set_ylabel("Climate Resilience Index")
    fig.colorbar(sc, ax=ax, label="CO2 (t/yr)")
    fig.savefig(f"{fig_dir}/fig1_cost_vs_cri.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    # Fig 2: Sobol
    S = {s: json.load(open(f"{res}/sobol_{s}.json")) for s in LAB}
    fig, ax = plt.subplots(1, 3, figsize=(12, 4))
    for j, (o, tt) in enumerate((("extra_cost_hybrid_vs_cheapest", "Extra cost of resilience"), ("cri_hybrid", "Index of hybrid design"),
                                 ("npc_cheapest", "NPC of cheapest design"))):
        for k, (s, d) in enumerate(S.items()):
            ST = np.array(d["ST"])[:, d["outputs"].index(o)]
            idx = np.argsort(-ST)[:5]
            ax[j].barh(np.arange(5) + 0.4 * k, ST[idx], 0.38, label=LAB[s])
            if k == 0:
                ax[j].set_yticks(np.arange(5) + 0.2)
                ax[j].set_yticklabels([d["names"][i] for i in idx])
        ax[j].invert_yaxis()
        ax[j].set_title(tt)
        ax[j].set_xlabel("Total-order Sobol index")
    ax[0].legend()
    fig.tight_layout()
    fig.savefig(f"{fig_dir}/fig2_sobol.png", dpi=200)
    plt.close(fig)
    # Fig 3: Monte Carlo NPC
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for i, s in enumerate(LAB):
        d = pd.read_csv(f"{res}/mc_{s}.csv.gz")
        order = d.groupby("design").npc.median().sort_values().index
        ax[i].boxplot([d[d.design == k].npc for k in order], orientation="horizontal", whis=(5, 95), showfliers=False)
        ax[i].set_yticklabels(order, fontsize=7)
        ax[i].set_title(LAB[s])
        ax[i].set_xlabel("NPC (million BDT), 5-95 %")
    fig.tight_layout()
    fig.savefig(f"{fig_dir}/fig3_mc_npc.png", dpi=200)
    plt.close(fig)
    # Fig 4 + table: scenario premium for CRI >= 0.95
    SF = pd.read_csv(f"{res}/scenario_fronts.csv.gz")
    rows = []
    for (s, c, g), x in SF.groupby(["site", "case", "growth"]):
        ok = x[x.cri >= 0.95]
        rows.append((s, c, g, x.npc_mbdt.min(), ok.npc_mbdt.min() if len(ok) else np.nan))
    P = pd.DataFrame(rows, columns=["site", "case", "growth", "cheapest", "cri95"])
    P["premium_pct"] = 100 * (P.cri95 / P.cheapest - 1)
    P.round(2).to_csv(f"{tab_dir}/table_scenarios.csv", index=False)
    fig, ax = plt.subplots(figsize=(9, 4))
    for k, s in enumerate(LAB):
        p = P[P.site == s]
        ax.bar(np.arange(len(p)) + 0.4 * k, p.premium_pct, 0.38, label=LAB[s])
    p = P[P.site == "Dhaka"]
    ax.set_xticks(np.arange(len(p)) + 0.2)
    ax.set_xticklabels([f'{c.replace("_2050", "").replace("ssp", "SSP")}\nx{g}' for c, g in zip(p.case, p.growth)], fontsize=6, rotation=60)
    ax.set_ylabel("Premium for CRI>=0.95 over cheapest (%)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(f"{fig_dir}/fig4_scenarios.png", dpi=200)
    plt.close(fig)
    print("figures and tables written to", res)
