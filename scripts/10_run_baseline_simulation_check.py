# Purpose: Run baseline simulation check (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP001: simulation validation of boundary location and width recovery."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]/"src"))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score
from marginmrf import simulate_margin
from marginmrf import MarginMRF

ROOT = pathlib.Path(__file__).resolve().parents[1]

def main():
    rows = []; example = None
    for geometry in ["compact","infiltrative","multifocal"]:
        for tau in [25,75,150,300]:
            for seed in range(3):
                sim = simulate_margin(geometry=geometry, tau_um=tau, seed=seed)
                for aniso in [True, False]:
                    out = MarginMRF(anisotropic=aniso, seed=seed).fit_predict(
                        sim["X"], sim["coords"], sim["malignant_score"])
                    rows.append({"geometry":geometry,"tau_true_um":tau,"seed":seed,
                        "model":"anisotropic" if aniso else "isotropic",
                        # Primary estimand: edge-level ROC-AUC against annotation truth.
                        "boundary_auc":roc_auc_score(sim["boundary_true"],
                                                     out["boundary_prob"]),
                        "tau_est_um":out["tau_est_um"]})
                    if geometry=="infiltrative" and tau==75 and seed==0 and aniso:
                        example = (sim, out)
    df = pd.DataFrame(rows)
    (ROOT/"results/metrics").mkdir(parents=True, exist_ok=True)
    # Write deterministic output table for provenance tracking.
    df.to_csv(ROOT/"results/metrics/EXP001_simulation_metrics.csv", index=False)
    print(df.groupby(["model","tau_true_um"])[["boundary_auc","tau_est_um"]]
            .mean().round(3))
    print("tau recovery correlation (anisotropic):",
          round(df[df.model=="anisotropic"][["tau_true_um","tau_est_um"]]
                .corr().iloc[0,1],3))
    sim, out = example
    fig, axes = plt.subplots(1,3, figsize=(10,3.2), constrained_layout=True)
    for ax, vals, title, cmap in [
            (axes[0], sim["m_true"], "True malignant field", "RdBu_r"),
            (axes[1], out["m_field"], "MarginMRF field", "RdBu_r"),
            (axes[2], out["boundary_prob"], "Boundary probability", "magma")]:
        sc = ax.scatter(sim["coords"][:,0], sim["coords"][:,1], c=vals, s=14, cmap=cmap)
        ax.set_title(title, fontsize=9); ax.set_aspect("equal")
        ax.set_xlabel("um", fontsize=8); ax.set_ylabel("um", fontsize=8)
        fig.colorbar(sc, ax=ax, shrink=0.85)
    figdir = ROOT/"results/figures/main"; figdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figdir/"FigEXP001_simulation_margin_field_v01.pdf")
    fig.savefig(figdir/"FigEXP001_simulation_margin_field_v01.png", dpi=300)
    sdir = ROOT/"results/figures/source_data"; sdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"x_um":sim["coords"][:,0],"y_um":sim["coords"][:,1],
                  "m_true":sim["m_true"],"m_field":out["m_field"],
                  "boundary_prob":out["boundary_prob"],
                  "signed_distance_um":sim["signed_distance"]}
                 # Write deterministic output table for provenance tracking.
                 ).to_csv(sdir/"FigEXP001_source_data.csv", index=False)
    print("figure and source data written")

if __name__ == "__main__":
    main()
