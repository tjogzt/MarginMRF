#!/usr/bin/env python3
# Purpose: Audit her2st annotations (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""EXP006 data audit: spot matching, duplicates, zero-library, labels, boundary truth."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from marginmrf import boundary_true_from_grid

DATA = ROOT / "data" / "raw" / "HER2ST"
OUT = ROOT / "results" / "metrics" / "EXP006_her2st_data_audit_v01.csv"
LABOUT = ROOT / "results" / "metrics" / "EXP006_her2st_label_counts_v01.csv"
PRIMARY = {"invasive cancer"}
SENS = {"invasive cancer", "cancer in situ"}


def main():
    secs = sorted(p.name.replace(".tsv.gz", "") for p in (DATA / "count-matrices").glob("*.tsv.gz"))
    ann = sorted(p.name.split("_")[0] for p in (DATA / "meta").glob("*_labeled_coordinates.tsv"))
    audit, labels = [], []
    for sec in secs:
        # Read frozen source data or metrics from the project root.
        c = pd.read_csv(DATA / "count-matrices" / (sec + ".tsv.gz"), sep="\t", index_col=0)
        s = pd.read_csv(DATA / "spot-selections" / (sec + "_selection.tsv.gz"), sep="\t")
        cidx = c.index.astype(str)
        skey = s["x"].astype(str) + "x" + s["y"].astype(str)
        sel = s["selected"] == 1
        totals = c.sum(axis=1).to_numpy(dtype=float)
        matched = set(cidx) & set(skey[sel])
        zero_mask = totals == 0
        used_keys = matched - set(cidx[zero_mask])
        r = {
            "section_id": sec, "patient_id": sec[0], "annotated": sec in ann,
            "n_spots_count": int(len(c)), "n_genes": int(c.shape[1]),
            "duplicate_spot_ids": int(cidx.duplicated().sum()),
            "duplicate_gene_names": int(pd.Index(c.columns.astype(str)).duplicated().sum()),
            "zero_library_spots": int(zero_mask.sum()),
            "count_total_min": float(np.nanmin(totals)),
            "count_total_max": float(np.nanmax(totals)),
            "count_value_max": float(np.nanmax(c.to_numpy())),
            "sparsity": float((c.to_numpy() == 0).mean()),
            "selection_rows": int(len(s)), "selection_selected": int(sel.sum()),
            "selection_not_selected": int((~sel).sum()),
            "n_match_selected": int(len(matched)),
            "n_selected_not_in_count": int((~skey[sel].isin(set(cidx))).sum()),
            "n_count_not_in_selection": int((~cidx.isin(set(skey))).sum()),
            "n_spots_used": int(len(used_keys)),
        }
        if sec in ann:
            # Read frozen source data or metrics from the project root.
            m = pd.read_csv(DATA / "meta" / (sec + "_labeled_coordinates.tsv"), sep="\t")
            mk = m["x"].round(3).astype(str) + "|" + m["y"].round(3).astype(str)
            sk3 = s["new_x"].round(3).astype(str) + "|" + s["new_y"].round(3).astype(str)
            sm = s.rename(columns={"x": "grid_x", "y": "grid_y"}).assign(key=sk3)
            mm_all = m.assign(key=mk).merge(sm[["key", "grid_x", "grid_y"]], on="key", how="left")
            mm_all["idx"] = mm_all["grid_x"].astype("Int64").astype(str) + "x" + mm_all["grid_y"].astype("Int64").astype(str)
            mm_all["in_count"] = mm_all["idx"].isin(set(cidx))
            mm = mm_all.loc[mm_all["in_count"]].copy()
            gx = mm["grid_x"].to_numpy(dtype=int)
            gy = mm["grid_y"].to_numpy(dtype=int)
            p = mm["label"].isin(PRIMARY).to_numpy()
            q = mm["label"].isin(SENS).to_numpy()
            r.update({
                "meta_rows": int(len(m)),
                "meta_matched_selection": int(mm_all["grid_x"].notna().sum()),
                "labeled_matched_count": int(len(mm)),
                "primary_positive": int(p.sum()),
                "primary_boundary_true": int(boundary_true_from_grid(gx, gy, p).sum()),
                "sensitivity_positive": int(q.sum()),
                "sensitivity_boundary_true": int(boundary_true_from_grid(gx, gy, q).sum()),
            })
            m_used = mm["label"].value_counts().to_dict()
            m_all = m["label"].value_counts().to_dict()
            for lab in sorted(set(m_all) | set(m_used)):
                labels.append({"section_id": sec, "label": lab,
                               "n_meta": int(m_all.get(lab, 0)),
                               "n_used_matched_count": int(m_used.get(lab, 0))})
        audit.append(r)
    # Write deterministic output table for provenance tracking.
    pd.DataFrame(audit).to_csv(OUT, index=False, float_format="%.12g")
    pd.DataFrame(labels).to_csv(LABOUT, index=False)
    print("wrote", OUT, "shape", pd.DataFrame(audit).shape)
    print("wrote", LABOUT, "shape", pd.DataFrame(labels).shape)
    print("total count spots", sum(x["n_spots_count"] for x in audit),
          "selection selected", sum(x["selection_selected"] for x in audit),
          "matched selected", sum(x["n_match_selected"] for x in audit),
          "used after zero removal", sum(x["n_spots_used"] for x in audit),
          "zero-library", sum(x["zero_library_spots"] for x in audit))


if __name__ == "__main__":
    main()
