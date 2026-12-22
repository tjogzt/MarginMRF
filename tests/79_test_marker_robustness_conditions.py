# Purpose: Test marker robustness conditions (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Pre-registered EXP005 condition-panel tests derived from the fixed W."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from marginmrf import simulate_margin

CFG = ROOT / "configs" / "EXP005_config_v01.json"


def _cfg():
    return json.loads(CFG.read_text(encoding="utf-8"))


def _w():
    return simulate_margin(geometry="compact", tau_um=25, seed=0,
                           fixed_loadings=True)["W"]


def test_condition_panel_indices_are_valid_and_disjoint():
    cfg = _cfg()
    W = _w()
    base_t = cfg["baseline_tumor_idx"]
    base_s = cfg["baseline_stromal_idx"]
    assert base_t == list(np.argsort(W[0] - W[1])[::-1][:8])
    assert base_s == list(np.argsort(W[1] - W[0])[::-1][:8])
    for c in cfg["conditions"]:
        t = np.asarray(c["tumor_idx"], dtype=int)
        s = np.asarray(c["stromal_idx"], dtype=int)
        assert len(t) == c["k_tumor"] == len(set(t.tolist()))
        assert len(s) == c["k_stromal"] == len(set(s.tolist()))
        assert set(t.tolist()).isdisjoint(set(s.tolist()))
        assert t.min() >= 0 and t.max() < 60
        assert s.min() >= 0 and s.max() < 60
    assert next(c for c in cfg["conditions"] if c["condition"] == "k2")["tumor_idx"] == base_t[:2]
    assert next(c for c in cfg["conditions"] if c["condition"] == "k4")["stromal_idx"] == base_s[:4]


def test_contamination_genes_come_from_program_3_ranking_and_are_disjoint():
    cfg = _cfg()
    W = _w()
    excluded = set(cfg["baseline_tumor_idx"]) | set(cfg["baseline_stromal_idx"])
    ranking = [int(i) for i in np.argsort(W[3] - W[0])[::-1]
               if int(i) not in excluded]
    assert cfg["contamination_ranking"] == ranking[:4]
    for name, n in (("contam25", 2), ("contam50", 4), ("combined", 1)):
        c = next(x for x in cfg["conditions"] if x["condition"] == name)
        assert c["contamination_idx"] == ranking[:n]
        assert len(c["tumor_idx"]) == c["k_tumor"]
        assert set(c["contamination_idx"]).issubset(set(c["tumor_idx"]))
        assert set(c["contamination_idx"]).isdisjoint(c["stromal_idx"])
        assert set(c["removed_tumor_idx"]).isdisjoint(c["tumor_idx"])
        assert len(c["removed_tumor_idx"]) == n
    for c in cfg["conditions"]:
        if c["condition"] not in ("contam25", "contam50", "combined"):
            assert c["contamination_idx"] == []
            assert c["removed_tumor_idx"] == []
    comb = next(x for x in cfg["conditions"] if x["condition"] == "combined")
    assert comb["k_tumor"] == 4 and comb["k_stromal"] == 4
    assert comb["noise_scale"] == 0.35
    assert next(x for x in cfg["conditions"] if x["condition"] == "noise070")["noise_scale"] == 0.70
    assert cfg["extra_noise_rng"]["seed_offset"] == 10000
