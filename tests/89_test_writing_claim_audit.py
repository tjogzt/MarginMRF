#!/usr/bin/env python3
# Purpose: Test writing claim audit (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tests for TASK016 writing claim-evidence audit deliverables (no new analysis)."""
from pathlib import Path
import hashlib
import re
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "manuscript" / "main"
REP = ROOT / "reports" / "writing_audit_v01"

VALID = {"supported", "descriptive_only", "unsupported", "killed"}
FAMILY_PREFIXES = ["ANISO", "ABS", "CBEST", "BASE", "HER", "SIM", "TAU", "SCORE", "PANEL",
                   "TRANSPORT", "MOD", "EXP14", "EXP15", "POSTHOC", "QINIT", "WORD"]


def ledger():
    # Read frozen source data or metrics from the project root.
    return pd.read_csv(MAIN / "claim_evidence_ledger_v01.csv", keep_default_na=False)


def test_ledger_schema_statuses_and_families():
    d = ledger()
    assert list(d.columns) == ["claim_id", "claim", "claim_type", "status", "evidence_exp", "source_file",
                               "estimand", "n_units", "unit_type", "effect", "uncertainty", "scope",
                               "allowed_wording", "forbidden_wording", "figure_or_table"]
    assert len(d) == 91 and d.claim_id.is_unique
    assert set(d.status) <= VALID
    assert d.status.value_counts().to_dict() == {"supported": 41, "descriptive_only": 31, "killed": 17, "unsupported": 2}
    for pref in FAMILY_PREFIXES:
        assert d.claim_id.str.startswith(pref + "-").any(), pref
    # Required semantic families must be present by claim text.
    allclaim = " ".join(d.claim.astype(str)).lower()
    for term in ["anisotropic", "absolute", "c was never", "baseline", "her2st", "simulation", "tau", "score input",
                 "panel", "transportability", "moderator", "label variant", "affinity", "post-hoc",
                 "q_init", "hmrf-gnn", "pan-cancer", "immune permeability", "clinical"]:
        assert term in allclaim, term
    # No row may lack a source path.
    assert (d.source_file.str.strip() != "").all()


def test_ledger_source_files_exist_and_units_are_explicit():
    d = ledger()
    missing = []
    for s in d.source_file:
        for f in str(s).split(";"):
            f = f.strip()
            if f and not (ROOT / f).exists():
                missing.append(f)
    assert not missing, missing[:20]
    units = set(d.unit_type.astype(str))
    assert any("patient" in u for u in units)
    assert any("section" in u for u in units)
    assert any("simulation_dataset" in u or "dataset" in u for u in units)
    # no unit_type should collapse patients/sections/datasets recklessly
    for _, r in d.iterrows():
        assert str(r.unit_type).strip() != "", r.claim_id
        assert str(r.scope).strip() != "", r.claim_id


def test_claim_id_references_and_architecture_requirements():
    ids = set(ledger().claim_id)
    pat = re.compile(r"\b(?:ANISO|ABS|CBEST|BASE|HER|SIM|TAU|SCORE|PANEL|TRANSPORT|MOD|EXP14|EXP15|POSTHOC|QINIT|WORD)-\d+\b")
    for fn in ["manuscript_architecture_v01.md", "reviewer_attack_audit_v01.md", "figure_table_plan_v01.csv"]:
        text = (MAIN / fn).read_text()
        used = set(pat.findall(text))
        assert used and not (used - ids), (fn, sorted(used - ids)[:10])
    arch = (MAIN / "manuscript_architecture_v01.md").read_text()
    assert "Boundary-score construction determines the transportability of spatial tumour-margin inference" in arch
    assert "One-sentence thesis" in arch
    assert "Abstract skeleton" in arch
    assert arch.count("### Results ") == 5
    assert "Explicit non-claim" in arch and "Discussion structure" in arch
    assert "Methods checklist" in arch and "readiness" in arch.lower()
    # old unsafe headline must not be reused
    assert "A probabilistic tumor margin field reveals conserved boundary width" not in arch


def test_figure_plan_has_five_main_figures_and_sources_exist():
    # Read frozen source data or metrics from the project root.
    p = pd.read_csv(MAIN / "figure_table_plan_v01.csv", keep_default_na=False)
    assert list(p.columns) == ["item_id", "main_or_supplementary", "question", "panels", "source_data_files",
                               "existing_figure_files", "new_plot_needed", "unit_type", "claim_ids", "risk_or_limit"]
    assert len(p) == 15 and p.item_id.is_unique
    assert int((p.main_or_supplementary == "main").sum()) == 7  # 5 main figures + 2 main tables
    mainfig = p[p.item_id.str.startswith("Fig") & (p.main_or_supplementary == "main")]
    assert len(mainfig) == 5 and set(mainfig.item_id) == {"Fig1", "Fig2", "Fig3", "Fig4", "Fig5"}
    ids = set(ledger().claim_id)
    used = set()
    for s in p.claim_ids:
        for x in str(s).split(";"):
            if x.strip():
                used.add(x.strip())
    assert not (used - ids)
    for s in p.source_data_files:
        for f in str(s).split(";"):
            f = f.strip()
            if f:
                assert (ROOT / f).exists(), f
    # existing figure files that are present must be valid nonempty paths
    for s in p.existing_figure_files:
        if "none" in str(s).lower():
            continue
        for f in str(s).split(";"):
            f = f.strip()
            if f:
                assert (ROOT / f).exists(), f


def test_methods_provenance_checklist_required_items():
    # Read frozen source data or metrics from the project root.
    p = pd.read_csv(MAIN / "methods_provenance_checklist_v01.csv", keep_default_na=False)
    assert list(p.columns) == ["item", "source_file", "status", "missing_information", "manuscript_section"]
    assert len(p) >= 30
    text = " ".join(p.item.astype(str)).lower()
    for term in ["equations", "encoder", "graph", "anisotropic", "affinity", "dapc", "aggregation", "preprocessing",
                 "panels", "cohort", "patient_section", "label", "evaluation_units", "statistics",
                 "multiplicity", "seeds", "software", "data_accessions", "code_availability"]:
        assert term in text, term
    for s in p.source_file:
        for f in str(s).split(";"):
            f = f.strip()
            if f and not (ROOT / f).exists():
                raise AssertionError(f)
    assert (p.status == "missing").any()
    assert "probability_calibration_analysis" in set(p.item)


def test_reviewer_audit_covers_all_12_mandatory_attacks():
    text = (MAIN / "reviewer_attack_audit_v01.md").read_text()
    for key in ["A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09", "A10", "A11", "A12"]:
        assert key in text
    for phrase in ["published spatial-domain", "learnable", "K=4", "marker", "pathology labels", "patient",
                   "AUPRC", "calibration", "tau", "simulation", "wet-lab", "licence"]:
        assert phrase.lower() in text.lower(), phrase
    assert "Disposition" in text and "Severity" in text


def test_protected_old_files_unchanged():
    expected = {
        "manuscript/main/manuscript_outline.md": "da1bb78681c6a904641247e60f4a657f699d9928c32033c2131e0e47b85b7efc",
        "docs/reviewer_attack_log.md": "523dd48d3a9b61af3d9184205c71499d4bd9dc052e2e1a628791027501c13cd3",
    }
    for f, h in expected.items():
        assert hashlib.sha256((ROOT / f).read_bytes()).hexdigest() == h, f


def test_manifest_and_report_present_and_hashes_verify():
    # Read frozen source data or metrics from the project root.
    m = pd.read_csv(ROOT / "results" / "OUTPUT_MANIFEST.csv")
    assert len(m) >= 198
    bad = []
    for f, h in zip(m.file, m.sha256):
        if hashlib.sha256((ROOT / f).read_bytes()).hexdigest() != h:
            bad.append(f)
    assert not bad, bad[:5]
    for f in ["manuscript/main/claim_evidence_ledger_v01.csv", "manuscript/main/manuscript_architecture_v01.md",
              "manuscript/main/figure_table_plan_v01.csv", "manuscript/main/reviewer_attack_audit_v01.md",
              "manuscript/main/methods_provenance_checklist_v01.csv", "reports/writing_audit_v01/RUN_REPORT.md"]:
        assert f in set(m.file), f
        assert (ROOT / f).exists()
