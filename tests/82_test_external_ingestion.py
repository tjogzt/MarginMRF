# Purpose: Test external ingestion (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("exp010_ingestion", ROOT / "scripts" / "22_ingest_external_cohorts.py")
ing = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ing)


def test_visium_hex_offsets_six_neighbours_and_100um_spacing():
    center = ing.visium_xy(20, 30)
    nbrs = ing.hex_neighbors(20, 30)
    assert len(nbrs) == 6
    assert len(set(nbrs)) == 6
    distances = []
    for r, c in nbrs:
        x, y = ing.visium_xy(r, c)
        distances.append(math.hypot(x - center[0], y - center[1]))
    assert all(abs(d - 100.0) < 1e-6 for d in distances)
    # opposite pairs are symmetric and each offset pair has a 60-degree-looking hex layout
    assert all((20 - dr, 30 - dc) in nbrs for dr, dc in ing.HEX_OFFSETS)


def test_unknown_annotation_maps_blank_with_unmapped_requires_amendment():
    lab, status, basis = ing.classify_annotation("CRC_CMS_Valdeolivas2024", "mystery_histology")
    assert lab is None
    assert status == "UNMAPPED_REQUIRES_AMENDMENT"
    assert "lead amendment" in basis.lower()
    # also unknown for breast and OSCC
    for cohort in ("BREAST_Wu2021", "OSCC_Arora2023"):
        lab, status, _ = ing.classify_annotation(cohort, "totally_unknown_category")
        assert lab is None and status == "UNMAPPED_REQUIRES_AMENDMENT"


def test_archive_path_traversal_is_rejected(tmp_path):
    with pytest.raises(ValueError):
        ing.safe_extract_path(tmp_path, "../escape.txt")
    with pytest.raises(ValueError):
        ing.safe_extract_path(tmp_path, "a/../../escape.txt")
    with pytest.raises(ValueError):
        ing.safe_extract_path(tmp_path, "/etc/passwd")
    # a normal nested path is accepted and stays under the extraction root
    p = ing.safe_extract_path(tmp_path, "good/member.txt")
    assert p == (tmp_path / "good" / "member.txt").resolve()


def test_manifest_parser_refuses_nonapproved_and_wrong_totals():
    good = [{"approval_status": "APPROVED", "file_size": "5"},
            {"approval_status": "APPROVED", "file_size": "7"}]
    assert ing.validate_manifest_rows(good, expected_rows=2, expected_total=12) == 12
    bad = [{"approval_status": "APPROVED", "file_size": "5"},
           {"approval_status": "PENDING_LEAD_APPROVAL", "file_size": "7"}]
    with pytest.raises(ValueError):
        ing.validate_manifest_rows(bad, expected_rows=2, expected_total=12)
    with pytest.raises(ValueError):
        ing.validate_manifest_rows(good, expected_rows=2, expected_total=13)
    with pytest.raises(ValueError):
        ing.validate_manifest_rows(good, expected_rows=3, expected_total=12)
