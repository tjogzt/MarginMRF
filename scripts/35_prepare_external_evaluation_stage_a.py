#!/usr/bin/env python3
# Purpose: Prepare external evaluation stage a (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK012 Stage A: OSCC Supplementary Table 1 / GEO characteristics, CRC mapping v02,
label crosswalk v02 and eligibility recomputation per label set (no outcomes)."""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import fitz
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CANON = ROOT / "data" / "interim" / "external_v01"
OUT = ROOT / "results" / "metrics"
EXP = ROOT / "experiments" / "EXP011_external_evaluation"
PDF = ROOT / "data" / "raw" / "OSCC_Arora2023" / "41467_2023_40271_MOESM1_ESM.pdf"
PDF_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-40271-4/MediaObjects/41467_2023_40271_MOESM1_ESM.pdf"
HEX_OFFSETS = [(-1,-1),(-1,1),(0,-2),(0,2),(1,-1),(1,1)]
THR = {"n_labelled": 100, "n_pos": 20, "n_neg": 20, "n_boundary_edges": 10}
COHORTS = ["OSCC_Arora2023", "CRC_CMS_Valdeolivas2024", "BREAST_Wu2021"]
LABEL_SETS = ["primary", "S1", "S2", "S3"]

# CRC mapping to publication sample labels (amendment02 §1, Valdeolivas Table 1)
CRC_PUBLICATION_LABEL = {
    "A551763": "S1_Cec", "A595688": "S2_Col_R", "A416371": "S3_Col_R",
    "A120838": "S4_Col_Sig", "A121573": "S5_Rec", "A938797": "S6_Rec",
    "A798015": "S7_Rec/Sig",
}


def parse_oscc_supplementary_table1():
    doc = fitz.open(PDF)
    if doc.page_count < 2:
        raise AssertionError("Supplementary Table 1 page missing")
    toks = [x.strip() for x in doc[1].get_text().split("\n") if x.strip()]
    starts = [i for i in range(26, len(toks)-1)
              if re.fullmatch(r"(?:S)?\d+", toks[i]) and re.fullmatch(r"P\d+", toks[i+1])]
    if len(starts) != 12:
        raise AssertionError(f"expected 12 Supplementary Table 1 sample rows, got {len(starts)}")
    ALC = {"Mod", "Heavy", "Previous", "Never", "Light"}
    STAGE = {"I", "II", "IVA", "IVB"}
    CAT = {"Yes", "No", "N/A"}
    rows = []
    for k, st in enumerate(starts):
        en = starts[k+1] if k+1 < len(starts) else len(toks)
        block = toks[st:en]
        sraw = block[0]; patient = block[1]; rest = block[2:]
        ai = next(j for j,t in enumerate(rest) if t.endswith("Drinker"))
        ast = ai - 1 if ai > 0 and rest[ai-1] in ALC else ai
        smoker = " ".join(rest[:ast]); alcohol = " ".join(rest[ast:ai+1])
        si = next(j for j in range(ai+1, len(rest)) if rest[j] in STAGE)
        therapy = " ".join(rest[ai+1:si]); stage = rest[si]
        phen = rest[si+1]; tnm = rest[si+2]
        di = next(j for j in range(si+3, len(rest)) if rest[j].endswith("diff"))
        diff = " ".join(rest[si+3:di+1]); cats = rest[di+1:di+5]
        if len(cats) != 4 or not all(c in CAT for c in cats):
            raise AssertionError(f"categorical fields parse failed {sraw}: {cats}")
        age = rest[-1]
        if not re.fullmatch(r"\d+-\d+", age):
            raise AssertionError(f"age parse failed {sraw}: {age}")
        site = " ".join(rest[di+5:-1])
        snum = int(re.sub(r"\D", "", sraw))
        rows.append({
            "section_id": f"sample_{snum}", "sample_label_raw": sraw,
            "sample_label_normalized": f"S{snum}", "patient_id": patient,
            "smoker_status": smoker, "alcohol_consumption": alcohol, "therapy": therapy,
            "stage": stage, "phenotype": phen, "tnm_staging": tnm,
            "differentiation": diff, "extracapsular_spread": cats[0],
            "lymphovascular_invasion": cats[1], "perineural_invasion": cats[2],
            "bone_invasion": cats[3], "tumor_site": site, "age_range": age,
            "source_pdf": PDF.name, "source_page": "2",
            "notes": ("PDF rendered sample label as '7'; canonical sample_7; exact raw label retained"
                      if sraw == "7" else "extracted from Supplementary Table 1 (page 2)"),
        })
    df = pd.DataFrame(rows)
    if df.section_id.nunique() != 12 or df.patient_id.nunique() != 10:
        raise AssertionError("OSCC Supplementary Table 1 structure is not 12 sections -> 10 patients")
    if df.section_id.tolist() != [f"sample_{i}" for i in range(1,13)]:
        raise AssertionError("unexpected OSCC sample order in Supplementary Table 1")
    return df


def fetch_geo_characteristics():
    # get GSM accessions and sample titles from the GDS summary
    j = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                     params={"db":"gds","id":"200208253","retmode":"json"}, timeout=60).json()
    ss = j["result"]["200208253"]["samples"]
    pairs = sorted([(int(x["title"].split("_")[1]), x["accession"], x["title"]) for x in ss])
    if len(pairs) != 12:
        raise AssertionError(f"GEO sample count !=12: {len(pairs)}")
    rows = []
    for n, gsm, title in pairs:
        r = requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",
                         params={"acc": gsm, "targ":"self", "form":"text", "view":"brief"}, timeout=30)
        if r.status_code != 200:
            raise AssertionError("GEO GSM fetch failed " + gsm)
        lines = r.text.replace("\r", "").splitlines()
        chars = [l.split(" = ", 1)[1] for l in lines if l.startswith("!Sample_characteristics_ch1 =")]
        parsed = {}
        for c in chars:
            if ": " in c:
                k, v = c.split(": ", 1); parsed[k.strip().lower()] = v.strip()
        keys = sorted(parsed)
        rows.append({
            "cohort_id": "OSCC_Arora2023", "section_id": f"sample_{n}",
            "gsm_accession": gsm, "sample_title": title,
            "stage": parsed.get("stage", ""), "tissue": parsed.get("tissue", ""),
            "library_preparation": parsed.get("library preparation", ""),
            "characteristic_keys": ";".join(keys),
            "patient_related_characteristic_found": "yes" if any("patient" in k for k in keys) else "no",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + gsm + ";form=text;view=brief",
            "retrieved_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        })
    return pd.DataFrame(rows)


def write_oscc_mapping_and_geo():
    tab = parse_oscc_supplementary_table1()
    # Write deterministic output table for provenance tracking.
    tab.to_csv(OUT / "EXP011_oscc_supplementary_table1_v01.csv", index=False)
    geo = fetch_geo_characteristics()
    geo.to_csv(OUT / "EXP011_oscc_geo_characteristics_v01.csv", index=False)
    prov = tab[["section_id", "sample_label_raw", "patient_id", "source_pdf", "source_page"]].copy()
    prov.insert(0, "cohort_id", "OSCC_Arora2023")
    prov["mapping_source"] = "Arora et al. Nat Commun 2023 Supplementary Information (MOESM1 PDF), Supplementary Table 1, page 2"
    prov["mapping_status"] = "VERIFIED_FROM_PUBLICATION_TABLE"
    prov["verification_note"] = "12 sample rows -> 10 patient IDs; P7 spans sample_7/sample_8, P8 spans sample_9/sample_10; GEO sample characteristics contain no patient field"
    # Write deterministic output table for provenance tracking.
    prov.to_csv(OUT / "EXP011_oscc_mapping_provenance_v01.csv", index=False)
    return tab, geo


def build_patient_map_v02(oscc_tab):
    # Read frozen source data or metrics from the project root.
    old = pd.read_csv(OUT / "EXP010_patient_section_map_v01.csv", dtype=str, keep_default_na=False)
    new = old.copy()
    oscc_map = dict(zip(oscc_tab["section_id"], oscc_tab["patient_id"]))
    new["source_sample_label"] = ""
    new["sample_status"] = "TUMOUR_SAMPLE"
    new["verification_detail"] = ""
    for i, r in new.iterrows():
        cid, sid = r["cohort_id"], r["section_id"]
        if cid == "OSCC_Arora2023":
            pid = oscc_map[sid]
            new.at[i, "patient_id"] = pid
            new.at[i, "mapping_status"] = "VERIFIED_FROM_PUBLICATION_TABLE"
            new.at[i, "mapping_source"] = "Arora et al. Nat Commun 2023 Supplementary Table 1 (MOESM1 p2) sample-to-patient mapping"
            new.at[i, "verification_detail"] = "Supplementary Table 1: " + sid + " -> " + pid + "; 12 samples, 10 unique patients"
            new.at[i, "source_sample_label"] = sid
            new.at[i, "notes"] = "patient mapping now verified from Supplementary Table 1; patient-level evaluation supported; do not call sections patients"
        elif cid == "CRC_CMS_Valdeolivas2024":
            pid = r["patient_id"]
            if pid not in CRC_PUBLICATION_LABEL:
                raise AssertionError("unknown CRC patient " + pid)
            new.at[i, "mapping_status"] = "VERIFIED_FROM_PUBLICATION_TABLE"
            new.at[i, "mapping_source"] = "Valdeolivas et al. 2024 Table 1: seven A-numbers = seven patient samples; two serial sections per patient"
            new.at[i, "source_sample_label"] = CRC_PUBLICATION_LABEL[pid]
            new.at[i, "verification_detail"] = pid + " -> " + CRC_PUBLICATION_LABEL[pid] + "; two serial sections per patient"
            if pid == "A798015":
                new.at[i, "sample_status"] = "NON_NEOPLASTIC_SAMPLE_NO_ELIGIBLE_SECTION"
                new.at[i, "notes"] = "A798015 (S7) is non-neoplastic tissue by design (Table 1 diagnosis); not a failed tumour section; excluded from tumour-boundary patient summaries and not fitted for boundary evaluation"
            else:
                new.at[i, "notes"] = "tumour patient (Table 1); two serial sections averaged patient-first in TASK012"
        else:  # breast
            new.at[i, "mapping_status"] = "VERIFIED_FROM_FILE_METADATA"
            new.at[i, "mapping_source"] = "metadata.tar.gz per-spot metadata column patientid"
            new.at[i, "source_sample_label"] = sid
            new.at[i, "verification_detail"] = "patientid from metadata; one section per patient"
    cols = ["cohort_id","patient_id","section_id","source_sample_name","mapping_source","mapping_status",
            "source_sample_label","sample_status","verification_detail","notes"]
    new = new[cols]
    # Write deterministic output table for provenance tracking.
    new.to_csv(OUT / "EXP011_patient_section_map_v02.csv", index=False)
    return new


# ---- crosswalk v02 ---------------------------------------------------------
def norm_ann(x):
    return str(x).strip().lower()


def build_crosswalk_v02():
    # Read frozen source data or metrics from the project root.
    v = pd.read_csv(OUT / "EXP010_label_vocabulary_v01.csv", dtype=str, keep_default_na=False)
    if len(v) != 73:
        raise AssertionError("vocab v01 is not 73 rows")
    # Primary decisions after amendment02 (all v01 UNMAPPED resolved).
    OSCC_NEG = {"lymphocyte negative stroma","lymphocyte positive stroma","muscle","glandular stroma",
                "keratin","lymphocyte positive muscles","non-cancerous mucosa","artery/vein"}
    OSCC_ART = {"artifact","cautery","fold","edge effects"}
    CRC_MIXED = {"tumor&stroma_ic med to high","tumor&stroma","tumor&stroma ic med to high","tumor&stroma_ic low"}
    BREAST_NEG = {"stroma","lymphocytes","normal glands + lymphocytes","normal + stroma + lymphocytes",
                  "stroma + adipose tissue","adipose tissue","tls","normal duct"}
    BREAST_MIXED = {"invasive cancer + stroma + lymphocytes","invasive cancer + stroma",
                    "invasive cancer + lymphocytes","invasive cancer + adipose tissue + lymphocytes",
                    "cancer trapped in lymphocyte aggregation"}
    # S1 negative sets frozen in amendment02 §5.
    # CRC: strictly stroma-prefixed categories plus connective tissue_1/2/3/4/6.
    # IC aggregate categories are immune aggregates and remain excluded under S1 even when
    # their name contains stroma/muscularis.
    def in_s1_negative(cid, n):
        if cid == "OSCC_Arora2023":
            return n in {"lymphocyte negative stroma", "lymphocyte positive stroma", "glandular stroma"}
        if cid == "CRC_CMS_Valdeolivas2024":
            if n.startswith("stroma_") or n.startswith("stroma "):
                return True
            return n in {"connective tissue_1_edema", "connective tissue_2_fibroblastic_ic low",
                         "connective tissue_3_fibroblastic_ic med", "connective tissue_4_muscularis_ic low",
                         "connective tissue_6_hemosiderin?"}
        if cid == "BREAST_Wu2021":
            return n in {"stroma", "stroma + adipose tissue"}
        raise AssertionError(cid)

    def primary_v02(cid, n):
        if n == "": return None, "EXCLUDED_UNANNOTATED"
        if cid == "OSCC_Arora2023":
            if n == "scc": return 1, "MAPPED_POSITIVE"
            if n in OSCC_NEG: return 0, "MAPPED_NEGATIVE"
            if n in OSCC_ART: return None, "EXCLUDED_ARTIFACT"
            raise AssertionError("unmapped OSCC primary " + repr(n))
        if cid == "CRC_CMS_Valdeolivas2024":
            if n == "tumor": return 1, "MAPPED_POSITIVE"
            if n == "exclude": return None, "EXCLUDED_ANNOTATOR"
            if n in CRC_MIXED: return None, "EXCLUDED_MIXED"
            return 0, "MAPPED_NEGATIVE"
        if cid == "BREAST_Wu2021":
            if n == "invasive cancer": return 1, "MAPPED_POSITIVE"
            if n in BREAST_NEG: return 0, "MAPPED_NEGATIVE"
            if n == "dcis": return None, "EXCLUDED_DCIS_PRIMARY"
            if n == "artefact": return None, "EXCLUDED_ARTIFACT"
            if n in ("uncertain","necrosis"): return None, "EXCLUDED_UNDETERMINED"
            if n in ("na",""): return None, "EXCLUDED_UNANNOTATED"
            if n in BREAST_MIXED: return None, "EXCLUDED_MIXED"
            raise AssertionError("unmapped breast primary " + repr(n))
        raise AssertionError(cid)
    out = []
    for _, r in v.iterrows():
        cid = r["cohort_id"]; raw = r["annotation_raw"]; n = norm_ann(raw)
        pl, ps = primary_v02(cid, n)
        # S1: positive as primary; negative restricted to S1_NEG; all other non-positive categories excluded
        if pl == 1:
            s1l, s1s = 1, "MAPPED_POSITIVE"
        elif pl == 0:
            s1l, s1s = (0, "MAPPED_NEGATIVE") if in_s1_negative(cid, n) else (None, "EXCLUDED_NOT_S1_NEGATIVE_SET")
        else:
            s1l, s1s = None, ps
        # S2: mixed tumour-containing categories become positive (same as primary for OSCC);
        # all other decisions unchanged.
        if pl == 1: s2l, s2s = 1, "MAPPED_POSITIVE"
        elif ps == "EXCLUDED_MIXED": s2l, s2s = 1, "MAPPED_POSITIVE_MIXED_AS_TUMOUR"
        elif pl == 0: s2l, s2s = 0, "MAPPED_NEGATIVE"
        else: s2l, s2s = None, ps
        # S3: DCIS becomes positive; mixed remains excluded; other primary decisions unchanged.
        if pl == 1: s3l, s3s = 1, "MAPPED_POSITIVE"
        elif ps == "EXCLUDED_DCIS_PRIMARY": s3l, s3s = 1, "MAPPED_POSITIVE_DCIS_AS_TUMOUR"
        elif pl == 0: s3l, s3s = 0, "MAPPED_NEGATIVE"
        else: s3l, s3s = None, ps
        basis = "amendment02 v02 crosswalk (primary: v01 + amendment02 §§2-3; S1/S2/S3 per amendment02 §5)"
        out.append({
            "cohort_id": cid, "annotation_raw": raw, "annotation_norm": n,
            "n_spots": int(r["n_spots"]), "n_sections": int(r["n_sections"]),
            "primary_label": pl, "primary_status": ps,
            "S1_label": s1l, "S1_status": s1s,
            "S2_label": s2l, "S2_status": s2s,
            "S3_label": s3l, "S3_status": s3s, "protocol_basis": basis,
        })
    cw = pd.DataFrame(out)
    # explicit zero-unmapped assertion in every label/status field
    for col in ["primary_status","S1_status","S2_status","S3_status"]:
        if cw[col].str.contains("unmapped", case=False, na=False).any():
            raise AssertionError("unmapped category remains in " + col)
    for col in ["primary_label","S1_label","S2_label","S3_label"]:
        cw[col] = pd.to_numeric(cw[col], errors="coerce").astype("Int64")
    # Write deterministic output table for provenance tracking.
    cw.to_csv(OUT / "EXP011_label_crosswalk_v02.csv", index=False)
    return cw


def load_spots_all():
    parts = []
    for cid in COHORTS:
        for d in sorted((CANON / cid).iterdir()):
            if not d.is_dir() or not (d / "spots.csv").is_file(): continue
            # Read frozen source data or metrics from the project root.
            sp = pd.read_csv(d / "spots.csv", dtype={"annotation_raw":"str"}, keep_default_na=False)
            sp["cohort_id"] = cid; parts.append(sp)
    return pd.concat(parts, ignore_index=True)


def hex_edges_for_labels(sp, raw2label):
    """Return (edge_i, edge_j) as positional arrays among labelled fit spots of a section."""
    lab = np.array([raw2label.get(a, None) for a in sp["annotation_raw"].astype(str)], dtype=object)
    valid = sp["fit_included"].astype(int).to_numpy() == 1
    lab = np.array([ (int(x) if (x is not None and x != "" and x == x) else -1) for x in lab], dtype=np.int64)
    pos = {}
    for i, (r,c) in enumerate(zip(sp["array_row"].astype(int), sp["array_col"].astype(int))):
        pos[(int(r), int(c))] = i
    labset = {i for k,i in pos.items() if valid[i] and lab[i] >= 0}
    edges = set()
    for (r,c), i in pos.items():
        if i not in labset: continue
        for dr,dc in HEX_OFFSETS:
            j = pos.get((r+dr,c+dc))
            if j is None or j not in labset: continue
            if i < j and lab[i] != lab[j]: edges.add((i,j))
    return edges, lab, valid


def recompute_eligibility(cw, pmap):
    # lookup: (cohort, annotation_raw) -> int or None for each label set
    maps = {}
    for ls in LABEL_SETS:
        key = "primary_label" if ls == "primary" else f"{ls}_label"
        maps[ls] = {}
        for _, r in cw.iterrows():
            v = r[key]
            maps[ls][(r.cohort_id, r.annotation_raw)] = None if pd.isna(v) else int(v)
    rows = []
    spots_all = load_spots_all()
    for cid in COHORTS:
        for sid in sorted(spots_all.loc[spots_all.cohort_id==cid, "section_id"].unique()):
            sp = spots_all[(spots_all.cohort_id==cid)&(spots_all.section_id==sid)].reset_index(drop=True)
            pm = pmap[(pmap.cohort_id==cid)&(pmap.section_id==sid)].iloc[0]
            pid = pm.patient_id
            for ls in LABEL_SETS:
                raw2lab = {a: maps[ls].get((cid, str(a)), None) for a in sp["annotation_raw"].astype(str).unique()}
                vals = np.array([raw2lab.get(a, None) for a in sp["annotation_raw"].astype(str)], dtype=object)
                numeric = np.array([v if v in (0,1) else -1 for v in vals], dtype=np.int64)
                fit = sp["fit_included"].astype(int).to_numpy() == 1
                lab = numeric[fit]
                npos = int((lab==1).sum()); nneg = int((lab==0).sum()); nlab=npos+nneg
                edges,_ ,_ = hex_edges_for_labels(sp, raw2lab)
                ne = len([e for e in edges])
                reasons=[]
                if nlab < THR["n_labelled"]: reasons.append("n_labelled<100")
                if npos < THR["n_pos"]: reasons.append("n_pos<20")
                if nneg < THR["n_neg"]: reasons.append("n_neg<20")
                if ne < THR["n_boundary_edges"]: reasons.append("n_boundary_edges<10")
                rows.append({"cohort_id":cid, "section_id":sid, "patient_id":pid, "label_set":ls,
                             "n_labelled":nlab, "n_pos":npos, "n_neg":nneg,
                             "n_boundary_edges":ne, "eligible":"yes" if not reasons else "no",
                             "reason":";".join(reasons)})
    el = pd.DataFrame(rows)
    # Write deterministic output table for provenance tracking.
    el.to_csv(OUT / "EXP011_eligibility_v01.csv", index=False)
    return el


def main():
    OUT.mkdir(parents=True, exist_ok=True); EXP.mkdir(parents=True, exist_ok=True)
    tab, geo = write_oscc_mapping_and_geo()
    pmap = build_patient_map_v02(tab)
    cw = build_crosswalk_v02()
    el = recompute_eligibility(cw, pmap)
    print("OSCC Supplementary Table1:", len(tab), "rows; patients", tab.patient_id.nunique())
    print("OSCC GEO characteristics:", len(geo), "rows; patient field found", geo.patient_related_characteristic_found.unique().tolist())
    print("crosswalk rows", len(cw), "status cols zero UNMAPPED")
    # expected checks
    chk = {}
    b = el[el.cohort_id=="BREAST_Wu2021"]
    chk["breast_primary_eligible"] = int((b[b.label_set=="primary"].eligible=="yes").sum())
    chk["breast_primary_ids"] = b[(b.label_set=="primary")&(b.eligible=="yes")].section_id.tolist()
    chk["breast_S2_eligible"] = int((b[b.label_set=="S2"].eligible=="yes").sum())
    c = el[el.cohort_id=="CRC_CMS_Valdeolivas2024"]
    chk["crc_primary_eligible_sections"] = int((c[c.label_set=="primary"].eligible=="yes").sum())
    cp = c[(c.label_set=="primary")&(c.eligible=="yes")].patient_id.nunique()
    chk["crc_primary_eligible_patients"] = int(cp)
    o = el[el.cohort_id=="OSCC_Arora2023"]
    chk["oscc_primary_eligible"] = int((o[o.label_set=="primary"].eligible=="yes").sum())
    chk["oscc_patients"] = int(o.patient_id.nunique())
    print("CHECKS", json.dumps(chk))
    expected_ok = (chk["breast_primary_eligible"]==1 and chk["breast_primary_ids"]==["CID4535"]
                   and chk["breast_S2_eligible"]==6 and chk["crc_primary_eligible_sections"]==12
                   and chk["crc_primary_eligible_patients"]==6 and chk["oscc_primary_eligible"]==12
                   and chk["oscc_patients"]==10)
    if not expected_ok:
        raise AssertionError("Stage A expected eligibility/mapping checks failed: "+json.dumps(chk))
    # report all label sets summary for context
    print(el.groupby(["cohort_id","label_set"]).eligible.value_counts().unstack(fill_value=0).to_string())
    (EXP / "stage_a_validation_v01.json").write_text(json.dumps({"checks": chk, "expected_ok": expected_ok}, indent=2)+"\n")
    print("STAGE_A_OK")

if __name__ == "__main__":
    main()
