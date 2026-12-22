#!/usr/bin/env python3
# Purpose: Build claim map v01 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Build manuscript_claim_map_v01.csv from paragraph anchors and ledger claim IDs."""
from __future__ import annotations
import csv, json, re
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
CFG = json.loads(r'''{"CID": {"P-ABS-01": ["SIM-01", "ANISO-01", "ANISO-02", "ANISO-03", "ANISO-04", "SIM-05", "HER-01", "ABS-01", "ABS-02", "ABS-03", "ABS-09", "ABS-05", "ANISO-07", "ANISO-08", "CBEST-01", "CBEST-02", "ABS-06", "TRANSPORT-01", "TRANSPORT-02", "MOD-05", "EXP15-01", "EXP15-06", "WORD-07", "WORD-02"], "P-R1-01": ["SIM-01"], "P-R1-02": ["ANISO-01", "ANISO-02", "ANISO-03", "ANISO-04", "ANISO-05"], "P-R1-03": ["QINIT-03", "SIM-04", "QINIT-05"], "P-R1-04": ["SIM-06"], "P-R2-01": ["HER-01", "SIM-05", "ANISO-06"], "P-R2-02": ["ANISO-09", "HER-02"], "P-R2-03": ["BASE-01", "BASE-02", "HER-03"], "P-R2-04": ["HER-01", "SIM-05", "ANISO-06", "ANISO-09", "BASE-02", "HER-03"], "P-R3-01": ["ABS-01", "ABS-02", "ABS-03", "QINIT-01", "ANISO-08", "ABS-07", "ABS-05", "CBEST-02"], "P-R3-02": ["ABS-01", "ABS-02", "ABS-03", "ABS-09"], "P-R3-03": ["ABS-05", "CBEST-01", "ABS-06", "CBEST-02", "BASE-03", "BASE-04"], "P-R3-04": ["ANISO-07", "ANISO-08", "ANISO-10", "QINIT-01", "QINIT-02"], "P-R3-05": ["ABS-05", "ABS-09", "CBEST-01", "CBEST-02", "ANISO-07", "ANISO-08", "BASE-03", "BASE-04"], "P-R4-01": ["SIM-08", "TRANSPORT-01", "TRANSPORT-02", "TRANSPORT-03", "SIM-09", "TRANSPORT-04"], "P-R4-02": ["MOD-01", "MOD-02", "MOD-03", "MOD-04", "MOD-05"], "P-R4-03": ["EXP14-01", "EXP14-02", "EXP14-03", "EXP14-04", "EXP14-05", "EXP14-06", "EXP14-07"], "P-R4-04": ["EXP15-01", "EXP15-02", "EXP15-03", "EXP15-04", "EXP15-05", "EXP15-06"], "P-R4-05": ["TAU-01", "TAU-03", "TAU-04", "TAU-05", "TAU-06", "TAU-07", "HER-04"], "P-R4-06": ["SIM-08", "TRANSPORT-01", "TRANSPORT-03", "MOD-01", "MOD-05", "EXP14-04", "EXP14-06", "EXP15-01", "EXP15-03", "EXP15-06"], "P-DISC-01": ["SIM-01", "ANISO-01", "ANISO-02", "ANISO-03", "ANISO-04", "SIM-05", "ABS-09", "ABS-05", "ABS-06", "ANISO-07", "ANISO-08"], "P-DISC-03": ["ABS-06", "CBEST-02", "BASE-03", "BASE-04", "HER-03", "QINIT-02"], "P-DISC-04": ["TRANSPORT-01", "SIM-08", "MOD-01", "MOD-05", "EXP14-03", "EXP14-04", "EXP15-01", "EXP15-03", "EXP15-04", "EXP15-06", "TAU-01", "TAU-04", "TAU-07"], "P-DISC-05": ["WORD-07", "WORD-02", "ABS-09"], "P-METH-02": ["SIM-01"], "P-METH-03": ["SIM-01"], "P-METH-04": ["HER-01"], "P-METH-06": ["ABS-01", "ABS-02", "ABS-03", "ABS-07"], "P-METH-08": ["ABS-01", "ABS-02", "ABS-03", "ABS-05"], "P-METH-09": ["WORD-01"], "P-METH-10": ["WORD-01"], "P-METH-11": ["WORD-01", "SIM-03"], "P-METH-12": ["ANISO-01", "ANISO-02", "ANISO-03", "ANISO-04"], "P-METH-13": ["SIM-03", "QINIT-01"], "P-METH-14": ["WORD-02"], "P-METH-15": ["SIM-04"], "P-METH-16": ["BASE-01", "BASE-02", "BASE-03", "BASE-04"], "P-METH-17": ["MOD-01"], "P-METH-18": ["SIM-08", "SIM-09", "TRANSPORT-04", "EXP14-01", "EXP14-02", "EXP14-03", "EXP14-04", "EXP14-05", "EXP15-01", "EXP15-02", "EXP15-03"], "P-METH-19": ["MOD-01", "HER-04", "TAU-01", "TAU-03", "TAU-04", "TAU-05", "TAU-06", "TAU-07"], "P-LIM-01": ["ABS-01", "ABS-02", "ABS-03", "HER-01", "ABS-07", "WORD-07", "WORD-02"], "P-LIM-02": ["HER-01", "TAU-06", "TAU-07", "MOD-01", "CBEST-02", "ABS-05"], "P-LIM-03": ["WORD-07", "WORD-02", "ABS-09"], "P-R1-05": ["SCORE-01", "SCORE-02", "SCORE-03", "PANEL-01", "PANEL-02", "PANEL-03", "PANEL-04"]}, "LIT": {"P-INT-02": ["xun2023cottrazm", "zang2026tuscan", "li2026synora", "feng2023spiat", "lou2025stlvg"], "P-INT-03": ["zhao2021bayesspace", "hu2021spagcn", "dong2022stagate", "long2023graphst", "singhal2024banksy", "varrone2024cellcharter", "birk2025nichecompass", "kang2025benchmark", "hu2024benchmark", "descoeudres2026benchmark"], "P-DISC-02": ["xun2023cottrazm", "zang2026tuscan", "li2026synora", "feng2023spiat", "lou2025stlvg", "kang2025benchmark", "hu2024benchmark", "descoeudres2026benchmark"], "P-METH-04": ["andersson2021her2st"], "P-METH-06": ["arora2023oscc", "valdeolivas2024crc", "wu2021breast"], "P-METH-09": ["zhang2001hmrf"], "P-METH-11": ["besag1974mrf", "jordan1999meanfield"], "P-METH-12": ["chen2019anisotropic"], "P-METH-14": ["potts1952potts", "geman1984gibbs"]}, "EXTRA": {"P-METH-01": "docs/tasks/TASK017_literature_positioning_and_draft_v01.md; docs/literature/related_work_audit_v01.md", "P-METH-02": "src/marginmrf/03_tissue_margin_simulator.py; configs/EXP008_config_v01.json; scripts/19_run_boundary_score_factorial.py", "P-METH-03": "src/marginmrf/03_tissue_margin_simulator.py; configs/EXP008_config_v01.json; scripts/19_run_boundary_score_factorial.py", "P-METH-04": "src/marginmrf/06_her2st_graph_helpers.py; configs/EXP006_config_v01.json; configs/EXP008_config_v01.json; experiments/EXP006_her2st_pilot/RUN_REPORT.md; results/metrics/EXP008_her2st_metrics.csv", "P-METH-05": "src/marginmrf/02_boundary_score_constructions.py; src/marginmrf/01_marginmrf_mean_field_model.py; configs/EXP006_config_v01.json; configs/EXP008_config_v01.json", "P-METH-06": "configs/EXP011_config_v01.json; results/metrics/EXP011_eligibility_v01.csv; results/metrics/EXP011_patient_section_map_v02.csv; docs/decisions/EXTERNAL_EVALUATION_PROTOCOL_v01_amendment02_20261220.md; data/metadata/dataset_registry.csv", "P-METH-07": "src/marginmrf/02_boundary_score_constructions.py; configs/EXP011_config_v01.json", "P-METH-08": "scripts/34_run_external_cohort_evaluation.py; configs/EXP011_config_v01.json; experiments/EXP011_external_evaluation/RUN_REPORT.md", "P-METH-09": "src/marginmrf/01_marginmrf_mean_field_model.py; src/marginmrf/02_boundary_score_constructions.py; configs/EXP008_config_v01.json", "P-METH-10": "src/marginmrf/01_marginmrf_mean_field_model.py; src/marginmrf/02_boundary_score_constructions.py; configs/EXP008_config_v01.json; configs/EXP011_config_v01.json", "P-METH-11": "src/marginmrf/01_marginmrf_mean_field_model.py; configs/EXP008_config_v01.json; configs/EXP011_config_v01.json", "P-METH-12": "src/marginmrf/01_marginmrf_mean_field_model.py; configs/EXP008_config_v01.json; configs/EXP011_config_v01.json", "P-METH-13": "src/marginmrf/01_marginmrf_mean_field_model.py; configs/EXP008_config_v01.json; configs/EXP011_config_v01.json", "P-METH-14": "scripts/19_run_boundary_score_factorial.py; configs/EXP008_config_v01.json; configs/EXP011_config_v01.json", "P-METH-15": "scripts/19_run_boundary_score_factorial.py; configs/EXP008_config_v01.json; configs/EXP011_config_v01.json", "P-METH-16": "scripts/19_run_boundary_score_factorial.py; scripts/34_run_external_cohort_evaluation.py; results/metrics/EXP007_her2st_baselines_summary.csv", "P-METH-17": "scripts/19_run_boundary_score_factorial.py; scripts/34_run_external_cohort_evaluation.py; configs/EXP011_config_v01.json", "P-METH-18": "configs/EXP009_config_v01.json; configs/EXP014_config_v01.json; configs/EXP015_config_v01.json; scripts/37_run_truth_sign_snr_scan.py; scripts/38_summarise_truth_sign_flip_surface.py; scripts/39_run_affinity_mismatch_scan.py; scripts/40_summarise_affinity_mismatch.py", "P-METH-19": "configs/EXP013_config_v01.json; configs/EXP014_config_v01.json; configs/EXP004_config_v01.json; src/marginmrf/07_tau_estimators.py; scripts/13_run_tau_profile_estimators.py", "P-METH-20": "configs/EXP008_config_v01.json; configs/EXP011_config_v01.json; configs/EXP013_config_v01.json; configs/EXP014_config_v01.json; configs/EXP015_config_v01.json; src/marginmrf/01_marginmrf_mean_field_model.py; src/marginmrf/02_boundary_score_constructions.py; results/OUTPUT_MANIFEST.csv", "P-METH-21": "docs/literature/related_work_audit_v01.csv; docs/literature/related_work_audit_v01.md; docs/literature/related_work_search_log_v01.csv", "P-METH-22": "manuscript/main/figure_table_plan_v01.csv; docs/tasks/TASK017_literature_positioning_and_draft_v01.md", "P-AVAIL-01": "data/metadata/dataset_registry.csv; docs/literature/related_work_audit_v01.csv", "P-AVAIL-02": "results/OUTPUT_MANIFEST.csv; docs/tasks/TASK017_literature_positioning_and_draft_v01.md"}}''')
CID, LIT, EXTRA = CFG['CID'], CFG['LIT'], CFG['EXTRA']
COLS = ['draft_section', 'sentence_or_paragraph_id', 'claim_ids', 'literature_keys', 'exact_numbers_used', 'source_files']
SEC = {'ABS':'Abstract','INT':'Introduction','R1':'Results 1 — Factorial decomposition in aligned simulation','R2':'Results 2 — Simulation ordering does not transport to HER2ST','R3':'Results 3 — External cohorts','R4':'Results 4 — Candidate explanations','DISC':'Discussion','METH':'Methods','AVAIL':'Data and code availability','LIM':'Limitations'}
NUM = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')
def paragraphs(text):
    lines = text.splitlines(); out=[]; cur=None
    for ln in lines:
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m:
            cur = m.group(1); out.append([cur, '']); continue
        if cur is not None and ln.strip() and not ln.startswith('#') and not ln.startswith('##'):
            out[-1][1] += (' ' if out[-1][1] else '') + ln.strip()
    return out
def nums(text):
    a=[]
    for m in NUM.finditer(text):
        v=m.group(0).rstrip('.,;:');
        if v not in a: a.append(v)
    return '; '.join(a) if a else 'none'
def main():
    text=(ROOT/'manuscript/main/manuscript_draft_v01.md').read_text()
    paras=paragraphs(text)
    import pandas as pd
    # Read frozen source data or metrics from the project root.
    led=pd.read_csv(ROOT/'manuscript/main/claim_evidence_ledger_v01.csv', keep_default_na=False)
    smap={r.claim_id: str(r.source_file) for r in led.itertuples()}
    rows=[]
    for pid,txt in paras:
        kind=pid.split('-')[1]
        claims=CID.get(pid,[]); lit=LIT.get(pid,[]); extra=EXTRA.get(pid,'')
        files=set()
        if claims:
            files.add('manuscript/main/claim_evidence_ledger_v01.csv')
            for c in claims:
                assert c in smap, (pid,c)
                for f in smap[c].split(';'):
                    f=f.strip();
                    if f: files.add(f)
        for f in extra.split(';'):
            f=f.strip();
            if f: files.add(f)
        if lit:
            files.add('docs/literature/related_work_audit_v01.csv'); files.add('docs/literature/related_work_audit_v01.md')
        if kind in ('INT','DISC'): files.add('docs/literature/related_work_audit_v01.md')
        rows.append({'draft_section':SEC[kind],'sentence_or_paragraph_id':pid,'claim_ids':'; '.join(claims),'literature_keys':'; '.join(lit),'exact_numbers_used':nums(txt),'source_files':'; '.join(sorted(files))})
    with (ROOT/'manuscript/main/manuscript_claim_map_v01.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=COLS); w.writeheader(); w.writerows(rows)
    print('wrote',len(rows),'claim-map rows')
if __name__=='__main__': main()
