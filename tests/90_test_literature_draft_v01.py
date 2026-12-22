#!/usr/bin/env python3
# Purpose: Test literature draft v01 (unit test module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Tests for TASK017 primary-literature positioning audit and manuscript draft v01."""
from pathlib import Path
import hashlib
import json
import re
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
REP = ROOT / 'reports' / 'manuscript_draft_v01'
LIT = ROOT / 'docs' / 'literature'

AUDIT_COLS = ['citation_key','authors','year','title','venue','doi_or_url','method_family','inputs','output','boundary_estimand','evaluation_labels','evaluation_metric','cohorts','code_availability','licence','benchmark_feasibility','relation_to_marginmrf','verified_from_primary_source']
MAP_COLS = ['draft_section','sentence_or_paragraph_id','claim_ids','literature_keys','exact_numbers_used','source_files']
BANNED = ['learnable GNN','HMRF-GNN','probabilistic boundary score','calibrated boundary score','pan-cancer','conserved width','conserved boundary width','immune permeability','clinical association','state of the art','winner','determines','C was never','never best']

# Read frozen source data or metrics from the project root.
def audit(): return pd.read_csv(LIT / 'related_work_audit_v01.csv', keep_default_na=False)
def cmap(): return pd.read_csv(MAIN / 'manuscript_claim_map_v01.csv', keep_default_na=False)
def ledger(): return pd.read_csv(MAIN / 'claim_evidence_ledger_v01.csv', keep_default_na=False)

def clean_words(text):
    text = re.sub(r'<!--.*?-->', ' ', text, flags=re.S)
    text = re.sub(r'^#{1,6} .*$', ' ', text, flags=re.M)
    text = re.sub(r'[*_`>]', ' ', text)
    return len(text.split())

def sec(text, name):
    m = re.search(r'^## ' + re.escape(name) + r'\s*$', text, flags=re.M); assert m
    rest = text[m.end():]; n = re.search(r'\n## ', rest)
    return rest[:n.start()] if n else rest

def pars(text):
    out = {}; cur = None
    for ln in text.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m: cur = m.group(1); out[cur] = ''; continue
        if cur and ln.strip() and not ln.startswith('#'):
            out[cur] += (' ' if out[cur] else '') + ln.strip()
    return out

def test_audit_csv_and_search_log_cover_required_literature():
    a = audit()
    assert list(a.columns) == AUDIT_COLS
    assert len(a) == 25 and a.citation_key.is_unique
    assert not a.eq('').any().any()
    assert set(a.verified_from_primary_source) <= {'yes_fulltext','yes_abstract','yes_metadata'}
    assert a.verified_from_primary_source.value_counts().to_dict() == {'yes_abstract':12,'yes_fulltext':7,'yes_metadata':6}
    required = {'xun2023cottrazm','zang2026tuscan','li2026synora','feng2023spiat','zhao2021bayesspace','hu2021spagcn','dong2022stagate','long2023graphst','singhal2024banksy','varrone2024cellcharter','birk2025nichecompass','lou2025stlvg','kang2025benchmark','hu2024benchmark','descoeudres2026benchmark','andersson2021her2st','arora2023oscc','valdeolivas2024crc','wu2021breast','besag1974mrf','geman1984gibbs','zhang2001hmrf','jordan1999meanfield','potts1952potts','chen2019anisotropic'}
    assert required == set(a.citation_key)
    assert a.doi_or_url.str.startswith('https://doi.org/').all()
    # Read frozen source data or metrics from the project root.
    b = pd.read_csv(LIT / 'related_work_search_log_v01.csv', keep_default_na=False)
    assert list(b.columns) == ['query_id','date','source','query_string','purpose','outcome']
    assert len(b) == 62 and b.query_id.is_unique and (b.date == '2026-12-21').all()
    assert (b.query_string.str.strip() != '').all() and (b.source.str.len() > 0).all()
    assert 'Europe PMC REST' in set(b.source) and 'OpenAlex Works API' in set(b.source)

def test_audit_md_answers_five_questions_and_avoids_broad_gap_claim():
    t = (LIT / 'related_work_audit_v01.md').read_text()
    for q in ['Which prior methods output a boundary/margin score rather than domains?',
              'Which evaluate against pathology-derived boundary edges?',
              'Which vary score construction while holding the domain posterior fixed?',
              'What exact gap remains?',
              'Which published methods could be benchmarked later using only existing local data?']:
        assert q in t, q
    for term in ['Cottrazm','BoundaryDefine','TUSCAN','Synora','SPIAT','BayesSpace','SpaGCN','STAGATE','GraphST','BANKSY','CellCharter','NicheCompass','Kang et al. 2025','Hu et al. 2024','Descoeudres','HER2ST','OSCC','CRC','breast','2026-12-21','not a PRISMA systematic review']:
        assert term.lower() in t.lower(), term
    tl = t.lower()
    assert 'we did not identify' in tl and "does not support 'existing work does not handle boundaries'" in tl and 'we do not claim priority' in tl
    assert 'no eligible boundary-edge benchmark' in t or 'No included benchmark reports an AUC' in t
    assert 'Cottrazm BoundaryDefine' in t
    # Required columns exist and all source links are declared in the audit.
    a = audit(); assert (a.boundary_estimand.str.len() > 10).all()

def test_draft_structure_paragraph_ids_and_word_caps():
    t = (MAIN / 'manuscript_draft_v01.md').read_text()
    assert t.splitlines()[1] == '# Transportability of spatial tumour-margin scores depends on boundary-score construction'
    h2 = re.findall(r'^## (.+)$', t, re.M)
    assert h2 == ['Abstract','Introduction','Results','Discussion','Methods','Data and code availability','Limitations']
    h3 = re.findall(r'^### ([1-4]\. .+)$', t, re.M)
    assert len(h3) == 4
    assert h3[0].startswith('1. Factorial decomposition in aligned simulation')
    assert h3[1].startswith('2. Simulation ordering does not transport to HER2ST')
    assert h3[2].startswith('3. External cohorts') and 'D/A/C-versus-P' in h3[2]
    assert h3[3].startswith('4. Candidate explanations tested and not confirmed')
    pids = re.findall(r'^<!-- (P-[A-Z0-9-]+) -->$', t, re.M)
    assert len(pids) == 58 and len(set(pids)) == 58 and pids == list(pars(t))
    assert clean_words(sec(t, 'Abstract')) == 194
    assert clean_words(sec(t, 'Introduction')) == 606
    assert clean_words(sec(t, 'Discussion')) == 490
    assert clean_words(sec(t, 'Abstract')) <= 220 and clean_words(sec(t, 'Introduction')) <= 900 and clean_words(sec(t, 'Discussion')) <= 1200

def test_claim_map_complete_and_numeric_traceability():
    t = (MAIN / 'manuscript_draft_v01.md').read_text(); p = pars(t); m = cmap(); l = ledger(); ids = set(l.claim_id)
    assert list(m.columns) == MAP_COLS and len(m) == 58 and m.sentence_or_paragraph_id.is_unique
    assert m.sentence_or_paragraph_id.tolist() == list(p)
    assert set(m.draft_section) == {'Abstract','Introduction','Results 1 — Factorial decomposition in aligned simulation','Results 2 — Simulation ordering does not transport to HER2ST','Results 3 — External cohorts','Results 4 — Candidate explanations','Discussion','Methods','Data and code availability','Limitations'}
    cmids = {x.strip() for s in m.claim_ids for x in str(s).split(';') if x.strip()}
    assert len(cmids) == 76 and not (cmids - ids)
    bib = (MAIN / 'references_v01.bib').read_text(); bk = set(re.findall(r'^@(?:article|misc)\{([^,]+),', bib, re.M))
    lk = {x.strip() for s in m.literature_keys for x in str(s).split(';') if x.strip()}
    assert lk == bk and len(bk) == 25
    # Number tokens embedded in prose must equal the map's exact_numbers_used for that paragraph.
    numre = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')
    for pid, txt in p.items():
        toks=[]
        for mm in numre.finditer(txt):
            v=mm.group(0).rstrip('.,;:');
            if v not in toks: toks.append(v)
        listed=[] if m.loc[m.sentence_or_paragraph_id == pid,'exact_numbers_used'].iloc[0]=='none' else [x.strip() for x in m.loc[m.sentence_or_paragraph_id == pid,'exact_numbers_used'].iloc[0].split(';')]
        assert toks == listed, (pid,toks,listed)
    s=json.loads((REP/'validation_summary_v01.json').read_text())
    assert s['numeric_without_claim_empirical'] == [] and s['unmapped_empirical_paragraphs'] == []
    assert s['numeric_without_claim_resolved_by_literature'] == ['P-DISC-02']
    assert not re.search(r'\b(?:ANISO|ABS|CBEST|BASE|HER|SIM|TAU|SCORE|PANEL|TRANSPORT|MOD|EXP14|EXP15|POSTHOC|QINIT|WORD)-\d+\b', re.sub(r'<!--.*?-->','',t,flags=re.S))

def test_draft_corrections_scope_and_killed_language():
    t = (MAIN / 'manuscript_draft_v01.md').read_text(); ab = sec(t,'Abstract'); low=t.lower()
    assert 'Boundary-score construction determines the transportability' not in t
    assert 'P, the tumour-state disagreement score' in ab
    assert 'P is a tumour-state disagreement, not a product score' in t
    assert 'C_ij=D_ij clip(|m_field_i−m_field_j|/0.5,0,1)' in t
    assert 'scores retaining the domain-disagreement factor (d/a/c)' in low
    assert '8 annotated HER2ST sections' in t
    assert '8 patients' not in ab
    assert not re.search(r'(HER2ST[^.]{0,80}8 patients|8 patients[^.]{0,80}HER2ST)', t)
    assert 'not 16 independent confirmations' in t
    assert 'OSCC primary' in ab and 'CRC primary' in ab and 'breast S2' in ab and '16' not in ab
    assert 'small, heterogeneous pathology cohorts' in ab and 'published-method benchmark' in ab and 'calibrated probability' in ab
    assert 'No single construction was best across these analyses' in ab
    assert 'CRC S1' in ab and 'C was highest' in ab
    assert 'Fig. 2 contains simulation panels only' in t and 'placed in Fig. 3' in t
    bh={b:len(re.findall(re.escape(b),t,flags=re.I)) for b in BANNED}; assert all(v==0 for v in bh.values()),bh
    assert 'C was never' not in t and 'never the best' not in t and 'never best' not in t
    # the only 'first' uses are non-priority wording (first-five latent factors, patient-first, enumerated limitation)
    assert 'first-method' not in t and 'first study' not in low and 'first to' not in low

def test_methods_equations_and_graph_definitions_present():
    t = (MAIN / 'manuscript_draft_v01.md').read_text()
    need = ['H←0.5H+0.5MH','k=6','KMeans','n_init=10','λ_c=0.6','q_init,ik ∝ exp[−δ_ik−λ_c(m0_i−a_k)²]', 'for at most 40 iterations', 'q_iso used uniform β_ij=β0=0.45', 'w_ij=(1−g_ij)exp(−κc_ij)', 'β_ij=β0 w_ij/mean(w)', 'm_field_i=0.7m0_i+0.3Σ_k q_ik a_k', 'D_ij = 1 − Σ_k q_ik q_jk', 'A_ij = Σ_{k,l} q_ik q_jl |a_k−a_l|/(max a−min a)', 'P_ij=p_i(1−p_j)+(1−p_i)p_j', 'C_ij=D_ij clip(|m_field_i−m_field_j|/0.5,0,1)', '1−∏(1−e_ij)', 'max_k6', 'grid4', 'hex edges followed the six Visium offsets', '10,000', 'seed 0']
    for s in need:
        assert s in t, s
    assert 'learnable' not in t.lower() and 'GNN' not in t and 'HMRF' not in t
    assert 'No model refits' in t

def test_bibliography_metadata_and_validation_receipt():
    bib=(MAIN/'references_v01.bib').read_text(); entries=re.findall(r'^@(?:article|misc)\{([^,]+),',bib,re.M)
    assert len(entries)==25 and len(set(entries))==25
    for k in entries:
        assert re.search(r'^@(?:article|misc)\{'+re.escape(k)+r',',bib,re.M)
    assert '\n  doi = {' in bib and '\n  url = {https://doi.org/' in bib and 'PLACEHOLDER' not in bib
    md=json.loads((REP/'reference_metadata_v01.json').read_text()); assert len(md['records'])==25
    assert {r['citation_key'] for r in md['records']}==set(entries)
    s=json.loads((REP/'validation_summary_v01.json').read_text())
    assert s['word_counts']=={'Abstract':194,'Introduction':606,'Discussion':490}
    assert s['paragraphs']==58 and s['claim_map_rows']==58 and s['paragraph_map_complete'] is True
    assert s['claim_ids_in_map']==76 and s['ledger_claims']==91 and len(s['claims_not_used'])==15
    assert s['unknown_claim_ids']==[] and s['unknown_literature_keys']==[]
    assert s['banned_term_hits'] and all(v==0 for v in s['banned_term_hits'].values())
    draft=(MAIN/'manuscript_draft_v01.md').read_bytes(); assert hashlib.sha256(draft).hexdigest()==s['draft_sha256']
    assert s['protected_task016_hashes_ok'] is True

def test_report_present_and_protected_files_unchanged():
    r=(REP/'RUN_REPORT.md').read_text()
    for term in ['194','606','490','58','76','91','2026-12-21','word count','claim map','killed','search','placeholder','manifest','pytest']:
        assert term.lower() in r.lower(), term
    protected={'manuscript/main/claim_evidence_ledger_v01.csv':'efd146fbda7f09904a1363e7d8ef33c16318d1f7cdeb34aa19a4b35fcb52e5e9','manuscript/main/manuscript_architecture_v01.md':'37ba59730c7dfa57b37be623d5dd247abbe4eada804798fc03a0b8b72d60986b','manuscript/main/figure_table_plan_v01.csv':'0a8d886e8bfc4629f55fe838721c303d19f686992658433b4571bed1c3612912','manuscript/main/reviewer_attack_audit_v01.md':'3c08d046665bd6ecd8ec2a01604ae407406cfef2dcb44b57b796eb81abf441e1','manuscript/main/methods_provenance_checklist_v01.csv':'74c11884998128210b920967b73d913d6bde6ae3c7597d886f71de17f9b3d80e','manuscript/main/manuscript_outline.md':'da1bb78681c6a904641247e60f4a657f699d9928c32033c2131e0e47b85b7efc','docs/reviewer_attack_log.md':'523dd48d3a9b61af3d9184205c71499d4bd9dc052e2e1a628791027501c13cd3'}
    for f,h in protected.items(): assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h, f

def test_manifest_hashes_verify_after_append():
    # Read frozen source data or metrics from the project root.
    m=pd.read_csv(ROOT/'results'/'OUTPUT_MANIFEST.csv', keep_default_na=False)
    assert len(m)>=211 and m.file.is_unique
    bad=[f for f,h in zip(m.file,m.sha256) if hashlib.sha256((ROOT/f).read_bytes()).hexdigest()!=h]
    assert not bad,bad[:5]
    if len(m)>211:
        t17=m[m.experiment=='TASK017_literature_positioning_and_draft_v01']
        assert len(t17)==17, (len(t17), t17.file.tolist())
        for f in ['docs/literature/related_work_audit_v01.csv','docs/literature/related_work_audit_v01.md','docs/literature/related_work_search_log_v01.csv','manuscript/main/manuscript_draft_v01.md','manuscript/main/manuscript_claim_map_v01.csv','manuscript/main/references_v01.bib','reports/manuscript_draft_v01/RUN_REPORT.md','tests/90_test_literature_draft_v01.py']:
            assert f in set(t17.file), f
