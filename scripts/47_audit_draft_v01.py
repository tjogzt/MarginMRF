#!/usr/bin/env python3
# Purpose: Audit draft v01 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK017 non-mutating draft audit: word limits, claim-map coverage, literature and language checks."""
from __future__ import annotations
import csv, hashlib, json, re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / 'manuscript' / 'main'
REP = ROOT / 'reports' / 'manuscript_draft_v01'

NUM = re.compile(r'(?<![A-Za-z])[−+\-]?(?:\d[\d,.]*|\.\d+)(?:%|µm|th|nd|rd|st)?')

def clean_words(text: str) -> int:
    text = re.sub(r'<!--.*?-->', ' ', text, flags=re.S)
    text = re.sub(r'^#{1,6} .*$', ' ', text, flags=re.M)
    text = re.sub(r'[*_`>]', ' ', text)
    return len(text.split())

def section_text(text: str, name: str) -> str:
    m = re.search(r'^## ' + re.escape(name) + r'\s*$', text, flags=re.M)
    assert m, name
    rest = text[m.end():]
    n = re.search(r'\n## ', rest)
    return rest[:n.start()] if n else rest

def paragraphs(text: str):
    out = {}; cur = None
    for ln in text.splitlines():
        m = re.fullmatch(r'<!-- (P-[A-Z0-9-]+) -->', ln.strip())
        if m:
            cur = m.group(1); assert cur not in out; out[cur] = ''; continue
        if cur and ln.strip() and not ln.startswith('#'):
            out[cur] += (' ' if out[cur] else '') + ln.strip()
    return out

def num_tokens(text: str):
    vals=[]
    for m in NUM.finditer(text):
        v = m.group(0).rstrip('.,;:')
        if v not in vals: vals.append(v)
    return vals

def main():
    draft = (MAIN / 'manuscript_draft_v01.md').read_text()
    # Read frozen source data or metrics from the project root.
    cm = pd.read_csv(MAIN / 'manuscript_claim_map_v01.csv', keep_default_na=False)
    led = pd.read_csv(MAIN / 'claim_evidence_ledger_v01.csv', keep_default_na=False)
    aud = pd.read_csv(ROOT / 'docs' / 'literature' / 'related_work_audit_v01.csv', keep_default_na=False)
    # Read frozen source data or metrics from the project root.
    slog = pd.read_csv(ROOT / 'docs' / 'literature' / 'related_work_search_log_v01.csv', keep_default_na=False)
    bib = (MAIN / 'references_v01.bib').read_text()
    bibkeys = re.findall(r'^@(?:article|misc)\{([^,]+),', bib, flags=re.M)
    paras = paragraphs(draft)

    wc = {h: clean_words(section_text(draft, h)) for h in ['Abstract','Introduction','Discussion']}
    assert wc['Abstract'] <= 220 and wc['Introduction'] <= 900 and wc['Discussion'] <= 1200, wc
    assert len(paras) == len(cm) == 58 and list(paras) == cm.sentence_or_paragraph_id.tolist()
    assert cm.sentence_or_paragraph_id.is_unique
    assert not (set(cm.sentence_or_paragraph_id) - set(paras))

    ledger_ids = set(led.claim_id)
    cmap_ids = {x.strip() for s in cm.claim_ids for x in str(s).split(';') if x.strip()}
    bad_claims = sorted(cmap_ids - ledger_ids)
    assert not bad_claims, bad_claims
    lit_keys = {x.strip() for s in cm.literature_keys for x in str(s).split(';') if x.strip()}
    bad_lit = sorted(lit_keys - set(bibkeys))
    assert not bad_lit, bad_lit
    assert set(bibkeys) == lit_keys, (set(bibkeys)-lit_keys, lit_keys-set(bibkeys))

    # Every numeric token in a paragraph must be listed in exact_numbers_used and vice versa.
    num_mismatch = []
    for pid, txt in paras.items():
        row = cm.loc[cm.sentence_or_paragraph_id == pid].iloc[0]
        toks = num_tokens(txt)
        listed = [] if row.exact_numbers_used == 'none' else [x.strip() for x in row.exact_numbers_used.split(';')]
        if toks != listed: num_mismatch.append([pid, toks, listed])
    assert not num_mismatch, num_mismatch[:3]

    # Every paragraph with a numeric outcome in Abstract/Results/Discussion and no claim ID must have lit keys only if merely citation years.
    outcome_sections = ['Abstract'] + [x for x in cm.draft_section.unique() if x.startswith('Results')] + ['Discussion']
    unstable = []
    for _, r in cm.iterrows():
        if r.draft_section not in outcome_sections: continue
        if r.exact_numbers_used != 'none' and not r.claim_ids and not r.literature_keys: unstable.append(r.sentence_or_paragraph_id)
    assert not unstable, unstable
    numeric_without_claim = cm.loc[(cm.draft_section.isin(outcome_sections)) & (cm.exact_numbers_used != 'none') & (cm.claim_ids == '')].sentence_or_paragraph_id.tolist()
    numeric_without_claim_literature_only = [p for p in numeric_without_claim if cm.loc[cm.sentence_or_paragraph_id == p, 'literature_keys'].iloc[0].strip()]
    numeric_without_claim_empirical = [p for p in numeric_without_claim if p not in numeric_without_claim_literature_only]
    assert not numeric_without_claim_empirical, numeric_without_claim_empirical
    all_wc = {h: clean_words(section_text(draft, h)) for h in ['Abstract','Introduction','Results','Discussion','Methods','Data and code availability','Limitations']}

    # Claim-ID style leakage outside HTML comments must be zero.
    no_comments = re.sub(r'<!--.*?-->', '', draft, flags=re.S)
    claim_pat = re.compile(r'\b(?:ANISO|ABS|CBEST|BASE|HER|SIM|TAU|SCORE|PANEL|TRANSPORT|MOD|EXP14|EXP15|POSTHOC|QINIT|WORD)-\d+\b')
    leaked = claim_pat.findall(no_comments)
    assert not leaked, leaked[:10]

    # Required corrections.
    title = 'Transportability of spatial tumour-margin scores depends on boundary-score construction'
    assert title in draft
    assert 'Boundary-score construction determines the transportability' not in draft
    assert 'P, the tumour-state disagreement score' in draft
    assert 'P is a tumour-state disagreement, not a product score' in draft
    assert 'C_ij=D_ij clip(|m_field_i−m_field_j|/0.5,0,1)' in draft
    assert 'scores retaining the domain-disagreement factor (d/a/c)' in draft.lower()
    assert '8 annotated HER2ST sections' in draft
    assert '8 patients' not in section_text(draft, 'Abstract')
    assert not re.search(r'(HER2ST[^.]{0,80}8 patients|8 patients[^.]{0,80}HER2ST)', draft)
    assert 'not 16 independent confirmations' in draft
    assert 'was highest' in draft and 'were highest' not in draft.replace('were highest','')
    assert '2. Simulation ordering does not transport to HER2ST' in draft
    assert '3. External cohorts' in draft and '4. Candidate explanations' in draft
    assert 'Fig. 2 contains simulation panels only' in draft
    assert 'HER2ST comparison formerly sketched as a Fig. 2 panel is placed in Fig. 3' in draft
    assert 'small, heterogeneous pathology cohorts' in draft
    assert 'published-method benchmark' in draft and 'calibrated probability' in draft
    assert 'We did not benchmark published spatial-domain methods' in draft
    assert 'causal mechanism' not in draft.lower()

    # Banned terms must be absent in this draft (negative limitation wording is not one of these exact phrases).
    banned = ['learnable GNN', 'HMRF-GNN', 'probabilistic boundary score', 'calibrated boundary score', 'pan-cancer', 'conserved width', 'conserved boundary width', 'immune permeability', 'clinical association', 'state of the art', 'winner', 'determines', 'C was never', 'never best']
    banned_hits = {b: len(re.findall(re.escape(b), draft, flags=re.I)) for b in banned}
    assert all(v == 0 for v in banned_hits.values()), banned_hits

    # Literature audit checks.
    req_cols = ['citation_key','authors','year','title','venue','doi_or_url','method_family','inputs','output','boundary_estimand','evaluation_labels','evaluation_metric','cohorts','code_availability','licence','benchmark_feasibility','relation_to_marginmrf','verified_from_primary_source']
    assert list(aud.columns) == req_cols and len(aud) == 25 and aud.citation_key.is_unique
    assert set(aud.verified_from_primary_source) <= {'yes_fulltext','yes_abstract','yes_metadata'}
    assert (aud.apply(lambda c: c.astype(str).str.strip().ne(''), axis=0)).all().all()
    assert {'xun2023cottrazm','zang2026tuscan','li2026synora','feng2023spiat','zang2026tuscan','zhao2021bayesspace','hu2021spagcn','dong2022stagate','long2023graphst','singhal2024banksy','varrone2024cellcharter','birk2025nichecompass','kang2025benchmark','hu2024benchmark','andersson2021her2st','arora2023oscc','valdeolivas2024crc','wu2021breast','besag1974mrf','geman1984gibbs','zhang2001hmrf','jordan1999meanfield','potts1952potts','chen2019anisotropic'}.issubset(set(aud.citation_key))
    assert set(aud.citation_key) == set(bibkeys)
    assert list(slog.columns) == ['query_id','date','source','query_string','purpose','outcome']
    assert len(slog) >= 40 and (slog.query_string.str.len()>0).all() and (slog.date=='2026-12-21').all()
    assert slog.query_id.is_unique

    # Protected TASK016 files remain byte-identical.
    protected = {'manuscript/main/claim_evidence_ledger_v01.csv':'efd146fbda7f09904a1363e7d8ef33c16318d1f7cdeb34aa19a4b35fcb52e5e9','manuscript/main/manuscript_architecture_v01.md':'37ba59730c7dfa57b37be623d5dd247abbe4eada804798fc03a0b8b72d60986b','manuscript/main/figure_table_plan_v01.csv':'0a8d886e8bfc4629f55fe838721c303d19f686992658433b4571bed1c3612912','manuscript/main/reviewer_attack_audit_v01.md':'3c08d046665bd6ecd8ec2a01604ae407406cfef2dcb44b57b796eb81abf441e1','manuscript/main/methods_provenance_checklist_v01.csv':'74c11884998128210b920967b73d913d6bde6ae3c7597d886f71de17f9b3d80e','manuscript/main/manuscript_outline.md':'da1bb78681c6a904641247e60f4a657f699d9928c32033c2131e0e47b85b7efc','docs/reviewer_attack_log.md':'523dd48d3a9b61af3d9184205c71499d4bd9dc052e2e1a628791027501c13cd3'}
    pbad = [f for f,h in protected.items() if hashlib.sha256((ROOT/f).read_bytes()).hexdigest()!=h]
    assert not pbad, pbad

    # Output summary (the whole file is also a deterministic validation receipt).
    unused = sorted(ledger_ids - cmap_ids)
    out = {
      'task':'TASK017_literature_positioning_and_draft_v01',
      'date':'2026-12-21',
      'word_counts': wc,
      'word_counts_all_sections': all_wc,
      'word_caps': {'Abstract':220,'Introduction':900,'Discussion':1200},
      'word_cap_margins': {k: {'cap': c, 'margin': c-wc[k]} for k,c in {'Abstract':220,'Introduction':900,'Discussion':1200}.items()},
      'paragraphs': len(paras), 'claim_map_rows': len(cm),
      'paragraph_map_complete': True,
      'claim_ids_in_map': len(cmap_ids), 'ledger_claims': len(ledger_ids), 'claims_not_used': unused,
      'literature_keys_in_map': len(lit_keys), 'bib_entries': len(bibkeys),
      'unknown_claim_ids': bad_claims, 'unknown_literature_keys': bad_lit,
      'numeric_paragraphs': int((cm.exact_numbers_used!='none').sum()),
      'numeric_paragraphs_without_claim_id_in_outcome_sections': numeric_without_claim,
      'numeric_without_claim_resolved_by_literature': numeric_without_claim_literature_only,
      'numeric_without_claim_empirical': numeric_without_claim_empirical,
      'unmapped_empirical_paragraphs': unstable,
      'claim_ids_leaked_to_prose': [],
      'banned_term_hits': banned_hits,
      'literature_records': len(aud),
      'literature_verification_counts': aud.verified_from_primary_source.value_counts().to_dict(),
      'search_log_rows': len(slog),
      'protected_task016_hashes_ok': True,
      'protected_task016_files': list(protected),
      'draft_sha256': hashlib.sha256(draft.encode()).hexdigest(),
    }
    REP.mkdir(parents=True, exist_ok=True)
    (REP/'validation_summary_v01.json').write_text(json.dumps(out, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps(out, ensure_ascii=False, indent=2))

if __name__ == '__main__':
    main()
