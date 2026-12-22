#!/usr/bin/env python3
# Purpose: Prepare benchmark stage a (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK018 Stage A: freeze the matched HER2ST A1 input snapshot for the three method smoke tests."""
from __future__ import annotations
import hashlib, importlib.util, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmwrite
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'EXP016_published_benchmark'/'smoke_inputs'

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load_exp006():
    p=ROOT/'scripts'/'17_run_her2st_pilot.py'
    spec=importlib.util.spec_from_file_location('exp006_her2st_pilot',p)
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

def grid4_edges(coords, spacing_um):
    coords=np.asarray(coords,dtype=float)
    gx=np.rint(coords[:,0]/float(spacing_um)).astype(np.int64)
    gy=np.rint(coords[:,1]/float(spacing_um)).astype(np.int64)
    lut={};
    for k,key in enumerate(zip(gx.tolist(),gy.tolist())):
        assert key not in lut; lut[key]=k
    ei=[]; ej=[]
    for k,(x,y) in enumerate(zip(gx.tolist(),gy.tolist())):
        for dx,dy in ((1,0),(0,1)):
            j=lut.get((x+dx,y+dy))
            if j is not None: ei.append(k); ej.append(j)
    return np.asarray(ei,dtype=int),np.asarray(ej,dtype=int)

def main():
    cfg=json.loads((ROOT/'configs'/'EXP006_config_v01.json').read_text())
    exp006=load_exp006()
    prepared=exp006._prepare_section('A1', cfg)
    ann=exp006._annotate_section('A1', prepared, cfg)
    X=np.asarray(prepared['X'],dtype=np.float64)
    coords=np.asarray(prepared['coords'],dtype=np.float64)
    gx=np.rint(coords[:,0]/float(cfg['spacing_um'])).astype(int)
    gy=np.rint(coords[:,1]/float(cfg['spacing_um'])).astype(int)
    spot_ids=np.asarray(prepared['used_idx'],dtype=str)
    # Recompute the deterministic selected gene list (same rule as _prepare_section) to label the frozen X columns.
    # Read frozen source data or metrics from the project root.
    c=pd.read_csv(ROOT/'data'/'raw'/'HER2ST'/'count-matrices'/'A1.tsv.gz',sep='\t',index_col=0,nrows=0)
    # canonical order from _prepare_section cannot be reconstructed from header alone; use original column order + same keep logic
    # Instead call a small extract by repeating the deterministic keep rule on the same count matrix
    # Read frozen source data or metrics from the project root.
    cfull=pd.read_csv(ROOT/'data'/'raw'/'HER2ST'/'count-matrices'/'A1.tsv.gz',sep='\t',index_col=0)
    sel=pd.read_csv(ROOT/'data'/'raw'/'HER2ST'/'spot-selections'/'A1_selection.tsv.gz',sep='\t')
    skey=sel['x'].astype(str)+'x'+sel['y'].astype(str); selected=sel['selected']==1
    use=np.asarray(cfull.index.astype(str).isin(set(skey[selected]))) & (cfull.sum(axis=1).to_numpy(dtype=float)>0)
    c2=cfull.loc[use]; vals=c2.to_numpy(dtype=np.float64); totals2=c2.sum(axis=1).to_numpy(dtype=float)
    lognorm=np.log1p(vals/totals2[:,None]*float(cfg['preprocessing']['library_size_target']))
    genes_all=c2.columns.astype(str).to_numpy(); g2i={g:i for i,g in enumerate(genes_all)}
    panel_all=cfg['marker_panel']['tumor']+cfg['marker_panel']['stromal']; present=[g for g in panel_all if g in g2i]
    var=np.var(lognorm,axis=0,ddof=0); top=np.argsort(-var,kind='stable')[:int(cfg['preprocessing']['hvg_top_n'])]; keep=np.zeros(len(genes_all),dtype=bool); keep[top]=True; keep[[g2i[g] for g in present]]=True; genes=genes_all[keep]
    assert X.shape==(len(spot_ids),len(genes)) and np.array_equal(genes,genes_all[keep])
    assert np.array_equal(X, lognorm[:, keep])
    assert np.array_equal(np.asarray(prepared['used_idx'],dtype=str), c2.index.astype(str).to_numpy())
    # confirm the snapshot equals the frozen prepared matrix and ids; no retransform.
    ei,ej=grid4_edges(coords,float(cfg['spacing_um'])); truth=ann['primary']; y=(truth[ei]!=truth[ej])
    # Frozen EXP008 metric row supplies the same edge and positive counts.
    # Read frozen source data or metrics from the project root.
    hm=pd.read_csv(ROOT/'results'/'metrics'/'EXP008_her2st_metrics.csv')
    ref=hm[(hm.scope=='her2st')&(hm.section_id=='A1')&(hm.label_set=='primary')&(hm.level=='edge')&(hm.q_source=='q_aniso')&(hm.edge_score=='D_disagreement')&(hm.aggregation=='edge')].iloc[0]
    assert int(ref.n_units)==len(ei)==638, (ref.n_units,len(ei))
    assert int(ref.positive_n)==int(y.sum())==30
    OUT.mkdir(parents=True,exist_ok=True)
    np.save(OUT/'A1_X.npy',X)
    mmwrite(OUT/'A1_X.mtx', coo_matrix(X), field='real', symmetry='general')
    # Write deterministic output table for provenance tracking.
    pd.DataFrame({'spot_id':spot_ids,'array_col':gx,'array_row':gy,'x_um':coords[:,0],'y_um':coords[:,1]}).to_csv(OUT/'A1_coords.tsv',sep='\t',index=False)
    pd.DataFrame({'gene':genes}).to_csv(OUT/'A1_genes.tsv',sep='\t',index=False)
    meta={'section':'A1','n_spots':int(X.shape[0]),'n_genes':int(X.shape[1]),'n_edges':int(len(ei)),'n_boundary_edges':int(y.sum()),'n_primary_positive':int(truth.sum()),'n_primary_boundary_spots':int(ann['boundary_primary'].sum()),'spacing_um':float(cfg['spacing_um']),'array_col_min':int(gx.min()),'array_col_max':int(gx.max()),'array_row_min':int(gy.min()),'array_row_max':int(gy.max()),'x_um_min':float(coords[:,0].min()),'x_um_max':float(coords[:,0].max()),'y_um_min':float(coords[:,1].min()),'y_um_max':float(coords[:,1].max()),'source':'scripts/17_run_her2st_pilot.py::_prepare_section(A1)'}
    (OUT/'A1_meta.json').write_text(json.dumps(meta,indent=2)+'\n')
    man={'files':{}}
    for f in ['A1_X.npy','A1_X.mtx','A1_coords.tsv','A1_genes.tsv','A1_meta.json']: man['files'][f]=sha(OUT/f)
    for f in ['data/raw/HER2ST/count-matrices/A1.tsv.gz','data/raw/HER2ST/spot-selections/A1_selection.tsv.gz','data/raw/HER2ST/meta/A1_labeled_coordinates.tsv']: man['files'][f]=sha(ROOT/f)
    (OUT/'INPUT_MANIFEST_v01.json').write_text(json.dumps(man,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
if __name__=='__main__': main()
