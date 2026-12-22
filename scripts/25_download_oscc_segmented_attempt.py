#!/usr/bin/env python3
# Purpose: Download oscc segmented attempt (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 fast segmented OSCC downloader (GEO tar + 25 Figshare constituents).

Resumes existing .part prefixes; uses 4 MiB curl byte-range requests through
IPv4 (default route returns HTTP 403). Every chunk is size-checked before it
is appended; final size + source MD5 (Figshare) are verified before atomic rename.
Only approved manifest / resolved Figshare URLs are used.
"""
import csv, json, hashlib, subprocess, time, os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT=Path(__file__).resolve().parents[1]
FIGRES=ROOT/'experiments/EXP010_external_ingestion_qc/figshare_20304456_resolution_v01.json'
MANIFEST=ROOT/'results/metrics/TASK010_download_manifest.csv'
PROGRESS=ROOT/'experiments/EXP010_external_ingestion_qc/oscc_download_progress_v01.json'
CHUNK_DIR=ROOT/'experiments/EXP010_external_ingestion_qc/oscc_chunks_v01'
CHUNK=4*1024*1024
WORKERS=24

def md5_file(p):
    h=hashlib.md5()
    with open(p,'rb') as f:
      for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()

def main():
    CHUNK_DIR.mkdir(parents=True,exist_ok=True)
    fig=json.loads(FIGRES.read_text())
    m=[r for r in csv.DictReader(open(MANIFEST,newline='')) if r['cohort_id']=='OSCC_Arora2023']
    assert len(m)==2 and next(r for r in m if r['file_name']=='GSE208253_RAW.tar')['file_size']=='160829440'
    tasks=[]
    # GSE tar first
    gt=next(r for r in m if r['file_name']=='GSE208253_RAW.tar')
    gpath=ROOT/'data/raw/OSCC_Arora2023/GSE208253_RAW.tar'
    tasks.append({'name':'GSE208253_RAW.tar','url':gt['source_url_or_accession'],'size':int(gt['file_size']),'md5':None,'target':gpath})
    for f in fig['files']:
        tasks.append({'name':f['name'],'url':f['download_url'],'size':int(f['size']),'md5':f.get('supplied_md5') or f.get('computed_md5'),'target':ROOT/'data/raw/OSCC_Arora2023'/f['name']})
    assert sum(t['size'] for t in tasks)==2826312726
    prog={}
    started_all=time.time()
    for ti,t in enumerate(tasks):
        target=t['target']; size=t['size']; md5=t['md5']; part=Path(str(target)+'.part')
        target.parent.mkdir(parents=True,exist_ok=True)
        if target.exists() and target.stat().st_size==size:
            print('ALREADY',t['name'],flush=True); prog[t['name']]={'status':'ALREADY','size':size}; continue
        if part.exists() and part.stat().st_size>size:
            print('OVERSIZE_PART',t['name'],part.stat().st_size,size,flush=True); prog[t['name']]={'status':'OVERSIZE_PART'}; continue
        prefix=part.stat().st_size if part.exists() else 0
        ranges=[]
        st=prefix
        i=0
        while st<size:
            en=min(size-1,st+CHUNK-1); ranges.append((i,st,en)); st=en+1; i+=1
        if not ranges:
            if md5 and md5_file(part)!=md5:
                print('MD5_FAIL_EXISTING_PART',t['name'],flush=True); prog[t['name']]={'status':'FAILED_MD5'}; continue
            part.replace(target); print('PROMOTED',t['name'],flush=True); prog[t['name']]={'status':'PROMOTED'}; continue
        # download chunks with worker pool
        def fetch(rg):
            i,s,e=rg
            cpath=CHUNK_DIR/f"{t['name'].replace('/','_')}.{i:04d}.chunk"
            want=e-s+1
            for attempt in range(4):
                if cpath.exists() and cpath.stat().st_size==want: return i,cpath,0
                cmd=['curl','-4','-sS','-L','--fail','--retry','2','--retry-delay','2','--max-time','1800','--connect-timeout','30','--range',f'{s}-{e}','-o',str(cpath),t['url']]
                cp=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
                if cp.returncode==0 and cpath.exists() and cpath.stat().st_size==want: return i,cpath,0
                time.sleep(1+attempt*2)
            return i,None,cp.returncode if 'cp' in locals() else -99
        results=[]; t0=time.time()
        with ThreadPoolExecutor(max_workers=WORKERS) as ex:
            futs={ex.submit(fetch,rg):rg for rg in ranges}
            for fut in as_completed(futs):
                i,cp,rc=fut.result(); results.append((i,cp,rc))
        bad=[x for x in results if x[1] is None]
        if bad:
            print('CHUNK_FAIL',t['name'],len(bad),bad[:5],flush=True); prog[t['name']]={'status':'CHUNK_FAIL','nbad':len(bad)}; PROGRESS.write_text(json.dumps(prog,indent=2)); continue
        results.sort()
        with open(part,'ab') as out:
            for i,cp,rc in results: out.write(cp.read_bytes())
        got=part.stat().st_size
        gotmd5=md5_file(part)
        if got!=size or (md5 and gotmd5!=md5):
            print('VERIFY_FAIL',t['name'],got,size,gotmd5,md5,flush=True); prog[t['name']]={'status':'VERIFY_FAIL','got':got}; PROGRESS.write_text(json.dumps(prog,indent=2)); continue
        part.replace(target)
        print('DONE',t['name'],size,round(time.time()-t0,1),'s md5',gotmd5,flush=True)
        prog[t['name']]={'status':'COMPLETE','size':size,'md5':gotmd5,'seconds':round(time.time()-t0,1)}
        PROGRESS.write_text(json.dumps(prog,indent=2)+'\n')
        # remove completed chunk files for this file to avoid disk bloat
        for i,cp,rc in results:
            try: cp.unlink()
            except: pass
    print('ALLDONE',round(time.time()-started_all,1),'s',flush=True)

if __name__=='__main__': main()
