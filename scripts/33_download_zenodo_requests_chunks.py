#!/usr/bin/env python3
# Purpose: Download zenodo requests chunks (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 remaining Zenodo downloads via plain HTTP range requests after access restore.

The browser challenge restored the IP-level access for plain requests (verified
206 on a 1 MiB range). Uses 16 MiB ranges so all remaining files fit inside the
133-request rate window. Only approved manifest URLs, exact size + Zenodo MD5.
"""
import csv,json,hashlib,time,requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/metrics'
MD5MAP=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_md5_map_v01.json'
CHUNKDIR=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_chunks_req16_v01'
PROG=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_requests_chunks_progress_v01.json'
CHUNK=16*1024*1024; WORKERS=24

def md5_file(p):
 h=hashlib.md5()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
 return h.hexdigest()

def main():
 CHUNKDIR.mkdir(parents=True,exist_ok=True)
 md5s=json.loads(MD5MAP.read_text())
 rows=[r for r in csv.DictReader(open(OUT/'TASK010_download_manifest.csv',newline='')) if r['cohort_id'] in ('CRC_CMS_Valdeolivas2024','BREAST_Wu2021')]
 prog=json.loads(PROG.read_text()) if PROG.exists() else {}
 for r in rows:
  name=r['file_name']; cid=r['cohort_id']; exp=int(r['file_size']); md5=md5s[name]
  tgt=ROOT/'data/raw'/cid/name; part=Path(str(tgt)+'.part')
  if tgt.exists() and tgt.stat().st_size==exp and md5_file(tgt)==md5: print('SKIP',name,flush=True); continue
  # clean a potentially stale part from other methods; only our own partial download file
  if part.exists(): part.unlink()
  n=(exp+CHUNK-1)//CHUNK; jobs=[]
  def fetch(i):
   st=i*CHUNK; en=min(exp-1,st+CHUNK-1); want=en-st+1
   cp=CHUNKDIR/f'{name}.{i:04d}.chunk'
   for attempt in range(4):
    if cp.exists() and cp.stat().st_size==want: return i,True
    try:
     rr=requests.get(r['source_url_or_accession'],headers={'Range':f'bytes={st}-{en}'},timeout=(30,600))
     if rr.status_code==206 and len(rr.content)==want:
      cp.write_bytes(rr.content); return i,True
     print('BAD',name,i,rr.status_code,len(rr.content),want,flush=True)
    except Exception as e: print('ERR',name,i,type(e).__name__,str(e)[:100],flush=True)
    time.sleep(2+attempt*2)
   return i,False
  t0=time.time(); good=True
  with ThreadPoolExecutor(max_workers=WORKERS) as ex:
   futs=[ex.submit(fetch,i) for i in range(n)]
   for f in as_completed(futs):
    i,ok=f.result()
    if not ok: good=False
  print('CHUNKS',name,'n',n,'ok',good,'sec',round(time.time()-t0,1),flush=True)
  if not good: break
  with open(part,'wb') as out:
   for i in range(n): out.write((CHUNKDIR/f'{name}.{i:04d}.chunk').read_bytes())
  if part.stat().st_size!=exp or md5_file(part)!=md5: print('VERIFY_FAIL',name,flush=True); break
  part.replace(tgt); print('DONE',name,exp,round(time.time()-t0,1),'s',flush=True)
  prog[name]={'status':'COMPLETE','bytes':exp,'seconds':round(time.time()-t0,1),'md5':md5}; PROG.write_text(json.dumps(prog,indent=2)+'\n')
 print('ALLDONE',flush=True)
if __name__=='__main__': main()
