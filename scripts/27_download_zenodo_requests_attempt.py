#!/usr/bin/env python3
# Purpose: Download zenodo requests attempt (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 Zenodo sequential downloader after normal access restore.

One GET per approved file (no parallel requests), streamed to .part, with
resume via Range if a partial exists, size+MD5 checks, atomic rename.
"""
import csv,json,hashlib,time,requests
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/'results/metrics/TASK010_download_manifest.csv'
MD5MAP=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_md5_map_v01.json'
PROGRESS=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_download_progress_v01.json'
def md5_file(p):
 h=hashlib.md5()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
 return h.hexdigest()
def main():
 rows=[r for r in csv.DictReader(open(MANIFEST,newline='')) if r['cohort_id'] in ('CRC_CMS_Valdeolivas2024','BREAST_Wu2021')]
 md5s=json.loads(MD5MAP.read_text()); prog=[]
 s=requests.Session(); s.headers['User-Agent']='Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Safari/537.36'
 for r in rows:
  cid=r['cohort_id']; name=r['file_name']; exp=int(r['file_size']); md5=md5s[name]
  tgt=ROOT/'data/raw'/cid/name; tgt.parent.mkdir(parents=True,exist_ok=True); part=Path(str(tgt)+'.part')
  if tgt.exists() and tgt.stat().st_size==exp and md5_file(tgt)==md5:
   print('SKIP',name,flush=True); prog.append({'name':name,'status':'ALREADY'}); continue
  have=part.stat().st_size if part.exists() else 0
  if have>exp: print('OVERSIZE',name,have); break
  headers={'Range':f'bytes={have}-'} if have else {}
  t=time.time(); got=have
  rq=s.get(r['source_url_or_accession'],headers=headers,stream=True,timeout=(60,1800))
  print('HTTP',name,rq.status_code,rq.headers.get('content-length'),'have',have,flush=True)
  if rq.status_code not in (200,206): print('FAIL',name,rq.status_code,flush=True); break
  mode='ab' if have else 'wb'
  with open(part,mode) as f:
   for chunk in rq.iter_content(4*1024*1024):
    if chunk: f.write(chunk); got+=len(chunk)
  if got!=exp: print('SIZE_MISMATCH',name,got,exp,flush=True); break
  if md5_file(part)!=md5: print('MD5FAIL',name,flush=True); break
  part.replace(tgt); dt=time.time()-t
  print('DONE',name,exp,round(dt,1),'s',round(exp/1024/1024/dt,2),'MB/s',flush=True)
  prog.append({'name':name,'status':'COMPLETE','bytes':exp,'seconds':round(dt,1),'md5':md5})
  PROGRESS.write_text(json.dumps(prog,indent=2)+'\n')
 print('ALLDONE',flush=True)
if __name__=='__main__': main()
