#!/usr/bin/env python3
# Purpose: Download zenodo session sequential (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 Zenodo sequential downloads in the restored browser session.

No parallel Zenodo requests: one full-file GET per approved file through the
browser context that holds the normal unblock session. Body -> .part, size +
MD5 verification -> atomic rename. Re-run skips already verified targets.
"""
import csv,json,hashlib,time
from pathlib import Path
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1]
STATE='/tmp/zenodo_storage_state2.json'
MAN='results/metrics/TASK010_download_manifest.csv'
MD5MAP=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_md5_map_v01.json'
PROGRESS=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_download_progress_v01.json'
UA='Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Safari/537.36'
def md5_file(p):
 h=hashlib.md5()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
 return h.hexdigest()
def main():
 rows=[r for r in csv.DictReader(open(ROOT/MAN,newline='')) if r['cohort_id'] in ('CRC_CMS_Valdeolivas2024','BREAST_Wu2021')]
 md5s=json.loads(MD5MAP.read_text()); assert len(rows)==18
 # small files first (maximises completed coverage if the anti-bot quota is tight)
 rows=sorted(rows,key=lambda r:int(r['file_size']))
 with sync_playwright() as p:
  br=p.chromium.launch(headless=True,executable_path='/Applications/Google Chrome.app/Contents/MacOS/Google Chrome')
  ctx=br.new_context(storage_state=STATE)
  prog=[]
  for r in rows:
   name=r['file_name']; cid=r['cohort_id']; exp=int(r['file_size']); md5=md5s[name]
   tgt=ROOT/'data/raw'/cid/name; tgt.parent.mkdir(parents=True,exist_ok=True); part=Path(str(tgt)+'.part')
   if tgt.exists() and tgt.stat().st_size==exp and md5_file(tgt)==md5:
    print('SKIP',name,flush=True); continue
   t=time.time(); resp=ctx.request.get(r['source_url_or_accession'],timeout=1800000); data=resp.body()
   print('HTTP',name,resp.status,len(data),'expected',exp,round(time.time()-t,1),'s',flush=True)
   if resp.status!=200 or len(data)!=exp:
    print('FAIL_STOP',name,resp.status,len(data),flush=True); prog.append({'name':name,'status':'FAIL','http':resp.status,"got":len(data)}); PROGRESS.write_text(json.dumps(prog,indent=2)); break
   part.write_bytes(data)
   if md5_file(part)!=md5: print('MD5FAIL_STOP',name,flush=True); break
   part.replace(tgt); print('DONE',name,round(time.time()-t,1),'s',flush=True)
   prog.append({'name':name,'status':'COMPLETE','bytes':exp,'seconds':round(time.time()-t,1),'md5':md5}); PROGRESS.write_text(json.dumps(prog,indent=2)+'\n')
   time.sleep(2)
  ctx.close(); br.close()
 print('ALLDONE',flush=True)
if __name__=='__main__': main()
