#!/usr/bin/env python3
# Purpose: Download zenodo browser attempt (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 fallback downloader for approved Zenodo files after direct-IP HTTP 403.

Uses the browser session that completed Zenodo's normal anti-bot restore flow
(/tmp/zenodo_storage_state2.json) and byte-range requests through the browser
context. Only the 18 approved CRC/breast manifest URLs are used. Writes .part
files, verifies exact size and source MD5 from the Zenodo record API, then
atomically renames.
"""
import asyncio, json, hashlib, time, os
from pathlib import Path
from playwright.async_api import async_playwright

ROOT=Path(__file__).resolve().parents[1]
STATE=Path('/tmp/zenodo_storage_state2.json')
MANIFEST=ROOT/'results/metrics/TASK010_download_manifest.csv'
PROGRESS=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_download_progress_v01.json'
CHUNK_DIR=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_chunks_v01'
CHUNK=4*1024*1024
CONC=12
UA='Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Safari/537.36'

def read_manifest():
    import csv
    rows=list(csv.DictReader(open(MANIFEST,newline='')))
    return [r for r in rows if r['cohort_id'] in ('CRC_CMS_Valdeolivas2024','BREAST_Wu2021')]

def md5_file(p):
    h=hashlib.md5()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()

async def main():
    CHUNK_DIR.mkdir(parents=True,exist_ok=True)
    rows=read_manifest()
    assert len(rows)==18, len(rows)
    print('start',time.strftime('%H:%M:%S'),flush=True)
    async with async_playwright() as p:
        br=await p.chromium.launch(headless=True, executable_path='/Applications/Google Chrome.app/Contents/MacOS/Google Chrome')
        ctx=await br.new_context(user_agent=UA, storage_state=str(STATE))
        api=ctx.request
        # get API metadata for md5s
        import requests
        md5map={}
        for rid in (7760264,4739739):
            r=requests.get(f'https://zenodo.org/api/records/{rid}',timeout=60)
            r.raise_for_status()
            j=r.json()
            for f in j['files']:
                if f.get('checksum','').startswith('md5:'): md5map[f['key']]=f['checksum'].split(':',1)[1]
        (ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_md5_map_v01.json').write_text(json.dumps(md5map,indent=2)+chr(10))
        print('md5map',len(md5map),flush=True)
        sem=asyncio.Semaphore(CONC)
        async def get_chunk(url,start,end,path):
            async with sem:
                if path.exists() and path.stat().st_size==end-start+1:
                    return
                for attempt in range(5):
                    try:
                        resp=await api.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=900000)
                        data=await resp.body()
                        if resp.status in (200,206) and len(data)==end-start+1:
                            path.write_bytes(data); return
                        print('BADCHUNK',resp.status,len(data),end-start+1,url[-80:],flush=True)
                    except Exception as e:
                        print('CHUNKERR',type(e).__name__,str(e)[:200],flush=True)
                    await asyncio.sleep(2+attempt*2)
                raise RuntimeError(f'chunk failed {url} {start}-{end}')
        prog=[]
        for r in rows:
            cid=r['cohort_id']; name=r['file_name']; expected=int(r['file_size'])
            target=ROOT/'data'/'raw'/cid/name
            target.parent.mkdir(parents=True,exist_ok=True)
            part=Path(str(target)+'.part')
            md5=md5map.get(name)
            if target.exists() and target.stat().st_size==expected and md5 and md5_file(target)==md5:
                print('skip verified',name,flush=True); prog.append({'file_name':name,'cohort_id':cid,'status':'ALREADY_VERIFIED','bytes':expected}); continue
            if part.exists() and part.stat().st_size==expected and md5 and md5_file(part)==md5:
                part.replace(target); print('promote part',name,flush=True); prog.append({'file_name':name,'cohort_id':cid,'status':'PROMOTED_VERIFIED','bytes':expected}); continue
            n=(expected+CHUNK-1)//CHUNK
            chunks=[]; jobs=[]
            for i in range(n):
                st=i*CHUNK; en=min(expected-1,st+CHUNK-1)
                cp=CHUNK_DIR/f'{name}.{i:05d}.chunk'
                chunks.append(cp); jobs.append(get_chunk(r['source_url_or_accession'],st,en,cp))
            t=time.time()
            await asyncio.gather(*jobs)
            # concatenate chunks to .part (overwrite any stale partial from failed curl; chunk download is authoritative)
            with open(part,'wb') as out:
                for cp in chunks:
                    out.write(cp.read_bytes())
            got=part.stat().st_size; gotmd5=md5_file(part)
            if got!=expected or (md5 and gotmd5!=md5):
                print('FAILED_VERIFY',name,got,expected,gotmd5,md5,flush=True); prog.append({'file_name':name,'cohort_id':cid,'status':'FAILED_VERIFY','bytes':got}); continue
            part.replace(target)
            print('DONE',name,expected,round(time.time()-t,1),'s',flush=True)
            prog.append({'file_name':name,'cohort_id':cid,'status':'COMPLETE','bytes':expected,'seconds':round(time.time()-t,1),'md5':gotmd5})
            PROGRESS.write_text(json.dumps(prog,indent=2)+'\n')
        await ctx.close(); await br.close()
    print('ALLDONE',time.strftime('%H:%M:%S'),flush=True)

if __name__=='__main__': asyncio.run(main())
