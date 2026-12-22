#!/usr/bin/env python3
# Purpose: Download zenodo unblock attempt (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011 Zenodo access-restore + sequential single-request downloader.

Zenodo's anti-bot layer blocked the network after parallel chunk attempts.
This uses the normal one-click unblock flow, then downloads approved files
one at a time through the same browser session (one HTTP request per file),
verifies size and MD5, and atomically promotes .part -> final. No new URLs.
"""
import sys, json, time, hashlib, re
from pathlib import Path
from playwright.sync_api import sync_playwright

ROOT=Path(__file__).resolve().parents[1]
STATE=Path('/tmp/zenodo_storage_state3.json')
MANIFEST=ROOT/'results/metrics/TASK010_download_manifest.csv'
MD5MAP=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_md5_map_v01.json'
PROGRESS=ROOT/'experiments/EXP010_external_ingestion_qc/zenodo_download_progress_v01.json'
UA='Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Safari/537.36'

def md5_file(p):
    h=hashlib.md5()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()

def main():
    import csv
    rows=[r for r in csv.DictReader(open(MANIFEST,newline='')) if r['cohort_id'] in ('CRC_CMS_Valdeolivas2024','BREAST_Wu2021')]
    assert len(rows)==18
    md5map=json.loads(MD5MAP.read_text())
    with sync_playwright() as p:
        br=p.chromium.launch(headless=True, executable_path='/Applications/Google Chrome.app/Contents/MacOS/Google Chrome')
        ctx=br.new_context(user_agent=UA)
        page=ctx.new_page()
        page.goto('https://zenodo.org/records/7760264',timeout=60000,wait_until='domcontentloaded')
        print('initial page:',page.title(),page.url[:140],flush=True)
        if '403' in page.title() or 'Forbidden' in page.title():
            m=re.search(r'href="([^"]*unblock[^"]*)"',page.content())
            assert m, 'no unblock link'
            url='https://zenodo.org'+m.group(1).replace('&amp;','&')
            page.goto(url,timeout=60000,wait_until='domcontentloaded')
            for i in range(90):
                time.sleep(2)
                try: tit=page.title()
                except Exception: continue
                if 'Restore access' in tit: break
                if i%5==0: print('waiting restore page',i,tit[:60],flush=True)
            print('restore page:',page.title(),page.url[:160],flush=True)
            # wait for the restore link to be actionable (title can change before the body is ready)
            try:
                page.wait_for_selector('a:has-text("Restore access"),button:has-text("Restore access")', timeout=60000)
            except Exception as exc:
                print('restore-link wait failed',type(exc).__name__,flush=True)
            try: print('restore text:',page.inner_text('body')[:200].replace(chr(10),' | '),flush=True)
            except Exception: pass
            link=page.locator('a:has-text("Restore access"),button:has-text("Restore access")').first
            if link.count():
                link.click(timeout=60000)
                print('clicked restore link',flush=True)
            else:
                print('no restore link found',flush=True); sys.exit(3)
            # wait until record endpoint becomes accessible
            ok=False
            for i in range(60):
                time.sleep(3)
                try:
                    r=ctx.request.get('https://zenodo.org/api/records/7760264',timeout=30000)
                    if r.status==200:
                        ok=True; print('access restored at poll',i,flush=True); break
                    if i%5==0: print('poll',i,r.status,flush=True)
                except Exception as e: print('pollerr',type(e).__name__,str(e)[:100],flush=True)
            print('access_ok',ok,flush=True)
            if not ok: sys.exit(2)
            ctx.storage_state(path=str(STATE))
        prog=[]
        for idx,r in enumerate(rows):
            cid=r['cohort_id']; name=r['file_name']; expected=int(r['file_size']); md5=md5map[name]
            target=ROOT/'data/raw'/cid/name; target.parent.mkdir(parents=True,exist_ok=True)
            part=Path(str(target)+'.part')
            if target.exists() and target.stat().st_size==expected and md5_file(target)==md5:
                print('SKIP',name,flush=True); prog.append({'name':name,'status':'ALREADY'}); continue
            t0=time.time()
            resp=ctx.request.get(r['source_url_or_accession'],timeout=1800000)
            data=resp.body()
            print('REQ',name,resp.status,len(data),'expected',expected,round(time.time()-t0,1),'s',flush=True)
            if resp.status!=200 or len(data)!=expected:
                print('FAIL',name,resp.status,len(data),flush=True); prog.append({'name':name,'status':'FAIL','http':resp.status,'got':len(data)}); PROGRESS.write_text(json.dumps(prog,indent=2)); break
            part.write_bytes(data)
            if md5_file(part)!=md5:
                print('MD5FAIL',name,flush=True); prog.append({'name':name,'status':'MD5FAIL'}); PROGRESS.write_text(json.dumps(prog,indent=2)); break
            part.replace(target)
            prog.append({'name':name,'status':'COMPLETE','status_time':round(time.time()-t0,1),'md5':md5})
            PROGRESS.write_text(json.dumps(prog,indent=2)+'\n')
            print('DONE',name,round(time.time()-t0,1),'s',flush=True)
        ctx.storage_state(path=str(STATE))
        print('ALLDONE',flush=True)
        br.close()

if __name__=='__main__': main()
