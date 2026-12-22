#!/usr/bin/env python3
# Purpose: Restore zenodo from file 403 (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011: restore Zenodo access when the page and API load but file requests 403.

Trigger the file-endpoint 403 page to obtain the official unblock link, complete
the normal browser check, click Restore access, and verify a 206 range response.
"""
import re,time,sys
from playwright.sync_api import sync_playwright
FILE='https://zenodo.org/records/7760264/files/Pathology_SpotAnnotations.zip'
with sync_playwright() as pw:
    br=pw.chromium.launch(headless=True, executable_path='/Applications/Google Chrome.app/Contents/MacOS/Google Chrome')
    ctx=br.new_context(storage_state='/tmp/zenodo_storage_state3.json')
    page=ctx.new_page()
    resp=ctx.request.get(FILE,timeout=60000)
    html=resp.text()
    print('file probe',resp.status,len(html),flush=True)
    m=re.search(r'href="([^"]*unblock[^"]*)"',html)
    if m is None:
        # maybe file became accessible again: try a range
        r2=ctx.request.get(FILE,headers={'Range':'bytes=0-99'},timeout=60000)
        print('no unblock link; range',r2.status,len(r2.body()),flush=True)
        if r2.status==206: ctx.storage_state(path='/tmp/zenodo_storage_state4.json'); print('ACCESS_OK',flush=True); br.close(); sys.exit(0)
        sys.exit(2)
    u='https://zenodo.org'+m.group(1).replace('&amp;','&')
    page.goto(u,timeout=60000,wait_until='domcontentloaded')
    for i in range(60):
        time.sleep(2)
        try: tit=page.title()
        except Exception: continue
        if 'Restore access' in tit: break
        if i%5==0: print('challenge',i,tit[:60],flush=True)
    print('restore page',page.title(),flush=True)
    try: page.wait_for_selector('a:has-text("Restore access"),button:has-text("Restore access")',timeout=60000)
    except Exception: print('waitlink timeout',flush=True)
    page.locator('a:has-text("Restore access"),button:has-text("Restore access")').first.click(timeout=60000)
    print('clicked restore',flush=True)
    ok=False
    for i in range(20):
        time.sleep(10)
        try:
            r=ctx.request.get(FILE,headers={'Range':'bytes=0-99'},timeout=45000)
            print('poll',i*10+10,r.status,len(r.body()),flush=True)
            if r.status==206: ok=True; break
        except Exception as e: print('pollerr',type(e).__name__,str(e)[:100],flush=True)
    ctx.storage_state(path='/tmp/zenodo_storage_state4.json')
    print('ACCESS_OK',ok,flush=True)
    br.close(); sys.exit(0 if ok else 3)
