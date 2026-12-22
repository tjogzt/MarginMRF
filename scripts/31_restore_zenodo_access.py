#!/usr/bin/env python3
# Purpose: Restore zenodo access (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""TASK011: one-click restore of Zenodo access through its normal browser flow."""
import re, time, sys, json
from pathlib import Path
from playwright.sync_api import sync_playwright
OUT='/tmp/zenodo_storage_state3.json'
STATE2='/tmp/zenodo_storage_state2.json'
with sync_playwright() as pw:
    br=pw.chromium.launch(headless=True, executable_path='/Applications/Google Chrome.app/Contents/MacOS/Google Chrome')
    ctx=br.new_context(storage_state=STATE2)
    page=ctx.new_page()
    page.goto('https://zenodo.org/records/7760264',timeout=60000,wait_until='domcontentloaded')
    print('page',page.title(),page.url[:120],flush=True)
    if '403' in page.title() or 'Forbidden' in page.title():
        m=re.search(r'href="([^"]*unblock[^"]*)"',page.content())
        if not m: print('NO_UNBLOCK_LINK'); sys.exit(2)
        u='https://zenodo.org'+m.group(1).replace('&amp;','&')
        page.goto(u,timeout=60000,wait_until='domcontentloaded')
        for i in range(60):
            time.sleep(2)
            try: tit=page.title()
            except Exception: continue
            if 'Restore access' in tit: break
            if i%5==0: print('challenge wait',i,tit[:60],flush=True)
        print('restore page',page.title(),flush=True)
        if 'Restore access' in page.title():
            try: page.wait_for_selector('a:has-text("Restore access"),button:has-text("Restore access")',timeout=60000)
            except Exception as e: print('waitlink',type(e).__name__,flush=True)
            page.locator('a:has-text("Restore access"),button:has-text("Restore access")').first.click(timeout=60000)
            print('clicked restore',flush=True)
    title='restore-clicked'
    # Wait quietly then check; avoid hammering.
    ok=False
    for i in range(12):
        time.sleep(15)
        try:
            r=ctx.request.get('https://zenodo.org/api/records/7760264',timeout=30000)
            print('poll',i*15+15,r.status,flush=True)
            if r.status==200: ok=True; break
        except Exception as e: print('pollerr',type(e).__name__,str(e)[:120],flush=True)
    ctx.storage_state(path=OUT)
    print('ACCESS_OK',ok,flush=True)
    br.close()
    sys.exit(0 if ok else 3)
