# Purpose: Download public datasets (analysis script).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Download selected public data from data/metadata/download_manifest.csv.
Dry run by default; pass --execute to download. Refuses unverified URLs.
Raw data land in data/raw/ and stay out of the project zip.
"""
import argparse, csv, hashlib, pathlib, sys, urllib.request
ROOT = pathlib.Path(__file__).resolve().parents[1]
MANIFEST = ROOT/"data/metadata/download_manifest.csv"
def sha256(path):
    h = hashlib.sha256()
    with open(path,"rb") as fh:
        for chunk in iter(lambda: fh.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--execute", action="store_true")
    ap.add_argument("--dataset", default=None)
    args = ap.parse_args()
    for row in csv.DictReader(open(MANIFEST, encoding="utf-8")):
        if args.dataset and row["dataset_id"] != args.dataset:
            continue
        url = (row.get("url_or_doi") or "").strip()
        print(row["dataset_id"], row.get("expected_size_mb",""), "MB",
              url or "URL_NOT_VERIFIED")
        if not args.execute:
            continue
        if not url.startswith("http"):
            print("  skip: URL not verified", file=sys.stderr); continue
        dest_dir = ROOT/(row.get("local_path") or "data/raw/")
        dest_dir.mkdir(parents=True, exist_ok=True)
        dest = dest_dir/pathlib.Path(url).name
        urllib.request.urlretrieve(url, dest)
        expected = (row.get("checksum_sha256") or "").strip()
        if expected and sha256(dest) != expected:
            raise SystemExit(f"checksum mismatch: {dest}")
        print("  saved", dest)
if __name__ == "__main__":
    main()
