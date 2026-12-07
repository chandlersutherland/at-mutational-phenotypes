#!/usr/bin/env python3
"""Download every published supplement and reference genome listed in config/studies.toml.

Idempotent: files already present are skipped. Gzipped FASTAs are decompressed (pyfaidx
needs plain or bgzip FASTA) and indexed on first use.

    python scripts/00_download.py            # everything
    python scripts/00_download.py --no-refs  # supplements only
"""
import argparse
import gzip
import io
import shutil
import sys
import tomllib
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path.cwd()  # e20 port: run from the repository root; TOML from $CS_CONFIG
CONFIG = __import__("os").environ.get("CS_CONFIG", "config/cross_species.toml")
UA = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) msh2-atm-spectra/1.0"}


def fetch(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=600) as r:
        return r.read()


def stream_to(url, dest):
    req = urllib.request.Request(url, headers=UA)
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as out:
        shutil.copyfileobj(r, out, length=1 << 20)
    tmp.rename(dest)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-refs", action="store_true")
    args = ap.parse_args()
    cfg = tomllib.loads((ROOT / CONFIG).read_text())
    raw = ROOT / cfg["paths"]["raw"]
    refs = ROOT / cfg["paths"]["refs"]
    failures = []

    for name, d in cfg["downloads"].items():
        dest = raw / d["dest"]
        if dest.exists():
            print(f"have  {dest.relative_to(ROOT)}")
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        try:
            blob = fetch(d["url"])
            if "zip_member" in d:
                with zipfile.ZipFile(io.BytesIO(blob)) as z:
                    blob = z.read(d["zip_member"])
            if blob[:15].lower().startswith(b"<!doctype html") or blob[:5] == b"<html":
                raise RuntimeError("got an HTML page (bot check?) instead of data")
            dest.write_bytes(blob)
            print(f"got   {dest.relative_to(ROOT)} ({len(blob):,} bytes)")
        except Exception as e:  # report every failure, keep going
            failures.append((name, d["url"], repr(e)))
            print(f"FAIL  {name}: {e}", file=sys.stderr)

    if not args.no_refs:
        for name, g in cfg["genomes"].items():
            if "fasta" in g:
                print(f"skip  genome {name}: using local {g['fasta']}")
                continue
            fa = refs / f"{name}.fa"
            if fa.exists():
                print(f"have  {fa.relative_to(ROOT)}")
                continue
            refs.mkdir(parents=True, exist_ok=True)
            gz = refs / f"{name}.fa.gz"
            try:
                if not gz.exists():
                    print(f"fetch genome {name} ...")
                    stream_to(g["url"], gz)
                with gzip.open(gz, "rb") as src, open(fa, "wb") as dst:
                    shutil.copyfileobj(src, dst, length=1 << 22)
                gz.unlink()
                print(f"got   {fa.relative_to(ROOT)}")
            except Exception as e:
                failures.append((f"genome {name}", g["url"], repr(e)))
                print(f"FAIL  genome {name}: {e}", file=sys.stderr)

    if failures:
        print("\nFailed downloads (fetch these by hand into the dest path):", file=sys.stderr)
        for f in failures:
            print("  ", *f, sep="  ", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
