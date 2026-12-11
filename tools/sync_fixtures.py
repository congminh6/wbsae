#!/usr/bin/env python3
"""Copy the Stata-generated fixtures into both packages and keep them identical.

    python tools/sync_fixtures.py          # after running Stata/fixtures/make_test_fixtures.do
    python tools/sync_fixtures.py --check  # in CI: fail if any copy differs from fixtures/stata

fixtures/stata/ is the single source. Each package needs its own copy because R CMD check and
pip builds only see files inside the package folder. The script also writes
fixtures/stata/SHA256SUMS so a reviewer can see in the diff exactly which files changed.
"""
from __future__ import annotations

import argparse
import hashlib
import shutil
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "fixtures" / "stata"
TARGETS = [ROOT / "Python" / "tests" / "fixtures" / "stata",
           ROOT / "R" / "wbsae" / "tests" / "testthat" / "fixtures" / "stata"]
SUMS = "SHA256SUMS"
# R <-> Python parity files written by Python/tests/fixtures/make_fixtures.py (from the Stata data)
PARITY_SRC = ROOT / "Python" / "tests" / "fixtures"
PARITY_DST = ROOT / "R" / "wbsae" / "tests" / "testthat" / "fixtures"
PARITY = ["survey.csv", "census.wbsae", "ydump.wbsae", "expected.json"]


TEXT = {".txt", ".csv", ".json"}  # git stores these with LF (.gitattributes); Stata writes CRLF on Windows


def sha(p: Path) -> str:
    b = p.read_bytes()
    if p.suffix.lower() in TEXT:
        b = b.replace(b"\r\n", b"\n")  # same hash on a Windows working copy and a fresh LF checkout
    return hashlib.sha256(b).hexdigest()


def _retry(fn, tries=10, wait=0.5):
    """Windows: a file being synced by OneDrive or scanned can be briefly locked."""
    for i in range(tries):
        try:
            return fn()
        except PermissionError:
            if i == tries - 1:
                raise
            time.sleep(wait)


def _unlink(p: Path):
    """Delete a file; on Windows via the \\\\?\\ prefix so reserved names (aux, con, nul) can go too."""
    if os.name == "nt":
        os.remove("\\\\?\\" + str(p.parent) + "\\" + p.name)
    else:
        p.unlink()


RESERVED = {"aux", "con", "prn", "nul"}  # Windows device names: never fixtures


def files(d: Path):
    return sorted(p for p in d.iterdir()
                  if p.is_file() and p.name != SUMS and p.stem.lower() not in RESERVED) if d.exists() else []


def read_sums(p: Path) -> dict:
    """Parse SHA256SUMS; tolerant of CRLF / LF (Windows checkouts)."""
    out = {}
    if p.exists():
        for line in p.read_text().splitlines():
            if line.strip():
                h, n = line.split(None, 1)
                out[n.strip()] = h
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="verify only; do not copy")
    a = ap.parse_args()
    src = files(SRC)
    if not src:
        print(f"no fixtures in {SRC}; run Stata/fixtures/make_test_fixtures.do first", file=sys.stderr)
        return 1
    sums = {p.name: sha(p) for p in src}
    listing = "".join(f"{h}  {n}\n" for n, h in sums.items())
    problems = []
    if a.check:
        recorded = read_sums(SRC / SUMS)
        if recorded != sums:
            diff = sorted(set(recorded.items()) ^ set(sums.items()))
            problems.append(f"fixtures/stata/{SUMS} is out of date for: {sorted({n for n, _ in diff})} "
                            "(fixtures changed without running sync)")
    else:
        with open(SRC / SUMS, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(listing)
    for t in TARGETS:
        if a.check:
            have = {p.name: sha(p) for p in files(t)}
            if have != sums:
                diff = sorted(set(have.items()) ^ set(sums.items()))
                problems.append(f"{t.relative_to(ROOT)} differs from fixtures/stata: {sorted({n for n, _ in diff})}")
        else:
            # Update in place (no rmtree): OneDrive / antivirus can lock the folder on Windows.
            t.mkdir(parents=True, exist_ok=True)
            names = {p.name for p in src}
            for old in files(t):
                if old.name not in names:
                    _retry(lambda old=old: _unlink(old))
            for p in src:
                _retry(lambda p=p: shutil.copyfile(p, t / p.name))
            print(f"copied {len(src)} files -> {t.relative_to(ROOT)}")
    for n in PARITY:
        s, d = PARITY_SRC / n, PARITY_DST / n
        if not s.exists():
            continue
        if a.check:
            if not d.exists() or sha(s) != sha(d):
                problems.append(f"{d.relative_to(ROOT)} differs from {s.relative_to(ROOT)}")
        else:
            _retry(lambda s=s, d=d: shutil.copyfile(s, d))
    if problems:
        print("\n".join(problems), file=sys.stderr)
        print("Fix: python tools/sync_fixtures.py, then commit.", file=sys.stderr)
        return 1
    if a.check:
        print(f"fixtures in sync ({len(src)} files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
