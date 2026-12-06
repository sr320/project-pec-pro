#!/usr/bin/env python3
"""Mirror results/ to gannet, then refresh the small tables committed to the repo.

Tillicum storage is not an archive (/gpfs/projects is 100 GB for the whole lab, /gpfs/scrubbed
is purged after 60 days), and structures, ColabFold output and Foldseek hit tables are too big
for GitHub. So:

  1. results/MANIFEST.tsv   path, bytes, mtime and md5 of every file under results/
  2. rsync results/  ->  $GANNET_RSYNC/results/   (gannet is the archive; the dashboard reads it)
  3. a second rsync dry run to confirm nothing is left to send
  4. metadata/results_snapshot/   copies of the small summary tables (ESMFold pLDDT, Merizo
     domains, ProstT5 hits, phase 5 rankings). Over --max-mb a table is gzipped; if it is still
     too big it stays on gannet only. Commit this folder so the tables are versioned with the
     code and the dashboard still has them when gannet cannot be reached.

Run from the Tillicum login node (transfers run there; compute nodes do not reach gannet)
after each phase finishes:

  python3 scripts/sync_to_gannet.py --dry-run   # what would be sent and snapshotted
  python3 scripts/sync_to_gannet.py             # do it
  python3 scripts/sync_to_gannet.py --no-rsync  # snapshot only (e.g. on a laptop)

Nothing is deleted, here or on gannet. The script does not commit; it prints the git command.
"""
import argparse
import csv
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
RESULTS = REPO / "results"
MANIFEST = RESULTS / "MANIFEST.tsv"
SNAP_DIR = REPO / "metadata" / "results_snapshot"

# Small tables worth versioning with the code. Paths are relative to results/; globs allowed.
# Structures, ColabFold output and Foldseek hit tables stay on gannet only.
SNAPSHOT_TABLES = [
    "phase0_triage/triage_summary.json",
    "phase0_triage/fhcf3_triage_table.tsv",
    "phase1_esmfold/esmfold_plddt.tsv",
    "phase1_prostt5/prostt5_vs_pdb.tsv",
    "phase3_domains/merizo_domains.tsv",
    "phase5_virulence/*.tsv",
]

# Group-readable on gannet so the web server (and the dashboard build) can serve the files.
RSYNC_OPTS = ["-rlt", "--partial", "--human-readable", "--chmod=Du=rwx,Dgo=rx,Fu=rw,Fgo=r"]


def read_env(path):
    """The export VAR="value" lines of config/tillicum.env; the shell environment wins."""
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            m = re.match(r'\s*export\s+([A-Z0-9_]+)="?([^"#]*)"?', line)
            if m:
                out[m.group(1)] = os.path.expandvars(m.group(2).strip())
    out.update({k: v for k, v in os.environ.items() if k in out})
    return out


def md5(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def write_manifest():
    """Checksum every file under results/, reusing sums for files whose size and mtime held."""
    old = {}
    if MANIFEST.exists():
        with open(MANIFEST) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                old[r["path"]] = r
    rows, hashed, total = [], 0, 0
    for p in sorted(RESULTS.rglob("*")):
        if not p.is_file() or p == MANIFEST:
            continue
        rel = p.relative_to(RESULTS).as_posix()
        st = p.stat()
        size, mtime = str(st.st_size), str(int(st.st_mtime))
        prev = old.get(rel)
        if prev and prev["bytes"] == size and prev["mtime"] == mtime:
            digest = prev["md5"]
        else:
            digest = md5(p)
            hashed += 1
        rows.append({"path": rel, "bytes": size, "mtime": mtime, "md5": digest})
        total += st.st_size
    with open(MANIFEST, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["path", "bytes", "mtime", "md5"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"[manifest] {len(rows)} files, {total / 1e9:.2f} GB, {hashed} newly checksummed "
          f"-> results/MANIFEST.tsv")


def run(cmd, dry_run=False):
    print("  $ " + " ".join(cmd))
    return subprocess.run(cmd, check=True, text=True, capture_output=dry_run)


def rsync_to_gannet(dest, dry_run):
    host, _, path = dest.partition(":")
    if not host or not path:
        sys.exit(f"GANNET_RSYNC must look like user@host:/path, got {dest!r}")
    target = f"{dest.rstrip('/')}/results/"
    print(f"[rsync] results/ -> {target}")
    if dry_run:
        out = run(["rsync", *RSYNC_OPTS, "--dry-run", "--itemize-changes",
                   f"{RESULTS}/", target], dry_run=True).stdout
        changes = [l for l in out.splitlines() if l and not l.startswith("cd")]
        print(f"[rsync] dry run: {len(changes)} files or folders would be sent")
        for line in changes[:20]:
            print("    " + line)
        if len(changes) > 20:
            print(f"    ... and {len(changes) - 20} more")
        return
    run(["ssh", host, f"mkdir -p '{path.rstrip('/')}/results'"])
    run(["rsync", *RSYNC_OPTS, "--stats", f"{RESULTS}/", target])
    # Verify: a second pass should find nothing left to send.
    out = run(["rsync", *RSYNC_OPTS, "--dry-run", "--itemize-changes",
               f"{RESULTS}/", target], dry_run=True).stdout
    left = [l for l in out.splitlines() if l.startswith(("<", ">"))]
    if left:
        sys.exit(f"[rsync] {len(left)} files still differ on gannet; rerun before deleting "
                 "anything on Tillicum:\n  " + "\n  ".join(left[:10]))
    print("[rsync] verified: gannet matches results/ (sizes and mtimes)")


def snapshot(max_mb, dry_run):
    """Copy the small summary tables into metadata/results_snapshot/."""
    limit = max_mb * 1e6
    kept, skipped = [], []
    for pattern in SNAPSHOT_TABLES:
        for src in sorted(RESULTS.glob(pattern)):
            rel = src.relative_to(RESULTS)
            dst = SNAP_DIR / rel
            size = src.stat().st_size
            if size <= limit:
                if not dry_run:
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(src, dst)
                    dst.with_name(dst.name + ".gz").unlink(missing_ok=True)
                kept.append(f"{rel} ({size / 1e6:.2f} MB)")
                continue
            data = gzip.compress(src.read_bytes(), mtime=0)
            if len(data) <= limit:
                if not dry_run:
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    dst.with_name(dst.name + ".gz").write_bytes(data)
                    dst.unlink(missing_ok=True)
                kept.append(f"{rel}.gz ({len(data) / 1e6:.2f} MB gzipped)")
            else:
                skipped.append(f"{rel} ({len(data) / 1e6:.1f} MB even gzipped; gannet only)")
    verb = "would snapshot" if dry_run else "snapshot"
    print(f"[snapshot] {verb} {len(kept)} tables into metadata/results_snapshot/")
    for k in kept:
        print("    " + k)
    for s in skipped:
        print("    skipped " + s)
    return bool(kept)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dry-run", action="store_true", help="show what would happen, change nothing")
    ap.add_argument("--no-rsync", action="store_true", help="skip the gannet transfer")
    ap.add_argument("--max-mb", type=float, default=10.0,
                    help="largest table to commit, after gzip (default 10 MB; GitHub warns at 50)")
    args = ap.parse_args()

    if not RESULTS.is_dir():
        sys.exit(f"No results/ folder at {RESULTS}")
    env = read_env(REPO / "config" / "tillicum.env")

    if not args.dry_run:
        write_manifest()
    if not args.no_rsync:
        dest = env.get("GANNET_RSYNC")
        if not dest:
            sys.exit("Set GANNET_RSYNC in config/tillicum.env (or the environment).")
        rsync_to_gannet(dest, args.dry_run)
    changed = snapshot(args.max_mb, args.dry_run)

    if changed and not args.dry_run:
        print("\nNext: python3 scripts/build_dashboard.py  # optional local preview\n"
              "      git add metadata/ && git commit -m 'Update results snapshot' && git push")


if __name__ == "__main__":
    main()
