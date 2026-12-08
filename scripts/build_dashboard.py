#!/usr/bin/env python3
"""Build site/data.json, the data behind the GitHub Pages dashboard (site/index.html).

Nothing on the page is typed in by hand; it is assembled from:

* data/phases.yaml                       where each phase stands, and open decisions
* config/tillicum.env                    account, partitions, paths, folding thresholds
* results/phase0_triage/                 triage summary and table, when present locally
* metadata/phase0_snapshot.json          committed snapshot of the above, so CI can build
                                         without the gitignored results/ tree
* results/ or gannet                     phase 1-5 outputs (ESMFold pLDDT, Foldseek hits,
                                         ranked virulence candidates) as they appear
* metadata/results_snapshot/             committed copies of the small phase 1-5 tables
                                         (scripts/sync_to_gannet.py), used when neither
                                         results/ nor gannet has them
* NCBI (live)                            whether the FHCF-3 assembly is still public

Run from the repo root:  python3 scripts/build_dashboard.py

When run where results/phase0_triage exists, it refreshes metadata/phase0_snapshot.json;
commit that file so the scheduled GitHub Actions build shows the same numbers.
"""
import csv
import gzip
import io
import json
import os
import re
import subprocess
import urllib.error
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
REPO_URL = "https://github.com/sr320/project-pec-pro"
SNAPSHOT = REPO / "metadata" / "phase0_snapshot.json"
RESULTS_SNAPSHOT = REPO / "metadata" / "results_snapshot"
UA = {"User-Agent": "pec-pro-dashboard"}

# Virulence fold categories, in the order scripts/05_rank_virulence_candidates.py defines them.
CATEGORY_LABELS = {
    "pore_forming_toxin": "Pore-forming toxins",
    "martx_rtx_repeat": "MARTX / RTX modules",
    "lipase_phospholipase": "Lipases / phospholipases",
    "protease_ecm": "Proteases / ECM-degrading",
    "t6ss_effector": "T6SS effectors",
    "remote_fold_hit": "Other remote fold hits",
}

LENGTH_BINS = [(0, 100), (100, 200), (200, 300), (300, 500), (500, 800),
               (800, 1200), (1200, 2000), (2000, 10000)]


def get(url, timeout=30):
    """Text of a URL, '' if the server says 404, None if it could not be reached."""
    try:
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return "" if e.code == 404 else None
    except Exception:
        return None


def tsv_rows(text):
    return list(csv.DictReader(io.StringIO(text), delimiter="\t")) if text else []


def num(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def read_env(path):
    """The export VAR="value" lines of config/tillicum.env, as a dict."""
    out = {}
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        m = re.match(r'\s*export\s+([A-Z0-9_]+)="?([^"#]*)"?', line)
        if m:
            out[m.group(1)] = m.group(2).strip()
    return out


def short(n):
    """1200 -> 1.2k, so the length-axis labels do not collide."""
    if n < 1000:
        return str(n)
    return f"{n / 1000:g}k"


def bin_label(lo, hi):
    return f"{short(lo)}+" if hi >= 10000 else f"{short(lo)}–{short(hi)}"


def build_phase0():
    """Triage numbers from results/, falling back to the committed snapshot."""
    summary_path = REPO / "results" / "phase0_triage" / "triage_summary.json"
    table_path = REPO / "results" / "phase0_triage" / "fhcf3_triage_table.tsv"
    if not (summary_path.exists() and table_path.exists()):
        if SNAPSHOT.exists():
            snap = json.loads(SNAPSHOT.read_text())
            snap["from_snapshot"] = True
            return snap
        return None

    summary = json.loads(summary_path.read_text())
    rows = tsv_rows(table_path.read_text())

    lengths = [int(num(r["length_aa"])) for r in rows]
    hist = []
    for lo, hi in LENGTH_BINS:
        n = sum(1 for L in lengths if lo <= L < hi)
        folded = sum(1 for r, L in zip(rows, lengths)
                     if lo <= L < hi and not r["exact_caim594_uniprot"])
        hist.append({"label": bin_label(lo, hi), "lo": lo, "hi": hi,
                     "total": n, "to_fold": folded})

    contigs = []
    for name, n in Counter(r["contig"] for r in rows).most_common():
        sub = [r for r in rows if r["contig"] == name]
        contigs.append({
            "contig": name,
            "orfs": n,
            "hypothetical": sum(r["is_hypothetical"] == "1" for r in sub),
            "t6ss": sum(r["is_t6ss_core"] == "1" for r in sub),
            "t6ss_neighborhood": sum(r["is_t6ss_neighborhood"] == "1" for r in sub),
            "toxin_keyword": sum(r["is_toxin_keyword"] == "1" for r in sub),
            "priority": sum(r["priority_colabfold"] == "1" for r in sub),
            "max_len": max(int(num(r["length_aa"])) for r in sub),
        })

    def longest(filt, n=8):
        sel = sorted((r for r in rows if filt(r)), key=lambda r: -int(num(r["length_aa"])))[:n]
        return [{"protein_id": r["protein_id"], "locus_tag": r["locus_tag"],
                 "contig": r["contig"], "length_aa": int(num(r["length_aa"])),
                 "product": r["product"],
                 "hypothetical": r["is_hypothetical"] == "1",
                 "t6ss_neighborhood": r["is_t6ss_neighborhood"] == "1",
                 "toxin_keyword": r["is_toxin_keyword"] == "1",
                 "priority": r["priority_colabfold"] == "1",
                 "matched": bool(r["exact_caim594_uniprot"])} for r in sel]

    # The folding queue, as the Slurm jobs will see it.
    queue = [
        {"route": "AFDB download", "label": "Exact match to CAIM 594",
         "n": summary["exact_100pct_caim594_afdb_matches"],
         "note": "structure pulled straight from AlphaFold DB, no folding"},
        {"route": "ESMFold", "label": "Divergent, ≤ 1,200 aa",
         "n": summary["unmatched_le1200_for_esmfold"],
         "note": "one H200 pass, pLDDT triage at 75"},
        {"route": "AlphaFold2", "label": "Priority set for LocalColabFold",
         "n": summary["priority_colabfold_set"],
         "note": "hypothetical, T6SS-neighborhood, toxin-keyword and low-pLDDT ORFs"},
        {"route": "AlphaFold2", "label": "Giant ORFs > 1,200 aa",
         "n": summary["giant_orfs_gt1200_aa"],
         "note": f"longest {summary['max_orf_length_aa']:,} aa, fits on one 141 GB H200"},
    ]

    return {
        "summary": summary,
        "length_hist": hist,
        "contigs": contigs,
        "queue": queue,
        "longest_overall": longest(lambda r: True),
        "longest_hypothetical": longest(lambda r: r["is_hypothetical"] == "1"),
        "from_snapshot": False,
    }


GANNET_DOWN = []  # set when any gannet read fails, so the page can say so


def read_snapshot(rel_path):
    """Committed copy of a results/ table in metadata/results_snapshot/, plain or gzipped."""
    snap = RESULTS_SNAPSHOT / Path(rel_path).relative_to("results")
    if snap.exists():
        return snap.read_text()
    gz = snap.with_name(snap.name + ".gz")
    if gz.exists():
        return gzip.decompress(gz.read_bytes()).decode("utf-8", "replace")
    return None


def find_output(rel_path, gannet_base):
    """Text of a pipeline output: local results/, then gannet, then the committed snapshot.
    Returns (text, where); text is '' when it exists nowhere yet."""
    local = REPO / rel_path
    if local.exists():
        return local.read_text(), "local"
    if gannet_base:
        text = get(f"{gannet_base}/{rel_path}")
        if text:
            return text, "gannet"
        if text is None:
            GANNET_DOWN.append(rel_path)
    snap = read_snapshot(rel_path)
    if snap:
        return snap, "snapshot"
    return "", "missing"


def build_downstream(gannet_base):
    """Phase 1-5 outputs, as far as they exist anywhere."""
    out = {"esmfold": None, "foldseek": None, "virulence": None}

    text, where = find_output("results/phase1_esmfold/esmfold_plddt.tsv", gannet_base)
    rows = tsv_rows(text)
    if rows:
        plddt = [num(r["mean_plddt"]) for r in rows]
        bands = [("≥ 90 very high", 90, 101), ("70–90 confident", 70, 90),
                 ("50–70 low", 50, 70), ("< 50 very low", 0, 50)]
        out["esmfold"] = {
            "where": where,
            "n": len(rows),
            "mean": round(sum(plddt) / len(plddt), 1),
            "above_cutoff": sum(p >= 75 for p in plddt),
            "bands": [{"label": lab, "n": sum(lo <= p < hi for p in plddt)} for lab, lo, hi in bands],
        }

    text, where = find_output("results/phase5_virulence/virulence_candidates_ranked.tsv", gannet_base)
    rows = tsv_rows(text)
    if rows:
        cats = Counter()
        for r in rows:
            for c in (r.get("virulence_categories") or "remote_fold_hit").split(","):
                if c:
                    cats[c] += 1
        proteins = {r["protein_id"] for r in rows}
        hyp = {r["protein_id"] for r in rows if r.get("is_hypothetical") == "1"}
        top = []
        for r in rows[:25]:
            top.append({
                "priority_score": num(r.get("priority_score")),
                "protein_id": r.get("protein_id", ""),
                "locus_tag": r.get("locus_tag", ""),
                "length_aa": r.get("length_aa", ""),
                "product": r.get("fhcf3_product", ""),
                "categories": [c for c in (r.get("virulence_categories") or "").split(",") if c],
                "source": r.get("search_source", ""),
                "target_header": r.get("target_header", ""),
                "alntmscore": num(r.get("alntmscore")),
                "fident": num(r.get("fident")),
                "evalue": r.get("evalue", ""),
                "hypothetical": r.get("is_hypothetical") == "1",
                "t6ss_neighborhood": r.get("is_t6ss_neighborhood") == "1",
            })
        out["virulence"] = {
            "where": where,
            "hits": len(rows),
            "proteins": len(proteins),
            "hypothetical_proteins": len(hyp),
            "categories": [{"key": k, "label": CATEGORY_LABELS.get(k, k), "n": n}
                           for k, n in sorted(cats.items(), key=lambda kv: -kv[1])],
            "top": top,
        }

    searches = []
    for unit in ("fulllength", "domains"):
        for db in ("pdb", "afdb50", "bfvd", "cath50"):
            rel = f"results/phase4_foldseek/{unit}_vs_{db}.tsv"
            text, where = find_output(rel, gannet_base)
            # foldseek --format-output tables have no header row; column 1 is the query
            rows = [line.split("\t", 1)[0] for line in (text or "").splitlines() if line.strip()]
            if rows:
                searches.append({"unit": unit, "db": db, "hits": len(rows),
                                 "queries": len(set(rows)), "where": where})
    if searches:
        out["foldseek"] = {"searches": searches,
                           "hits": sum(s["hits"] for s in searches),
                           "queries": max(s["queries"] for s in searches)}
    out["gannet_reachable"] = not GANNET_DOWN
    return out


def check_sources(env):
    """Live checks: the FHCF-3 assembly and BioProject are still public."""
    checked = []
    eu = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?retmode=json"
    for label, db, term in (
        (f"Assembly {env.get('FHCF3_ACCESSION', 'GCF_049194845.1')}", "assembly",
         env.get("FHCF3_ACCESSION", "GCF_049194845.1")),
        ("BioProject PRJNA1232168", "bioproject", "PRJNA1232168"),
    ):
        text = get(f"{eu}&db={db}&term={term}")
        try:
            n = int(json.loads(text)["esearchresult"]["count"]) if text else None
        except (ValueError, KeyError, TypeError):
            n = None
        checked.append({"what": label, "found": None if n is None else n > 0})
    url = f"https://rest.uniprot.org/proteomes/{env.get('UNIPROT_REF_PROTEOME', 'UP000269041')}"
    text = get(url)
    checked.append({"what": f"Reference proteome {env.get('UNIPROT_REF_PROTEOME', 'UP000269041')}"
                            " (non-SSWD CAIM 594)",
                    "found": None if text is None else bool(text)})
    return checked


def main():
    env = read_env(REPO / "config" / "tillicum.env")
    phases_cfg = yaml.safe_load((REPO / "data" / "phases.yaml").read_text())
    phases = phases_cfg.get("phases", [])
    for p in phases:
        p["note"] = " ".join(str(p.get("note", "")).split())

    phase0 = build_phase0()
    if phase0 and not phase0["from_snapshot"]:
        SNAPSHOT.parent.mkdir(parents=True, exist_ok=True)
        SNAPSHOT.write_text(json.dumps({k: v for k, v in phase0.items()
                                        if k != "from_snapshot"}, indent=1) + "\n")

    gannet = (env.get("GANNET_URL") or "").rstrip("/")
    downstream = build_downstream(gannet)

    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO,
                                capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        commit = ""

    s = (phase0 or {}).get("summary", {})
    structures_done = 0
    if downstream["esmfold"]:
        structures_done += downstream["esmfold"]["n"]
    structures_done += s.get("exact_100pct_caim594_afdb_matches", 0) if phase0 else 0
    to_model = s.get("total_fhcf3_orfs", 0)

    data = {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "commit": commit,
        "repo_url": REPO_URL,
        "gannet_url": gannet,
        "gannet_available": downstream["gannet_reachable"],
        "organism": "Vibrio pectenicida FHCF-3",
        "accession": env.get("FHCF3_ACCESSION", "GCF_049194845.1"),
        "reference_proteome": env.get("UNIPROT_REF_PROTEOME", "UP000269041"),
        "compute": {
            "cluster": "UW Hyak Tillicum",
            "account": env.get("HYAK_ACCOUNT", ""),
            "partition": env.get("GPU_PARTITION", ""),
            "gpu": "NVIDIA H200 141 GB HBM3",
            "esmfold_max_len": int(num(env.get("ESMFOLD_MAX_LEN"), 1200)),
            "plddt_cutoff": num(env.get("ESMFOLD_PLDDT_CUTOFF"), 75.0),
        },
        "phases": phases,
        "open_decisions": phases_cfg.get("open_decisions", []),
        "phase0": phase0,
        "esmfold": downstream["esmfold"],
        "foldseek": downstream["foldseek"],
        "virulence": downstream["virulence"],
        "sources": check_sources(env),
        "totals": {
            "orfs": to_model,
            "structures_available": structures_done,
            "phases_done": sum(p["status"] == "done" for p in phases),
            "phases": len(phases),
            "in_progress": [p["title"] for p in phases if p["status"] == "in_progress"],
        },
    }

    out = REPO / "site" / "data.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {out.relative_to(REPO)}: {to_model} ORFs, "
          f"phase 0 {'from snapshot' if (phase0 or {}).get('from_snapshot') else 'from results/'}, "
          f"{'virulence table found' if data['virulence'] else 'no virulence table yet'}")


if __name__ == "__main__":
    main()
