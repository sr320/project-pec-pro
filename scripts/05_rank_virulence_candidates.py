#!/usr/bin/env python3
"""
Phase 5: Merge Foldseek structural hits (full-length + Merizo domains across
PDB, AFDB50, BFVD, CATH50) with Phase 0 FHCF-3 triage metadata, classify hits
into target SSWD virulence fold categories:
  1. Pore-forming toxins (aerolysin, cytolysin, MACPF, CDC, ClyA, TcdA/TcdB, VasX)
  2. MARTX / RTX repeat & effector modules (RTX, CPD, RID, ABH, MCF, RRSP, ACD)
  3. Lipases / Phospholipases (Tle1-5, GDSL/SGNH, patatin, PLA2, lecithinase)
  4. Proteases / ECM-degrading enzymes (M4/vibriolysin, M6, M9 collagenase, M91)
  5. T6SS effectors & toxins (PAAR/VgrG/Hcp-linked, Tae/Tge, HNH/GHH nuclease, Tse)

Outputs:
  - virulence_candidates_ranked.tsv  (all structural virulence hits, ranked)
  - hypothetical_dark_matter_hits.tsv (hits where FHCF-3 annotation is hypothetical/DUF)
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

VIRULENCE_PATTERNS: dict[str, re.Pattern] = {
    "pore_forming_toxin": re.compile(
        r"\b(aerolysin|pore[- ]forming|cytolysin|hemolysin|haemolysin|macpf|"
        r"cholesterol[- ]dependent|clya|tcda|tcdb|vasx|colicin|leukocidin|"
        r"alpha[- ]hemolysin|beta[- ]barrel toxin|cry toxin|delta[- ]endotoxin)\b",
        re.IGNORECASE,
    ),
    "martx_rtx_repeat": re.compile(
        r"\b(martx|rtx|repeats[- ]in[- ]toxin|cysteine protease domain|cpd|"
        r"rho[- ]inactivation|alpha/beta hydrolase effector|mcf|rrsp|acd|"
        r"parallel beta[- ]roll|calcium[- ]binding repeat|frpa|hlya)\b",
        re.IGNORECASE,
    ),
    "lipase_phospholipase": re.compile(
        r"\b(lipase|phospholipase|patatin|gdsl|sgnh|lecithinase|tle[1-5]|"
        r"esterase|acylhydrolase|sphingomyelinase|lysophospholipase)\b",
        re.IGNORECASE,
    ),
    "protease_ecm": re.compile(
        r"\b(protease|peptidase|collagenase|metalloprotease|thermolysin|"
        r"vibriolysin|elastase|gelatinase|mucinase|chitinase|hyaluronidase|"
        r"chondroitinase|subtilisin|serralysin|m4 family|m6 family|m9 family|m91)\b",
        re.IGNORECASE,
    ),
    "t6ss_effector": re.compile(
        r"\b(type vi|t6ss|vgrg|paar|hcp|mix domain|fix domain|tae[1-4]|tge[1-3]|"
        r"tse[1-8]|tox[- ]ghh|hnh nuclease|nad\+? glycohydrolase|res domain|"
        r"amidase effector|muramidase|peptidoglycan hydrolase|immunity protein)\b",
        re.IGNORECASE,
    ),
}

FOLDSEEK_COLS = [
    "query",
    "target",
    "fident",
    "alnlen",
    "evalue",
    "bits",
    "alntmscore",
    "qtmscore",
    "ttmscore",
    "lddt",
    "prob",
    "qcov",
    "tcov",
    "qlen",
    "tlen",
    "theader",
]


def base_protein_id(query_name: str) -> str:
    """Strip .pdb/.cif extensions and Merizo _dom_N suffixes to recover WP_ ID."""
    q = re.sub(r"\.(pdb|cif)$", "", query_name)
    q = re.sub(r"_dom_\d+$", "", q)
    return q


def classify_header(text: str) -> list[str]:
    cats = []
    for cat, pat in VIRULENCE_PATTERNS.items():
        if pat.search(text):
            cats.append(cat)
    return cats


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--triage-tsv", required=True)
    parser.add_argument("--foldseek-dir", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--min-tm", type=float, default=0.45)
    parser.add_argument("--max-evalue", type=float, default=1e-2)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load Phase 0 triage table
    triage: dict[str, dict] = {}
    with open(args.triage_tsv, "r") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            triage[row["protein_id"]] = row

    foldseek_dir = Path(args.foldseek_dir)
    tsv_files = sorted(foldseek_dir.glob("*.tsv"))
    if not tsv_files:
        print(f"[warn] No Foldseek TSV files found in {foldseek_dir}")
        return

    best_hits: list[dict] = []
    for tsv in tsv_files:
        source_run = tsv.stem  # e.g., domains_vs_pdb
        with open(tsv, "r") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < len(FOLDSEEK_COLS):
                    continue
                rec = dict(zip(FOLDSEEK_COLS, parts))
                try:
                    alntm = float(rec["alntmscore"])
                    evalue = float(rec["evalue"])
                    fident = float(rec["fident"])
                    prob = float(rec["prob"])
                except ValueError:
                    continue
                if alntm < args.min_tm or evalue > args.max_evalue:
                    continue

                prot_id = base_protein_id(rec["query"])
                meta = triage.get(prot_id, {})
                cats = classify_header(rec["theader"])
                is_t6ss_nb = meta.get("is_t6ss_neighborhood") == "1"
                is_hyp = meta.get("is_hypothetical") == "1"
                is_accessory = not bool(meta.get("exact_caim594_uniprot"))

                # Keep if it matches a virulence fold class OR sits in a T6SS neighborhood
                # OR is a hypothetical protein with a strong remote fold hit (TM >= 0.5, fident < 30%)
                is_remote_dark_matter = is_hyp and alntm >= 0.50 and fident < 30.0
                if not (cats or is_t6ss_nb or is_remote_dark_matter):
                    continue

                # Composite prioritization score
                score = alntm * 100.0
                if cats:
                    score += 25.0
                if is_hyp:
                    score += 20.0  # dark-matter discovery bonus
                if is_accessory:
                    score += 15.0  # divergent/unique vs non-SSWD CAIM 594
                if is_t6ss_nb:
                    score += 15.0  # T6SS operon guilt-by-association
                if fident < 25.0:
                    score += 10.0  # BLAST-invisible remote homology
                if "pdb" in source_run:
                    score += 10.0  # experimentally determined target fold

                best_hits.append(
                    {
                        "priority_score": round(score, 2),
                        "protein_id": prot_id,
                        "locus_tag": meta.get("locus_tag", ""),
                        "length_aa": meta.get("length_aa", ""),
                        "fhcf3_product": meta.get("product", ""),
                        "is_hypothetical": meta.get("is_hypothetical", ""),
                        "is_t6ss_neighborhood": meta.get("is_t6ss_neighborhood", ""),
                        "is_accessory_vs_caim594": int(is_accessory),
                        "virulence_categories": ",".join(cats) if cats else "remote_fold_hit",
                        "search_source": source_run,
                        "query_unit": rec["query"],
                        "target": rec["target"],
                        "target_header": rec["theader"],
                        "alntmscore": rec["alntmscore"],
                        "fident": rec["fident"],
                        "evalue": rec["evalue"],
                        "prob": rec["prob"],
                        "lddt": rec["lddt"],
                        "qcov": rec["qcov"],
                        "tcov": rec["tcov"],
                    }
                )

    best_hits.sort(key=lambda x: -x["priority_score"])

    # Deduplicate to top 3 hits per (protein_id, search_source)
    seen_counts: dict[tuple[str, str], int] = {}
    filtered = []
    for h in best_hits:
        key = (h["protein_id"], h["search_source"])
        seen_counts[key] = seen_counts.get(key, 0) + 1
        if seen_counts[key] <= 3:
            filtered.append(h)

    if not filtered:
        print("[Phase 5] No hits passed thresholds.")
        return

    cols = list(filtered[0].keys())
    all_out = out_dir / "virulence_candidates_ranked.tsv"
    with open(all_out, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(filtered)

    hyp_hits = [h for h in filtered if str(h["is_hypothetical"]) == "1"]
    hyp_out = out_dir / "hypothetical_dark_matter_hits.tsv"
    with open(hyp_out, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(hyp_hits)

    print(
        f"[Phase 5] Wrote {len(filtered)} ranked virulence hits -> {all_out}\n"
        f"[Phase 5] Wrote {len(hyp_hits)} hypothetical dark-matter hits -> {hyp_out}"
    )


if __name__ == "__main__":
    main()
