#!/usr/bin/env python3
"""
Phase 0: Fetch Vibrio pectenicida FHCF-3 (GCF_049194845.1) proteome & GFF3
and non-SSWD reference V. pectenicida CAIM 594 (UP000269041) from NCBI/UniProt,
then perform structural annotation triage:
  - Identify "hypothetical protein" / uncharacterized ORFs
  - Flag giant ORFs (>1,200 aa; e.g., MARTX/RTX toxins)
  - Flag T6SS core genes & ±10-ORF genomic neighborhoods (effector candidates)
  - Flag known/annotated toxin keywords (aerolysin, RTX, MARTX, lipase, protease, etc.)
  - Identify exact/near-exact matches to CAIM 594 (UP000269041, in AFDB)
  - Output clean FASTA splits & triage master table for Tillicum GPU jobs
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request
import zipfile
from collections import defaultdict
from pathlib import Path


NCBI_DATASET_URL = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
    "{accession}/download?include_annotation_type=PROT_FASTA"
    "&include_annotation_type=GENOME_GFF&hydrated=FULLY_HYDRATED"
)
UNIPROT_FASTA_URL = (
    "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta"
    "&query=%28proteome%3A{proteome_id}%29"
)

T6SS_CORE_RE = re.compile(
    r"\b(tss[a-m]|vgrg|hcp|paar|imp[a-m]|vas[a-l]|type vi secretion|t6ss)\b",
    re.IGNORECASE,
)
TOXIN_KEYWORD_RE = re.compile(
    r"\b(aerolysin|hemolysin|haemolysin|cytolysin|martx|rtx|pore[- ]forming|"
    r"toxin|lipase|phospholipase|protease|peptidase|collagenase|metalloprotease|"
    r"vibriolysin|nuclease|effector|colicin|pyocin|lecithinase|mucinase|chitinase)\b",
    re.IGNORECASE,
)
HYPOTHETICAL_RE = re.compile(
    r"(hypothetical protein|uncharacterized protein|duf\d+|domain of unknown function|"
    r"putative protein|unknown function)",
    re.IGNORECASE,
)


def download_file(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[skip] Already exists: {dest}")
        return
    print(f"[fetch] {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "project-pec-pro/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(dest, "wb") as out:
        shutil.copyfileobj(resp, out)
    print(f"[ok] Saved {dest} ({dest.stat().st_size / 1e6:.2f} MB)")


def parse_fasta(path: Path) -> list[tuple[str, str, str]]:
    """Return list of (id, full_header, seq)."""
    records = []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        header = None
        chunks = []
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    rec_id = header.split()[0]
                    records.append((rec_id, header, "".join(chunks)))
                header = line[1:]
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            rec_id = header.split()[0]
            records.append((rec_id, header, "".join(chunks)))
    return records


def write_fasta(records: list[tuple[str, str, str]], dest: Path) -> None:
    with open(dest, "w") as out:
        for _, header, seq in records:
            out.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i : i + 80] + "\n")


def parse_gff_cds_order(gff_path: Path) -> dict[str, dict]:
    """
    Parse RefSeq GFF3 to extract contig, strand, start, end, locus_tag,
    product, and ordered CDS index per contig (for T6SS neighborhood flagging).
    Returns dict keyed by protein_id (e.g., WP_...).
    """
    cds_by_contig: dict[str, list[dict]] = defaultdict(list)
    with open(gff_path, "r") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            contig, _, _, start, end, _, strand, _, attrs_raw = parts
            attrs = {}
            for kv in attrs_raw.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k] = urllib.parse.unquote(v) if hasattr(urllib, "parse") else v
            prot_id = attrs.get("protein_id") or attrs.get("Name")
            if not prot_id:
                continue
            cds_by_contig[contig].append(
                {
                    "protein_id": prot_id,
                    "contig": contig,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                    "locus_tag": attrs.get("locus_tag", ""),
                    "product": attrs.get("product", ""),
                }
            )

    # Sort each contig by start coordinate and flag T6SS neighborhoods (±10 ORFs)
    prot_meta: dict[str, dict] = {}
    for contig, entries in cds_by_contig.items():
        entries.sort(key=lambda x: x["start"])
        t6ss_indices = [
            idx
            for idx, e in enumerate(entries)
            if T6SS_CORE_RE.search(e["product"])
        ]
        for idx, e in enumerate(entries):
            min_dist = (
                min(abs(idx - ti) for ti in t6ss_indices) if t6ss_indices else None
            )
            e["cds_index"] = idx
            e["is_t6ss_core"] = idx in t6ss_indices
            e["t6ss_neighbor_dist"] = min_dist if (min_dist is not None and min_dist <= 10) else ""
            e["is_t6ss_neighborhood"] = min_dist is not None and min_dist <= 10
            prot_meta[e["protein_id"]] = e
    return prot_meta


def extract_uniprot_accession(header: str) -> str:
    # Format: tr|A0A...|A0A..._9VIBR ... or sp|...|...
    parts = header.split()[0].split("|")
    return parts[1] if len(parts) >= 2 else parts[0]


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase 0 triage for V. pectenicida FHCF-3")
    parser.add_argument("--accession", default="GCF_049194845.1")
    parser.add_argument("--uniprot-proteome", default="UP000269041")
    parser.add_argument("--data-dir", default="data")
    parser.add_argument("--results-dir", default="results/phase0_triage")
    parser.add_argument("--esmfold-max-len", type=int, default=1200)
    args = parser.parse_args()

    data_dir = Path(args.data_dir)
    results_dir = Path(args.results_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    # 1. Fetch NCBI FHCF-3 dataset (protein FASTA + GFF3)
    zip_path = data_dir / f"{args.accession}_dataset.zip"
    download_file(NCBI_DATASET_URL.format(accession=args.accession), zip_path)

    fhcf3_faa = data_dir / f"{args.accession}_protein.faa"
    fhcf3_gff = data_dir / f"{args.accession}_genomic.gff"
    if not (fhcf3_faa.exists() and fhcf3_gff.exists()):
        with zipfile.ZipFile(zip_path, "r") as zf:
            for member in zf.namelist():
                if member.endswith("protein.faa"):
                    with zf.open(member) as src, open(fhcf3_faa, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                elif member.endswith("genomic.gff"):
                    with zf.open(member) as src, open(fhcf3_gff, "wb") as dst:
                        shutil.copyfileobj(src, dst)
        print(f"[ok] Extracted {fhcf3_faa} and {fhcf3_gff}")

    # 2. Fetch UniProt UP000269041 (V. pectenicida CAIM 594, in AFDB)
    caim_faa = data_dir / f"{args.uniprot_proteome}_CAIM594.faa.gz"
    download_file(UNIPROT_FASTA_URL.format(proteome_id=args.uniprot_proteome), caim_faa)

    # 3. Parse sequences & GFF3
    import urllib.parse  # ensure available for parse_gff_cds_order

    fhcf3_records = parse_fasta(fhcf3_faa)
    caim_records = parse_fasta(caim_faa)
    gff_meta = parse_gff_cds_order(fhcf3_gff)

    # Index CAIM 594 by exact sequence SHA256 (100% identity & 100% coverage)
    caim_exact: dict[str, str] = {}
    for _, hdr, seq in caim_records:
        h = hashlib.sha256(seq.encode()).hexdigest()
        caim_exact[h] = extract_uniprot_accession(hdr)

    # 4. Triage every FHCF-3 ORF
    rows = []
    splits = {
        "afdb_exact_caim594": [],
        "unmatched_esmfold_le1200": [],
        "priority_colabfold": [],
        "giant_gt1200": [],
        "hypothetical_all": [],
        "t6ss_neighborhood": [],
    }

    for rec_id, hdr, seq in fhcf3_records:
        length = len(seq)
        meta = gff_meta.get(rec_id, {})
        # Extract product from FASTA header if missing in GFF
        product = meta.get("product") or re.sub(r"^\S+\s+", "", hdr)
        product = re.sub(r"\s*\[Vibrio pectenicida\]\s*$", "", product).strip()

        seq_hash = hashlib.sha256(seq.encode()).hexdigest()
        caim_acc = caim_exact.get(seq_hash, "")
        is_exact_caim = bool(caim_acc)
        is_hyp = bool(HYPOTHETICAL_RE.search(product))
        is_t6ss_core = bool(meta.get("is_t6ss_core", False))
        is_t6ss_nb = bool(meta.get("is_t6ss_neighborhood", False))
        is_toxin_kw = bool(TOXIN_KEYWORD_RE.search(product))
        is_giant = length > args.esmfold_max_len

        # Priority for high-accuracy ColabFold/Boltz-2:
        # hypothetical OR T6SS neighborhood OR giant (>1200 aa) OR toxin-keyword unmatched
        is_priority_af2 = (
            is_giant
            or is_t6ss_nb
            or (is_hyp and not is_exact_caim)
            or (is_toxin_kw and not is_exact_caim)
        )

        if is_exact_caim:
            splits["afdb_exact_caim594"].append((rec_id, hdr, seq))
        else:
            if not is_giant:
                splits["unmatched_esmfold_le1200"].append((rec_id, hdr, seq))

        if is_giant:
            splits["giant_gt1200"].append((rec_id, hdr, seq))
        if is_hyp:
            splits["hypothetical_all"].append((rec_id, hdr, seq))
        if is_t6ss_nb:
            splits["t6ss_neighborhood"].append((rec_id, hdr, seq))
        if is_priority_af2:
            splits["priority_colabfold"].append((rec_id, hdr, seq))

        rows.append(
            {
                "protein_id": rec_id,
                "locus_tag": meta.get("locus_tag", ""),
                "contig": meta.get("contig", ""),
                "start": meta.get("start", ""),
                "end": meta.get("end", ""),
                "strand": meta.get("strand", ""),
                "length_aa": length,
                "product": product,
                "exact_caim594_uniprot": caim_acc,
                "afdb_url": (
                    f"https://alphafold.ebi.ac.uk/files/AF-{caim_acc}-F1-model_v4.cif"
                    if caim_acc
                    else ""
                ),
                "is_hypothetical": int(is_hyp),
                "is_giant_gt1200": int(is_giant),
                "is_t6ss_core": int(is_t6ss_core),
                "is_t6ss_neighborhood": int(is_t6ss_nb),
                "t6ss_neighbor_dist": meta.get("t6ss_neighbor_dist", ""),
                "is_toxin_keyword": int(is_toxin_kw),
                "priority_colabfold": int(is_priority_af2),
            }
        )

    # 5. Write TSV master table & split FASTAs
    tsv_path = results_dir / "fhcf3_triage_table.tsv"
    fieldnames = list(rows[0].keys())
    with open(tsv_path, "w") as out:
        out.write("\t".join(fieldnames) + "\n")
        for r in rows:
            out.write("\t".join(str(r[k]) for k in fieldnames) + "\n")

    for name, recs in splits.items():
        write_fasta(recs, results_dir / f"{name}.faa")

    # Also write list of exact AFDB UniProt accessions for batch download
    afdb_list = results_dir / "afdb_exact_uniprot_ids.txt"
    with open(afdb_list, "w") as out:
        for r in rows:
            if r["exact_caim594_uniprot"]:
                out.write(f"{r['protein_id']}\t{r['exact_caim594_uniprot']}\n")

    # 6. Summary JSON + stdout report
    summary = {
        "fhcf3_accession": args.accession,
        "reference_proteome": args.uniprot_proteome,
        "total_fhcf3_orfs": len(fhcf3_records),
        "total_caim594_orfs": len(caim_records),
        "exact_100pct_caim594_afdb_matches": len(splits["afdb_exact_caim594"]),
        "non_exact_orfs_needing_mmseqs_or_folding": len(fhcf3_records) - len(splits["afdb_exact_caim594"]),
        "unmatched_le1200_for_esmfold": len(splits["unmatched_esmfold_le1200"]),
        "hypothetical_total": len(splits["hypothetical_all"]),
        "hypothetical_not_exact_caim594": sum(
            1 for r in rows if r["is_hypothetical"] and not r["exact_caim594_uniprot"]
        ),
        "giant_orfs_gt1200_aa": len(splits["giant_gt1200"]),
        "max_orf_length_aa": max(r["length_aa"] for r in rows),
        "t6ss_core_genes": sum(r["is_t6ss_core"] for r in rows),
        "t6ss_neighborhood_orfs": len(splits["t6ss_neighborhood"]),
        "t6ss_neighborhood_hypothetical": sum(
            1 for r in rows if r["is_t6ss_neighborhood"] and r["is_hypothetical"]
        ),
        "toxin_keyword_orfs": sum(r["is_toxin_keyword"] for r in rows),
        "priority_colabfold_set": len(splits["priority_colabfold"]),
    }
    with open(results_dir / "triage_summary.json", "w") as out:
        json.dump(summary, out, indent=2)

    print("\n=== Phase 0 Triage Summary (V. pectenicida FHCF-3) ===")
    for k, v in summary.items():
        print(f"  {k}: {v}")

    print("\n=== Giant ORFs (>1,200 aa) ===")
    for r in sorted(rows, key=lambda x: -x["length_aa"]):
        if r["is_giant_gt1200"]:
            print(
                f"  {r['protein_id']} ({r['locus_tag']}) | {r['length_aa']} aa | "
                f"exact_CAIM594={bool(r['exact_caim594_uniprot'])} | {r['product']}"
            )


if __name__ == "__main__":
    main()
