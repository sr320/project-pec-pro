# project-pec-pro

Structural annotation and fold-level virulence discovery for ***Vibrio pectenicida* strain FHCF-3** (Sea Star Wasting Disease / SSWD pathogen; NCBI RefSeq `GCF_049194845.1`, BioProject `PRJNA1232168`) on **UW Hyak Tillicum** (`gpu-h200`, NVIDIA H200 141 GB HBM3).

## Dashboard
[**sr320.github.io/project-pec-pro**](https://sr320.github.io/project-pec-pro/) — where each phase
stands, the proteome triage, the folding queue, ESMFold confidence and the ranked virulence
candidates as they appear. Rebuilt by `scripts/build_dashboard.py`
(`.github/workflows/pages.yml`) on every push to `main` and every three hours, so progress mirrored
to gannet shows up without a push.

- `data/phases.yaml` — edit `status` and `note` here as work moves; the dashboard reads it.
- `metadata/phase0_snapshot.json` — committed snapshot of the gitignored phase 0 triage, so the
  Actions build shows the same numbers. Refreshed whenever the build script runs where
  `results/phase0_triage/` exists; commit it after a re-triage.
- Phases 1–5 fill in automatically once their output tables exist in `results/` locally, under
  `$GANNET_URL` (`config/tillicum.env`), or in the committed `metadata/results_snapshot/`. Nothing on the page is typed in by hand.

Preview locally:
```bash
python3 scripts/build_dashboard.py && python3 -m http.server --directory site 8777
```

## Why Fold-Level Annotation?
BLAST and HMMER routinely miss remote bacterial toxins and effectors below ~20% sequence identity. By predicting 3D structures for the FHCF-3 proteome, segmenting multi-domain proteins with **Merizo**, and searching against **PDB, AFDB50, BFVD (phage/viral), and CATH50** with GPU-accelerated **Foldseek**, this pipeline surfaces candidate:
- **Pore-forming toxins** (aerolysin/β-PFT, cytolysin, TcdA/TcdB, VasX)
- **MARTX / RTX repeat & effector modules**
- **Lipases & phospholipases** (Tle1–5, GDSL/SGNH, patatin-like)
- **Proteases & ECM-degrading enzymes** (vibriolysin/M4, M6, M9 collagenase, M91)
- **T6SS effectors** sitting in the *"hypothetical protein"* pile

## Phase 0 Triage Results (`GCF_049194845.1` vs. non-SSWD `UP000269041`)
Running `python3 scripts/00_fetch_and_triage.py` on FHCF-3 produces:
- **3,582** total RefSeq proteins (max length **3,908 aa** — every ORF fits on a single H200 141 GB GPU)
- **594** exact 100% sequence matches to non-SSWD *V. pectenicida* CAIM 594 (`UP000269041`, pulled directly from AFDB)
- **2,988** non-exact / FHCF-3-divergent ORFs (**2,956** ≤ 1,200 aa for ESMFold + **33** giant ORFs > 1,200 aa)
- **506** hypothetical / DUF proteins (**441** divergent from CAIM 594, including a **3,664 aa** hypothetical ORF `WP_421586463.1`)
- **39** T6SS core genes and **159** T6SS-neighborhood ORFs (±10 genes), including **25 hypothetical proteins** inside T6SS loci
- **678** priority ORFs flagged for high-accuracy LocalColabFold AF2 folding (or set `FOLD_ALL_UNMATCHED=1` for uniform AF2 across all 2,988 unmatched ORFs)

## Directory Layout
```text
project-pec-pro/
├── site/index.html                     # GitHub Pages dashboard (reads site/data.json)
├── data/phases.yaml                    # Phase status and open decisions, shown on the dashboard
├── metadata/phase0_snapshot.json       # Committed triage snapshot for the Pages build
├── metadata/results_snapshot/          # Committed small phase 1-5 tables (sync_to_gannet.py)
├── config/tillicum.env                 # srlab account, partitions, GPFS paths (preset)
├── containers/build_containers.sh      # Pulls/builds Apptainer .sif images in /tmp
├── scripts/
│   ├── 00_fetch_and_triage.py          # Phase 0: Fetch FHCF-3 & CAIM 594, triage & split FASTAs
│   ├── build_dashboard.py              # Builds site/data.json for the dashboard
│   ├── sync_to_gannet.py               # Mirror results/ to gannet + refresh committed snapshot
│   ├── run_esmfold_batch.py            # Phase 1B: H200 ESMFold runner with pLDDT triage
│   └── 05_rank_virulence_candidates.py # Phase 5: Classify & rank toxin/effector Foldseek hits
├── slurm/
│   ├── 01_stage_dbs.sbatch             # Stage Foldseek DBs on /gpfs/scrubbed + pull AFDB CIFs
│   ├── 02_prostt5_esmfold.sbatch       # Phase 1: ProstT5 3Di search + ESMFold (1x H200)
│   ├── 03_colabfold_priority.sbatch    # Phase 2: LocalColabFold AF2 (1x H200; tiered or uniform)
│   └── 04_domains_and_foldseek.sbatch  # Phases 3-5: Merizo domains + Foldseek (--gpu 1) + ranking
├── data/                               # Downloaded proteomes & GFF3 (gitignored)
└── results/                            # Triage tables, structures, Foldseek hits (gitignored)
```

## Quick Start on UW Hyak Tillicum

1. **Check configuration** in `config/tillicum.env`. It is preset for the `srlab` account (100 free GPU-hours; check with `hyakusage`), `/gpfs/projects/srlab/project-pec-pro` for code and summary tables (100 GB shared by the whole lab), and `/gpfs/scrubbed/$USER/project-pec-pro` for databases, containers and working files (purged after 60 days). Final results go back to gannet. Edit only if you use a different account or paths.
2. **Build Apptainer containers** (builds in `/tmp` to avoid GPFS locks and home quota limits):
   ```bash
   bash containers/build_containers.sh
   ```
3. **Run Phase 0 triage** (already tested locally; fast CPU step):
   ```bash
   python3 scripts/00_fetch_and_triage.py
   ```
4. **Submit Tillicum H200 pipeline jobs** (chained via Slurm dependencies):
   ```bash
   source config/tillicum.env
   J1=$(sbatch --parsable --account="${HYAK_ACCOUNT}" slurm/01_stage_dbs.sbatch)
   J2=$(sbatch --parsable --account="${HYAK_ACCOUNT}" --dependency=afterok:${J1} slurm/02_prostt5_esmfold.sbatch)
   J3=$(sbatch --parsable --account="${HYAK_ACCOUNT}" --dependency=afterok:${J2} slurm/03_colabfold_priority.sbatch)
   J4=$(sbatch --parsable --account="${HYAK_ACCOUNT}" --dependency=afterok:${J3} slurm/04_domains_and_foldseek.sbatch)
   ```
   *(Optional: pass `--export=ALL,FOLD_ALL_UNMATCHED=1` to `03_colabfold_priority.sbatch` for uniform AlphaFold2 across all 2,988 unmatched ORFs.)*
5. **Send results to gannet after each phase** (login node; gannet is the archive, and Tillicum's
   `/gpfs/projects` is 100 GB for the whole lab while `/gpfs/scrubbed` is purged after 60 days):
   ```bash
   python3 scripts/sync_to_gannet.py --dry-run   # preview
   python3 scripts/sync_to_gannet.py
   git add metadata/ && git commit -m "Update results snapshot" && git push
   ```
   This writes `results/MANIFEST.tsv` (md5 of every file), rsyncs `results/` to
   `$GANNET_RSYNC/results/` and checks that nothing is left to send. Then it copies the small
   summary tables (ESMFold pLDDT, Merizo domains, ProstT5 hits, phase 5 rankings) into
   `metadata/results_snapshot/`, gzipping any table over 10 MB. Structures, ColabFold output and
   Foldseek hit tables stay on gannet only. Nothing is deleted on either side.
6. **Inspect results** in `results/phase5_virulence/virulence_candidates_ranked.tsv` and `results/phase5_virulence/hypothetical_dark_matter_hits.tsv`, and monitor spend with `hyakusage`.
