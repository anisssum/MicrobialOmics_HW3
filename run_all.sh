#!/usr/bin/env bash
# Full pipeline.
#   conda env create -f environment.yml && conda activate microsporidia-viruses && bash run_all.sh
# Runtime: about 45 min, nearly all of it waiting on NCBI. Downloads are cached.
set -euo pipefail
export NCBI_EMAIL="${NCBI_EMAIL:-anonymous@example.org}"

python scripts/00_download.py            # viral and cellular CDS + mitochondrial panel
python scripts/01_label_viruses.py       # /host -> NCBI Taxonomy -> host class
python scripts/02_composition.py         # 59-number synonymous codon vectors
python scripts/02b_homology.py           # homology groups -> clusters of genomes
python scripts/03_tests.py               # blocks A-E -> results/stats.txt
python scripts/04_screen_microsporidia.py  # viruses with no host in the record
python scripts/05_figures.py             # Fig 1-3
python scripts/06_slides.py              # the three-slide deck
echo "Done: results/figures, results/tables, results/stats.txt"
