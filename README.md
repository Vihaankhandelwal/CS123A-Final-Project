## Project Report

[CS123A Phylogenetic Tree Building — Full Report](https://docs.google.com/document/d/1CE12dw__Aq9S-3htstLOIC1HnQPKMWbD/edit?usp=sharing&ouid=115570527199843329660&rtpof=true&sd=true)

---

# CS123A Bioinformatics Project — Phylogenetic Tree Building Algorithm Comparison

## Team Members

| Name | Major | Email |
|---|---|---|
| Herga Aman Kedlaya | Data Science | hergaaman.kedlaya@sjsu.edu |
| Shiva Anne | Data Science | shiva.anne@sjsu.edu |
| Sujan Nandikal | CS & Linguistics | sujan.nandikolsunilkumar@sjsu.edu |
| Vihaan Khandelwal | Data Science | vihaan.khandelwal@sjsu.edu |

## Requirements

Python 3.9 or later is required.

**Python packages:**
```
pip install -r requirements.txt
```

**External tools (must be installed separately):**

- **MAFFT:** https://mafft.cbrc.jp/alignment/software/
  - Mac: `brew install mafft`
  - Conda: `conda install -c bioconda mafft`

- **FastTree:** http://www.microbesonline.org/fasttree/
  - Mac: `brew install fasttree`
  - Conda: `conda install -c bioconda fasttree`

> FastTree is required only for Maximum Likelihood tree construction. If FastTree is not installed, the ML step will be skipped and a warning will be printed. UPGMA and NJ will still run normally.

## Datasets

Sequences are downloaded automatically from NCBI GenBank when you run `main.py`. The script fetches cytochrome c oxidase subunit I (COX1) gene sequences from vertebrates in three sizes:

- **small:** 15 sequences
- **medium:** 50 sequences
- **large:** 150 sequences

An internet connection is required for the first run. Downloaded FASTA files are cached in `data/raw/` and reused on subsequent runs.

## How to Run

Run all commands from the project root directory (where this README lives). Do **not** `cd` into `src/` — all paths are relative to the project root.

```bash
# Full pipeline (download, align, build trees, evaluate, visualize)
python src/main.py

# Skip download and use existing data/raw/ files
python src/main.py --skip-download

# Run only on the small dataset (faster for testing)
python src/main.py --datasets small

# Run only UPGMA and NJ (skip ML/FastTree)
python src/main.py --skip-ml
```

## Output

After running, outputs are written to:

| Directory | Contents |
|---|---|
| `results/trees/` | Newick tree files (.nwk) for each algorithm and dataset |
| `results/figures/` | PNG plots (tree visualizations, runtime charts, RF charts) |
| `results/metrics/` | CSV files with runtime and Robinson-Foulds distance data |

## Project Structure

```
cs123Project/
├── src/
│   ├── main.py                 End-to-end pipeline runner
│   ├── data_acquisition.py     Download sequences from NCBI
│   ├── alignment.py            Sequence alignment + distance matrix
│   ├── upgma.py                UPGMA algorithm (from scratch)
│   ├── neighbor_joining.py     Neighbor-Joining algorithm (from scratch)
│   ├── maximum_likelihood.py   Maximum Likelihood via FastTree
│   ├── evaluation.py           RF distance, bootstrap support, runtime
│   └── visualization.py        Tree plots and comparison charts
├── data/
│   ├── raw/                    Downloaded FASTA files
│   └── aligned/                MAFFT-aligned FASTA files
├── results/
│   ├── trees/                  Generated Newick files
│   ├── figures/                Plots
│   └── metrics/                CSV results
├── hands_on_exercise/
│   └── exercise.md             Tutorial for non-programmers
├── requirements.txt
└── README.md
```
