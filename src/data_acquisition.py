"""Download biological sequence datasets from NCBI GenBank."""

import os
import time
from Bio import Entrez, SeqIO

Entrez.email = "sujan.nandikolsunilkumar@sjsu.edu"

DATASET_QUERIES = {
    "small":  ("COX1[Gene] AND Vertebrata[Organism] AND 500:700[SLEN]", 15),
    "medium": ("COX1[Gene] AND Vertebrata[Organism] AND 500:700[SLEN]", 50),
    "large":  ("COX1[Gene] AND Vertebrata[Organism] AND 500:700[SLEN]", 150),
}


def _fetch_ids(query: str, max_count: int) -> list[str]:
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=max_count)
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"]


def _fetch_sequences(ids: list[str], out_path: str) -> None:
    handle = Entrez.efetch(
        db="nucleotide",
        id=",".join(ids),
        rettype="fasta",
        retmode="text",
    )
    with open(out_path, "w") as f:
        f.write(handle.read())
    handle.close()


def download_datasets(raw_dir: str, force: bool = False) -> dict[str, str]:
    """Download all three dataset sizes to raw_dir. Returns {size: fasta_path}."""
    os.makedirs(raw_dir, exist_ok=True)
    paths = {}
    for size, (query, count) in DATASET_QUERIES.items():
        out_path = os.path.join(raw_dir, f"{size}.fasta")
        paths[size] = out_path
        if os.path.exists(out_path) and not force:
            print(f"  [skip] {size} dataset already exists at {out_path}")
            continue
        print(f"  Downloading {count} sequences for '{size}' dataset...")
        ids = _fetch_ids(query, count)
        if not ids:
            print(f"  WARNING: No sequences found for query: {query}")
            continue
        _fetch_sequences(ids, out_path)
        time.sleep(0.5)  # be polite to NCBI
        records = list(SeqIO.parse(out_path, "fasta"))
        print(f"  Saved {len(records)} sequences to {out_path}")
    return paths


def load_fasta(fasta_path: str):
    """Return a list of SeqRecord objects from a FASTA file."""
    return list(SeqIO.parse(fasta_path, "fasta"))
