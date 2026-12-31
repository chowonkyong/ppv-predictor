# PPV Strain Predictor

Streamlit app for plum pox virus (PPV) strain assignment (D, M, T, C, W)
from a nucleotide sequence, with nearest reference genomes, gene-wise
amino-acid variants, sequence completeness check, country similarity
and an open-set reject flag. Canonical 6-mer centroid model trained on
581 high-confidence ORF sequences (D 336, M 139, T 58, C 28, W 20).

## Run locally
```bash
pip install -r requirements.txt
streamlit run app.py
```
Deploy on Streamlit Community Cloud with main file `app.py`.

## What it does
- Strain assignment with centroid cosine and margin
- Open-set reject flag for inputs of at least 6,000 nt: flagged when
  the centroid margin or top cosine falls below the 1st percentile of
  the 581-genome training cohort (margin 0.0107, top cosine 0.9867).
  A flag means the genome may belong to a strain outside D/M/T/C/W or
  may not be PPV; confirm by phylogenetic analysis. The same combined
  rule form rejected 581/581 genomes in the manuscript
  leave-one-strain-out analysis.
- 12-window ancestry pattern and mosaic-candidate flag (not a formal
  recombination test)
- Five nearest reference genomes (accession, strain, country, host,
  best-offset ungapped identity) from the 581-genome cohort
- Gene-wise amino-acid variants against the PPV-D reference
  LC375092.1 (*Prunus mume*, Japan). Position-wise comparison without
  alignment; indels inflate downstream counts, especially for PPV-C
  and PPV-W whose ORF lengths differ from the reference.
- ORF completeness check (length, start/stop codons, internal stops)
- Country similarity, top 5 country groups (similarity only, not an
  origin claim)
- CP 140 nt primer check (*in silico* only)
- Auxiliary host and country archive-similarity scores. These are
  **not** host or origin determination; see validation limits below.

## Validation
Strain balanced accuracy was 1.0000 in random, cluster, country, host,
batch-proxy and period splits (centroid). Host and country prediction
were weak under group-external splits. Full table:
`validation_results.tsv`.

## Files
`app.py`, `predictor.py`, `model.json`,
`reference_orfs_1.fasta` ... `reference_orfs_6.fasta` (581 cohort ORFs,
split for upload size limits), `reference_metadata.tsv`,
`validation_results.json`, `validation_results.tsv`, `examples/`,
`tests/`, `LICENSE`.
