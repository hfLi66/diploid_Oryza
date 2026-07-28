# QuIBL analysis

This folder contains files associated with QuIBL analyses used to evaluate the relative contributions of incomplete lineage sorting (ILS) and introgression-associated signals among diploid *Oryza* species.

## Input files

- `3973_singlecopy_gene.tree`
  
  Gene trees inferred from 3,973 single-copy orthologous genes.

- `alltree.nwk`

  Gene tree file used as input for QuIBL analyses.

- `sampleInputFile.txt`

  QuIBL input configuration file.

## Results

The QuIBL output files include:

- Triplet-level summaries.
- Branch-level summaries.
- Pairwise introgression fraction estimates.
- Non-independence-aware branch summaries.

Visualization files include:

- Pairwise heatmaps.
- Candidate introgression fraction distributions.
- Branch-level candidate introgression summaries.
- ΔBIC distributions.

## Scripts

- `QuIBL.safe.py`
- `QuIBL_result_analysis_oryza.R`

Script used for QuIBL analysis processing and summary generation.

## Software

QuIBL