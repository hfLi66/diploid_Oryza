# MCMCTree divergence-time analysis

This folder contains files associated with Bayesian divergence-time estimation using MCMCTree.

## Analysis overview

Divergence times were estimated using transcriptome-derived single-copy orthologous coding sequences.

Two calibration constraints were incorporated:

- *Leersia*–*Oryza* divergence.
- *O. meridionalis*-related divergence constraint.

Calibration uncertainty was modeled using Bayesian priors.

## Folder contents

### 01.usedata3

Contains input files and control files used for MCMCTree analyses.

### 02.baseml_BV

Contains intermediate files generated during branch-length estimation.

### 03.mcmctree_summary

Contains summarized posterior divergence-time estimates.

### 04.results_chains_1B

Contains results from four independent MCMC chains, including:

- Control files.
- Tree files.
- MCMC output files.
- Chain-specific results.

## Software

MCMCTree implemented in PAML