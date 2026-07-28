# An Integrative Phylogenomic Framework Disentangles Incomplete Lineage Sorting and Introgression in Phylogenetic Discordance among Diploid *Oryza* Species

This repository contains representative input files, output files, and scripts associated with the phylogenomic analyses of diploid *Oryza* species.

This study integrates genome resequencing, transcriptome-derived single-copy orthologs, phylogenetic reconstruction, gene-tree discordance analyses, phylogenetic network inference, QuIBL analyses, allele-sharing tests, genomic localization analyses, and divergence-time estimation to investigate the relative roles of incomplete lineage sorting (ILS) and introgression in generating phylogenetic discordance among diploid *Oryza* lineages.

Different analytical approaches were applied to characterize distinct aspects of evolutionary history, including species-tree relationships, gene-tree discordance, reticulate evolutionary signals, allele-sharing patterns, and genomic signatures associated with historical introgression.

Detailed analytical procedures, software versions, and parameter settings are described in the associated manuscript and in the README files within individual analysis directories.

---

## Repository structure

```text
diploid_*Oryza*/

├── Phylogenetic/                  # Nuclear and chloroplast phylogenetic reconstruction analyses
├── Phyparts_tree/                 # Gene-tree concordance and conflict analyses
├── QuIBL/                         # Evaluation of ILS and introgression-associated components
├── PhyloNet/                      # Phylogenetic network inference
├── Dstats_genome/                 # Genome-wide D-statistic, f4-ratio and f-branch analyses
├── Dstats_transcriptome/          # Transcriptome-derived D-statistic analyses
├── orthogroup_overlap/            # Comparison between transcriptome- and genome-derived single-copy orthogroup datasets
└── MCMCTree/                      # Bayesian divergence-time estimation
```

---

## Organization of analysis folders

Each directory corresponds to an independent analytical module used in the study.

The individual folders contain:

- analysis scripts;
- representative input files;
- parameter settings;
- output files or summary tables;
- workflow descriptions.

Detailed instructions for reproducing each analysis are provided in the README file within each directory.

------

## Reproducibility

The analyses were performed using the software and parameters described in the associated manuscript.

For each analytical module, the corresponding scripts and parameter files are provided together with representative results.

Software versions and computational requirements are documented within individual analysis directories.

The workflows are organized to allow independent reproduction of:

- phylogenetic reconstruction;
- gene-tree discordance analyses;
- ILS and introgression assessment;
- phylogenetic network inference;
- allele-sharing analyses;
- genomic localization of introgression-associated regions;
- divergence-time estimation.

------

## Data availability

The raw sequence data generated in this study are publicly available through the Genome Sequence Archive (GSA) hosted by the China National Center for Bioinformation (CNCB)/National Genomics Data Center (NGDC):

https://ngdc.cncb.ac.cn/gsa

The transcriptome sequencing data are available under BioProject PRJCA056805.

Input data sources, accession information, and sampling details are described in the associated manuscript.

The files provided in this repository correspond to the analyses and results presented in the study.

------

## Analysis overview

The integrated framework combines complementary approaches operating at different evolutionary levels.

Phylogenetic reconstruction and multispecies coalescent analyses were used to establish the backbone species relationships.

Gene-tree discordance analyses were used to evaluate the contribution of incomplete lineage sorting and additional non-ILS signals.

Phylogenetic network analyses and allele-sharing approaches were used to identify reticulate evolutionary signals and lineage-associated patterns of excess allele sharing.

Genomic scans were used to localize candidate regions associated with historical gene flow.

Together, these approaches provide an integrated framework for investigating complex evolutionary histories involving rapid divergence, incomplete lineage sorting, and introgression.

------

## Citation

If you use these materials or workflows, please cite:

Li H.-F., Dai S.-F., Fang T.-L., Gao L.-Z.

*An Integrative Phylogenomic Framework Disentangles Incomplete Lineage Sorting and Introgression in Phylogenetic Discordance among Diploid Oryza Species.*

*New Phytologist.*

---

