# Overlap between transcriptome- and genome-derived single-copy orthogroup datasets

## Purpose

The 846 transcriptome-derived single-copy orthogroups and the 3,973
genome-derived single-copy orthogroups were identified in two independent
OrthoFinder analyses using different taxon sets. Consequently, orthogroup
identifiers from the two analyses are not directly comparable.

This workflow performs a sequence-based comparison to estimate the overlap
between the two independently generated orthogroup datasets.

## Input datasets

The analysis used:

- 846 transcriptome-derived single-copy orthogroups identified across
  16 diploid *Oryza* species and *Leersia perrieri*;
- 3,973 genome-derived single-copy orthogroups identified across
  12 diploid *Oryza* species and *L. perrieri*;
- 13 species shared between the two datasets.

Each orthogroup FASTA file contained one protein sequence per species.
Protein headers were reformatted as:

```text
Orthogroup_ID|Original_sequence_ID
```

The correspondence between genome and transcriptome species prefixes is
 provided in `species_prefix_map.tsv`.

## Workflow

The analysis consisted of four steps:

1. Extract one protein representative for each of the 13 shared species from
    every transcriptome- and genome-derived orthogroup.
2. Conduct reciprocal DIAMOND protein searches separately for each shared
    species.
3. Identify unique reciprocal best hits and classify them according to
    sequence identity and alignment coverage.
4. Integrate species-specific reciprocal best hits to identify consistent
    orthogroup correspondences across species.

The DIAMOND searches were performed using:

```
--very-sensitive
--evalue 1e-5
--max-target-seqs 10
--max-hsps 1
```

The ten highest-scoring hits were retained so that tied best hits could be
 identified rather than being treated as unique matches.

## Conservative matching criteria

An orthogroup pair was considered a strict species-level match when the
 corresponding proteins satisfied all of the following criteria:

- unique reciprocal best hit in both search directions;
- amino-acid identity of at least 80%;
- alignment coverage of at least 70% for both proteins;
- E-value no greater than `1 × 10^-10`.

A conservative multispecies orthogroup match additionally required:

- support from at least two shared species;
- consistent identification of the same transcriptome-to-genome orthogroup
   correspondence across supporting species;
- absence of conflicting strict mappings;
- a one-to-one correspondence between the transcriptome- and genome-derived
   orthogroups.

Support from at least three shared species was also evaluated as a more
 stringent sensitivity criterion.

## Results

Among the 846 transcriptome-derived single-copy orthogroups:

- 270 had at least one strict species-level reciprocal best hit;
- 259 were consistently matched to 259 genome-derived orthogroups by at least
   two shared species;
- 237 remained matched when support from at least three shared species was
   required;
- no conflicting strict orthogroup mappings were detected among species.

The 259 conservatively matched orthogroup pairs represented:

- 30.61% of the 846 transcriptome-derived orthogroups;
- 6.52% of the 3,973 genome-derived orthogroups.

These results indicate partial but clearly identifiable overlap between the
 two independently generated single-copy orthogroup datasets.

## Scripts

- `scripts/extract_all_species_sc.py`
   Extracts species-specific proteins from the two orthogroup datasets.
- `scripts/run_all_species_diamond.slurm`
   Performs reciprocal DIAMOND searches for the 13 shared species.
- `scripts/integrate_multispecies_rbh.py`
   identifies species-specific reciprocal best hits and integrates them across
   species.

## Main output files

- `results/extraction_summary.tsv`
   Number of proteins extracted for each shared species.
- `results/per_species_rbh_summary.tsv`
   Summary of reciprocal best-hit classifications for each species.
- `results/orthogroup_pair_support.tsv`
   Species-level support for each transcriptome-to-genome orthogroup pair.
- `results/transcriptome_og_consensus.tsv`
   Integrated correspondence and support for every transcriptome-derived
   orthogroup.
- `results/transcriptome_og_species_matrix.tsv`
   Species-by-orthogroup matrix of reciprocal best-hit classifications.
- `results/conservative_overlap_ge2.tsv`
   Conservative one-to-one orthogroup matches supported by at least two shared
   species.
- `results/conservative_overlap_ge3.tsv`
   More stringent orthogroup matches supported by at least three shared
   species.
- `results/multispecies_overlap_summary.txt`
   Overall thresholds and summary statistics.

## Reproducibility

The Python scripts use only the Python standard library. DIAMOND was installed
 through Bioconda. Exact software versions are provided in
 `software_versions.txt`.

Cluster-specific settings in the Slurm script, including the partition,
 resource requests, and Conda environment name, should be adjusted for the
 local computing environment.