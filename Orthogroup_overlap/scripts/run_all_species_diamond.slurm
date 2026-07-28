#!/bin/bash -l
#SBATCH --job-name=multi_RBH
#SBATCH --partition=cpu.q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=multispecies_rbh/slurm/multi_RBH.%j.out
#SBATCH --error=multispecies_rbh/slurm/multi_RBH.%j.err

set -euo pipefail

module add singularity

WORK="/data/home/lihuifang/projects/Oryza_dsf/09.ortholog/SC_overlap_compare"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

cd "$WORK"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate diamond_env

diamond version

mkdir -p multispecies_rbh/{db,results,logs}

tail -n +2 species_prefix_map.tsv |
while IFS=$'\t' read -r CODE GENOME_PREFIX TRANSCRIPTOME_PREFIX SPECIES
do
    echo "========================================"
    echo "Processing ${CODE}: ${SPECIES}"
    echo "========================================"

    GENOME_FASTA="multispecies_rbh/input/${CODE}.genome.fa"
    TRANSCRIPTOME_FASTA="multispecies_rbh/input/${CODE}.transcriptome.fa"

    if [[ ! -s "$GENOME_FASTA" ]]; then
        echo "ERROR: missing $GENOME_FASTA" >&2
        exit 1
    fi

    if [[ ! -s "$TRANSCRIPTOME_FASTA" ]]; then
        echo "ERROR: missing $TRANSCRIPTOME_FASTA" >&2
        exit 1
    fi

    diamond makedb \
        --in "$GENOME_FASTA" \
        --db "multispecies_rbh/db/${CODE}.genome"

    diamond makedb \
        --in "$TRANSCRIPTOME_FASTA" \
        --db "multispecies_rbh/db/${CODE}.transcriptome"

    diamond blastp \
        --query "$TRANSCRIPTOME_FASTA" \
        --db "multispecies_rbh/db/${CODE}.genome" \
        --out "multispecies_rbh/results/${CODE}.transcriptome_vs_genome.tsv" \
        --outfmt 6 \
            qseqid sseqid pident length qlen slen \
            qstart qend sstart send evalue bitscore \
        --very-sensitive \
        --evalue 1e-5 \
        --max-target-seqs 10 \
        --max-hsps 1 \
        --threads "$THREADS" \
        > "multispecies_rbh/logs/${CODE}.forward.log" 2>&1

    diamond blastp \
        --query "$GENOME_FASTA" \
        --db "multispecies_rbh/db/${CODE}.transcriptome" \
        --out "multispecies_rbh/results/${CODE}.genome_vs_transcriptome.tsv" \
        --outfmt 6 \
            qseqid sseqid pident length qlen slen \
            qstart qend sstart send evalue bitscore \
        --very-sensitive \
        --evalue 1e-5 \
        --max-target-seqs 10 \
        --max-hsps 1 \
        --threads "$THREADS" \
        > "multispecies_rbh/logs/${CODE}.reverse.log" 2>&1

    FORWARD_QUERIES=$(
        cut -f1 \
        "multispecies_rbh/results/${CODE}.transcriptome_vs_genome.tsv" |
        sort -u |
        wc -l
    )

    REVERSE_QUERIES=$(
        cut -f1 \
        "multispecies_rbh/results/${CODE}.genome_vs_transcriptome.tsv" |
        sort -u |
        wc -l
    )

    echo "${CODE}: forward queries aligned = ${FORWARD_QUERIES}"
    echo "${CODE}: reverse queries aligned = ${REVERSE_QUERIES}"
done

echo "All 13 species completed."
