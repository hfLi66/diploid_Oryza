#!/bin/bash
#SBATCH --job-name=Dsuite_transCDS
#SBATCH --partition=cpu.q
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=50G
#SBATCH --time=1-00:00:00
#SBATCH --output=02_run_Dsuite_Dtrios_Fbranch.%j.out
#SBATCH --error=02_run_Dsuite_Dtrios_Fbranch.%j.err

set -euo pipefail

module add singularity

IMAGE=/data/home/lihuifang/singf/Geneflow_genek.sif

VCF=01.input/oryza17_transcriptome846.complete_biallelic.vcf
SETS=01.input/oryza17_transcriptome846.sets.txt

TREE_OLD=01.input/species_tree.old_fixed_topology.for_Dsuite.nwk
TREE_OF=01.input/species_tree.orthofinder_topology.for_Dsuite.nwk

echo "============================================"
echo "Dsuite Dtrios and Fbranch for transcriptome CDS SNPs"
echo "Start time: $(date)"
echo "Working directory: $(pwd)"
echo "============================================"

echo
echo "Input files:"
ls -lh "$VCF" "$SETS" "$TREE_OLD" "$TREE_OF"

echo
echo "VCF SNP number:"
grep -vc '^#' "$VCF"

echo
echo "Check Dsuite:"
which singularity
singularity exec "$IMAGE" which Dsuite

mkdir -p 02.Dsuite_old_topology
mkdir -p 03.Dsuite_orthofinder_topology

echo
echo "Running Dsuite Dtrios with old fixed topology..."

singularity exec "$IMAGE" Dsuite Dtrios \
  -t "$TREE_OLD" \
  -k 100 \
  -o 02.Dsuite_old_topology/old_fixed_topology \
  "$VCF" \
  "$SETS" \
  > 02.Dsuite_old_topology/Dtrios.old_fixed_topology.log 2>&1

echo
echo "Running Dsuite Fbranch with old fixed topology..."

singularity exec "$IMAGE" Dsuite Fbranch \
  "$TREE_OLD" \
  02.Dsuite_old_topology/old_fixed_topology_tree.txt \
  > 02.Dsuite_old_topology/old_fixed_topology_Fbranch.txt

echo
echo "Running Dsuite Dtrios with OrthoFinder topology..."

singularity exec "$IMAGE" Dsuite Dtrios \
  -t "$TREE_OF" \
  -k 100 \
  -o 03.Dsuite_orthofinder_topology/orthofinder_topology \
  "$VCF" \
  "$SETS" \
  > 03.Dsuite_orthofinder_topology/Dtrios.orthofinder_topology.log 2>&1

echo
echo "Running Dsuite Fbranch with OrthoFinder topology..."

singularity exec "$IMAGE" Dsuite Fbranch \
  "$TREE_OF" \
  03.Dsuite_orthofinder_topology/orthofinder_topology_tree.txt \
  > 03.Dsuite_orthofinder_topology/orthofinder_topology_Fbranch.txt

echo
echo "Output files:"
find 02.Dsuite_old_topology 03.Dsuite_orthofinder_topology -maxdepth 1 -type f -print -exec ls -lh {} \;

echo
echo "============================================"
echo "Finished"
echo "End time: $(date)"
echo "============================================"
