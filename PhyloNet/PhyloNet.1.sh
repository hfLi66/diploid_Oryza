#!/bin/bash
#SBATCH  -J net1
#SBATCH  -p cpu.q
#SBATCH  -N 1
#SBATCH --ntasks-per-node=40
#SBATCH -n 40
#SBATCH  -o  PhyloNet1.log
#module add openmpi3

java -jar PhyloNetv3_8_2.jar script1.nex
