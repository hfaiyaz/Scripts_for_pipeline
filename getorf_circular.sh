#!/bin/sh

#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=03:00:00
#SBATCH --mem=32G
#SBATCH --ntasks=1
#SBATCH --account=amc-general
#SBATCH --job-name=getorf_C_neoformans_circular
#SBATCH --output=/scratch/alpine/fhasan1@xsede.org/data/getorf_C_neoformans_circular_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

module load emboss

python3 getorf_circular.py /scratch/alpine/fhasan1@xsede.org/C_neoformans_circular_contigs.fna /pl/active/Viralogue/C_neoformans_circular_translated_333aa_contigs.fa