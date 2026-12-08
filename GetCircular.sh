#!/bin/sh

#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=16:00:00
#SBATCH --mem=4G
#SBATCH --ntasks=1
#SBATCH --account=amc-general
#SBATCH --job-name=GetCicrular_C_neo_exhaustive
#SBATCH --output=./data/GetCicrular_C_neo_exhaustive_%J.out
#SBATCH --mail-user=faiyaz.hasan@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

python3 /scratch/alpine/fhasan1@xsede.org/get_circular_exhaustive.py /scratch/alpine/fhasan1@xsede.org/C_neoformans_triple_noMatch.fasta /scratch/alpine/fhasan1@xsede.org/C_neoformans_circular_exhaustive.fna
