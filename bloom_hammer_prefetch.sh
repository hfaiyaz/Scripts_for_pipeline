#!/bin/sh

#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=20:00:00
#SBATCH --mem=48G
#SBATCH --ntasks=12
#SBATCH --account=amc-general
#SBATCH --job-name=neoformans_regular_test
#SBATCH --output=./data/neoformans_regular_%J.out
#SBATCH --array=1-10
#SBATCH --mail-user=holly.vose@cuanschutz.edu
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

module load sra-toolkit
module load biobloom

python3 bloom_hammer_prefetch.py /projects/hvose@xsede.org/AccessionLists/c_neoformans_10_test.txt \
$SLURM_ARRAY_TASK_ID $SLURM_ARRAY_TASK_COUNT $SLURM_NTASKS \
/projects/$USER/bloom_references/neoformans.bf /scratch/alpine/hvose@xsede.org/neoformans_out/