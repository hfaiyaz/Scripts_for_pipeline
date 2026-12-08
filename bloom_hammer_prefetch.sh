#!/bin/sh

#SBATCH --nodes=1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --time=12:00:00
#SBATCH --mem=8GG
#SBATCH --ntasks=12
#SBATCH --account=amc-general
#SBATCH --job-name=C_neoformans_daily_test
#SBATCH --output=./data/C_neoformans_daily_test_%J.out
#SBATCH --array=1-200
#SBATCH --mail-user=[INSERT EMAIL HERE]
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

module load bloom_suite

python3 ./bloom_hammer_prefetch.py /pl/active/Viralogue/c_neoformans_[INSERT FILE NUMBER HERE].txt \
$SLURM_ARRAY_TASK_ID $SLURM_ARRAY_TASK_COUNT $SLURM_NTASKS \
/pl/active/Viralogue/neoformans.bf /scratch/alpine/$USER/neoformans_out/