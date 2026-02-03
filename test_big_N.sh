#!/bin/bash
#SBATCH --nodes=1
#SBATCH --time=07-00:00:00
#SBATCH -o output_%j.out                    
#SBATCH -e error_%j.err                   
#SBATCH --job-name=test_sweep
#SBATCH --mem=160G
#SBATCH --partition=lotterhos

echo "Job started at: $(date)"
module load anaconda3/2024.06
eval "$(conda shell.bash hook)"
conda activate 2d-sweep

L1=500
L2=500
rho=500
m=0.25
s=0.005
T_post_sweep=1000
r=1e-8
OUTNAME="big_N"

echo "SLiM sim started at: $(date)"
slim -d L1=$L1 -d L2=$L2 -d rho=$rho -d m=$m -d s=$s -d r=$r -d OUTNAME=\"$OUTNAME\" 2d_spatial_sweep.slim
echo "slim sim finished at: $(date)"
echo "running post-sweep msprime sims for $T_post_sweep generations at: $(date)"
python -u post_slim_process.py $OUTNAME $T_post_sweep
echo "finished pyslim + msprime post-processing at: $(date)"
