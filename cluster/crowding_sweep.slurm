#!/bin/bash
#SBATCH --job-name=ntm_crowding_sweep
#SBATCH --partition=nodes
#SBATCH --array=0-14
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=23:00:00
#SBATCH --output=logs/crowding_sweep_%A_%a.out

cd /home/bimstepf/endor/vault/NTM_RU_AB/Transport_Network_Neumann
/opt/matlab/r2022b/bin/matlab -nodisplay -nosplash -batch "call_NTM_crowding_sweep_cluster"
