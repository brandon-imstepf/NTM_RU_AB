#!/bin/bash
#SBATCH --job-name=ntm_parfor_check
#SBATCH --partition=nodes
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=logs/parfor_check_%j.out

cd /home/bimstepf/endor/vault/NTM_RU_AB/Transport_Network_Neumann
/opt/matlab/r2022b/bin/matlab -nodisplay -nosplash -batch "addpath('/home/bimstepf/endor/vault/NTM_RU_AB/Transport_Network_Neumann'); run('/home/bimstepf/endor/vault/NTM_RU_AB/cluster/R_test_Sweep.m')"
