#!/bin/bash
#SBATCH --job-name=crk_anchored
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=/global/home/users/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/013_CRK_cluster/graph_tools/logs/anchored_%j.log
cd /global/home/users/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/013_CRK_cluster/graph_tools
~/miniforge3/envs/kmate/bin/python region_gfa_anchored.py && bash odgi_render.sh
