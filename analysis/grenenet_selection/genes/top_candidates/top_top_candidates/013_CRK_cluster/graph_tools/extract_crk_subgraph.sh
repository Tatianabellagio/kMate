#!/bin/bash
#SBATCH --job-name=crk_subgraph
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=/global/home/users/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/013_CRK_cluster/graph_tools/logs/extract_%j.log
# Cut the CRK cluster (Chr4 12,133,000-12,166,500 on the TAIR10 path) out of the Minigraph-Cactus graph the panel was
# built from, keeping every assembly's path, as GFA for graph tube-map tools (odgi viz, vg / Sequence Tube Map).
# Read-only on the graph. New folder: 013_CRK_cluster/graph_tools (no existing CRK file is touched).
VG=/global/home/users/tbellg/miniforge3/envs/vg/bin/vg
GBZ=/global/scratch/users/tbellg/pang/pang_1001gplus/pang_all/output/pang_1001gplus_all.gbz
D=/global/home/users/tbellg/kmate/analysis/grenenet_selection/genes/top_candidates/top_top_candidates/013_CRK_cluster/graph_tools
cd $D
echo "== reference paths"; $VG paths -x $GBZ -L -Q TAIR10 2>&1 | head -10
echo "== sample names (first 5)"; $VG paths -x $GBZ -M 2>&1 | head -6
REF=$($VG paths -x $GBZ -L -Q TAIR10 2>/dev/null | grep -E "Chr4" | head -1); echo "REF path: $REF"
echo "== chunk A (default)"; $VG chunk -x $GBZ -p "${REF}:12133000-12166500" -c 1 -O gfa -t 4 > crk_A.gfa 2> logs/chunkA.err; tail -3 logs/chunkA.err
echo "   segments $(grep -c '^S' crk_A.gfa)  walks $(grep -c '^W' crk_A.gfa)  paths $(grep -c '^P' crk_A.gfa)"
echo "== chunk B (-T, haplotype traversals)"; $VG chunk -x $GBZ -p "${REF}:12133000-12166500" -c 1 -T -O gfa -t 4 > crk_B.gfa 2> logs/chunkB.err; tail -3 logs/chunkB.err
echo "   segments $(grep -c '^S' crk_B.gfa)  walks $(grep -c '^W' crk_B.gfa)  paths $(grep -c '^P' crk_B.gfa)"
ls -la crk_*.gfa
echo DONE
