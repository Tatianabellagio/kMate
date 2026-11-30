#!/bin/bash
# Provenance checks for `te_library_choice.ipynb` (compute node; novelseq env for BLAST+):
#   every RepBase 31.09 A. thaliana entry, and the 269 SPLITREADER family sequences, aligned to the TAIR10 genome.
# The SPLITREADER family sequences are the FAMILY@FAMILY entries of TE_all_Athaliana.fasta (github baduelp/public,
# SPLITREADER_v1.3/TE_sequence), written to provenance/splitreader_fam.fa.
set -euo pipefail
cd /global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection/r1_sv_negative_selection
B=/global/home/users/tbellg/miniforge3/envs/novelseq/bin
P=results/sv_adaptive/te_lib_bench/provenance; DB=results/sv_adaptive/blast/tair10
mkdir -p $P
awk '/^>/{split($0,a,"@"); keep=(substr(a[1],2)==a[2]); if(keep) print ">"a[2]; next} keep' \
  /global/scratch/projects/fc_moilab/tbellg/kmate/telib/baduel2021/TE_all_Athaliana.fasta > $P/splitreader_fam.fa
$B/blastn -task dc-megablast -query /global/scratch/projects/fc_moilab/tbellg/kmate/telib/repbase/RepBase31.09.fasta/athrep.ref \
  -db $DB -evalue 1e-10 -outfmt "6 qseqid qlen sseqid qstart qend sstart send pident length bitscore" \
  -max_target_seqs 50 -max_hsps 200 -num_threads 4 -out $P/repbase_vs_col0.tsv
$B/blastn -task dc-megablast -query $P/splitreader_fam.fa -db $DB -evalue 1e-10 \
  -outfmt "6 qseqid qlen sseqid qstart qend sstart send pident length bitscore" -max_target_seqs 5 -num_threads 4 -out $P/sr_vs_col0.tsv
# SPLITREADER family sequences vs RepBase A. thaliana (main + appendix), both directions, for the library-to-library
# comparison in te_library_choice.ipynb
RB=/global/scratch/projects/fc_moilab/tbellg/kmate/telib/repbase/RepBase31.09.fasta
awk -F'\t' '/^>/{print $1; next}{print}' $RB/athrep.ref > $P/repbase_main.fa
awk -F'\t' '/^>/{sub(/^>/,">APP_",$1); print $1; next}{print}' $RB/appendix/athapp.ref > $P/repbase_app.fa
cat $P/repbase_main.fa $P/repbase_app.fa > $P/repbase_all.fa
$B/makeblastdb -in $P/repbase_all.fa -dbtype nucl -out $P/repbase_all > /dev/null
$B/makeblastdb -in $P/splitreader_fam.fa -dbtype nucl -out $P/splitreader_fam > /dev/null
$B/blastn -task dc-megablast -dust no -query $P/splitreader_fam.fa -db $P/repbase_all -evalue 1e-10 \
  -outfmt "6 qseqid qlen sseqid slen qstart qend sstart send pident length bitscore" -max_target_seqs 20 -num_threads 4 -out $P/sr_vs_repbase.tsv
$B/blastn -task dc-megablast -dust no -query $P/repbase_all.fa -db $P/splitreader_fam -evalue 1e-10 \
  -outfmt "6 qseqid qlen sseqid slen qstart qend sstart send pident length bitscore" -max_target_seqs 20 -num_threads 4 -out $P/repbase_vs_sr.tsv
