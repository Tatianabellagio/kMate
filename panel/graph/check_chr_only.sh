#!/bin/bash
#SBATCH --job-name=check_chr_only
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --output=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/graph/logs/check_chr_only_%j.out
# Verifies that every FASTA in seqfile.txt (the graph's 136 inputs) equals `samtools faidx <source> Chr1 Chr2 Chr3 Chr4
# Chr5` of its source: 01_assemblies/<id>.scaffolds_contigs.fa.gz for the 82, pang_69/upload_genome/<acc>.fasta for the
# 53, ref_gen/TAIR10.nuclear.Chr.fa for TAIR10. Compares bytes, and if those differ, the sequences with line breaks
# removed (samtools 1.23 keeps the source's line width; the pang_69 sources are single-line FASTAs and the files used
# for the graph are wrapped at 60, so those 53 differ in wrapping only). Prints one line per input
# (OK_BYTES / OK_SEQUENCE / DIFF) and a summary. Read-only.
# env: kmate. Usage: sbatch panel/graph/check_chr_only.sh
set -uo pipefail
SAMTOOLS=/global/home/users/tbellg/miniforge3/envs/kmate/bin/samtools
P=/global/scratch/users/tbellg/pang
G=/global/scratch/projects/fc_moilab/tbellg/kmate/panel/graph
ok=0; okseq=0; bad=0
unwrap() { awk '/^>/{if(s!="")print s; print; s=""; next}{s=s $0} END{if(s!="")print s}' | md5sum | cut -d' ' -f1; }
while IFS=$'\t' read -r name path; do
    local_path=${path/\/home\/tbellagio\/scratch\/pang/$P}
    case "$local_path" in
        */20260209_Exposito-Alonso/chr_only/TAIR10.chr.fa) src=$P/ref_gen/TAIR10.nuclear.Chr.fa ;;
        */20260209_Exposito-Alonso/chr_only/*) src=$P/pang_1001gplus/20260209_Exposito-Alonso/01_assemblies/$name.scaffolds_contigs.fa.gz ;;
        */pang_69/chr_only/*) src=$P/pang_69/upload_genome/$name.fasta ;;
        *) echo "UNKNOWN $name $path"; bad=$((bad+1)); continue ;;
    esac
    a=$($SAMTOOLS faidx "$src" Chr1 Chr2 Chr3 Chr4 Chr5 | md5sum | cut -d' ' -f1)
    b=$(md5sum < "$local_path" | cut -d' ' -f1)
    if [ "$a" = "$b" ]; then echo -e "OK_BYTES\t$name\t$b"; ok=$((ok+1)); continue; fi
    a=$($SAMTOOLS faidx "$src" Chr1 Chr2 Chr3 Chr4 Chr5 | unwrap); b=$(unwrap < "$local_path")
    if [ "$a" = "$b" ]; then echo -e "OK_SEQUENCE\t$name\t$b"; okseq=$((okseq+1)); else echo -e "DIFF\t$name\t$a\t$b"; bad=$((bad+1)); fi
done < $G/seqfile.txt
echo "SUMMARY ok_bytes=$ok ok_sequence=$okseq diff=$bad (expected ok_bytes+ok_sequence=136, diff=0)"
