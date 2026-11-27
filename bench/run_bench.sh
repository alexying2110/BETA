#!/bin/bash
# Back-to-back timing: original (py2.7/Rosetta) vs new, interleaved, N runs each; appends to bench/timings.tsv
# Usage: bench/run_bench.sh "<case1> <case2> ..." [N]
set -u
B=/Users/yingalex/code/optimizer/beta
source $B/baseline/env.sh          # sets PATH to the original env; run_orig
NEWBIN=/Users/yingalex/code/optimizer/.mamba/envs/beta-dev/bin/beta
W=/private/tmp/claude-501/-Users-yingalex-code-optimizer/be3dbe8f-04b0-4ca5-9211-6bd4c2688b3d/scratchpad/bench
mkdir -p $W
T=$REPO/BETA_test_data; D=$DATA
args() {
  case $1 in
    smoke_basic)  echo "basic -p $T/3656_peaks.bed -e $T/AR_diff_expr.xls -k LIM -g hg19 -n AR --da 500 --info 1,2,6";;
    smoke_minus)  echo "minus -p $T/3656_peaks.bed -g hg19 -n AR";;
    bench_basic)  echo "basic -p $D/GSM6481881_AR_DHT01_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_refseq.tsv -k LIM -g hg19 -n ARb";;
    bench_gname2) echo "basic -p $D/GSM6481881_AR_DHT01_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_symbol.tsv -k LIM -g hg19 -n ARs --gname2";;
    bench_minus)  echo "minus -p $D/GSM3138626_AR_LNCaP_DHT_peaks.bed -g hg19 -n ARm --pn 20000";;
    bench_large)  echo "basic -p $D/GSM3138626_AR_LNCaP_DHT_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_refseq.tsv -k LIM -g hg19 -n ARL --pn 20000";;
    smoke_plus)   echo "plus -p $T/3656_peaks.bed -e $T/AR_diff_expr.xls -k LIM -g hg19 -n AR --da 500 --gs $D/genome/hg19.fa";;
    bench_plus)   echo "plus -p $D/GSM6481881_AR_DHT01_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_refseq.tsv -k LIM -g hg19 -n ARb --gs $D/genome/hg19.fa";;
  esac
}
measure() {  # measure <label> <case> <run> <log>
  local wall=$(grep " real" $4 | awk '{print $1}') rss=$(grep "maximum resident" $4 | awk '{print $1}')
  echo -e "$2\t$1\t$3\t$wall\t$rss" | tee -a $B/bench/timings.tsv
}
N=${2:-3}
for c in $1; do
  for r in $(seq 1 $N); do
    run_orig $W/orig_$c $(args $c); measure orig $c $r $W/orig_$c/stderr.txt
    extra=""; [[ $c == *plus ]] && extra="-t 2"
    rm -rf $W/new_$c; ( /usr/bin/time -l $NEWBIN $(args $c) $extra -q -o $W/new_$c ) > $W/new_$c.log 2>&1; measure new $c $r $W/new_$c.log
  done
done
