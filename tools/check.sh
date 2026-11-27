#!/bin/bash
# Gate: run the NEW code on every baseline case and diff against the golden outputs.
# Usage: bench/check.sh [case-substring,...]   (default: all cases with a golden dir)
set -u
B=/Users/yingalex/code/optimizer/beta
export MAMBA_ROOT_PREFIX=/Users/yingalex/code/optimizer/.mamba
NEW=${NEW_OUT:-/private/tmp/claude-501/-Users-yingalex-code-optimizer/be3dbe8f-04b0-4ca5-9211-6bd4c2688b3d/scratchpad/gate}
BETA="micromamba run -n beta-dev beta"
T=$B/repo/BETA_test_data; D=$B/data
sel=${1:-all}
want() { [[ $sel == all || $sel == *"$1"* ]] && [[ -d $B/baseline/$1/out ]]; }
fail=0
run() {  # run <case> <args...>
  local c=$1; shift
  rm -rf "$NEW/$c"; mkdir -p "$NEW"
  /usr/bin/time -l $BETA "$@" -q -o "$NEW/$c" > "$NEW/$c.log" 2>&1
  grep -E "real|maximum resident" "$NEW/$c.log" | tr -s ' ' | tr '\n' ' '; echo
  python3 $B/bench/compare.py $B/baseline/$c/out "$NEW/$c" || fail=1
}
want smoke_basic  && run smoke_basic basic $T/3656_peaks.bed -e $T/AR_diff_expr.xls -k LIM -g hg19 -n AR --da 500 --info 1,2,6
want smoke_minus  && run smoke_minus minus $T/3656_peaks.bed -g hg19 -n AR
want smoke_bl     && run smoke_bl basic $T/3656_peaks.bed -e $T/AR_diff_expr.xls -k LIM -g hg19 -n ARbl --bl
want smoke_cuf    && run smoke_cuf basic $T/349_peaks.bed -e $T/CUF_expr.diff -k CUF -g hg19 -n CUF --da 1000
want smoke_plus   && run smoke_plus plus $T/3656_peaks.bed -e $T/AR_diff_expr.xls -k LIM -g hg19 -n AR --da 500 -f $D/genome/hg19.fa -t 2
want bench_basic  && run bench_basic basic $D/GSM6481881_AR_DHT01_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_refseq.tsv -k LIM -g hg19 -n ARb
want bench_gname2 && run bench_gname2 basic $D/GSM6481881_AR_DHT01_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_symbol.tsv -k LIM -g hg19 -n ARs --gname2
want bench_minus  && run bench_minus minus $D/GSM3138626_AR_LNCaP_DHT_peaks.bed -g hg19 -n ARm --pn 20000
want bench_large  && run bench_large basic $D/GSM3138626_AR_LNCaP_DHT_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_refseq.tsv -k LIM -g hg19 -n ARL --pn 20000
want bench_plus   && run bench_plus plus $D/GSM6481881_AR_DHT01_peaks.bed -e $D/GSE211638_DHT01_vs_DHT0_limma_refseq.tsv -k LIM -g hg19 -n ARb -f $D/genome/hg19.fa -t 2
exit $fail
