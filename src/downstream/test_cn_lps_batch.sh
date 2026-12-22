#!/bin/bash
# Run from the repository root. Simulate Slurm locally, finishing chunks in reverse order.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
script=src/downstream/run_cn_lps_batch.sh
bash -n "$script"
sbatch() {
 local array="" i
 [[ " $* " == *" --time=02:00:00 "* && " $* " == *" --mem=${MEMORY:-2G} "* ]] || return 4
 while [[ $1 == --* ]]; do
   case "$1" in --array=*) array=$1 ;; esac
   shift
 done
 if [[ -n $array ]]; then
    [[ "$array" == "--array=${EXPECTED:-0-2%40}" ]] || return 3
    for i in ${TASKS:-2 1 0}; do
      if [[ "$i" == "${FAIL:-none}" ]]; then return 1; fi
      SLURM_ARRAY_TASK_ID=$i bash "$@" >&2 || return 1
    done
 else
    if [[ "$2" == _merge && "${HOLD:-}" == yes ]]; then return 1; fi
    bash "$@" >&2 || return 1
 fi
 echo 123
}
squeue() { echo "${ACTIVE:-}"; }
export -f sbatch squeue
tmp=$(mktemp -d)
echo "$tmp"
python - "$tmp" <<'PY'
import gzip,sys,pathlib
d=pathlib.Path(sys.argv[1])
header='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n'
row='chr1\t{}\t.\tCAGCAG\tCAGCAGCAG\t.\tPASS\tMOTIF=CAG;REFCN=2\tGT:CN:DS:DP:SD\t0/1:2,3:(CAG)2,(CAG)3:20:10,10\t0/0:2,2:(CAG)2,(CAG)2:22:11,11'
data=header+'\n'.join(row.format(i) for i in [10,20,30,40,50])
(d/'in.vcf').write_bytes(data.encode())
(d/'in.vcf.gz').write_bytes(gzip.compress(data.encode()))
(d/'samples').write_text('S1\n')
PY
python src/downstream/cn_lps_stats_atarva.py --vcf "$tmp/in.vcf" --out "$tmp/ref.tsv" --samples "$tmp/samples"
for ext in vcf vcf.gz; do
 bash "$script" --vcf "$tmp/in.$ext" --out "$tmp/out dir/$ext.tsv" --chunk-size 2 --samples "$tmp/samples"
 cmp "$tmp/ref.tsv" "$tmp/out dir/$ext.tsv"
done
out="$tmp/recovery.tsv"
if FAIL=0 bash "$script" --vcf "$tmp/in.vcf.gz" --out "$out" --chunk-size 2 --samples "$tmp/samples"; then
    exit 1
fi
work=$(dirname "$(find "$tmp" -name run.args -print -quit)")
test -f "$work/results/chunk_000002.tsv"
if ACTIVE=${work##*/} bash "$script" --resume "$work"; then exit 1; fi
printf 'invalid\n' > "$work/results/chunk_000001.tsv"
MEMORY=4G EXPECTED=0,1%2 TASKS="1 0" bash "$script" --resume "$work" --mem 4G --max-jobs 2
cmp "$tmp/ref.tsv" "$out"
test ! -d "$work"
if HOLD=yes EXPECTED=0-0%40 TASKS=0 bash "$script" --vcf "$tmp/in.vcf" --out "$tmp/merge.tsv" --samples "$tmp/samples"; then exit 1; fi
work=$(dirname "$(find "$tmp" -name run.args -print -quit)")
EXPECTED=none bash "$script" --resume "$work"
cmp "$tmp/ref.tsv" "$tmp/merge.tsv"
echo PASS
