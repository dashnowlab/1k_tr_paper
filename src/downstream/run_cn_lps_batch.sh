#!/bin/bash
# Launch with bash from the activated analysis environment on a Slurm login node.
set -euo pipefail

die() { echo "$*" >&2; exit 1; }
resources=(--parsable --partition=acpu --qos=cpu-normal --ntasks=1
           --cpus-per-task=1 --time=02:00:00)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

# Slurm runs a spool copy of this file. Pass the original shared path to the jobs.
case ${1:-} in
    _prepare)
        script=$2 work=$3 memory=$4 limit=$5
        resources+=("--mem=$memory" "--comment=${work##*/}")
        mapfile -d '' -t config < "$work/run.args"
        input=${config[0]} output=${config[1]} size=${config[2]}
        analysis="$(dirname "$script")/cn_lps_stats_atarva.py"
        if [[ ! -f "$work/counts" ]]; then
        python - "$input" "$work" "$size" <<'PY'
import gzip
import itertools
import sys
from pathlib import Path

source, directory, size = sys.argv[1:]
work = Path(directory)
opener = gzip.open if source.endswith(".gz") else open
with opener(source, "rb") as vcf, (work / "counts.partial").open("w") as counts:
    header = bytearray()
    for line in vcf:
        header.extend(line)
        if line.startswith(b"#CHROM\t"):
            break
        if not line.startswith(b"#"):
            raise ValueError("Expected VCF header before records")
    else:
        raise ValueError("Missing #CHROM header")

    records = (line for line in vcf if not line.startswith(b"#") and line.strip())
    for index, first in enumerate(records):
        path = work / "vcf" / f"chunk_{index:06d}.vcf.gz"
        with gzip.open(path, "wb", compresslevel=1) as chunk:
            chunk.write(header)
            chunk.write(first)
            count = 1
            for record in itertools.islice(records, int(size) - 1):
                chunk.write(record)
                count += 1
        print(count, file=counts)
if not (work / "counts.partial").stat().st_size:
    raise ValueError("No records in input VCF")
(work / "counts.partial").replace(work / "counts")
PY
            chunks=$(wc -l < "$work/counts")
            pending="0-$((chunks-1))"
        else
            pending=$(bash "$script" _check "$work" "$output" "$analysis")
        fi
        dependency=()
        if [[ -n "$pending" ]]; then
            array=$(sbatch "${resources[@]}" --job-name=cn_lps \
                --array="$pending%$limit" --output="$work/logs/%A_%a.log" \
                "$script" _worker "$work" "$analysis" "${config[@]:3}")
            echo "Submitted array $array for chunks $pending"
            dependency=(--dependency="afterok:${array%%;*}" --kill-on-invalid-dep=yes)
        fi
        sbatch "${resources[@]}" --job-name=cn_lps_merge \
            "${dependency[@]}" --output="$work/logs/merge.log" "$script" _merge "$work" "$output" "$analysis"
        ;;
    _worker)
        work=$2 analysis=$3
        shift 3
        printf -v chunk 'chunk_%06d' "${SLURM_ARRAY_TASK_ID:?}"
        python "$analysis" --vcf "$work/vcf/$chunk.vcf.gz" \
            --out "$work/results/$chunk.partial.tsv" "$@"
        mv -- "$work/results/$chunk.partial.tsv" "$work/results/$chunk.tsv"
        ;;
    _merge|_check)
        python - "$2" "$3" "$4" "$1" <<'PY'
import os
import shutil
import sys
from pathlib import Path

work = Path(sys.argv[1]).resolve()
output = Path(sys.argv[2]).absolute()
sys.path.insert(0, str(Path(sys.argv[3]).parent))
from cn_lps_stats_atarva import OUTPUT_COLUMNS

columns = "\t".join(OUTPUT_COLUMNS).encode()
if work.parent != output.parent or not work.name.startswith("tmp_cn_lps."):
    raise ValueError("Unexpected batch directory")
counts = [int(line) for line in (work / "counts").read_text().splitlines()]
if not counts or min(counts) < 1:
    raise ValueError("Invalid chunk counts")

def validate(index, expected, merged=None):
    path = work / "results" / f"chunk_{index:06d}.tsv"
    with path.open("rb") as part:
        header = part.readline()
        if header.rstrip(b"\r\n") != columns:
            raise ValueError(f"Header mismatch in {path}")
        if merged and index == 0:
            merged.write(header)
        actual = 0
        for row in part:
            if not row.endswith(b"\n") or row.count(b"\t") != len(OUTPUT_COLUMNS) - 1:
                raise ValueError(f"Incomplete record in {path}")
            if merged:
                merged.write(row)
            actual += 1
        if actual != expected:
            raise ValueError(f"{path}: expected {expected} records, got {actual}")

if sys.argv[4] == "_check":
    pending = []
    for index, expected in enumerate(counts):
        try:
            validate(index, expected)
        except (FileNotFoundError, ValueError):
            pending.append(str(index))
    print(",".join(pending))
    sys.exit(0)

staged = work / "merged.tsv"
with staged.open("wb") as merged:
    for index, expected in enumerate(counts):
        validate(index, expected, merged)

# Publish without overwriting another run that finished first.
os.link(staged, output)
print(f"Wrote {sum(counts):,} records to {output}")
shutil.rmtree(work)
PY
        ;;
    *)
        input='' output='' size='' limit=40 memory=2G resume=''
        options=()
        while (( $# )); do
            case $1 in
                -h|--help)
                    echo "Usage: bash $0 --vcf FILE --out FILE.tsv [--chunk-size 10000] [--max-jobs 40] [--mem 2G] [--samples FILE] [threshold options]"
                    echo "       bash $0 --resume DIRECTORY [--mem 4G] [--max-jobs 40]"
                    exit 0 ;;
                --resume) resume=${2:?Missing batch directory} ;;
                --mem) memory=${2:?Missing memory} ;;
                --vcf) input=${2:?Missing VCF} ;;
                --out) output=${2:?Missing output} ;;
                --chunk-size) size=${2:?Missing chunk size} ;;
                --max-jobs) limit=${2:?Missing job limit} ;;
                --samples)
                    [[ -f "${2:?Missing sample file}" ]] || die "Missing sample file"
                    options+=("$1" "$(realpath "$2")") ;;
                --rare-allele-threshold|--low-depth-threshold|--allele-balance-min|--allele-balance-max)
                    options+=("$1" "${2:?Missing option value}") ;;
                *) die "Unknown option: $1 (use --help)" ;;
            esac
            shift 2
        done
        if [[ -n "$resume" ]]; then
            [[ -z "$input$output$size" && ${#options[@]} == 0 ]] || die "Resume accepts only --mem and --max-jobs"
            work=$(realpath "$resume")
            [[ "${work##*/}" == tmp_cn_lps.* && -s "$work/run.args" ]] || die "Invalid batch directory"
            mapfile -d '' -t config < "$work/run.args"
            output=${config[1]}
            active=$(squeue --noheader --user="$(id -un)" --format='%k')
            if grep -Fxq "${work##*/}" <<< "$active"; then
                die "Batch still has active Slurm jobs"
            fi
        else
            [[ -f "$input" && -r "$input" ]] || die "Provide a readable --vcf"
        fi
        size=${size:-10000}
        [[ "$memory" =~ ^[1-9][0-9]*[KMGT]?$ ]] || die "Invalid --mem, e.g. 2G"
        [[ "$output" == *.tsv || "$output" == *.tab ]] || die "Provide --out ending in .tsv or .tab"
        [[ ! -e "$output" && ! -L "$output" ]] || die "Output already exists: $output"
        [[ "$size" =~ ^[1-9][0-9]*$ && "$limit" =~ ^[1-9][0-9]*$ ]] || die "Use positive integers"
        command -v sbatch >/dev/null || die "Slurm sbatch is required"
        script=$(realpath "$0")
        python "$(dirname "$script")/cn_lps_stats_atarva.py" --help >/dev/null
        if [[ -z "$resume" ]]; then
            mkdir -p -- "$(dirname "$output")"
            work=$(mktemp -d "$(realpath "$(dirname "$output")")/tmp_cn_lps.XXXXXXXX")
            mkdir "$work/vcf" "$work/results" "$work/logs"
            printf '%s\0' "$(realpath "$input")" "${work%/*}/$(basename "$output")" "$size" "${options[@]}" > "$work/run.args"
        fi
        echo "Batch directory: $work"
        job=$(sbatch "${resources[@]}" --mem="$memory" --comment="${work##*/}" --job-name=cn_lps_split --output="$work/logs/split.log" \
            "$script" _prepare "$script" "$work" "$memory" "$limit")
        echo "Submitted split job $job. Final output: $output"
        ;;
esac
