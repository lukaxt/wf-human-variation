#!/usr/bin/env bash
# Run wf-human-variation on several samples and compare their ClinVar results.
#
# Each sample is analysed by an independent run of the (single-sample) workflow, so
# samples can never mix. Outputs go to <outdir>/<sample>/<stage>/, and when all runs
# are done a ClinVar comparison report is written to
# <outdir>/wf-human-clinvar-comparison.html
#
# Requires bash >= 4, python3 and Nextflow.

set -uo pipefail

WF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
    cat <<'EOF'
Usage: run_samples.sh --samples SHEET.csv --outdir DIR [options] [-- WORKFLOW ARGS]

  --samples FILE   CSV with a header line "sample,bam" or "sample,fastq" and one row per
                   sample. The BAM/FASTQ value is a file or a folder (relative paths are
                   relative to the CSV file).
  --outdir DIR     Output directory. Each sample gets <outdir>/<sample>/.
  --parallel N     Number of samples to run at the same time (default: 1).
  --profile NAME   Nextflow profile (default: standard).
  --nextflow CMD   Nextflow executable (default: nextflow).
  --no-compare     Do not build the ClinVar comparison report at the end.
  --dry-run        Print the commands without running them.
  -h, --help       Show this help.

Everything after "--" is passed unchanged to every sample's run, for example:
  ./run_samples.sh --samples samples.csv --outdir results --parallel 2 -- \
      --ref hg38.fa --snp --annotation --override_basecaller_cfg dna_r10.4.1_e8.2_400bps_hac@v4.2.0 \
      --cutadapt --cutadapt_args="-g ADAPTER --revcomp -m 200" --sequali

--sample_name, --bam, --fastq and --outdir are set per sample by this script.
EOF
}

SAMPLES="" OUTDIR="" PARALLEL=1 PROFILE="standard" NEXTFLOW="nextflow" COMPARE=1 DRY=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --samples) SAMPLES="${2:-}"; shift 2 ;;
        --outdir) OUTDIR="${2:-}"; shift 2 ;;
        --parallel) PARALLEL="${2:-}"; shift 2 ;;
        --profile) PROFILE="${2:-}"; shift 2 ;;
        --nextflow) NEXTFLOW="${2:-}"; shift 2 ;;
        --no-compare) COMPARE=0; shift ;;
        --dry-run) DRY=1; shift ;;
        -h|--help) usage; exit 0 ;;
        --) shift; break ;;
        *) echo "ERROR: unknown option '$1' (workflow arguments go after --)" >&2; usage >&2; exit 2 ;;
    esac
done
EXTRA=("$@")

[[ -n "$SAMPLES" && -n "$OUTDIR" ]] || { echo "ERROR: --samples and --outdir are required" >&2; usage >&2; exit 2; }
[[ -f "$SAMPLES" ]] || { echo "ERROR: sample sheet not found: $SAMPLES" >&2; exit 2; }
[[ "$PARALLEL" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: --parallel must be a positive integer" >&2; exit 2; }
if (( BASH_VERSINFO[0] < 4 )); then
    echo "ERROR: bash >= 4 is required (found ${BASH_VERSION})" >&2; exit 2
fi
for arg in "${EXTRA[@]}"; do
    case "$arg" in
        --sample_name|--sample_name=*|--bam|--bam=*|--fastq|--fastq=*|--outdir|--outdir=*)
            echo "ERROR: '$arg' is set per sample by this script; remove it from the workflow arguments" >&2
            exit 2 ;;
    esac
done
# Samples run from their own directories, so relative paths in the workflow arguments
# (for example --ref hg38.fa or -c my.config) would no longer point at the right place.
# Resolve any argument (or --key=value) naming an existing relative path to an absolute one.
RESOLVED=()
for arg in "${EXTRA[@]}"; do
    key="" val="$arg"
    if [[ "$arg" == --*=* ]]; then key="${arg%%=*}="; val="${arg#*=}"; fi
    if [[ -n "$val" && "$val" != -* && "$val" != /* && -e "$val" ]]; then
        abs="$(cd "$(dirname "$val")" && pwd)/$(basename "$val")"
        echo "[note] resolved relative path '$val' -> '$abs'"
        RESOLVED+=("${key}${abs}")
    else
        RESOLVED+=("$arg")
    fi
done
EXTRA=("${RESOLVED[@]+"${RESOLVED[@]}"}")

if [[ "$NEXTFLOW" == */* && "$NEXTFLOW" != /* && -e "$NEXTFLOW" ]]; then
    NEXTFLOW="$(cd "$(dirname "$NEXTFLOW")" && pwd)/$(basename "$NEXTFLOW")"
fi

command -v python3 >/dev/null || { echo "ERROR: python3 is required" >&2; exit 2; }
if (( ! DRY )); then
    command -v "$NEXTFLOW" >/dev/null || { echo "ERROR: '$NEXTFLOW' not found (use --nextflow)" >&2; exit 2; }
fi

mkdir -p "$OUTDIR" || exit 2
OUTDIR="$(cd "$OUTDIR" && pwd)"

# Validate the sheet and print "sample<TAB>kind<TAB>absolute path" per row.
ROWS="$(python3 - "$SAMPLES" <<'PY'
import csv, os, re, sys
sheet = os.path.abspath(sys.argv[1]); base = os.path.dirname(sheet)
with open(sheet, newline="", encoding="utf-8-sig") as fh:
    rows = [r for r in csv.reader(fh) if r and not r[0].strip().startswith("#")]
if not rows:
    sys.exit("ERROR: the sample sheet is empty")
header = [h.strip().lower() for h in rows[0]]
kinds = [k for k in ("bam", "fastq") if k in header]
if "sample" not in header or len(kinds) != 1:
    sys.exit("ERROR: the header must contain 'sample' and exactly one of 'bam' or 'fastq' (found: %s)" % ",".join(header))
kind = kinds[0]; si = header.index("sample"); ki = header.index(kind)
seen, errors, out = set(), [], []
for n, row in enumerate(rows[1:], start=2):
    if len(row) <= max(si, ki):
        errors.append(f"line {n}: too few columns"); continue
    sample, path = row[si].strip(), row[ki].strip()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", sample):
        errors.append(f"line {n}: invalid sample name '{sample}' (letters, digits, '.', '_' and '-' only)")
    elif sample in seen:
        errors.append(f"line {n}: duplicate sample name '{sample}'")
    seen.add(sample)
    path = path if os.path.isabs(path) else os.path.normpath(os.path.join(base, path))
    if not os.path.exists(path):
        errors.append(f"line {n}: input does not exist: {path}")
    out.append(f"{sample}\t{kind}\t{path}")
if errors:
    sys.exit("ERROR in sample sheet:\n  " + "\n  ".join(errors))
print("\n".join(out))
PY
)" || { echo "$ROWS" >&2; exit 2; }

mapfile -t SAMPLE_ROWS <<<"$ROWS"
echo "Samples: ${#SAMPLE_ROWS[@]}  |  parallel: $PARALLEL  |  outdir: $OUTDIR"

declare -A PID_SAMPLE
declare -A RESULT
RUNNING=0

run_sample() {
    local sample="$1" kind="$2" path="$3"
    local run_dir="$OUTDIR/.runs/$sample"
    mkdir -p "$run_dir"
    local cmd=("$NEXTFLOW" run "$WF_DIR" -profile "$PROFILE" -w "$run_dir/work" -resume
               --sample_name "$sample" "--$kind" "$path" --outdir "$OUTDIR" "${EXTRA[@]}")
    if (( DRY )); then
        printf '(cd %q &&' "$run_dir"; printf ' %q' "${cmd[@]}"; printf ')\n'
        return 0
    fi
    # Each sample is launched from its own directory so that parallel runs do not share
    # Nextflow's cache/lock files. The log is kept with the run. Nextflow gets no terminal
    # input (</dev/null), so a run behaves the same whether or not the launcher is attached
    # to a terminal. The run writes its own exit code to <run dir>/exit_code, which is what
    # decides success; it is the exit code of Nextflow itself.
    rm -f "$run_dir/exit_code"
    ( cd "$run_dir" && "${cmd[@]}" < /dev/null ) > "$run_dir/run.log" 2>&1
    local rc=$?
    echo "$rc" > "$run_dir/exit_code"
    return "$rc"
}

# Wait until one running sample has finished and record its result.
# (Polling keeps this working on any bash >= 4; `wait -n -p` needs 5.1.)
finish_one() {
    local pid rc sample
    while true; do
        for pid in "${!PID_SAMPLE[@]}"; do
            if ! kill -0 "$pid" 2>/dev/null; then
                wait "$pid"; rc=$?
                sample="${PID_SAMPLE[$pid]}"
                local recorded=""
                [[ -f "$OUTDIR/.runs/$sample/exit_code" ]] && recorded="$(< "$OUTDIR/.runs/$sample/exit_code")"
                if [[ "$recorded" =~ ^[0-9]+$ ]]; then
                    if [[ "$recorded" != "$rc" ]]; then
                        echo "[note]   $sample: launcher saw exit $rc but Nextflow recorded exit $recorded; using $recorded"
                    fi
                    rc=$recorded
                fi
                RESULT[$sample]=$rc
                if (( rc == 0 )); then
                    echo "[done]   $sample"
                else
                    echo "[FAILED] $sample (exit $rc) - see $OUTDIR/.runs/$sample/run.log"
                    echo "         last lines of run.log:"
                    tail -n 15 "$OUTDIR/.runs/$sample/run.log" 2>/dev/null | sed 's/^/         | /'
                fi
                unset "PID_SAMPLE[$pid]"
                RUNNING=$((RUNNING - 1))
                return
            fi
        done
        sleep 1
    done
}

for line in "${SAMPLE_ROWS[@]}"; do
    IFS=$'\t' read -r sample kind path <<<"$line"
    if (( DRY )); then run_sample "$sample" "$kind" "$path"; continue; fi
    while (( RUNNING >= PARALLEL )); do finish_one; done
    echo "[start]  $sample ($kind: $path)"
    run_sample "$sample" "$kind" "$path" &
    PID_SAMPLE[$!]="$sample"
    RUNNING=$((RUNNING + 1))
done
while (( RUNNING > 0 )); do finish_one; done

(( DRY )) && exit 0

OK=() FAILED=()
for line in "${SAMPLE_ROWS[@]}"; do
    sample="${line%%$'\t'*}"
    if [[ "${RESULT[$sample]:-1}" == 0 ]]; then OK+=("$sample"); else FAILED+=("$sample"); fi
done
echo "Succeeded: ${#OK[@]}  Failed: ${#FAILED[@]}${FAILED[*]:+ (${FAILED[*]})}"

if (( COMPARE )) && (( ${#OK[@]} > 0 )); then
    echo "Building the ClinVar comparison report..."
    if ! python3 "$WF_DIR/bin/workflow_glue/report_clinvar_compare.py" \
            --outdir "$OUTDIR" --samples "${OK[@]}"; then
        echo "WARNING: no comparison report was written (it needs --snp and --annotation, with hg19/hg38 data)." >&2
    fi
fi

(( ${#FAILED[@]} == 0 ))
