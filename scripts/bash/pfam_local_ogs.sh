
#!/bin/bash
#SBATCH --job-name=pfam_local_ogs
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=pfam_local_ogs_%j.out
#SBATCH --error=pfam_local_ogs_%j.err

# Functional annotation of candidate orthogroups using Pfam
# Requirements: HMMER and an indexed Pfam-A database
# Usage: bash pfam_local_ogs.sh WORK_DIR PFAM_DB

# Define input parameters
if [[ $# -ne 2 ]]; then
    echo "Usage: $0 WORK_DIR PFAM_DB" >&2
    exit 1
fi

WORK_DIR="$1"
PFAM_DB=$(realpath "$2") || exit 1
THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Check dependencies
command -v hmmscan >/dev/null || {
    echo "Error: hmmscan not found" >&2
    exit 1
}

[[ -f "$PFAM_DB" ]] || {
    echo "Error: Pfam database not found" >&2
    exit 1
}

# Set working directory
cd "$WORK_DIR" || exit 1

echo "=== Pfam annotation started ==="
date
hostname
echo "hmmscan path: $(command -v hmmscan)"

mkdir -p pfam logs || exit 1

# Identify candidate orthogroup FASTA files
shopt -s nullglob
FASTA_FILES=(og_fastas/*.fa)

if [[ ${#FASTA_FILES[@]} -eq 0 ]]; then
    echo "Error: no FASTA files found" >&2
    exit 1
fi

FAILED=0

# Run Pfam annotation for each orthogroup
for f in "${FASTA_FILES[@]}"; do
    base=$(basename "$f" .fa)

    echo "Running Pfam for $base"

    if ! hmmscan --cpu "$THREADS" \
        --domtblout "pfam/${base}_pfam.domtblout" \
        "$PFAM_DB" \
        "$f" \
        > "logs/${base}_pfam.log" 2>&1; then

        echo "Error: hmmscan failed for $base" >&2
        FAILED=$((FAILED + 1))
    fi
done

echo "=== Pfam annotation finished ==="
echo "Orthogroups processed: ${#FASTA_FILES[@]}"
echo "Failed analyses: $FAILED"
date

if [[ "$FAILED" -gt 0 ]]; then
    exit 1
fi

