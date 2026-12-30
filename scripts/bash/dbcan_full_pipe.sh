#!/bin/bash
#SBATCH --job-name=dbcan_full_scale
#SBATCH --partition=genouest
#SBATCH --time=120:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --output=logs/dbcan_full_%j.out
#SBATCH --error=logs/dbcan_full_%j.err
# Locate the repository scripts directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ==============================================================================
# FULL-SCALE dbCAN CAZyme Annotation Pipeline
# Annotate orthogroups using dbCAN
# ==============================================================================

# Check command-line arguments
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <orthogroups_dir> <output_dir> <database_dir>"
    exit 1
fi

# Configurable input and output directories
ORTHOGROUPS_DIR="$1"
OUTPUT_DIR="$2"
DATABASE_DIR="$3"

# Check required directories
if [ ! -d "$ORTHOGROUPS_DIR" ]; then
    echo "Error: orthogroups directory not found."
    exit 1
fi

if [ ! -d "$DATABASE_DIR" ]; then
    echo "Error: dbCAN database directory not found."
    exit 1
fi

# Check required software
if ! command -v run_dbcan >/dev/null 2>&1; then
    echo "Error: run_dbcan is not available."
    echo "Activate the dbCAN environment before running."
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# Resolve absolute paths
ORTHOGROUPS_DIR="$(realpath "$ORTHOGROUPS_DIR")"
OUTPUT_DIR="$(realpath "$OUTPUT_DIR")"
DATABASE_DIR="$(realpath "$DATABASE_DIR")"

# Count already completed files (resume capability)
completed=$(find "$OUTPUT_DIR" -type d -name "OG*" -exec test -f {}/overview.txt \; -print 2>/dev/null | wc -l || echo "0")
echo "Already completed: $completed files"

# Go to orthogroups directory
cd "$ORTHOGROUPS_DIR" || exit 1

# Detect and count orthogroup FASTA files
shopt -s nullglob
OG_FILES=(OG*.fa)
TOTAL_OGS=${#OG_FILES[@]}

# Check that input files exist
if [ "$TOTAL_OGS" -eq 0 ]; then
    echo "Error: no orthogroup FASTA files found."
    exit 1
fi

echo "Total orthogroups detected: $TOTAL_OGS"

# Process ALL files with proven working configuration
count=0
success=0
failed=0
cazyme_hits=0

echo "Processing ALL orthogroups with WORKING dbCAN configuration..."
echo ""

for file in "${OG_FILES[@]}"; do
    count=$((count + 1))
    og_name=$(basename "$file" .fa)
    output_subdir="$OUTPUT_DIR/$og_name"
    
    # Progress reporting every 50 files
    if [ $((count % 50)) -eq 0 ]; then
        echo "Progress: $count files processed - $success successful, $cazyme_hits with CAZymes ($(date))"
        
        # Major milestones
        if [ $((count % 1000)) -eq 0 ]; then
            echo "🎉 MILESTONE: $count files completed!"
            echo "   Success rate: $((success * 100 / count))%"
            echo "  CAZyme hit rate: $((success > 0 ? cazyme_hits * 100 / success : 0))%"
            
                        # Time estimation
            if [ "$count" -gt 100 ] && [ "$SECONDS" -gt 0 ]; then
                remaining_files=$((TOTAL_OGS - count))
                remaining_hours=$((remaining_files * SECONDS / count / 3600))
                echo "  Estimated completion: $remaining_hours hours"
            fi
        fi
    fi
    
    # Skip if already successfully processed
    if [ -d "$output_subdir" ] && [ -f "$output_subdir/overview.txt" ] && [ -s "$output_subdir/overview.txt" ]; then
        success=$((success + 1))
        
        # Count CAZyme families
        families=$(grep -v "^Gene ID" "$output_subdir/overview.txt" 2>/dev/null | \
                  grep -oE '\b(GH|GT|PL|CE|CBM|AA)[0-9]+\b' | sort -u | wc -l || echo "0")
        if [ $families -gt 0 ]; then
            cazyme_hits=$((cazyme_hits + 1))
        fi
        continue
    fi
    
    # Clean up any partial results
    rm -rf "$output_subdir"
    
    # Run dbCAN with PROVEN WORKING configuration
    if run_dbcan "$file" protein \
                 --out_dir "$output_subdir" \
                 --db_dir "$DATABASE_DIR" \
                 --dbCANFile dbCAN-HMMdb-V14.txt \
                 --tools hmmer diamond >/dev/null 2>&1; then
        
        # Verify success
        if [ -f "$output_subdir/overview.txt" ] && [ -s "$output_subdir/overview.txt" ]; then
            success=$((success + 1))
            
            # Count CAZyme families found
            families=$(grep -v "^Gene ID" "$output_subdir/overview.txt" 2>/dev/null | \
                      grep -oE '\b(GH|GT|PL|CE|CBM|AA)[0-9]+\b' | sort -u | wc -l || echo "0")
            
            if [ $families -gt 0 ]; then
                cazyme_hits=$((cazyme_hits + 1))
                
                # Show interesting hits occasionally
                if [ $((cazyme_hits % 100)) -eq 0 ]; then
                    family_list=$(grep -v "^Gene ID" "$output_subdir/overview.txt" 2>/dev/null | \
                                 grep -oE '\b(GH|GT|PL|CE|CBM|AA)[0-9]+\b' | sort -u | tr '\n' ' ')
                    echo "  $og_name: $families families ($family_list)"
                fi
            fi
        else
            rm -rf "$output_subdir"
            failed=$((failed + 1))
        fi
    else
        failed=$((failed + 1))
    fi
done

echo ""
echo "=== FULL-SCALE PIPELINE COMPLETED ==="
echo "Finished: $(date)"
echo ""
echo "Final Statistics:"
echo "  - Total files processed: $count"
echo "  - Successful annotations: $success"
echo "  - Failed: $failed"
echo "  - Success rate: $((success * 100 / count))%"
echo "  - Orthogroups with CAZymes: $cazyme_hits"
echo "   CAZyme hit rate: $((success > 0 ? cazyme_hits * 100 / success : 0))%"
echo ""

# Generate comprehensive CAZyme analysis
echo "=== COMPREHENSIVE CAZYME ANALYSIS ==="
python3 "$SCRIPT_DIR/../python/summarize_dbcan.py" "$OUTPUT_DIR"


echo ""
echo "FULL dbCAN ANNOTATION COMPLETE"
echo ""
echo "PUBLICATION-READY RESULTS:"
echo "  - V14 CAZy database (most current)"
echo "  - Comprehensive CAZyme family annotation"
echo "  - Ready for destructivum vs non-destructivum analysis"
echo ""
echo "Key Results Files:"
echo "  - Individual results: $OUTPUT_DIR/OG*/overview.txt"
echo "  - Summary: $OUTPUT_DIR/cazyme_summary.txt"
echo ""
echo "NEXT STEPS:"
echo "1. Download CAZyme results for integration"
echo "2. Merge with comparative genomics analysis"
echo "3. Generate publication figures"
echo ""
echo "Total runtime: $((SECONDS / 3600))h $((SECONDS % 3600 / 60))m"
