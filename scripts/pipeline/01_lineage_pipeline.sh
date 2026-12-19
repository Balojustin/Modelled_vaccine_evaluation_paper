#!/bin/bash

###############################################################################
# AUTOMATED LINEAGE ANALYSIS PIPELINE
# Bactinspector -> Reference preparation -> Snippy -> Clean alignment -> Gubbins
#
# Expected layout:   ./lineages/ST15/*.fasta   ./lineages/ST36/*.fasta  ...
###############################################################################

# =========================
# 1. CONFIGURATION
# =========================

START_DIR="$PWD"

# Install the conda environments below if they do not exist yet
bash "$(dirname "${BASH_SOURCE[0]}")/setup_envs.sh" || { echo "ERROR: environment setup failed" >&2; exit 1; }
LINEAGE_DIR="$START_DIR/lineages"
OUTPUT_DIR="$START_DIR/bactinspector_analysis"

CPUS=16

# Conda environments (as in the GHRU SOP). Set a name to "" to skip activation
# (e.g. if the tools are already on your PATH or you launched the script from
# inside the right environment).
BACTINSPECTOR_ENV="bactinspector"   # created by setup_envs.sh; set "" if bactinspector is already on PATH
SNIPPY_ENV="snippy"         # snippy, snippy-multi, snippy-clean_full_aln
GUBBINS_ENV="gubbins"       # run_gubbins.py

# Set to 1 to run a step; set to 0 to skip a completed step.
RUN_BACTINSPECTOR=1
RUN_DOWNLOAD=1
RUN_REFERENCE_PREP=1
RUN_SAMPLE_TABLE=1
RUN_SNIPPY_MULTI=1
RUN_SNIPPY_EXEC=1
RUN_CLEAN=1
RUN_GUBBINS=1

MIN_GUBBINS_SEQS=4          # Gubbins needs >= 4 sequences (reference counts as one)

COMPLETED=()
FAILED=()
NO_GUBBINS=()

mkdir -p "$OUTPUT_DIR"

###############################################################################
# 2. HELPER FUNCTIONS
###############################################################################

fail() {
    echo "ERROR [$ST]: $*" >&2
    FAILED+=("$ST: $*")
}

activate_env() {
    local env="$1"

    [[ -z "$env" ]] && return 0

    if ! command -v conda > /dev/null 2>&1; then
        echo "WARNING: conda not found; assuming tools for '$env' are already on PATH"
        return 0
    fi

    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh" || return 1
    conda activate "$env" || return 1
}

require_cmd() {
    command -v "$1" > /dev/null 2>&1 || {
        echo "ERROR: required command '$1' not found on PATH" >&2
        return 1
    }
}

###############################################################################
# 3. PROCESS EACH LINEAGE
###############################################################################

for ST_DIR in "$LINEAGE_DIR"/ST*; do

    [[ -d "$ST_DIR" ]] || continue

    ST=$(basename "$ST_DIR")

    # Always start each lineage from a known directory
    cd "$START_DIR" || exit 1

    echo ""
    echo "########################################################"
    echo "STARTING ANALYSIS: $ST"
    echo "########################################################"

    WORK_DIR="$OUTPUT_DIR/$ST"
    GENOME_DIR="$WORK_DIR/genomes"
    BI_DIR="$WORK_DIR/bactinspector"
    REF_DIR="$WORK_DIR/references"
    SNIPPY_DIR="$WORK_DIR/snippy_output"

    mkdir -p "$WORK_DIR" "$GENOME_DIR" "$REF_DIR" "$SNIPPY_DIR"

    cd "$WORK_DIR" || { fail "cannot enter $WORK_DIR"; continue; }

    ###########################################################################
    # STEP 1: LINK LINEAGE FASTA FILES
    ###########################################################################

    # Remove links from earlier runs so removed genomes do not linger
    find "$GENOME_DIR" -maxdepth 1 -type l -delete

    for fasta in "$ST_DIR"/*.fasta; do

        [[ -e "$fasta" ]] || continue

        ln -sf "$(realpath -e "$fasta")" "$GENOME_DIR/"

    done

    # NOTE: the genomes are symlinks, so "-type f" alone would count zero.
    GENOME_COUNT=$(find "$GENOME_DIR" -maxdepth 1 -name "*.fasta" \
        \( -type l -o -type f \) | wc -l)

    echo "STEP 1 COMPLETED: $GENOME_COUNT genomes identified for $ST"

    if [[ "$GENOME_COUNT" -lt 2 ]]; then
        echo "Skipping $ST: insufficient genomes."
        FAILED+=("$ST: fewer than 2 genomes")
        continue
    fi

    ###########################################################################
    # STEP 2: BACTINSPECTOR CLOSEST MATCH
    ###########################################################################

    if [[ "$RUN_BACTINSPECTOR" -eq 1 ]]; then

        mkdir -p "$BI_DIR"

        activate_env "$BACTINSPECTOR_ENV" \
            || { fail "could not activate $BACTINSPECTOR_ENV"; continue; }
        require_cmd bactinspector || { fail "bactinspector not found"; continue; }

        if ! bactinspector closest_match \
            -i "$GENOME_DIR" \
            -f "*.fasta" \
            -o "$BI_DIR"; then
            fail "Bactinspector failed"
            continue
        fi

        echo "STEP 2 COMPLETED: Bactinspector analysis for $ST"

    fi

    ###########################################################################
    # STEP 3: IDENTIFY AND DOWNLOAD CLOSEST REFERENCE
    ###########################################################################

    if [[ "$RUN_DOWNLOAD" -eq 1 ]]; then

        RESULT=$(find "$BI_DIR" -maxdepth 1 \
            -name "closest_matches_*.tsv" \
            -printf '%T@ %p\n' 2>/dev/null | sort -nr | head -n 1 | cut -d' ' -f2-)

        if [[ -z "$RESULT" ]]; then
            fail "closest match result not found"
            continue
        fi

        # Reference chosen from the first sample's closest match (as in the SOP)
        FTP_PATH=$(sed -n '2p' "$RESULT" |
            grep -oE '(ftp|https?)://[^[:space:]]+\.gz' | head -n 1)

        if [[ -z "$FTP_PATH" ]]; then
            fail "reference link not found in $RESULT"
            continue
        fi

        # NCBI serves the same files over HTTPS; try that first, fall back to FTP
        DL_URL=$(sed 's#^ftp://#https://#' <<< "$FTP_PATH")

        echo "Reference URL: $FTP_PATH"

        if ! compgen -G "$REF_DIR/*.gz" > /dev/null &&
           ! compgen -G "$REF_DIR/*.fna" > /dev/null; then

            if ! wget -nv -P "$REF_DIR" "$DL_URL"; then
                echo "HTTPS download failed; retrying original link..."
                if ! wget -nv -P "$REF_DIR" "$FTP_PATH"; then
                    rm -f "$REF_DIR"/*.gz
                    fail "reference download failed"
                    continue
                fi
            fi

        else
            echo "Reference file already downloaded for $ST"
        fi

        echo "STEP 3 COMPLETED: Reference downloaded for $ST"

    fi

    ###########################################################################
    # STEP 4: PREPARE REFERENCE FASTA
    ###########################################################################

    if [[ "$RUN_REFERENCE_PREP" -eq 1 ]]; then

        if [[ ! -s "$REF_DIR/reference.fas" ]]; then

            # Decompress downloaded reference while retaining original .gz
            for gz in "$REF_DIR"/*.gz; do

                [[ -e "$gz" ]] || continue

                gunzip -kf "$gz"

            done

            # Identify downloaded FASTA
            GENOME_FILE=""

            for ext in fna fa fasta; do

                for file in "$REF_DIR"/*."$ext"; do

                    [[ -f "$file" ]] || continue

                    GENOME_FILE="$file"
                    break 2

                done

            done

            if [[ -z "$GENOME_FILE" ]]; then
                fail "downloaded reference FASTA not found"
                continue
            fi

            # Retain first FASTA record only (chromosome), as specified in the SOP
            awk '/^>/ {n++} n>1 {exit} {print}' \
                "$GENOME_FILE" > "$REF_DIR/reference.fas"

            N_REC=$(grep -c '^>' "$GENOME_FILE")
            REF_LEN=$(grep -v '^>' "$REF_DIR/reference.fas" | tr -d '\n' | wc -c)
            echo "Reference: kept 1 of $N_REC records ($REF_LEN bp)."
            if [[ "$N_REC" -gt 1 ]]; then
                echo "NOTE: reference has $N_REC records; if it is a draft assembly" \
                     "rather than a complete genome, only its first contig was kept."
            fi

        fi

        if [[ ! -s "$REF_DIR/reference.fas" ]]; then
            fail "reference preparation failed"
            continue
        fi

        echo "STEP 4 COMPLETED: Reference FASTA prepared for $ST"

    fi

    ###########################################################################
    # STEP 5: SELECT REFERENCE FOR SNIPPY
    ###########################################################################

    # Prefer GenBank if available; otherwise use prepared FASTA.
    if [[ -s "$REF_DIR/reference.gbk" ]]; then

        REF="$REF_DIR/reference.gbk"

    elif [[ -s "$REF_DIR/reference.fas" ]]; then

        REF="$REF_DIR/reference.fas"

    else

        fail "no usable Snippy reference found"
        continue

    fi

    echo "Snippy reference: $REF"

    ###########################################################################
    # STEP 6: GENERATE SAMPLE PATHS
    ###########################################################################

    cd "$SNIPPY_DIR" || { fail "cannot enter $SNIPPY_DIR"; continue; }

    if [[ "$RUN_SAMPLE_TABLE" -eq 1 ]]; then

        : > input.tab

        for fasta in "$GENOME_DIR"/*.fasta; do

            [[ -e "$fasta" ]] || continue

            sample=$(basename "$fasta" .fasta)

            # Snippy can refuse symlinks, so resolve to the real file here
            if ! real=$(realpath -e "$fasta"); then
                echo "WARNING: could not resolve $fasta; skipping" >&2
                continue
            fi

            printf '%s\t%s\n' "$sample" "$real" >> input.tab

        done

        cp input.tab sample_paths_resolved.tsv

        if [[ ! -s input.tab ]]; then
            fail "no samples written to input.tab"
            continue
        fi

        echo "STEP 6 COMPLETED: Sample input table generated for $ST"

        echo "Number of samples:"
        wc -l < input.tab

    fi

    ###########################################################################
    # STEP 7: GENERATE SNIPPY-MULTI SCRIPT
    ###########################################################################

    if [[ "$RUN_SNIPPY_MULTI" -eq 1 ]]; then

        if [[ ! -s input.tab ]]; then
            fail "input.tab missing"
            continue
        fi

        activate_env "$SNIPPY_ENV" || { fail "could not activate $SNIPPY_ENV"; continue; }
        require_cmd snippy-multi || { fail "snippy-multi not found"; continue; }

        if ! snippy-multi input.tab \
                --ref "$REF" \
                --cpus "$CPUS" \
                --force > runme.sh \
           || [[ ! -s runme.sh ]]; then
            fail "snippy-multi failed"
            continue
        fi

        echo "STEP 7 COMPLETED: Snippy runme.sh generated for $ST"

    fi

    ###########################################################################
    # STEP 8: EXECUTE SNIPPY
    ###########################################################################

    if [[ "$RUN_SNIPPY_EXEC" -eq 1 ]]; then

        if [[ ! -s runme.sh ]]; then
            fail "runme.sh missing"
            continue
        fi

        activate_env "$SNIPPY_ENV" || { fail "could not activate $SNIPPY_ENV"; continue; }
        require_cmd snippy || { fail "snippy not found"; continue; }

        echo "Running Snippy for $ST..."

        if ! bash ./runme.sh > snippy_run.log 2>&1; then
            fail "Snippy execution failed (see $SNIPPY_DIR/snippy_run.log)"
            continue
        fi

        if [[ ! -s core.full.aln ]]; then
            fail "core.full.aln was not generated"
            continue
        fi

        echo "STEP 8 COMPLETED: Snippy and core alignment completed for $ST"

    fi

    ###########################################################################
    # STEP 9: CLEAN FULL ALIGNMENT
    ###########################################################################

    if [[ "$RUN_CLEAN" -eq 1 ]]; then

        if [[ ! -s core.full.aln ]]; then
            fail "core.full.aln missing"
            continue
        fi

        activate_env "$SNIPPY_ENV" || { fail "could not activate $SNIPPY_ENV"; continue; }
        require_cmd snippy-clean_full_aln \
            || { fail "snippy-clean_full_aln not found"; continue; }

        if ! snippy-clean_full_aln core.full.aln > clean.full.aln \
           || [[ ! -s clean.full.aln ]]; then
            fail "alignment cleaning failed"
            continue
        fi

        echo "STEP 9 COMPLETED: Clean alignment generated for $ST"

    fi

    ###########################################################################
    # STEP 10: GUBBINS RECOMBINATION ANALYSIS
    ###########################################################################

    if [[ "$RUN_GUBBINS" -eq 1 ]]; then

        if [[ ! -s clean.full.aln ]]; then
            fail "clean.full.aln missing"
            continue
        fi

        # Gubbins needs at least 4 sequences (the alignment includes the reference)
        NSEQ=$(grep -c '^>' clean.full.aln)

        if [[ "$NSEQ" -lt "$MIN_GUBBINS_SEQS" ]]; then

            echo "SKIPPING Gubbins for $ST: only $NSEQ sequences in clean.full.aln" \
                 "(minimum $MIN_GUBBINS_SEQS)."
            NO_GUBBINS+=("$ST ($NSEQ sequences)")

        else

            activate_env "$GUBBINS_ENV" \
                || { fail "could not activate $GUBBINS_ENV"; continue; }
            require_cmd run_gubbins.py \
                || { fail "run_gubbins.py not found"; continue; }

            echo "Running Gubbins for $ST..."

            if ! run_gubbins.py --threads "$CPUS" -p gubbins clean.full.aln \
                    > gubbins_run.log 2>&1; then
                fail "Gubbins failed (see $SNIPPY_DIR/gubbins_run.log)"
                continue
            fi

            echo "STEP 10 COMPLETED: Gubbins completed for $ST"

            # Bridge to the layout read by 02_run_gubbins_by_lineage.py and 03_locate_cps.py:
            #   <ST>/<ST>.final_tree.tre ..., <ST>/<ST>_clean_full_aln, <ST>/core.ref.fa
            for f in gubbins.*; do
                [[ -e "$f" ]] && ln -sf "$SNIPPY_DIR/$f" "$WORK_DIR/${ST}.${f#gubbins.}"
            done
            ln -sf "$SNIPPY_DIR/clean.full.aln" "$WORK_DIR/${ST}_clean_full_aln"
            [[ -e core.ref.fa ]] && ln -sf "$SNIPPY_DIR/core.ref.fa" "$WORK_DIR/core.ref.fa"

        fi

    fi

    ###########################################################################
    # FINAL STATUS
    ###########################################################################

    COMPLETED+=("$ST")

    echo ""
    echo "************************************************"
    echo "SUCCESSFULLY COMPLETED: $ST"
    echo "Results: $SNIPPY_DIR"
    echo "************************************************"

done

cd "$START_DIR" || exit 1

###############################################################################
# 4. SUMMARY
###############################################################################

echo ""
echo "================================================"
echo "ALL LINEAGE PROCESSING ATTEMPTS COMPLETED"
echo "================================================"
echo "Completed (${#COMPLETED[@]}): ${COMPLETED[*]}"

if [[ ${#NO_GUBBINS[@]} -gt 0 ]]; then
    echo "Completed without Gubbins (too few sequences):"
    printf '  - %s\n' "${NO_GUBBINS[@]}"
fi

if [[ ${#FAILED[@]} -gt 0 ]]; then
    echo "Failed or skipped (${#FAILED[@]}):"
    printf '  - %s\n' "${FAILED[@]}"
fi
