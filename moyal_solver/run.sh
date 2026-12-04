#!/usr/bin/env bash
set -u
# ==========================================
# CONFIGURATION
# ==========================================
MAX_JOBS=4
THREADS=6
# Absolute paths
ROOT_DIR="/home/marta/Documents/code/Proton_dynamics_in_DNA/moyal_solver/"
BUILD_DIR="$ROOT_DIR/build"
LOG_DIR="$ROOT_DIR/logs"
DONE_DIR="$LOG_DIR/completed"

mkdir -p "$LOG_DIR" "$DONE_DIR"
# ==========================================
# PARAMETERS
# ==========================================

E0_VALUES=(
    0.00005
    0.00053479
    0.011104192
    0.021673594
)

NU_VALUES=(
    2.4188840000000002e-6
    3.628326e-6
    4.8377680000000005e-6
    6.04721e-6
    7.256652e-6
    8.466094e-6
    9.675536000000001e-6
    1.0884978e-5
    1.209442e-5
    2.418884e-5
    4.837768e-5
    7.256652e-5
    0.0001209442
    0.00019351072
    0.0002418884
    0.00029026608
    0.00033864376
    0.0003628326
    0.00038702144
    0.00041121028
    0.0004837768
    0.0009675536
    0.0014513304
    0.0019351072
    0.002418884
    0.0029026608
    0.0036283260000000003
    0.004837768
    0.00604721
    0.007256652000000001
    0.008466094
    0.0093127034
)

# ==========================================
# COUNTERS
# ==========================================

TOTAL=0
STARTED=0
SKIPPED=0
FAILED=0

# ==========================================
# SIMULATION FUNCTION
# ==========================================

run_simulation() {

    local E0="$1"
    local NU="$2"

    local NAME="E0_${E0}_nu_${NU}"
    local LOG="$LOG_DIR/${NAME}.log"
    local DONE="$DONE_DIR/${NAME}.done"

    echo "START: E0=$E0 | nu=$NU"

    # Run from build directory, so output folders
    # are created inside build/

    (
        cd "$BUILD_DIR" || exit 99

        export OMP_NUM_THREADS=$THREADS
        export OMP_DYNAMIC=FALSE

        exec ./main "$E0" "$NU"

    ) > "$LOG" 2>&1

    local STATUS=$?

    if [ "$STATUS" -eq 0 ]; then

        touch "$DONE"

        echo "SUCCESS: E0=$E0 | nu=$NU"

    else

        rm -f "$DONE"

        echo "FAILED: E0=$E0 | nu=$NU | exit=$STATUS"

    fi

    return "$STATUS"
}

# ==========================================
# MAIN LOOP
# ==========================================

echo "=========================================="
echo "          MOYAL SIMULATION MANAGER"
echo "=========================================="
echo "CPU logical threads: 24"
echo "Threads per simulation: $THREADS"
echo "Maximum parallel simulations: $MAX_JOBS"
echo "=========================================="

for E0 in "${E0_VALUES[@]}"; do

    for NU in "${NU_VALUES[@]}"; do

        TOTAL=$((TOTAL + 1))

        NAME="E0_${E0}_nu_${NU}"
        DONE="$DONE_DIR/${NAME}.done"

        # Skip simulations already completed
        if [ -f "$DONE" ]; then

            echo "SKIP: $NAME (already completed)"

            SKIPPED=$((SKIPPED + 1))
            continue

        fi

        # Wait until a free slot is available
        while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do

            if ! wait -n; then
                FAILED=$((FAILED + 1))
            fi

        done

        run_simulation "$E0" "$NU" &

        STARTED=$((STARTED + 1))

    done

done

# ==========================================
# WAIT FOR REMAINING JOBS
# ==========================================

while [ "$(jobs -rp | wc -l)" -gt 0 ]; do

    if ! wait -n; then
        FAILED=$((FAILED + 1))
    fi

done

# ==========================================
# SUMMARY
# ==========================================

echo ""
echo "=========================================="
echo "          SIMULATIONS FINISHED"
echo "=========================================="
echo "Total combinations: $TOTAL"
echo "Started this run:   $STARTED"
echo "Already completed:  $SKIPPED"
echo "Failed simulations: $FAILED"
echo "=========================================="

if [ "$FAILED" -gt 0 ]; then
    echo "WARNING: Some simulations failed."
    echo "Check logs/ for details."
    exit 1
fi

echo "All simulations completed successfully!"
