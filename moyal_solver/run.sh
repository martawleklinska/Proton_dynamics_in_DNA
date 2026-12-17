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

# E0 in V/nm
E0_VALUES=(
    # 0.27
    # 1.0
    # 2.0 # didnt have the first sim
    # 3.0 # didnt have
    5.14
    # 10.0 # didnt have
    # 20.0 # didnt have
)
# original frequency values
NU_VALUES=(
    # 0.1
    # 0.2
    # 0.3
    # 0.4
    # 0.5
    # 1.0
    # 1.5
    # 2.0
    # 2.5
    # 3.0
    # 3.5
    # 4.0
    # 4.5
    # 5.0
    # 5.5
    # 6.0
    # 6.5
    # 7.0
    # 7.5
    # 8.0
    # 8.5
    # 9.0
    9.5
    10.
    10.5
    11.0
    11.5
    12.0
    12.5
    13.0
    13.5
    14.0
    14.5
    15.0
    15.5
    16.0
    16.5
    17.0
    17.5
    18.0
    18.5
    19.0
    19.5
    20.0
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
