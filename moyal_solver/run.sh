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
    0.27
    1.0
    2.0
    3.0
    5.14
    # 10.0 # didnt have
    # 20.0 # didnt have
)
# original frequency values
NU_VALUES=(
    0.1
    0.2
    0.3
    0.4
    0.5
    1.0
    1.5
    2.0
    2.5
    3.0
    3.5
    4.0
    4.5
    5.0
    5.5
    6.0
    6.5
    7.0
    7.5
    8.0
    8.5
    9.0
    9.5
    10.
    10.5
    10.6
    10.7
    10.8
    10.9
    11.0
    11.1
    11.2
    11.3
    11.4
    11.5
    11.6
    11.7
    11.8
    11.9
    12.0
    12.1
    12.2
    12.3
    12.4
    12.5
    12.6
    12.7
    12.8
    12.9
    13.0
    13.1
    13.2
    13.3
    13.4
    13.5
    13.6.
    13.7
    13.8
    13.9
    14.0
    14.1
    14.2
    14.3
    14.4
    14.5
    14.6
    14.7
    14.8
    14.9
    15.0
    15.1
    15.2
    15.3
    15.4
    15.5
    15.6
    15.7
    15.8
    15.9
    16.0
    16.1
    16.2
    16.3
    16.4
    16.5
    16.6
    16.7
    16.8
    16.9
    17.0
    17.1
    17.2
    17.3
    17.4
    17.5
    17.6
    17.7
    17.8
    17.9
    18.0
    18.1
    18.2
    18.3
    18.4
    18.5
    18.6.
    18.7
    18.8
    18.9
    19.0
    19.1
    19.2
    19.3
    19.4
    19.5
    19.6
    19.7
    19.8
    19.9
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
