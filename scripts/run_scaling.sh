#!/bin/bash
mkdir -p results/scaling

OUT="results/scaling/scaling_results.csv"
echo "procs,time_seconds" > "$OUT"

for p in 1 2 4 8
do
    echo "Running with $p processes..."
    T=$(mpirun -np $p bin/sir_mpi | grep 'MPI total time' | awk '{print $4}')
    echo "$p,$T" >> "$OUT"
done

echo "Done. Results saved in $OUT"
