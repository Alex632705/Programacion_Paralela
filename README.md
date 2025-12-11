# EPIDEMIC-SIMULATION

Simulación Monte-Carlo del modelo SIR en una grilla 2D (1000×1000), versión secuencial y paralela (MPI 2D decomposition).

## Requisitos
- gcc, mpicc
- mpirun (OpenMPI/MPICH)
- Python3 + Pillow (`pip install pillow`)
- ffmpeg (opcional, para crear video)

## Estructura
epidemic-simulation/
├─ src/
│ ├─ sequential/sir_model.c
│ └─ parallel/sir_model_mpi.c
├─ tests/validation.c
├─ scripts/run_scaling.sh
├─ scripts/stitch_frames.py
├─ results/
└─ Makefile