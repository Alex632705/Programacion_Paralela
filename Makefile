CC = gcc
MPICC = mpicc
CFLAGS = -O3 -march=native -funroll-loops -std=c99 -Wall
LDFLAGS = -lm

SEQ_SRC = src/sequential/sir_model.c
MPI_SRC = src/parallel/sir_model_mpi.c

BIN_DIR = bin
RESULTS = results
TILES = $(RESULTS)/tiles

SEQ_BIN = $(BIN_DIR)/sir_seq
MPI_BIN = $(BIN_DIR)/sir_mpi

all: directories seq mpi

directories:
	@mkdir -p $(BIN_DIR) $(RESULTS) $(TILES) snapshots docs

seq: $(SEQ_BIN)
mpi: $(MPI_BIN)

$(SEQ_BIN): $(SEQ_SRC)
	$(CC) $(CFLAGS) $< -o $@ $(LDFLAGS)
	@echo "Compiled seq -> $@"

$(MPI_BIN): $(MPI_SRC)
	$(MPICC) $(CFLAGS) $< -o $@ $(LDFLAGS)
	@echo "Compiled mpi -> $@"

run-seq: seq
	@echo "Running sequential..."
	./$(SEQ_BIN)

run-mpi: mpi
	@echo "Running parallel (example 4 ranks)..."
	mpirun -np 4 ./$(MPI_BIN)

validate:
	@echo "Run validation scripts (see tests/)"

clean:
	rm -rf $(BIN_DIR) $(RESULTS)/tiles/* $(RESULTS)/statistics_mpi.csv $(RESULTS)/statistics_sequential.csv snapshots/*
