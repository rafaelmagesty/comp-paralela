# Makefile - IFT particionada com MPI
# -----------------------------------------------------------------------------
# Alvos:
#   make            -> compila seq, testes e (se houver mpic++) o executavel MPI
#   make seq        -> so o executavel sequencial (baseline)
#   make mpi        -> so o executavel MPI (requer mpic++/OpenMPI)
#   make tests      -> compila os testes (nucleo + particionamento simulado)
#   make check      -> compila e roda os testes
#   make mpi-stub   -> compila o driver MPI contra um stub de 1 processo (sem MPI)
#   make correctness-> roda scripts/correctness.sh (MPI real, varios P)
#   make clean      -> remove binarios
#
# No cluster use a MESMA versao de OpenMPI em todos os nos e compile em cada um
# (ou num diretorio compartilhado): ver scripts/cloudlab/README.md.
# -----------------------------------------------------------------------------

CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra
CPPFLAGS += -Isrc
MPICXX   := $(shell command -v mpic++ 2>/dev/null || command -v mpicxx 2>/dev/null)
# -DOMPI_SKIP_MPICXX: nao puxa os bindings C++ obsoletos do OpenMPI (warnings)
MPIFLAGS := -DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX

BIN  := bin
SRC  := src
HDRS := $(wildcard $(SRC)/*.hpp)

BASE := $(BIN)/ift_seq $(BIN)/test_core $(BIN)/test_partition

.PHONY: all seq mpi tests check mpi-stub correctness clean

ifeq ($(MPICXX),)
all: $(BASE)
	@echo ">> mpic++ nao encontrado: pulei o executavel MPI."
	@echo ">> Instale: sudo apt install openmpi-bin libopenmpi-dev && make mpi"
else
all: $(BASE) $(BIN)/ift_mpi
endif

$(BIN):
	@mkdir -p $(BIN)

seq: $(BIN)/ift_seq
tests: $(BIN)/test_core $(BIN)/test_partition

$(BIN)/ift_seq: $(SRC)/ift_seq.cpp $(HDRS) | $(BIN)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@

$(BIN)/test_core: tests/test_core.cpp $(HDRS) | $(BIN)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@

$(BIN)/test_partition: tests/test_partition.cpp $(HDRS) | $(BIN)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@

mpi: $(BIN)/ift_mpi

$(BIN)/ift_mpi: $(SRC)/ift_mpi.cpp $(HDRS) | $(BIN)
ifeq ($(MPICXX),)
	@echo "ERRO: mpic++ nao encontrado. Instale o OpenMPI."; exit 1
else
	$(MPICXX) $(CXXFLAGS) $(CPPFLAGS) $(MPIFLAGS) $< -o $@
endif

mpi-stub: $(SRC)/ift_mpi.cpp $(HDRS) tests/stub/mpi.h | $(BIN)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -Itests/stub $(SRC)/ift_mpi.cpp -o $(BIN)/ift_mpi_stub

check: tests
	@echo "=== test_core ===";      ./$(BIN)/test_core
	@echo "=== test_partition ==="; ./$(BIN)/test_partition

correctness: $(BIN)/ift_mpi
	scripts/correctness.sh

clean:
	rm -rf $(BIN)
