# Makefile - IFT particionada com MPI
# -----------------------------------------------------------------------------
# Alvos:
#   make            -> compila tudo que for possivel (seq, testes e, se houver
#                      mpic++, o executavel MPI)
#   make seq        -> so o executavel sequencial (baseline)
#   make mpi        -> so o executavel MPI (requer mpic++/OpenMPI)
#   make tests      -> compila os testes (nucleo + particionamento simulado)
#   make check      -> compila e roda os testes
#   make mpi-stub   -> compila o driver MPI contra um stub de 1 processo (sem MPI)
#   make clean      -> remove binarios
# -----------------------------------------------------------------------------

CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Isrc
MPICXX   := $(shell command -v mpic++ 2>/dev/null)

BIN := bin
SRC := src

# Alvos que sempre dao para compilar (nao precisam de MPI)
BASE := $(BIN)/ift_seq $(BIN)/test_core $(BIN)/test_partition

.PHONY: all seq mpi tests check mpi-stub clean dirs

# Se mpic++ existir, 'all' inclui o executavel MPI; senao, avisa e segue sem ele.
ifeq ($(MPICXX),)
all: dirs $(BASE)
	@echo ">> mpic++ nao encontrado: pulei o executavel MPI."
	@echo ">> Instale o OpenMPI (ex.: sudo apt install openmpi-bin libopenmpi-dev) e rode 'make mpi'."
else
all: dirs $(BASE) $(BIN)/ift_mpi
endif

dirs:
	@mkdir -p $(BIN)

seq: dirs $(BIN)/ift_seq
tests: dirs $(BIN)/test_core $(BIN)/test_partition

$(BIN)/ift_seq: $(SRC)/ift_seq.cpp $(SRC)/*.hpp | dirs
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN)/test_core: tests/test_core.cpp $(SRC)/*.hpp | dirs
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN)/test_partition: tests/test_partition.cpp $(SRC)/*.hpp | dirs
	$(CXX) $(CXXFLAGS) $< -o $@

# Executavel MPI (so com mpic++)
mpi: dirs
ifeq ($(MPICXX),)
	@echo "ERRO: mpic++ nao encontrado. Instale o OpenMPI."; exit 1
else
	$(MPICXX) -std=c++17 -O2 -Wall -Isrc $(SRC)/ift_mpi.cpp -o $(BIN)/ift_mpi
endif

$(BIN)/ift_mpi: $(SRC)/ift_mpi.cpp $(SRC)/*.hpp | dirs
	$(MPICXX) -std=c++17 -O2 -Wall -Isrc $< -o $@

# Smoke test do driver MPI sem MPI instalado (1 processo, via stub)
mpi-stub: dirs
	$(CXX) $(CXXFLAGS) -Itests/stub $(SRC)/ift_mpi.cpp -o $(BIN)/ift_mpi_stub

check: tests
	@echo "=== test_core ===";      ./$(BIN)/test_core
	@echo "=== test_partition ==="; ./$(BIN)/test_partition

clean:
	rm -rf $(BIN)
