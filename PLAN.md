# Execution plan: Partitioned IFT with MPI on a 4-node CloudLab cluster

Branch: `feat/cluster`. Deadline: 2 days. Deliverables: **working code** and a
**revised proposal**.

## Starting point
`main` already had ~1.6k lines of C++17 (AI-generated): sequential IFT with a
Dial queue, the PIFT+DIFT MPI driver, tests, and scripts. It builds and works for
watershed, so we **extend it instead of rewriting it**.

## Steps

### Code
- [x] Branch `feat/cluster`
- [x] One message per border face (`BorderRec` + `MPI_Type_create_struct`) instead of 3
- [x] `--decomp block|slab` (2D/3D blocks vs. 1D slices), a study point in the proposal
- [x] `--seeds uniform|cluster` (concentrated seeds → load-imbalance study)
- [x] Rank 0 sends each process **only its block** (`MPI_Type_create_subarray`);
      seeds go out by `MPI_Bcast`. Other ranks never allocate the whole image.
- [x] BrainWeb / RAW volume input (`src/brainweb.hpp`): morphological gradient +
      marker grid for watershed; Otsu mask boundary as seeds for EDT
- [x] Shared options/problem builder (`src/problem.hpp`) so seq and MPI solve the same instance
- [x] Metrics: per-phase time (local/exchange/DIFT/allreduce), work imbalance,
      message count, nodes used (`--hosts`), CSV line (`--csv`)
- [x] EDT verification against an **exact EDT** (see finding below)
- [x] Update tests (`tests/test_partition.cpp`, stub `tests/stub/mpi.h`)
- [x] Makefile (`-DOMPI_SKIP_MPICXX`, new headers, `make check`)

### Cluster (CloudLab, SSH)
- [x] `scripts/cloudlab/setup.sh` (OpenMPI install, SSH keys, copy binaries)
- [x] Hostfile generated automatically by `setup.sh` (`~/hosts`); instructions in `scripts/cloudlab/README.md`
- [x] `scripts/run_all.sh`: correctness → strong scaling → weak scaling → study
      points, with `--map-by node` (spread over 4 nodes) and `--map-by core`
      (packed on 1 node) for intra- vs. inter-node comparison → CSV
- [x] `scripts/plot.py`: speedup, efficiency, rounds, reprocessed fraction, communication

- [x] `--dump`: images for visual checking (cost, labels, input; middle slice in 3D), seq and MPI
- [x] Synthetic watershed input replaced by a Voronoi cell image (one marker per basin)

### Proposal
- [x] `docs/proposta.tex`: revised proposal (Portuguese). Compile on Overleaf (no LaTeX locally)
- [x] README update (inputs, outputs, how to check correctness)

### Your part (needs you)
- [ ] Reserve 4 CloudLab nodes (`small-lan`, Ubuntu 22.04, same node type)
- [x] Download BrainWeb into `data/t1_brainweb.rawb` (tested locally: 144/144 correctness runs pass)
- [ ] Run `scripts/cloudlab/setup.sh`, then `correctness.sh`, then `run_all.sh` (see `scripts/cloudlab/README.md`)
- [ ] Fill in the node type in `docs/proposta.tex` §4 and compile it

## Findings during execution
- **EDT is not order-independent (bug in the original claim).** With 6-neighborhood
  adjacency, the IFT-EDT fixed point depends on processing order. The partitioned
  version differs from the sequential one in a handful of voxels (e.g. 2–3 of 69k
  on 48×40×36), always with a *lower* (better) cost. The original code had the
  same mismatch; its scripts only tested a size that happens to match.
  → Watershed (`fmax`, smooth) must be **identical** to sequential, and it is in
    every tested configuration.
  → EDT: compare seq and MPI against the exact EDT (Felzenszwalb–Huttenlocher) and
    accept MPI if it is as accurate as seq. The revised proposal states this.

- **Watershed baseline was ~56× slower than it should be** (tie-break re-opened
  voxels on plateaus). Fixed; see `PROBLEMS.md` §2.1.
- **Low label agreement** came from a bad synthetic image; replaced. See `PROBLEMS.md` §2.2.

## Verification
- `make check`, then `scripts/correctness.sh` locally (WSL, `--oversubscribe`, P = 1…16)
- Same on CloudLab before any benchmark; `--hosts` confirms ranks are on 4 nodes

## BrainWeb download
https://brainweb.bic.mni.mcgill.ca/brainweb/ → Simulated Brain Database → normal
brain, modality T1, slice thickness 1mm, noise 3%, intensity non-uniformity 20% →
file format **raw byte**, compression **none** → download. You get 181×217×181
uint8 (7,109,137 bytes). Save it as `data/t1_brainweb.rawb` (`data/` is gitignored).

    ./bin/ift_seq watershed 181 217 181 512 --input data/t1_brainweb.rawb
    mpirun -np 4 ./bin/ift_mpi edt 181 217 181 --input data/t1_brainweb.rawb --verify
