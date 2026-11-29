# Result discussion: Partitioned IFT with MPI on a 4-node cluster

This document collects what the experiments show, how to read the numbers, and
what to say about them in the report. Raw data is in `results/`.

## 1. Setup

| Item | Value |
|---|---|
| Cluster | CloudLab (Apt), 4 nodes: `node-4`..`node-7` (apt031–apt036) |
| Node model | Dell PowerEdge C6220 II (all 4 identical) |
| CPU per node | 2 × Intel Xeon E5-2650 v2 (Ivy Bridge, 2013), 2.6 GHz base / 3.4 GHz turbo |
| Cores per node | 16 physical (8 per socket), 32 hardware threads; we use physical cores only |
| Cache | L1d 32 KiB + L2 256 KiB per core; L3 20 MiB per socket |
| RAM per node | 64 GB installed (62 GiB usable), DDR3, 2 NUMA nodes (one per socket) |
| Disk | 1 TB spinning HDD (input is generated or read only by rank 0) |
| Network | 10 Gb/s experimental LAN 10.10.1.0/24, used by MPI (see §3); 1 Gb/s control network not used |
| Software | Ubuntu 22.04.2, kernel 5.15, g++ 11.4.0 (`-O2`), OpenMPI 4.1.2 |
| Placement | `--map-by node --bind-to core` (ranks round-robin over the nodes) unless stated |
| Repetitions | 5 per configuration (3 for 512³, 1 for the >1-node volumes); numbers are **medians** |
| Inputs | synthetic 256³ and 512³ (strong), 128×128×(128·P) (weak), BrainWeb T1 181×217×181 1 mm, 3% noise, 20% INU, synthetic 1400³ and 1500³ (beyond one node) |

The original proposal planned a single 4-core machine; the experiments ran on a
64-core cluster instead (revised proposal, `docs/proposta.tex` §4).

**Speedup** = sequential IFT time / parallel IFT time, both measured on this
hardware. **Efficiency** = speedup / P. Unless stated, times are the IFT computation
only (local phase + boundary rounds); setup is in §9.

Files (all in `results/`):

| File | Content |
|---|---|
| `all_p64.csv` | main run, P = 1..64: strong, weak, blocks vs slabs, concentrated seeds, packed P = 2/4, BrainWeb (`all_p64_raw.csv`: before removing 2 duplicate rows from an interrupted restart) |
| `all_20261129_053545.csv` | first run, P = 1..16 (consistent with the main run; kept for reference) |
| `extra.csv` | number of seeds, packed P = 8/16, strong scaling at 512³ |
| `nodes.csv` | same P on 2 nodes |
| `weak_slab.csv` | weak scaling with slabs (one 128³ cube per process), fixed number of seeds |
| `weak_true.csv` | weak scaling with slabs and constant seed density per process |
| `placement_socket.csv` | one node, processes alternating the 2 sockets |
| `huge.csv`, `huge.log`, `huge_mem.txt` | volumes larger than one node's memory, with measured memory per node |
| `correctness.log` | correctness sweep on the cluster, P = 1..64 (`correctness_broken_parse.log`: an earlier sweep whose script read the wrong CSV column after `setup_ms` was added and marked every run as failed; kept for reference, not valid) |
| `*.log` | console output of each script |
| `plots/` | `plot.py` and `plot_extra.py` output; `plots_p16/` is the first run |

## 2. Correctness

Criterion (from the proposal):
- **Watershed** (`fmax`): parallel cost map must be **identical** to the sequential one
  (checksum and voxel-by-voxel).
- **EDT**: the IFT-EDT on face adjacency depends on processing order, so parallel and
  sequential may differ in a few voxels; both are compared against the **exact EDT**
  (Felzenszwalb–Huttenlocher) and the parallel version must be at least as accurate.
- **Labels**: agreement is measured, not required, because cost ties allow different
  but equally optimal forests.

**Sweep on the cluster** (`scripts/correctness.sh`, P = 1, 2, 4, 8, 16, 32, 64; 2D and
3D synthetic and BrainWeb; blocks and slabs; uniform and concentrated seeds; 168 runs):

| Result | Count | Notes |
|---|---|---|
| Identical cost map | **131** | includes BrainWeb watershed at every P up to 64 |
| EDT approximation, accepted | 33 | in **every** case MPI has as many or **fewer** wrong voxels than sequential vs the exact EDT |
| "Failure" | 4 | not wrong results: P = 64 with slabs on volumes only 36 voxels deep; the program refuses (`grade de processos 1x1x64 nao cabe em 40x48x36`, exit code 1). No run exited with code 2 (wrong result). |

EDT approximations in detail:
- synthetic 48×40×36: sequential has 3 wrong voxels (max error 0.083); MPI has 0 or 1.
- BrainWeb: sequential has 49,241 wrong voxels (max 0.334); MPI between 24,975 and
  48,967, same max error. The parallel version is consistently *closer* to the exact
  EDT.

Every benchmark configuration was also verified with the exact benchmark options at
P = 4 and 16 (watershed uniform/concentrated, EDT, BrainWeb): identical, or accepted
EDT approximation.

## 3. Bug found during the cluster runs: OpenMPI using two networks

**Symptom.** The first correctness sweep failed on BrainWeb watershed at P = 2: the
parallel cost map differed from sequential. The wrong result was **different on
every run**, and some runs **hung**. The same case was identical:
- on a single node (shared memory),
- on a single node forcing TCP (`--mca btl tcp,self`),
- across nodes for small problems (128³ and the small correctness cases).

A synthetic 256³ watershed spread over 2 nodes also failed, so it was not
specific to BrainWeb.

**Cause.** Each CloudLab node has two interfaces: the control network
(128.110.x, `eno1`) and the experimental LAN (10.10.1.x). Without restriction,
OpenMPI's TCP transport uses both. With large, non-contiguous messages
(MPI subarray/struct datatypes, several in flight at once), data arrived corrupted
or the run deadlocked. A plain contiguous transfer test up to 64 MB was clean on
both settings, so the problem depends on the application's message pattern
combined with the two interfaces.

**Fix.** Restrict OpenMPI to the experimental LAN:
`--mca btl_tcp_if_include 10.10.1.0/24 --mca oob_tcp_if_include 10.10.1.0/24`
(printed by `scripts/cloudlab/mpinet.sh`). With it, every failing case became
identical. `scripts/run_all.sh` already used these options, so **all benchmark
timings were measured in the correct configuration**; only `scripts/correctness.sh`
was missing them and has been fixed.

**Lesson for the report.** "It works on one machine" is not enough for MPI code:
the cluster run exposed a configuration problem that no single-node test could.
Correctness was re-verified on the cluster before any number was trusted.

## 4. Strong scaling

**256³ synthetic and BrainWeb (speedup):**

| | P=2 | P=4 | P=8 | P=16 | P=32 | P=64 | eff. P=64 |
|---|---|---|---|---|---|---|---|
| EDT 256³ | 2.5× | 5.3× | 10.2× | 15.6× | 23.3× | **34.0×** | 53% |
| Watershed 256³ | 2.2× | 4.5× | 8.2× | 11.3× | 15.7× | **27.8×** | 43% |
| BrainWeb EDT | 2.4× | 5.0× | 8.8× | 11.3× | 15.0× | 25.5× | 40% |
| BrainWeb watershed | 2.1× | 5.0× | 8.8× | 14.1× | 20.0× | **35.5×** | 55% |

Times: EDT 256³ 8.8 s (sequential) → 0.26 s at P = 64; watershed 256³ 5.2 s → 0.19 s;
BrainWeb watershed 1.65 s → 0.05 s.

**512³ (8× the volume):**

| | P=8 | P=16 | P=32 | P=64 | eff. P=64 |
|---|---|---|---|---|---|
| EDT 512³ | 7.3× | 13.8× | 21.0× | **44.9×** | **70%** |
| Watershed 512³ | 5.1× | 7.6× | 12.1× | 23.7× | 37% |

Sequential 512³: EDT 104 s, watershed 53 s.

- **It keeps scaling up to 64 processes** on every input.
- **EDT scales better on the larger volume** (70% vs 53% efficiency at P = 64): more
  work per process makes the boundary rounds relatively cheaper.
- **Watershed 512³ does not improve,** because the 16 markers stay fixed while the
  volume grows 8×: each marker's region is 8× larger, paths cross more boundaries
  (95% reprocessed at P = 64). This is the seed-distribution effect of §6.

**Superlinear speedup at P = 2..8 (256³ only).** EDT reaches 5.3× at P = 4 and 10.2× at
P = 8. With P = 2 each process's local EDT takes 3.3 s, well under half the sequential
time: smaller blocks fit better in cache, so each voxel is processed faster
(`PROBLEMS.md`). At 512³ there is **no** superlinear speedup (7.3× at P = 8): even
blocks of 1/8 of the volume are far too large for cache. This supports the cache
explanation. The speedup at 256³ therefore combines parallelism and memory-hierarchy
gains.

**Memory.** Memory per process falls in proportion to P: 448 MiB (EDT) / 512 MiB
(watershed) at P = 1 → 7 / 8 MiB at P = 64. §10 uses this to process volumes larger
than one node.

Plots: `plots/strong_speedup.png`, `plots/strong_efficiency.png`, `plots/big.png`.

## 5. What limits scaling: rounds and reprocessing

Each boundary round exchanges faces and runs a local DIFT. Paths that cross many
partitions need more rounds, and partitions they enter must redo work.

| 256³ | rounds P=16 / 64 | reprocessed P=16 / 64 | imbalance P=64 | communication P=64 | speedup P=64 |
|---|---|---|---|---|---|
| EDT, 64 uniform seeds | 4 / 4 | 37% / 65% | 1.51 | 108 MiB | 34.0× |
| Watershed, 16 markers | 7 / 10 | 50% / 91% | 1.56 | 270 MiB | 27.8× |
| Watershed, concentrated seeds | 9 / 12 | 95% / 112% | 1.77 | 324 MiB | 8.8× |

(Reprocessed fraction can exceed 100%: some voxels are reprocessed in several rounds.)

**Hypothesis from the proposal confirmed.** Watershed with few seeds produces paths
crossing many partitions, so more rounds and more reprocessing, so less speedup than
EDT.

**Concentrated seeds are the worst case:** 3.6× at P = 16 and 8.8× at P = 64 (against
its own sequential time, 3.3 s). Processes far from the seeds have nothing useful to
do until costs arrive one round at a time, so the computation advances in waves.
The time shows up as waiting at the end-of-round `Allreduce` (740 ms of 913 ms at
P = 16).

Phase times in the CSV are the **maximum over processes** for each phase, so they do
not add up to the total; the `Allreduce` time mostly measures waiting for the slowest
process.

Plots: `plots/rounds.png`, `plots/reproc.png`, `plots/phases.png`.

## 6. Seed distribution governs scalability (directly measured)

**Number of seeds** (watershed 256³, same volume and operator, only the number of
markers changes; `extra.csv`, `plots/nseeds.png`):

| Seeds | speedup P=16 | speedup P=64 | efficiency P=64 | reprocessed P=64 | rounds P=64 |
|---|---|---|---|---|---|
| 16 | 10.7× | 26.7× | 42% | 91% | 10 |
| 64 | 14.1× | 34.8× | 54% | 59% | 9 |
| 256 | 15.6× | 47.3× | 74% | 33% | 7 |
| 1024 | 15.4× | **53.0×** | **83%** | 19% | 8 |

Efficiency at P = 64 doubles and reprocessing falls almost 5× when only the number of
seeds changes.

**BrainWeb shows the same thing from the other side.** On the real volume watershed
scales *better* than EDT (35.5× vs 25.5× at P = 64), the opposite of the synthetic
case:
- watershed uses **512 markers on a grid**: every block has seeds, little crosses
  boundaries (16% reprocessed at P = 64, imbalance 1.24);
- EDT seeds lie only on the **outer surface of the head**: interior blocks start
  empty, like concentrated seeds (44% reprocessed, imbalance 1.48).

**Conclusion:** scalability is governed by how the seeds are distributed relative to
the partitions, not by the operator. Many, well-spread seeds keep paths inside
partitions; few or concentrated seeds force rounds and reprocessing.

(Setup time in the number-of-seeds test grows with the number of seeds because the
synthetic generator is O(voxels × seeds): 1.6 s for 16 seeds, 73 s for 1024. That is a
property of how the test input is built, not of the method; end-to-end numbers for
this test are not meaningful.)

## 7. Decomposition shape

**Blocks vs slabs (256³).**

| | speedup P=16 | speedup P=64 | rounds P=64 | reprocessed P=64 | communication P=64 |
|---|---|---|---|---|---|
| Watershed, blocks | 11.3× | 27.8× | 10 | 91% | 270 MiB |
| Watershed, slabs | 7.2× | **2.8×** | 39 | 213% | 7.2 GB |
| EDT, blocks | 15.6× | 34.0× | 4 | 65% | 108 MiB |
| EDT, slabs | 9.9× | 6.1× | 23 | 216% | 4.2 GB |

Slabs have only 2 neighbours but much larger faces, and a path crossing the volume
crosses every slab in sequence: rounds grow with P. At P = 2..4 the two are close; for
P ≥ 16 slabs get *slower* as P grows. Blocks are the right default for cube-like
volumes.

**Weak scaling: the process grid must follow the volume's shape.** In weak scaling the
volume grows only along z (128 × 128 × 128·P), so each process should get one 128³
cube. `MPI_Dims_create`, which picks the block grid, ignores the volume's shape:

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| nz (volume 128×128×nz) | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 |
| Grid from `MPI_Dims_create` | 1×1×1 | 2×1×1 | 2×2×1 | 2×2×2 | 4×2×2 | 4×4×2 | 4×4×4 |
| Block per process | 128³ | 64×128×256 | 64×64×512 | 64×64×512 | 32×64×1024 | 32×32×2048 | **32×32×2048** |

At P = 64 every process gets a 32×32×2048 rod. Its internal boundary
(4 × 32×2048 + 2 × 32×32 ≈ 264k voxels) is about 8× that of a 128³ cube in a 1×1×64
arrangement (2 × 128×128 ≈ 33k voxels). With blocks (default grid):

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| Watershed time | 0.40 s | 0.43 s | 0.55 s | 0.75 s | 1.24 s | 2.33 s | 2.86 s |
| EDT time | 0.60 s | 0.66 s | 0.79 s | 1.07 s | 1.51 s | 2.52 s | 3.42 s |
| Weak efficiency, watershed | 100% | 93% | 73% | 54% | 32% | 17% | 14% |
| Weak efficiency, EDT | 100% | 92% | 77% | 56% | 40% | 24% | 18% |
| Watershed rounds / reprocessed | 1 / 0% | 5 / 12% | 6 / 54% | 6 / 69% | 10 / 114% | 13 / 168% | 15 / 172% |
| Watershed communication | 0 | 7.5 MiB | 36 MiB | 77 MiB | 488 MiB | 1.8 GB | 4.3 GB |

With slabs along z (grid 1×1×P, exactly one 128³ cube per process, `weak_slab.csv`):

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| EDT time | 0.60 s | 0.62 s | 0.64 s | 0.75 s | 1.00 s | 1.80 s | 2.53 s |
| Weak efficiency, EDT | 100% | 97% | 94% | 80% | 60% | 33% | 24% |
| EDT rounds / reprocessed / comm. | 1 / 0% / 0 | 2 / 5% / 1.5 MiB | 2 / 8% / 4.5 MiB | 2 / 12% / 11 MiB | 2 / 18% / 23 MiB | 3 / 30% / 70 MiB | 4 / 48% / 189 MiB |
| Watershed time | 0.39 s | 0.42 s | 0.61 s | 1.16 s | 1.34 s | 1.97 s | 4.51 s |
| Weak efficiency, watershed | 100% | 93% | 64% | 34% | 29% | 20% | 9% |
| Watershed rounds / reprocessed / comm. | 1 / 0% / 0 | 5 / 8% / 3.8 MiB | 5 / 20% / 11 MiB | 6 / 41% / 32 MiB | 7 / 48% / 79 MiB | 9 / 71% / 209 MiB | 12 / 83% / 567 MiB |

- **EDT improves clearly with cubes**: at P = 64, 4 rounds instead of 8, 48% reprocessed
  instead of 163%, 189 MiB instead of 2.3 GB, 2.53 s instead of 3.42 s.
- **Watershed gets slower** with cubes at most P, although its communication and
  reprocessing fall. The reason is a second flaw in this weak-scaling setup: the
  **number of seeds is fixed** (16 watershed markers, 64 EDT seeds) while the volume
  grows P times, so **seed density falls P times**. At P = 64 there are 16 markers for
  64 slabs: at least 48 slabs contain no marker and must wait for costs to arrive
  through their neighbours, slab by slab — the concentrated-seeds situation of §5.
  Blocks suffer from the same low density but were faster here despite 8× more
  communication; a plausible reason (not verified) is that each rod touches 4–6
  neighbours instead of 2, so costs reach empty partitions in fewer, more parallel
  steps.

So neither of these runs is true weak scaling: the work per process is constant, but
the seed density is not. A run with constant seed density per process (4 markers / 16
EDT seeds per process, cubes along z, `weak_true.csv`) follows:

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| Processes per socket in use | 1 | 1 | 1 | 2 | 4 | 8 | 8 |
| EDT seeds | 16 | 32 | 64 | 128 | 256 | 512 | 1024 |
| EDT time | 0.58 s | 0.61 s | 0.64 s | 0.77 s | 1.16 s | 1.49 s | 1.51 s |
| Weak efficiency, EDT | 100% | 95% | 91% | 75% | 50% | 39% | **38%** |
| EDT rounds / reprocessed | 1 / 0% | 2 / 4% | 2 / 8% | 2 / 11% | 2 / 11% | 2 / 12% | **2 / 13%** |
| Watershed markers | 4 | 8 | 16 | 32 | 64 | 128 | 256 |
| Watershed time | 0.35 s | 0.40 s | 0.61 s | 0.63 s | 0.78 s | 1.09 s | 1.28 s |
| Weak efficiency, watershed | 100% | 88% | 57% | 56% | 45% | 32% | **27%** |
| Watershed rounds / reprocessed | 1 / 0% | 4 / 8% | 5 / 20% | 5 / 18% | 8 / 16% | 8 / 21% | **8 / 21%** |

(Processes per socket: `--map-by node` places P/4 processes per node for P ≥ 4, filling
socket 0 first; at P = 64 each node uses both sockets with 8 processes each.)

With constant seed density, weak scaling behaves as it should algorithmically:
- **Rounds and reprocessing stop growing.** EDT needs 2 rounds and reprocesses about
  12% at every P from 2 to 64; watershed settles at 8 rounds and about 20%. Compare
  with fixed seeds: 15 rounds and 172% (blocks) or 12 rounds and 83% (slabs) at P = 64.
- **Efficiency at P = 64 is higher** than with fixed seeds: watershed 27% (vs 14%
  blocks / 9% slabs, 2–3×), EDT 38% (vs 18% / 24%, 1.6–2×). For EDT at P = 4..16 the
  fixed-seed slab run is slightly *better* (e.g. 60% vs 50% at P = 16): its P = 1
  reference has 64 seeds instead of 16, and at these P its rounds have not yet started
  to grow. The difference only turns in favour of constant density at P = 32–64, where
  fixed seeds start to need more rounds.
- **The remaining loss follows processes per socket, i.e. memory bandwidth (§8).**
  EDT does the same algorithmic work at every P ≥ 2, yet its time grows exactly with
  the number of processes sharing a socket: 1 per socket (P ≤ 4) ≈ 0.6 s, 2 → 0.77 s,
  4 → 1.16 s, 8 → 1.49–1.51 s. P = 32 and P = 64 have the same load per socket and the
  same time. The P = 1 reference runs alone on a socket with all its bandwidth, so on
  this hardware weak efficiency is bounded by how memory bandwidth is shared, not by
  the algorithm.

The two weak-scaling pitfalls found here (`MPI_Dims_create` ignoring the volume's
shape, and a fixed number of seeds) are worth stating in the report, because both make
the method look worse than it is.

Plot: `plots/weak_shape.png`.

## 8. Placement: one socket, one node, several nodes

Same P, different placement (256³, IFT time). Open MPI's `--bind-to core` fills
socket 0 of each node first (checked with `--report-bindings`), so the number of
**sockets in use** (each with its own memory controller and L3) is shown in brackets:

- *1 socket*: `--map-by core` on one node (`placement`);
- *1 node, 2 sockets*: `--map-by socket` on one node (`placement_socket.csv`);
- *2 nodes*: `--map-by node` on 2 nodes (`nodes.csv`; `strong` for P = 2);
- *4 nodes*: `--map-by node` on 4 nodes (`strong`).

| Watershed | 1 socket | 1 node, 2 sockets | 2 nodes | 4 nodes |
|---|---|---|---|---|
| P = 2 | 2.77 s [1] | 2.39 s [2] | 2.38 s [2] | — |
| P = 4 | 1.70 s [1] | 1.37 s [2] | 1.39 s [2] | **1.17 s** [4] |
| P = 8 | 0.98 s [1] | 0.77 s [2] | 0.78 s [2] | **0.64 s** [4] |
| P = 16 | — | 0.57 s [2] | 0.57 s [2] | **0.46 s** [4] |
| P = 32 | — | — | 0.30 s [4] | 0.33 s [4] |

| EDT | 1 socket | 1 node, 2 sockets | 2 nodes | 4 nodes |
|---|---|---|---|---|
| P = 2 | 4.74 s [1] | 3.58 s [2] | 3.58 s [2] | — |
| P = 4 | 2.72 s [1] | 2.02 s [2] | 2.05 s [2] | **1.68 s** [4] |
| P = 8 | 1.48 s [1] | 1.12 s [2] | 1.13 s [2] | **0.86 s** [4] |
| P = 16 | — | 0.68 s [2] | 0.69 s [2] | **0.56 s** [4] |
| P = 32 | — | — | 0.38 s [4] | 0.38 s [4] |

(For P = 16 on one node both sockets are necessarily in use; `placement` at P = 16 gave
0.57 s / 0.68 s, the same as the 2-socket column.)

**Time is set by the number of sockets in use, not by the number of nodes.** With
the same number of sockets, one node and two nodes give the same time (e.g. P = 8: 0.77
vs 0.78 s), and at P = 32 two full nodes match four half-full nodes. Rounds,
reprocessing and communication volume are identical in every column, so the whole
difference is in the **local computation**, which has no communication: the IFT is
memory-bound, and each socket brings its own memory bandwidth.

Consequences:
- **The network costs nothing visible** at this scale: spreading the same processes
  over more nodes never made things slower.
- This is the opposite of what the original proposal expected (that a single node
  would underestimate the cost of the network). Memory bandwidth per socket is the
  dominant effect.
- The default placement wastes bandwidth: with `--map-by node --bind-to core` and up to
  8 processes per node, socket 1 of every node is idle. `--map-by socket` (or
  `--map-by ppr:N:socket`) would spread processes over both sockets; at P = 16 on 4 nodes
  this would use 8 sockets instead of 4. Not measured here; a cheap improvement to try.

Plot: `plots/nodes.png`.

## 9. End-to-end time (including setup)

The speedups above measure the IFT computation. Setup (rank 0 builds or reads the
whole input, computes the gradient, and sends each process its block with
`MPI_Type_create_subarray`) is serial. The CSV records `setup_ms` for both programs
(sequential: building the problem; MPI: building on rank 0 plus distribution).
Neither includes `mpirun` start-up or `MPI_Init`. One asymmetry: the sequential
`setup_ms` also includes allocating the result maps and the priority queue, while the
MPI one stops before them (each rank allocates only its block afterwards). This
inflates the sequential setup slightly (e.g. 0.23 s for EDT 256³), so end-to-end
speedups are very slightly optimistic; it does not change any conclusion.

| | P=16 IFT / end-to-end | P=64 IFT / end-to-end | setup (MPI) |
|---|---|---|---|
| EDT 256³ | 15.6× / 16.0× | 34.0× / 34.8× | ~0 s |
| Watershed 256³ | 11.3× / **3.4×** | 27.8× / **3.8×** | 1.5–1.6 s |
| BrainWeb EDT | 11.3× / 5.4× | 25.5× / 5.7× | 0.35–0.46 s |
| BrainWeb watershed | 14.1× / 3.4× | 35.5× / 3.6× | 0.5–0.6 s |
| Watershed 1400³ (§10) | — | IFT 60 s, setup **257 s** | 81% of total |

- **EDT synthetic**: setup is negligible (only the seeds are broadcast), so end-to-end
  equals the IFT speedup.
- **Watershed**: building the gradient on rank 0 costs as much as the sequential setup
  (≈1.5 s for 256³) and does not shrink with P, so end-to-end speedup saturates around
  3–4× (Amdahl's law). In weak scaling at P = 64, setup takes 12.5 s against 2.9 s of
  IFT.
- **BrainWeb**: setup includes reading the file and building gradient/seeds on rank 0.

This is the strongest argument for parallel input reading (§13). Plot:
`plots/end_to_end.png`.

## 10. Volumes larger than one node

Everything above fits in one node (largest: 134M voxels ≈ 4.3 GB), because speedup
needs a sequential baseline. To show the point of distributing memory, two volumes
that **cannot** fit in one node's 62 GB were run at P = 64 (16 processes per node), with
memory measured on every node every 5 s (`huge_mem.txt`):

| | EDT 1500³ | Watershed 1400³ |
|---|---|---|
| Voxels | 3.4 billion | 2.7 billion |
| Peak memory used per node | **35 GB** (×4 ≈ 139 GB) | **25.7 GB** (×4 ≈ 103 GB) |
| vs one node's 62 GB | 2.2× | 1.7× |
| IFT time | 121 s | 60 s |
| Setup | 0.002 s | **257 s** (gradient built on rank 0) |
| Rounds / reprocessed / imbalance | 4 / 65% / 1.55 | 12 / 98% / 1.62 |
| Communication | 3.6 GB in 1,152 messages | 9.5 GB in 3,456 messages |

- **Processing volumes larger than one machine is demonstrated**, not only inferred
  from memory per process.
- No sequential baseline is possible on this hardware. Extrapolating the per-voxel
  sequential rate measured at 512³, one (hypothetical) node with enough memory would
  need roughly 45 min for EDT 1500³ and 18 min for watershed 1400³, so the IFT
  speedups are on the order of 20×. This is an **estimate, not a measurement**.
- Measured memory (35 GB/node for EDT) is above the 28 bytes/voxel of the maps alone
  because of the priority queues; worth stating when sizing problems.
- Watershed 1400³ with only 16 markers is the hard case (12 rounds, 98% reprocessed),
  consistent with §6. Its 257 s of serial setup (81% of the total) is the clearest
  measurement of the rank-0 bottleneck.

## 11. Why MPI: features used, and comparison with GPU and OpenMP

### 11.1 MPI features used (`src/ift_mpi.cpp`)

| Feature | Calls | Role in this project |
|---|---|---|
| Cartesian topology | `MPI_Dims_create`, `MPI_Cart_create`, `MPI_Cart_coords`, `MPI_Cart_shift` | Arranges processes in a 3D grid (e.g. 4×4×4 at P = 64) and finds the 6 face neighbours; borders without a neighbour get `MPI_PROC_NULL`, so the code needs no special cases. |
| Non-blocking point-to-point | `MPI_Isend`, `MPI_Irecv`, `MPI_Waitall` | Boundary exchange in each round: up to 6 faces sent and received at once, without deadlock. |
| Blocking point-to-point | `MPI_Send`, `MPI_Recv` | Rank 0 sends each process its block of the input; results gathered back for `--verify`. |
| Derived datatypes | `MPI_Type_create_subarray`, `MPI_Type_create_struct`, `MPI_Type_create_resized` | *Subarray*: "this 3D block inside the full volume", so MPI picks out non-contiguous data without manual packing. *Struct*: one boundary record (cost, root, label) per voxel, so one message per face instead of three. |
| Collectives | `MPI_Allreduce` (LOR), `MPI_Bcast`, `MPI_Reduce`, `MPI_Gather`, `MPI_Barrier` | `Allreduce` with logical OR detects global termination ("did anyone change?"); `Bcast` sends the seeds; `Reduce` collects metrics (max time, total work); `Gather` collects host names to confirm placement. |
| Timing | `MPI_Wtime` | Per-phase timing. |

Not used, but relevant:
- **MPI-IO** (`MPI_File_*`): parallel input reading (§13).
- **Neighbourhood collectives** (`MPI_Neighbor_alltoallw`): could replace the manual
  Isend/Irecv loop with one call over the Cartesian topology.
- **Non-blocking collectives** (`MPI_Iallreduce`): would let the termination check
  overlap with computation (the proposal's "overlap" extension).
- **Persistent requests** (`MPI_Send_init`/`MPI_Recv_init`): the same face messages
  are posted every round, so they could be set up once.
- **One-sided communication** (`MPI_Put`/`MPI_Get`): an alternative boundary exchange.

`MPI_Dims_create` deserves a note: it balances the grid by process count only, not by
the volume's shape, which hurt weak scaling (§7). A shape-aware grid (choosing the
factorization that minimizes block surface for the given dimensions) is a simple
improvement.

### 11.2 MPI vs GPU

The sequential IFT is like Dijkstra's algorithm: a priority queue processes the
cheapest voxel next, with irregular memory access. GPUs are fastest when thousands of
threads do the same work on neighbouring data. A GPU IFT generally becomes repeated
parallel relaxation (every voxel updates from its neighbours until nothing changes):
massively parallel, but with much more total work than the sequential IFT. It is our
boundary-round mechanism taken to the extreme, with every voxel as its own partition.

- **A GPU would win** for operators that parallelize naturally, such as the exact
  separable EDT (Felzenszwalb–Huttenlocher, our reference), which works line by line
  along each axis. That is a different algorithm, not the IFT. A GPU also has more
  memory bandwidth than one CPU node, and the IFT is limited by memory access.
- **MPI wins** on the proposal's goal: memory grows with the number of nodes (§10
  processed 139 GB of state across 4 nodes), while a GPU has a fixed memory (typically
  16–80 GB). MPI also keeps the work-efficient sequential IFT inside each block; only
  the boundaries need repeated passes.
- **They combine:** MPI across nodes and a GPU (or OpenMP) inside each node. The
  partitioning scheme stays the same; only the local IFT changes.

### 11.3 MPI vs OpenMP

- **OpenMP only works inside one node** (here 16 cores and 62 GB). MPI used 4 nodes
  (64 cores, about 250 GB) and ran volumes up to 2.2× one node's memory (§10).
- **The data shows what happens inside one node.** At the same P, packing processes on
  one node is slower than spreading them over nodes (§8), and the difference is in the
  **local phase, which has no communication**: the processes compete for one node's
  memory bandwidth. OpenMP threads on one node would face the same limit.
- **OpenMP does not avoid the algorithmic limit.** One IFT cannot simply be split
  across threads because of its priority queue; a threaded version would also give
  each thread a block and fix the boundaries in rounds. OpenMP would save the cost of
  messages (threads read neighbours' faces directly), but communication is a small
  part of the time here; rounds and reprocessing are the limit, and they would remain.
- **OpenMP would be simpler**: no data distribution, no derived datatypes, no gather,
  and the volume exists once in memory.

**Hybrid MPI+OpenMP** (the proposal's extension): MPI between nodes, threads inside.
The main benefit would be fewer MPI partitions (4 instead of 64), and rounds and
reprocessing grow with the number of partitions. But if the threads inside a node also
split their block into sub-blocks, those boundaries come back; the gain depends on
parallelizing the IFT inside a block without creating more boundaries, which is hard
because of the priority queue.

**Summary for the report.** MPI was the right tool for this goal: it scales memory
across machines and keeps the efficient IFT. A GPU would be faster for naturally
parallel operators (e.g. the exact EDT) but needs a different, less work-efficient
algorithm for the general IFT. OpenMP would be simpler but is limited to one node, and
the data shows that one node runs into memory bandwidth first.

## 12. Hardware and threats to validity

The nodes use a 2013 processor (Xeon E5-2650 v2). What would change on newer hardware:

**Absolute times: yes.** A modern core does more work per cycle, runs at higher
clocks and has faster memory. All times in seconds are specific to this machine. The
report compares speedup and efficiency, not absolute times.

**Algorithmic metrics: no.** Rounds, reprocessed fraction, communication volume and
work imbalance depend only on the partitioning and the seeds, not on the hardware.
The main conclusions (seed distribution limits scaling; blocks beat slabs;
concentrated seeds are the worst case; the grid must follow the volume's shape) carry
over to any machine.

**Memory contention within a node: probably stronger.** The IFT is memory-bound. On
recent CPUs the number of cores per socket has grown much faster than memory
bandwidth, so bandwidth *per core* is similar or lower. The placement effect (§8) is
therefore expected to be at least as strong on modern many-core nodes, which
reinforces the case for distributing over nodes.

**Superlinear speedup: would shift.** It comes from blocks fitting in cache (it
disappears at 512³, §4). Larger L3 caches on newer CPUs make blocks fit at lower P (but
also help the sequential baseline), so the effect should appear at different P. This
is the most hardware-specific result.

**Network: relatively more important, still minor.** Faster cores shrink computation
while the network stays the same, so communication becomes a larger share. Here it
was small (2 full nodes matched 4 half-full nodes at P = 32, §8), and current clusters
use 100–400 Gb/s interconnects (e.g. InfiniBand), so the balance should be similar.

**Two sockets per node.** Each node has 2 NUMA domains. `--map-by core` fills socket 0
first, so packed runs with P ≤ 8 used one socket only; §8 separates the effects.

**Planned comparison.** A second run on CloudLab nodes with an **AMD EPYC 7302P**
(Zen 2 "Rome", 2019) is planned:

| | Xeon E5-2650 v2 (this run) | EPYC 7302P |
|---|---|---|
| Year | 2013 | 2019 |
| Cores per node | 16 (2 sockets × 8) | 16 (1 socket) |
| Clock | 2.6 / 3.4 GHz | 3.0 / 3.3 GHz |
| L3 | 20 MiB per socket (40 MiB) | 128 MiB |
| Memory | 4 × DDR3-1866 per socket (~60 GB/s per socket) | 8 × DDR4-3200 (~205 GB/s) |
| Peak bandwidth per core | ~7.5 GB/s | ~12.8 GB/s |

(EPYC figures are vendor specifications, not measured. Bandwidth figures are
theoretical peaks.)

Same core count per node, but about 1.7× the bandwidth per core, one socket (no
cross-socket penalty) and over 3× the L3. Expected: lower absolute times, a smaller
placement gap, superlinear speedup at different P, and **identical** rounds,
reprocessing and communication volume. If the algorithmic metrics match and only
times change, that confirms the scaling limits are properties of the algorithm.
If those nodes have more memory than 62 GB, the volumes in `scripts/huge.sh` must be
enlarged to still exceed one node.

## 13. Future work

### 13.1 Parallel input reading

**Current design.** Rank 0 alone builds (or reads) the whole volume, computes the
gradient, and sends each process its block with `MPI_Send` of a subarray type
(`src/ift_mpi.cpp`, "construcao e distribuicao da entrada"). The other ranks never
allocate the full image, so the *memory* scales, but the *setup time* does not: it is
serial on rank 0 and grows with the total volume, independent of P.

**Why it matters (measured, §9–10).** Watershed end-to-end speedup saturates at 3–4×
on 256³ because of 1.5 s of serial setup; in weak scaling at P = 64 setup is 12.5 s
against 2.9 s of IFT; on the 1400³ volume it is 257 s against 60 s (81% of the total).
Rank 0 also needs memory for the whole gradient (11 GB for 1400³), which caps the
largest volume at what one node can hold in a single array.

**What to try.**
1. **Parallel reading with MPI-IO.** Each rank opens the RAW file with
   `MPI_File_open` and reads only its block with `MPI_File_set_view` (using the same
   `MPI_Type_create_subarray` already used for distribution) and
   `MPI_File_read_all`. This removes the serial read and the rank-0 bottleneck.
2. **Halo for the gradient.** The morphological gradient needs each voxel's
   neighbours, so each rank would read its block plus a 1-voxel halo, compute the
   gradient locally, and discard the halo.
3. **Seeds.** Watershed markers sit on a regular grid and are labelled by the
   intensity at their own position, so each rank can generate its own from the block
   coordinates. EDT seeds (outer surface of the head, `src/brainweb.hpp`) come from a
   low threshold plus a flood fill from the border of **each axial slice**. With a
   slab decomposition along z each slice is entirely in one rank, so this stays
   local; with 2D/3D blocks a slice spans several ranks and the fill needs boundary
   exchange (another propagation, much like the IFT rounds).
4. **Measure.** Compare `setup_ms` and end-to-end time against the current rank-0
   design, in weak scaling, where the difference grows with P.

On a real cluster this also depends on the file system: with a local disk per node
(as on CloudLab) the file must be present on every node or on shared storage (NFS or a
parallel file system such as Lustre) for MPI-IO to help.

### 13.2 Other improvements suggested by the results
- **Shape-aware process grid** instead of `MPI_Dims_create` (§7, §11.1).
- **Overlap and fewer synchronizations**: `MPI_Iallreduce` for termination and
  persistent requests for the face exchange (§11.1).
- **Hybrid MPI+OpenMP** to reduce the number of partitions (§11.3).

## 14. Overall assessment

The partitioned IFT with MPI is **correct** (131 identical cost maps and 33 accepted
EDT approximations on the cluster, P up to 64, including BrainWeb) and **scales well**:
34× (EDT) and 28× (watershed) on 64 processes for 256³, 45× for EDT on 512³, 35.5× for
watershed on the real BrainWeb volume, and 53× (83% efficiency) for watershed with
well-distributed seeds. It processes volumes up to 2.2× larger than one node's memory.

Its limits are **algorithmic, not communication**: the number of boundary rounds and
the reprocessed fraction grow with P and, above all, with how few or concentrated the
seeds are. This is the mechanism the proposal predicted, now measured directly by
varying the number of seeds. The network is not a bottleneck on this cluster; at the
same P, time depends on how many sockets (memory controllers) are in use, not on how
many nodes (§8).

Points to state precisely in the report (not weaknesses of the result, just how
to read it):
1. Speedups measure the IFT computation; end-to-end including the serial setup is much
   lower for watershed (§9). Parallel input reading is the fix (§13.1).
2. Part of the speedup at P = 2..8 on 256³ is a cache effect (superlinear); it
   disappears at 512³.
3. The baseline is our own sequential IFT with a Dial queue, not a third-party library.
4. Correctness on the cluster required restricting MPI to the experimental LAN (§3).
5. The default process grid ignores the volume's shape; weak scaling must be read
   with §7 in mind.
6. Speedups for the volumes larger than one node are estimates (no baseline possible).
