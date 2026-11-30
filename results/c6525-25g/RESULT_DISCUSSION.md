# Result discussion: Partitioned IFT with MPI on a 4-node AMD EPYC cluster

This document collects what the experiments on the **c6525-25g cluster** show, how to
read the numbers, and what to say about them in the report. It is self-contained:
every number here was measured on this cluster. Raw data is in this folder
(`results/c6525-25g/`). A comparison with the earlier run on an older Intel Xeon
cluster is in [`COMPARISON.md`](COMPARISON.md).

## 1. Setup

| Item | Value |
|---|---|
| Cluster | CloudLab Utah, 4 nodes: `node-0`..`node-3` (amd125, amd126, amd138, amd157) |
| Node model | CloudLab type `c6525-25g` (Dell PowerEdge C6525), all 4 identical |
| CPU per node | 1 × AMD EPYC 7302P (Zen 2 "Rome", 2019), 3.0 GHz base / 3.3 GHz boost |
| Cores per node | 16 physical, 32 hardware threads; we use physical cores only |
| Cache | L1d 32 KiB + L2 512 KiB per core; **L3 16 MiB per pair of cores** (8 slices, 128 MiB per node) |
| RAM per node | 128 GB installed (125 GiB usable), 8 × DDR4-3200, 1 NUMA node |
| Network | 25 Gb/s experimental LAN 10.10.1.0/24, used by MPI (§3); control network not used |
| Software | Ubuntu 22.04.2, kernel 5.15, g++ 11.4.0 (`-O2`), OpenMPI 4.1.2 |
| Placement | `--map-by node --bind-to core` (ranks round-robin over the nodes) unless stated |
| Repetitions | 5 per configuration in the main run; 3 in the follow-up runs (2 for 512³; 1 for the larger-than-one-node volumes). Numbers are **medians**. |
| Inputs | synthetic 256³ and 512³ (strong), 128×128×(128·P) (weak), BrainWeb T1 181×217×181 1 mm, 3% noise, 20% INU, synthetic 1700³ (larger than one node) |

The L3 layout matters for §8: each pair of consecutive cores (0–1, 2–3, …) shares one
16 MiB L3 slice, and `--bind-to core` fills cores in that order (topology and
bindings recorded in `machine.txt`).

**Speedup** = sequential IFT time / parallel IFT time, both measured on this cluster.
The baseline is the separate sequential program (`bin/ift_seq`, the plain IFT with a
Dial queue, no MPI) on one core. **Efficiency** = speedup / P. Unless stated, times
are the IFT computation only (local phase + boundary rounds); setup is in §9.

**Where the processes run.** With `--map-by node`, P = 1 runs on 1 node, P = 2 on 2
nodes, and P ≥ 4 on all 4 nodes (P/4 per node, up to 16 per node at P = 64). The
direct comparison of 1 vs 2 vs 4 nodes at the same P is in §8.

Files (all in this folder):

| File | Content |
|---|---|
| `all_p64.csv` | main run (`run_all.sh`), P = 1..64: sequential baseline, strong, weak, blocks vs slabs, concentrated seeds, packed P = 2/4, BrainWeb |
| `brainweb.csv` | BrainWeb strong scaling again (independent repeat; medians agree with `all_p64.csv` within 1%) |
| `extra.csv` | number of seeds, packed P = 8/16, strong scaling at 512³ |
| `nodes.csv` | same P on 2 nodes |
| `weak_slab.csv` | weak scaling with slabs (one 128³ cube per process), fixed number of seeds |
| `weak_true.csv` | weak scaling with slabs and constant seed density per process |
| `huge.csv`, `huge.log`, `huge_mem.txt`, `huge_mem_samples.csv` | volumes larger than one node; peak and every 5-s sample of memory used on each node |
| `correctness.log`, `correctness_bw.log` | correctness sweep without and with BrainWeb |
| `machine.txt` | hardware, software versions, L3 topology, process bindings |
| `run_suite.sh`, `run_rest.sh`, `brainweb.sh` | the exact commands used |
| `*.log` | console output of each script |
| `plots/` | `plot.py` and `plot_extra.py` output |

Every CSV row is one run (no aggregation), so other plots can be made from them.

## 2. Correctness

Criterion (from the proposal):
- **Watershed** (`fmax`): parallel cost map must be **identical** to the sequential one
  (checksum and voxel-by-voxel).
- **EDT**: the IFT-EDT on face adjacency depends on processing order, so parallel and
  sequential may differ in a few voxels; both are compared against the **exact EDT**
  (Felzenszwalb–Huttenlocher) and the parallel version must be at least as accurate.
- **Labels**: agreement is measured, not required, because cost ties allow different
  but equally optimal forests.

**Sweep on the cluster** (`scripts/correctness.sh`, P = 1, 2, 3, 4, 8, 16, 32, 64; 2D
and 3D synthetic and BrainWeb; blocks and slabs; uniform and concentrated seeds; 168
runs, `correctness_bw.log`):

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

## 3. Network configuration

Each CloudLab node has two interfaces: the control network (128.110.x) and the
experimental LAN (10.10.1.x, 25 Gb/s). Left alone, OpenMPI's TCP transport uses both,
which is known from earlier development on CloudLab to corrupt or deadlock large
non-contiguous messages (MPI subarray/struct datatypes) such as the ones this program
sends. All runs here, correctness and benchmarks, restrict OpenMPI to the LAN from
the start:
`--mca btl_tcp_if_include 10.10.1.0/24 --mca oob_tcp_if_include 10.10.1.0/24`
(printed by `scripts/cloudlab/mpinet.sh`).

## 4. Strong scaling

**256³ synthetic and BrainWeb (speedup):**

| | P=2 | P=4 | P=8 | P=16 | P=32 | P=64 | eff. P=64 |
|---|---|---|---|---|---|---|---|
| EDT 256³ | 2.4× | 5.3× | 10.4× | 22.8× | 37.9× | **59.4×** | 93% |
| Watershed 256³ | 2.2× | 4.8× | 9.2× | 16.7× | 29.9× | **54.5×** | 85% |
| BrainWeb EDT | 2.5× | 6.4× | 12.0× | 18.2× | 25.1× | 41.5× | 65% |
| BrainWeb watershed | 2.1× | 4.9× | 8.9× | 21.8× | 51.6× | **73.9×** | **115%** |

Times: EDT 256³ 6.39 s (sequential) → 0.108 s at P = 64; watershed 256³ 5.22 s →
0.096 s; BrainWeb watershed 1.56 s → 0.021 s; BrainWeb EDT 2.16 s → 0.052 s.

The MPI program at P = 1 runs at 0.97–1.01× the sequential program (uniform seeds and
BrainWeb), so the MPI version has no measurable overhead of its own. (With
concentrated seeds the MPI P = 1 run is even 1.27× faster than the sequential one;
not investigated.)

**512³ (8× the volume):**

| | P=8 | P=16 | P=32 | P=64 | eff. P=64 |
|---|---|---|---|---|---|
| EDT 512³ | 7.0× | 16.1× | 26.2× | **59.2×** | **93%** |
| Watershed 512³ | 5.5× | 9.5× | 16.5× | 35.7× | 56% |

Sequential 512³: EDT 69.6 s, watershed 53.8 s.

- **It keeps scaling up to 64 processes** on every input, with no sign of saturating.
- **Watershed 512³ scales less well than 256³** (56% vs 85%): the 16 markers stay
  fixed while the volume grows 8×, so each marker's region is 8× larger and paths
  cross more boundaries (95% reprocessed at P = 64 vs 91%; 9 rounds). This is the
  seed-distribution effect of §6.
- **EDT 512³ matches 256³** at P = 64 (93% both).

**Superlinear speedup from P = 4 on (cache).** Efficiency is above 100% for EDT 256³
at P = 2..32 (up to 143% at P = 16), for watershed 256³ at P = 2..16, and for BrainWeb
watershed at every P ≥ 2 (up to 161% at P = 32). The local phase (no communication) shows why: the sequential
IFT costs about **311 ns per voxel** for watershed 256³ and **381 ns** for EDT; at P = 64
each process's local IFT costs about **80 ns** and **137 ns** per voxel. The memory per
process is 8 MiB (watershed) and 7 MiB (EDT) at P = 64, i.e. each block's state fits in
its share of the L3 (16 MiB per pair of cores), whereas the sequential run's 512 MiB
does not. Smaller blocks are processed faster per voxel, so the speedup combines
parallelism and memory-hierarchy gains (`PROBLEMS.md`).

The 512³ volume confirms this: at P = 8 blocks are 64× larger than the L3 share and
the speedup is **sublinear** (7.0×, 87%); efficiency only reaches ~100% at P = 16
(16.1×), when blocks are 8× smaller.

**Memory.** Memory per process falls in proportion to P: 448 MiB (EDT) / 512 MiB
(watershed) at P = 1 → 7 / 8 MiB at P = 64. §10 uses this to process volumes larger
than one node.

Plots: `plots/strong_speedup.png`, `plots/strong_efficiency.png`, `plots/big.png`.

## 5. What limits scaling: rounds and reprocessing

Each boundary round exchanges faces and runs a local DIFT. Paths that cross many
partitions need more rounds, and partitions they enter must redo work.

| 256³ | rounds P=16 / 64 | reprocessed P=16 / 64 | imbalance P=64 | communication P=64 | speedup P=64 |
|---|---|---|---|---|---|
| EDT, 64 uniform seeds | 4 / 4 | 37% / 65% | 1.51 | 108 MiB | 59.4× |
| Watershed, 16 markers | 7 / 10 | 50% / 91% | 1.56 | 270 MiB | 54.5× |
| Watershed, concentrated seeds | 9 / 12 | 95% / 112% | 1.77 | 324 MiB | 17.0× |

(Reprocessed fraction can exceed 100%: some voxels are reprocessed in several rounds.)

**Hypothesis from the proposal confirmed.** Watershed with few seeds produces paths
crossing many partitions, so more rounds and more reprocessing, so less speedup than
EDT (54.5× vs 59.4× at P = 64; 16.7× vs 22.8× at P = 16).

**Concentrated seeds are the worst case:** 5.8× at P = 16 and 17.0× at P = 64 (against
its own sequential time, 3.23 s), 27% efficiency. Processes far from the seeds have
nothing useful to do until costs arrive one round at a time, so the computation
advances in waves. The time shows up as waiting at the end-of-round `Allreduce`
(452 ms of 555 ms at P = 16).

Phase times in the CSV are the **maximum over processes** for each phase, so they do
not add up to the total; the `Allreduce` time mostly measures waiting for the slowest
process.

Plots: `plots/rounds.png`, `plots/reproc.png`, `plots/phases.png`.

## 6. Seed distribution governs scalability (directly measured)

**Number of seeds** (watershed 256³, same volume and operator, only the number of
markers changes; `extra.csv`, `plots/nseeds.png`):

| Seeds | speedup P=16 | speedup P=64 | efficiency P=64 | reprocessed P=64 | rounds P=64 |
|---|---|---|---|---|---|
| 16 | 16.7× | 54.7× | 85% | 91% | 10 |
| 64 | 22.8× | 73.4× | 115% | 59% | 9 |
| 256 | 22.2× | 99.1× | 155% | 33% | 7 |
| 1024 | 20.6× | **130.7×** | **204%** | 19% | 8 |

At P = 64, efficiency rises from 85% to 204% and reprocessing falls almost 5× when
only the number of seeds changes. Efficiencies above 100% are the cache effect of §4
on top of the algorithm: with many seeds almost no work is redone, so each process does
little more than its share, and does it on a block that fits in L3. (At P = 16 the
gain flattens at 64+ seeds: blocks of 32 MiB do not fit in L3, so the per-voxel cost,
not the redone work, dominates.)

**BrainWeb shows the same thing from the other side.** On the real volume watershed
scales *better* than EDT (73.9× vs 41.5× at P = 64), the opposite of the synthetic
case:
- watershed uses **512 markers on a grid**: every block has seeds, little crosses
  boundaries (16% reprocessed at P = 64, imbalance 1.24);
- EDT seeds lie only on the **outer surface of the head**: interior blocks start
  empty, like concentrated seeds (44% reprocessed, imbalance 1.48).

**Conclusion:** scalability is governed by how the seeds are distributed relative to
the partitions, not by the operator. Many, well-spread seeds keep paths inside
partitions; few or concentrated seeds force rounds and reprocessing.

(Setup time in the number-of-seeds test grows with the number of seeds because the
synthetic generator is O(voxels × seeds). That is a property of how the test input is
built, not of the method; end-to-end numbers for this test are not meaningful.)

## 7. Decomposition shape

**Blocks vs slabs (256³).**

| | speedup P=16 | speedup P=64 | rounds P=64 | reprocessed P=64 | communication P=64 |
|---|---|---|---|---|---|
| Watershed, blocks | 16.7× | 54.5× | 10 | 91% | 270 MiB |
| Watershed, slabs | 12.1× | **6.1×** | 39 | 213% | 7.2 GB |
| EDT, blocks | 22.8× | 59.4× | 4 | 65% | 108 MiB |
| EDT, slabs | 15.0× | 10.1× | 23 | 216% | 4.2 GB |

Slabs have only 2 neighbours but much larger faces, and a path crossing the volume
crosses every slab in sequence: rounds grow with P. At P = 2..4 the two are close; for
P > 16–32 slabs get *slower* as P grows (watershed 12.1× at P = 16 → 6.1× at P = 64).
Blocks are the right default for cube-like volumes.

**Weak scaling: the process grid must follow the volume's shape.** In weak scaling the
volume grows only along z (128 × 128 × 128·P), so each process should get one 128³
cube. `MPI_Dims_create`, which picks the block grid, ignores the volume's shape:

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| nz (volume 128×128×nz) | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 |
| Grid from `MPI_Dims_create` | 1×1×1 | 2×1×1 | 2×2×1 | 2×2×2 | 4×2×2 | 4×4×2 | 4×4×4 |
| Block per process | 128³ | 64×128×256 | 64×64×512 | 64×64×512 | 32×64×1024 | 32×32×2048 | **32×32×2048** |

At P = 64 every process gets a 32×32×2048 rod, with about 8× the internal boundary of a
128³ cube in a 1×1×64 arrangement. With blocks (default grid):

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| Watershed time | 0.39 s | 0.39 s | 0.38 s | 0.60 s | 0.73 s | 1.17 s | 1.95 s |
| EDT time | 0.43 s | 0.42 s | 0.47 s | 0.69 s | 0.72 s | 1.17 s | 1.62 s |
| Weak efficiency, watershed | 100% | 100% | 101% | 65% | 53% | 33% | 20% |
| Weak efficiency, EDT | 100% | 104% | 92% | 63% | 60% | 37% | 27% |
| Watershed rounds / reprocessed | 1 / 0% | 5 / 12% | 6 / 54% | 6 / 69% | 10 / 114% | 13 / 168% | 15 / 172% |
| Watershed communication | 0 | 7.5 MiB | 36 MiB | 76 MiB | 488 MiB | 1.8 GB | 4.3 GB |

With slabs along z (grid 1×1×P, exactly one 128³ cube per process, `weak_slab.csv`):

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| EDT time | 0.44 s | 0.43 s | 0.43 s | 0.53 s | 0.56 s | 0.84 s | 1.23 s |
| Weak efficiency, EDT | 100% | 102% | 101% | 82% | 78% | 52% | 35% |
| EDT rounds / reprocessed / comm. | 1 / 0% / 0 | 2 / 5% / 1.5 MiB | 2 / 8% / 4.5 MiB | 2 / 12% / 10 MiB | 2 / 18% / 22 MiB | 3 / 30% / 70 MiB | 4 / 48% / 189 MiB |
| Watershed time | 0.39 s | 0.40 s | 0.52 s | 1.02 s | 1.13 s | 1.60 s | 3.84 s |
| Weak efficiency, watershed | 100% | 96% | 75% | 38% | 34% | 24% | 10% |
| Watershed rounds / reprocessed / comm. | 1 / 0% / 0 | 5 / 8% / 3.8 MiB | 5 / 20% / 11 MiB | 6 / 41% / 32 MiB | 7 / 48% / 79 MiB | 9 / 71% / 209 MiB | 12 / 83% / 567 MiB |

- **EDT improves clearly with cubes**: at P = 64, 4 rounds instead of 8, 48% reprocessed
  instead of 163%, 189 MiB instead of 2.3 GB, 1.23 s instead of 1.62 s.
- **Watershed gets slower** with cubes, although its communication and reprocessing
  fall. The reason is a second flaw in this weak-scaling setup: the **number of seeds
  is fixed** (16 watershed markers, 64 EDT seeds) while the volume grows P times, so
  **seed density falls P times**. At P = 64 there are 16 markers for 64 slabs: at least
  48 slabs contain no marker and must wait for costs to arrive through their
  neighbours, slab by slab — the concentrated-seeds situation of §5. Blocks suffer
  from the same low density but were faster here despite 8× more communication; a
  plausible reason (not verified) is that each rod touches 4–6 neighbours instead of
  2, so costs reach empty partitions in fewer, more parallel steps.

So neither of these runs is true weak scaling: the work per process is constant, but
the seed density is not. A run with constant seed density per process (4 markers / 16
EDT seeds per process, cubes along z, `weak_true.csv`):

| P | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| Processes per L3 slice in use | 1 | 1 | 1 | 2 | 2 | 2 | 2 |
| EDT seeds | 16 | 32 | 64 | 128 | 256 | 512 | 1024 |
| EDT time | 0.34 s | 0.39 s | 0.43 s | 0.58 s | 0.63 s | 0.64 s | 0.66 s |
| Weak efficiency, EDT | 100% | 88% | 79% | 59% | 54% | 54% | **52%** |
| EDT rounds / reprocessed | 1 / 0% | 2 / 4% | 2 / 8% | 2 / 11% | 2 / 11% | 2 / 12% | **2 / 13%** |
| Watershed markers | 4 | 8 | 16 | 32 | 64 | 128 | 256 |
| Watershed time | 0.30 s | 0.36 s | 0.52 s | 0.58 s | 0.58 s | 0.73 s | 0.86 s |
| Weak efficiency, watershed | 100% | 83% | 58% | 52% | 52% | 41% | **35%** |
| Watershed rounds / reprocessed | 1 / 0% | 4 / 8% | 5 / 20% | 5 / 18% | 8 / 16% | 8 / 21% | **8 / 21%** |

(Processes per L3 slice: `--map-by node` places P/4 processes per node for P ≥ 4, on
cores 0, 1, 2, …; from 2 processes per node on, cores 0 and 1 share an L3 slice.)

With constant seed density, weak scaling behaves as it should algorithmically:
- **Rounds and reprocessing stop growing.** EDT needs 2 rounds and reprocesses about
  12% at every P from 2 to 64; watershed settles at 8 rounds and about 20%. Compare
  with fixed seeds: 15 rounds and 172% (blocks) or 12 rounds and 83% (slabs) at P = 64.
- **Efficiency at P = 64 is the highest of the three setups**: watershed 35% (vs 20%
  blocks / 10% slabs), EDT 52% (vs 27% / 35%).
- **For EDT the time is flat from P = 8 to 64** (0.58–0.66 s), and the one step up
  is at P = 8, exactly where two processes start sharing an L3 slice. From then on the
  load per slice does not change, and neither does the time. The P = 1 reference
  runs alone on its node with the whole L3 and memory bandwidth, so on this hardware
  weak efficiency is bounded by how the cache and memory are shared, not by the
  algorithm.

The two weak-scaling pitfalls found here (`MPI_Dims_create` ignoring the volume's
shape, and a fixed number of seeds) are worth stating in the report, because both make
the method look worse than it is.

Plot: `plots/weak_shape.png`.

## 8. Placement: one node, two nodes, four nodes

Same P, different placement (256³, IFT time):
- *1 node*: `--map-by core` on one node (`placement`, packed);
- *2 nodes*: `--map-by node` on 2 nodes (`nodes.csv`; `strong` for P = 2);
- *4 nodes*: `--map-by node` on 4 nodes (`strong`).

The number of **processes sharing each L3 slice** is in brackets (cores are filled in
order 0, 1, 2, …, and cores 2k and 2k+1 share a slice):

| Watershed | 1 node | 2 nodes | 4 nodes |
|---|---|---|---|
| P = 2 | 2.57 s [2] | **2.33 s** [1] | — |
| P = 4 | 1.30 s [2] | 1.31 s [2] | **1.10 s** [1] |
| P = 8 | 0.59 s [2] | 0.58 s [2] | 0.57 s [2] |
| P = 16 | 0.34 s [2] | 0.31 s [2] | 0.31 s [2] |
| P = 32 | — | 0.16 s [2] | 0.17 s [2] |

| EDT | 1 node | 2 nodes | 4 nodes |
|---|---|---|---|
| P = 2 | 3.16 s [2] | **2.70 s** [1] | — |
| P = 4 | 1.55 s [2] | 1.49 s [2] | **1.21 s** [1] |
| P = 8 | 0.64 s [2] | 0.63 s [2] | 0.61 s [2] |
| P = 16 | 0.31 s [2] | 0.29 s [2] | 0.28 s [2] |
| P = 32 | — | 0.17 s [2] | 0.17 s [2] |

(A node has 16 cores, so P = 32 does not fit on one node.)

**Time follows the number of processes per L3 slice, not the number of nodes.**
- Whenever two processes share a slice, the time is the same whether they are on 1, 2
  or 4 nodes (within about 10%; e.g. P = 8: 0.59 / 0.58 / 0.57 s; P = 4 on 1 or 2 nodes:
  1.30 / 1.31 s).
- Only when each process has a slice to itself (P = 2 on 2 nodes, P = 4 on 4 nodes) is
  it faster: by 9–15% (watershed) and 15–22% (EDT). The difference is in the **local
  computation**, which has no communication (EDT P = 4: 1312 ms packed vs 948 ms on
  4 nodes).
- Rounds, reprocessing and communication volume are identical in every column.

Consequences:
- **The network costs nothing visible** at this scale: at P = 32, 2 full nodes and 4
  half-full nodes take the same time, and spreading never made a run slower.
- **One node is almost as good as several for the same P**, as long as the processes
  share caches the same way. The reason to use more nodes is more cores and more
  memory (§10), not faster processes.
- Default placement could be improved for small P per node: with up to 8 processes per
  node, `--map-by l3cache` (or `ppr:1:l3cache`) would give each process its own L3
  slice. This was not measured, and it would only matter for P ≤ 32.

Plot: `plots/nodes.png`.

## 9. End-to-end time (including setup)

The speedups above measure the IFT computation. Setup (rank 0 builds or reads the
whole input, computes the gradient, and sends each process its block with
`MPI_Type_create_subarray`) is serial. The CSV records `setup_ms` for both programs
(sequential: building the problem; MPI: building on rank 0 plus distribution).
Neither includes `mpirun` start-up or `MPI_Init`. The sequential `setup_ms` also
includes allocating the result maps and the queue, which the MPI one does not, so
end-to-end speedups are very slightly optimistic; it does not change any conclusion.

| | P=16 IFT / end-to-end | P=64 IFT / end-to-end | setup (MPI) |
|---|---|---|---|
| EDT 256³ | 22.8× / 23.6× | 59.4× / 61.0× | ~0 s |
| Watershed 256³ | 16.7× / **5.0×** | 54.5× / **6.0×** | 0.95 s |
| BrainWeb EDT | 18.2× / 7.8× | 41.5× / 8.5× | 0.20–0.24 s |
| BrainWeb watershed | 21.8× / 5.0× | 73.9× / 5.5× | 0.32–0.33 s |
| Watershed 1700³ (§10) | — | IFT 87.5 s, setup **270 s** | 76% of total |

- **EDT synthetic**: setup is negligible (only the seeds are broadcast), so end-to-end
  equals the IFT speedup.
- **Watershed**: building the gradient on rank 0 takes about 1 s for 256³ and does not
  shrink with P, so end-to-end speedup saturates around 5–6× (Amdahl's law) while the
  IFT alone reaches 54.5×. In weak scaling at P = 64, setup takes 7.3 s against 1.95 s
  of IFT.
- **BrainWeb**: setup includes reading the file and building gradient/seeds on rank 0.

This is the strongest argument for parallel input reading (§13). Plot:
`plots/end_to_end.png`.

## 10. Volumes larger than one node

Everything above fits in one node (largest: 134M voxels), because speedup needs a
sequential baseline. To show the point of distributing memory, two volumes that
**cannot** fit in one node's 125 GB were run at P = 64 (16 processes per node), with
memory measured on every node every 5 s (`huge_mem.txt`, `huge_mem_samples.csv`):

| | EDT 1700³ | Watershed 1700³ |
|---|---|---|
| Voxels | 4.9 billion | 4.9 billion |
| Peak memory used per node | **50.4–51.5 GB** (≈ 203 GB in total) | 45.2–51.8 GB (≈ 188 GB in total) |
| vs one node's 125 GB | 1.6× | 1.5× |
| IFT time | 109 s | 88 s |
| Setup | 0.001 s | **270 s** (gradient built on rank 0) |
| Rounds / reprocessed / imbalance | 4 / 73% / 1.48 | 12 / 93% / 1.54 |
| Communication | 4.7 GB in 1,152 messages | 14.0 GB in 3,456 messages |

- **Processing volumes larger than one machine is demonstrated**, not only inferred
  from memory per process.
- No sequential baseline is possible on this hardware. Extrapolating the per-voxel
  sequential rate measured at 512³ (518 ns for EDT, 401 ns for watershed), one
  (hypothetical) node with enough memory would need roughly 42 min for EDT and 33 min
  for watershed at 1700³, so the IFT speedups are on the order of 22–23×. This is an
  **estimate, not a measurement**, and lower than at 512³ because the 1700³ blocks
  (about 77 million voxels each) are far too large for cache.
- Measured memory (about 40 bytes/voxel for EDT) is above the 28 bytes/voxel of the
  maps alone because of the priority queues; worth stating when sizing problems.
- For watershed, node-0 peaked 6.4 GB above the other nodes: rank 0 builds the whole
  gradient (4 bytes/voxel, about 20 GB) before sending each process its block.
- Watershed 1700³ with only 16 markers is the hard case (12 rounds, 93% reprocessed),
  consistent with §6. Its 270 s of serial setup (76% of the total) is the clearest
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

Not used, but relevant: MPI-IO for parallel input reading (§13); neighbourhood
collectives (`MPI_Neighbor_alltoallw`) to replace the Isend/Irecv loop; non-blocking
collectives (`MPI_Iallreduce`) to overlap the termination check with computation;
persistent requests for the face messages that repeat every round.

`MPI_Dims_create` balances the grid by process count only, not by the volume's shape,
which hurt weak scaling (§7). A shape-aware grid is a simple improvement.

### 11.2 MPI vs GPU

The sequential IFT is like Dijkstra's algorithm: a priority queue processes the
cheapest voxel next, with irregular memory access. A GPU IFT generally becomes repeated
parallel relaxation (every voxel updates from its neighbours until nothing changes):
massively parallel, but with much more total work. It is our boundary-round mechanism
taken to the extreme, with every voxel as its own partition.

- **A GPU would win** for operators that parallelize naturally, such as the exact
  separable EDT (our reference), which is a different algorithm, not the IFT.
- **MPI wins** on the proposal's goal: memory grows with the number of nodes (§10
  processed about 200 GB of state across 4 nodes), while a GPU has a fixed memory
  (typically 16–80 GB). MPI also keeps the work-efficient sequential IFT inside each
  block; only the boundaries need repeated passes.
- **They combine:** MPI across nodes and a GPU (or OpenMP) inside each node.

### 11.3 MPI vs OpenMP

- **OpenMP only works inside one node** (here 16 cores and 125 GB). MPI used 4 nodes
  (64 cores, 500 GB) and ran volumes 1.6× one node's memory (§10).
- **Inside one node the processes compete for shared caches** (§8): two processes per
  L3 slice are up to 28% slower than one. OpenMP threads would face the same limit.
- **OpenMP does not avoid the algorithmic limit.** One IFT cannot simply be split
  across threads because of its priority queue; a threaded version would also give
  each thread a block and fix the boundaries in rounds. OpenMP would save the cost of
  messages, but communication is a small part of the time here; rounds and
  reprocessing are the limit, and they would remain.
- **OpenMP would be simpler**: no data distribution, no derived datatypes, no gather.

**Summary for the report.** MPI was the right tool for this goal: it scales memory
across machines and keeps the efficient IFT, and on this cluster it reached 54–59×
on 64 cores for the 256³ synthetic volumes and 74× on BrainWeb watershed.

## 12. Threats to validity

- **Superlinear speedups are hardware-specific.** They come from blocks fitting in
  L3 (§4) and are large here because the EPYC has 128 MiB of L3 per node. Efficiencies
  above 100% should be presented as "parallelism + cache", not as algorithmic gains.
  The 512³ volume (no superlinearity at P = 8) and the per-voxel local costs support
  this explanation.
- **Algorithmic metrics are not hardware-specific.** Rounds, reprocessed fraction,
  communication volume and work imbalance depend only on the partitioning and the
  seeds. The main conclusions (seed distribution limits scaling; blocks beat slabs;
  concentrated seeds are the worst case; the grid must follow the volume's shape) do
  not depend on this machine.
- **Medians of 3–5 repetitions.** Repeats agree closely: the independent BrainWeb
  repeat (`brainweb.csv`) matches the main run within 1% at every P.
- **Setup on rank 0** is not parallelized (§9); end-to-end speedups for watershed are
  limited by it, not by the IFT.
- **The larger-than-one-node runs** were done once each, and their speedups are
  extrapolated, not measured (§10).

## 13. Future work

- **Parallel input reading (MPI-IO).** Rank 0 alone builds or reads the whole volume:
  270 s of 358 s for watershed 1700³, and 7.3 s against 1.95 s of IFT in weak scaling
  at P = 64. Each rank could read only its block with `MPI_File_set_view` (using the
  same subarray datatype) plus a 1-voxel halo for the gradient, and generate its own
  markers. With a local disk per node (as on CloudLab) the file must be on every node
  or on shared storage.
- **Shape-aware process grid** instead of `MPI_Dims_create` (§7).
- **Cache-aware placement** (`--map-by l3cache`) for runs with few processes per node
  (§8).
- **Overlap** of the termination `Allreduce` with computation (`MPI_Iallreduce`), and
  persistent requests for the boundary messages.
