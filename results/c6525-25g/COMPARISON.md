# Comparison: Intel Xeon cluster (2013) vs AMD EPYC cluster (2019)

The same code, scripts and inputs were run on two CloudLab clusters of 4 nodes each.
This document compares them. Each cluster's full results are in its own report:

- **Xeon**: `RESULT_DISCUSSION.md` (repository root), data in `results/`
- **EPYC**: `results/c6525-25g/RESULT_DISCUSSION.md`, data in `results/c6525-25g/`

## 1. Hardware

| | Xeon cluster (Apt, C6220 II) | EPYC cluster (Utah, c6525-25g) |
|---|---|---|
| CPU per node | 2 × Xeon E5-2650 v2 (Ivy Bridge, 2013) | 1 × EPYC 7302P (Zen 2, 2019) |
| Cores per node | 16 (2 sockets × 8) | 16 (1 socket) |
| Clock | 2.6 / 3.4 GHz | 3.0 / 3.3 GHz |
| L2 per core | 256 KiB | 512 KiB |
| L3 | 20 MiB per socket (40 MiB per node), shared by 8 cores | 16 MiB per **pair of cores** (128 MiB per node) |
| Memory per node | 64 GB DDR3-1866, 2 NUMA nodes | 128 GB DDR4-3200 (8 channels), 1 NUMA node |
| Network (MPI) | 10 Gb/s LAN | 25 Gb/s LAN |
| Software | Ubuntu 22.04, g++ 11.4 `-O2`, OpenMPI 4.1.2 | same |

Both use 64 cores in total (P up to 64), the same placement (`--map-by node
--bind-to core`) and the same inputs, except for the volumes larger than one node
(§7), which had to grow because the EPYC nodes have twice the memory.

## 2. Algorithmic metrics: identical

For every one of the 121 parallel configurations that ran on both clusters (checked
run by run), the **rounds, reprocessed fraction,
work imbalance, communication volume and number of messages are exactly the same**
(e.g. watershed 256³, P = 64: 10 rounds, 91% reprocessed, 1.56 imbalance, 270 MiB on
both). The correctness sweep gave the same outcome in every case: 131 identical, 33
accepted EDT approximations (with the same voxel counts), and the same 4 slab cases
that do not fit.

This was the main prediction of the plan for the second run: **the scaling limits are
properties of the algorithm** (partitioning and seeds), not of the machine. Everything
that differs below is time per unit of work.

## 3. Sequential baseline

| Sequential IFT | Xeon | EPYC | EPYC faster by |
|---|---|---|---|
| EDT 256³ | 8.80 s | 6.39 s | 1.38× |
| EDT 512³ | 104.4 s | 69.6 s | 1.50× |
| BrainWeb EDT | 2.84 s | 2.16 s | 1.32× |
| Watershed 256³ | 5.24 s | 5.22 s | **1.00×** |
| Watershed 512³ | 53.1 s | 53.8 s | **0.99×** |
| BrainWeb watershed | 1.65 s | 1.56 s | 1.05× |
| Setup, watershed 256³ (gradient) | 1.55 s | 1.12 s | 1.38× |

EDT is 1.3–1.5× faster on the EPYC, but **sequential watershed is not faster at all**.
A plausible reason (not measured) is that the sequential watershed is limited by
memory *latency* rather than bandwidth (one voxel at a time, scattered accesses), and
DRAM latency has improved much less than bandwidth between these two generations. Whatever the cause, it
makes the watershed speedups on the EPYC larger, since the baseline did not move while
the parallel times did (§4).

## 4. Strong scaling

**Speedup at P = 64 (and efficiency):**

| | Xeon | EPYC |
|---|---|---|
| EDT 256³ | 34.0× (53%) | **59.4× (93%)** |
| Watershed 256³ | 27.8× (43%) | **54.5× (85%)** |
| Watershed 256³, concentrated seeds | 8.8× (14%) | 17.0× (27%) |
| BrainWeb EDT | 25.5× (40%) | 41.5× (65%) |
| BrainWeb watershed | 35.5× (55%) | **73.9× (115%)** |
| EDT 512³ | 44.9× (70%) | 59.2× (93%) |
| Watershed 512³ | 23.7× (37%) | 35.7× (56%) |
| Watershed 256³, 1024 seeds | 53.0× (83%) | **130.7× (204%)** |

**Parallel time at P = 64 (256³):** EDT 258 → 108 ms (2.4× faster), watershed 189 →
96 ms (2.0×). The parallel version gained much more from the new hardware than the
sequential one.

**Where the gain comes from: the local phase.** At P = 64 the local IFT (no
communication) takes 98 → 36 ms (EDT) and 40 → 21 ms (watershed); per voxel, about
374 → 137 ns and 153 → 80 ns. Each process's block at P = 64 is 7–8 MiB, which fits in
the EPYC's 8 MiB of L3 per core but not in the Xeon's 2.5 MiB per core. The
end-of-round waiting (`Allreduce`) also halves (172 → 70 ms for EDT), because it
waits on the slowest process's local work.

**Superlinear speedup moved, as predicted.** On the Xeon it appeared only at P = 2..8
on 256³ and disappeared from P = 16 on. On the EPYC it extends to P = 32 for EDT (143%
at P = 16) and to every P for BrainWeb watershed, and the 512³ volume reaches ~100%
efficiency from P = 16 on (Xeon: 86%). The larger L3 lets blocks fit at lower P and
keeps them in cache at higher P. This was predicted as "the most hardware-specific
result", and it is.

## 5. Placement: what limits processes on the same node

| EDT 256³ | Xeon: 1 node packed / 4 nodes | EPYC: 1 node packed / 4 nodes |
|---|---|---|
| P = 4 | 2.72 / 1.68 s (**1.62×**) | 1.55 / 1.21 s (1.28×) |
| P = 8 | 1.48 / 0.86 s (**1.72×**) | 0.64 / 0.61 s (1.05×) |
| P = 16 | 0.68 / 0.56 s (1.21×) | 0.31 / 0.28 s (1.11×) |

On both clusters the time is set by how processes share a **cache/memory unit**, not
by the number of nodes, and the network never made a run slower. What the unit is
differs:
- **Xeon**: the **socket** (one L3 and one memory controller for 8 cores). Packing 8
  processes on one socket was 1.7× slower than spreading them.
- **EPYC**: the **L3 slice shared by 2 cores**. Any two processes on consecutive cores
  share a slice; with 2 per slice the time is the same on 1, 2 or 4 nodes, and only one
  process per slice is faster (by up to 1.28×).

The Xeon report expected the placement effect to be **at least as strong** on modern
many-core nodes, on the grounds that bandwidth per core has not grown. On this EPYC
it is **weaker** (at most 1.28× vs 1.72×): 8 memory channels and 128 MiB of L3 for 16
cores leave much more per core than the Xeon's 4 channels and 20 MiB for 8. The
other expectation in the Xeon report, a smaller placement gap on the EPYC because of
its 1.7× peak bandwidth per core, is the one that held.

## 6. Weak scaling

| Weak efficiency at P = 64 | Xeon | EPYC |
|---|---|---|
| Watershed, blocks / slabs / constant seed density | 14% / 9% / 27% | 20% / 10% / 35% |
| EDT, blocks / slabs / constant seed density | 18% / 24% / 38% | 27% / 35% / **52%** |

The ranking of the three setups and the rounds and reprocessing behind them are the
same on both clusters. In the constant-density run the remaining loss followed **load
per socket** on the Xeon (EDT time 0.6 → 1.5 s as 1 → 8 processes shared a socket) and
**load per L3 slice** on the EPYC (0.43 s with 1 process per slice → 0.58–0.66 s with 2,
flat from P = 8 to 64). The same mechanism shows up in §5: memory sharing inside the
node, not the algorithm, bounds weak efficiency.

## 7. End-to-end and setup

| | Xeon | EPYC |
|---|---|---|
| Watershed 256³ setup (rank 0) | 1.6 s | 0.95 s |
| Watershed 256³ end-to-end speedup, P = 64 | 3.8× | 6.0× |
| Weak scaling P = 64: setup vs IFT (watershed) | 12.5 s vs 2.9 s | 7.3 s vs 1.95 s |

The serial setup on rank 0 is faster on the EPYC but still dominates: on both clusters
it caps the end-to-end watershed speedup at a single digit while the IFT reaches
30–70×. Parallel input reading (MPI-IO) remains the most valuable improvement on
either machine.

## 8. Volumes larger than one node

| | Xeon | EPYC |
|---|---|---|
| Memory per node | 62 GB usable | 125 GB usable |
| EDT volume | 1500³ (3.4 billion voxels) | 1700³ (4.9 billion voxels) |
| EDT peak memory | 35 GB/node, ≈139 GB total (2.2× one node) | 51 GB/node, ≈203 GB total (1.6× one node) |
| EDT IFT time / throughput | 121 s / 28 M voxels/s | 109 s / 45 M voxels/s |
| Watershed volume | 1400³ (2.7 billion voxels) | 1700³ (4.9 billion voxels) |
| Watershed peak memory | 25.7 GB/node, ≈103 GB total (1.7×) | 45–52 GB/node, ≈188 GB total (1.5×) |
| Watershed IFT time / throughput | 60 s / 45 M voxels/s | 88 s / 56 M voxels/s |
| Watershed setup (rank 0) | 257 s (81% of total) | 270 s (76% of total) |
| Rounds (EDT / watershed) | 4 / 12 | 4 / 12 |

The volumes had to be enlarged (1500³/1400³ would almost fit in one EPYC node), so the
times are not directly comparable; throughput is. On both clusters the volume
exceeded one node's memory by 1.5–2.2× and ran correctly, with the same number of
rounds, and the serial setup on rank 0 dominated the watershed run.

## 9. Summary for the report

1. **The algorithm behaves identically on both machines.** Rounds, reprocessing,
   communication and correctness do not change; the conclusions about seed
   distribution, blocks vs slabs and the shape of the process grid hold on both.
2. **The newer machine scales much better** (EDT 256³ at P = 64: 53% → 93% efficiency;
   watershed 43% → 85%), because the parallel local phase benefits from the larger
   L3 while the sequential baseline barely changes (watershed not at all).
3. **Speedups above 100% efficiency must be read as cache effects.** They are small and
   limited to small P on the Xeon, large and widespread on the EPYC. Reporting both
   clusters makes this visible; reporting only one would hide it.
4. **Memory sharing inside a node limits both**, at different granularity: the socket
   on the Xeon, the 2-core L3 slice on the EPYC. The network was never the
   bottleneck on either.
5. **Rank-0 setup is the bottleneck for end-to-end time on both.**
