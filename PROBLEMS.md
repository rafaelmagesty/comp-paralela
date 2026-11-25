# Problems log: errors, fixes, and open issues

A record of what went wrong while executing `PLAN.md`: my own mistakes, bugs
found in the code that was already on `main`, and environment problems.
Section 0 is the short version, for answering "what problems did you face?".

## 0. High-level summary (for the presentation / the teacher)

**1. "Correct" is harder to define than the proposal assumed.**
The proposal said the parallel cost map must be identical to the sequential
one. That holds for the **watershed** (`fmax`): its optimal cost is a minimax
value, unique regardless of processing order, and we verified identity in
every configuration. It does **not** hold for the **Euclidean distance
transform** computed by the IFT with 6-neighbor adjacency. That method is an
approximation whose result depends on the order voxels are processed, and
partitioning changes the order. We measured it: the two versions differ in
~0.003% of voxels, and against the *exact* EDT the parallel version is often
*more* accurate than the sequential one. We changed the criterion: watershed
must be identical; the parallel EDT must be as accurate as the sequential one
when both are compared with an exact EDT algorithm (Felzenszwalb–Huttenlocher).
Our first rule ("differ from sequential in < 0.1% of voxels") failed on the
real brain scan even though the parallel result was the more accurate one.

**2. Ties (plateaus) are the central difficulty of the partitioned watershed.**
With `fmax`, once a path crosses a ridge, whole regions get the *same* cost
from several seeds. Who "wins" a tie depends on who arrives first, and in the
partitioned version each block starts alone. Costs stay identical, but
**labels** (the segmentation) can differ in tied regions. Our first synthetic
image made this extreme (30–84% agreement, with block borders visible in the
segmentation) because its valleys were connected and seeds were placed
randomly. With a proper test image (one basin per marker) agreement is
94–99.8%, and the leftover differences lie on the watershed lines, where both
answers are optimal. This is why the proposal measures label *agreement*,
and also why the choice of test input matters.

**3. A naive tie-breaking rule destroyed the performance of the baseline.**
The inherited code forced a global tie rule (lowest seed index wins) to make
results order-independent. On realistic images, with huge plateaus, every tie
re-opened voxels: **56 expansions per voxel, 96 s instead of 1.7 s**. Against
that slow baseline the parallel version would have shown an impossible ~30×
speedup on 8 processes. Lesson: before measuring speedup, check that the
sequential baseline is actually linear (we now print the expansion count, which
must equal the number of voxels).

**4. Single machine → cluster.**
The original plan ran on one 4-core machine, where MPI messages go through
shared memory, so communication cost was underestimated (the proposal admitted
this). Moving to 4 CloudLab nodes required: sending each process only its own
block (the original rebuilt the whole image on every process), packing border
data into one message per face, choosing the right network interface, and
setting up SSH between nodes. The intra- vs. inter-node comparison is now an
experiment instead of a limitation.

**5. Inherited AI-generated code.**
The starting code compiled and passed its own tests, but those tests only used
sizes that happen to work. Widening the test matrix (2D/3D, blocks/slices,
uniform/clustered seeds, P up to 16) is what exposed problems 1–3. We kept the
design and fixed it, instead of rewriting, because of the 2-day deadline.


## 1. My mistakes (Claude)

| # | What I did wrong | How it was caught | Fix |
|---|---|---|---|
| 1 | **Overclaimed in the plan.** I wrote that the existing code produced a cost map "identical to the sequential" for both operators. I had only run the sizes from the original scripts (256×256 watershed, 48×48×48 EDT), which happen to pass. | When I ran a wider test matrix, EDT failed on 48×40×36 with P = 4, 8, 16. | Investigated (see §2.3); the plan and verification criteria now say what is actually guaranteed. |
| 2 | Wrote a call to a function that doesn't exist (`nx_or(gg, 0)`) in a `printf` of `src/ift_mpi.cpp`. | Re-reading before the first build. | Replaced with `gg.dims[0]`. |
| 3 | Added `-march=x86-64-v2` to the Makefile. gcc 9.4 (the DCC machine) doesn't accept that flag, and it ties the binary to a CPU level for no measured gain. | Review after the build. | Flag removed. |
| 4 | `scripts/cloudlab/mpinet.sh` (picks the network OpenMPI should use) chose WSL's internal `10.255.255.254/32` address on the loopback interface. On a machine like that, MPI would be told to use a network that reaches no other node. | Ran the script locally and read its output. | Now ignores `lo` and `/32` host addresses. Can be overridden with `MPI_NET=10.10.1.0/24`. |

| 6 | `--dump` printed "imagens -> …" even when every file write failed (the `out/` folder didn't exist), so a missing output looked like a success. | Listed the folder after a run: it didn't exist. | Folder is now created automatically; a failed write prints `ERRO` on stderr. |
| 7 | Tried moving each synthetic seed downhill to a gradient minimum to raise label agreement. In 3D it made things worse (49% → 30%). | Measured. | Replaced by a better synthetic image (§2.2). |
| 8 | **EDT seeds on the brain scan were wrong.** I chose "outside the head" as every voxel darker than the Otsu threshold. In a T1 MRI the skull bone and the fluid inside the brain are as dark as the background, so 457k seeds went on every internal fluid border instead of the skin, and the distance map was meaningless. My first fix (flood from the volume border) still leaked in: 447k seeds. | Looked at the `_cost` and `_seeds` images of the real scan; then printed the intensity profile across the head (background 4, scalp 64–134, skull 4). | Threshold = 1/3 of Otsu, and "outside" = dark voxels connected to the border of each **axial slice** (the neck is cut at the bottom of the volume, so a 3D flood enters from below). 113k seeds, all on the head surface; distance map correct. |
| 9 | **EDT acceptance rule was wrong.** I required the parallel EDT to differ from the sequential one in < 0.1% of voxels. With 16 slices on BrainWeb it differed in 0.11% and failed, yet it was *more* accurate vs. the exact EDT (41,939 wrong voxels vs. 49,241). The sequential EDT is itself approximate, so it can't be the reference. | `correctness.sh` with the real scan. | Parallel EDT must be as accurate as the sequential one vs. the exact EDT (≤ 0.1% more wrong voxels, max error ≤ 0.5 voxel larger). |
| 5 | Tried switching the Dial queue to FIFO order inside buckets, expecting it to raise label agreement in the watershed. It changed nothing (64–74% before and after) and made the sequential run slower (1.7 s → 2.7 s). | Measured before keeping it. | Reverted. The cause of the low agreement was elsewhere (§2.2). |

## 2. Bugs found in the code that was already on `main`

### 2.1 Watershed baseline reprocessed every voxel ~56 times (critical)
- **Symptom:** on a 181×217×181 volume (BrainWeb size), the *sequential*
  watershed took **96 s** and did **400 million expansions for 7.1 million
  voxels**. The MPI version was 6.8 s with P = 4, an impossible "14×" speedup.
- **Cause:** `tryRelax` re-opened a voxel whenever a path of *equal* cost came
  from a seed with a lower index. With `fmax`, equal costs are everywhere, so
  voxels were relabeled and re-expanded in cascades.
- **Fix:** the tie rule is applied only to EDT. For watershed, strict `<`.
  Result: exactly 1 expansion per voxel, **1.7 s**, and the **same cost map**
  (identical checksum before and after).
- **Lesson:** sanity-check the baseline before measuring speedup.

### 2.2 Low label agreement on the synthetic watershed (bad test image)
- After fix 2.1, the parallel watershed had identical costs, but labels agreed
  in only 30–84% of voxels on the synthetic image. In the label images the
  MPI segmentation showed **straight edges along the block borders**.
- **Cause:** the original synthetic gradient was a sum of sine waves. Its
  valleys are long connected trenches crossing the whole image, and seeds were
  dropped at random positions (often on slopes). Several seeds shared the same
  valley and tied over huge areas, and in a tie the winner depends on
  processing order. Two attempts that did **not** help: FIFO queue order
  (mistake 5) and sliding seeds downhill (mistake 7).
- **Fix:** a new synthetic image (`buildCellGradient` in `src/synth.hpp`):
  Voronoi cells with low gradient inside and high gradient on the borders, and
  one seed at the center of each cell. This is what watershed-by-markers is
  meant for, and the expected segmentation is known (the cells).
  Agreement is now **94–99.8%** (100% in 2D slices of the brain-like volume).
  The remaining disagreement sits on the border lines, where two seeds
  genuinely tie and both answers are equally optimal.

### 2.3 EDT result is not order-independent (correctness claim was false)
- **Symptom:** `--verify` reports `DIFERENTE!` for EDT on some 3D sizes and
  partitions (e.g. `edt 48 40 36 16 3`, P = 4 blocks or P = 2 slabs). The
  original code built from `main` shows the **same wrong checksum**, so the bug
  predates my changes.
- **Cause:** the IFT-EDT with face adjacency (6-neighborhood) is an *approximate*
  EDT. Its fixed point depends on the order in which voxels are processed: a
  root can be "blocked" by a voxel that took another root, even though the
  first root would be better further along. Partitioning changes the order,
  so the result changes. The comment in `src/ift.hpp` ("the result is
  independent of order") holds for `fmax` (watershed) but not for `feuc`.
- **Size of the effect:** 2–3 voxels out of ~69,000 (0.003–0.004%). In every
  case measured, the parallel cost is *lower*. Compared with the **exact** EDT,
  the sequential IFT is wrong in 3 voxels and the parallel one in 0–1.
- **Fix:**
  - Added the exact EDT (Felzenszwalb–Huttenlocher, `exactSquaredEDT` in
    `src/common.hpp`), tested against brute force in `tests/test_partition.cpp`.
  - `--verify` now reports, for EDT, the errors of both seq and MPI against
    the exact EDT, and accepts MPI if it is as accurate as seq
    (status `approx`). Watershed must still be **identical** (status `ok`).
  - The acceptance rule was later changed (mistake 9): MPI must be as accurate as
    seq *against the exact EDT*, not close to seq.
  - This has to be stated in the revised proposal: "identical cost map" is the
    criterion for watershed only.

### 2.4 Every process rebuilt the whole image
- `ift_mpi.cpp` generated the full global gradient on **every** rank and then
  cropped its block. That contradicts the proposal's motivation (memory for
  large 3D volumes) and doesn't work with an input file.
- **Fix:** rank 0 builds/reads the input and sends each rank only its block
  using `MPI_Type_create_subarray`; seeds go out by `MPI_Bcast`.

### 2.5 Silent wrong results when P is larger than an image dimension
- `blockGrid` clamps an empty block to size 1, so a process grid larger than
  the image along one axis would produce overlapping/invalid blocks without
  any error.
- **Fix:** `procGridFits` check; the program exits with a clear message.

### 2.6 Mixed communicators in `--verify`
- Verification sent with `MPI_COMM_WORLD` ranks while the topology was
  created with `reorder=1`. It worked only because each block sent its own
  header. **Fix:** everything uses the Cartesian communicator and
  subarray datatypes.

### 2.7 Inefficiencies
- 3 messages per face per round (C, L, R separately) → now 1 message with a
  derived struct type. This matters on a real network, where per-message
  latency dominates for small faces.
- `DialQueue::clear()` scanned all `cmax + 1` buckets every boundary round
  (for EDT, `cmax` ≈ sum of dims², so hundreds of thousands of buckets).
  It now skips the scan when the queue is already empty.

### 2.8 Narrow test coverage
- The original scripts only tested sizes that pass, so they never revealed
  2.1. `scripts/correctness.sh` now tests 2D + 3D, block + slab, uniform +
  clustered seeds, and P = 1, 2, 3, 4, 8, 16 (144 runs locally including BrainWeb:
  116 identical, 28 EDT `approx`, 0 failures).

## 3. Environment problems

| Problem | Impact | Workaround |
|---|---|---|
| WSL laptop, one machine | Can't measure real inter-node network cost locally | Correctness and debugging locally with `mpirun --oversubscribe`; performance numbers only from CloudLab. |
| Local OpenMPI 4.1.2 vs. 5.0.11 in the original proposal | Version mismatch with the proposal text | CloudLab Ubuntu 22.04 also ships 4.1.2; the revised proposal will state 4.1.x. Every node must have the same version. |
| No LaTeX installed locally | Can't compile the revised proposal here | Compile on Overleaf, or `sudo apt install texlive-latex-extra texlive-lang-portuguese`. |
| BrainWeb download came gzip-compressed (`.rawb.gz`, 5.5 MB) | The reader expects the raw 7,109,137-byte file | `gzip -dc ... > data/t1_brainweb.rawb` (documented in README). |
| No matplotlib installed locally | Can't render plots here | `setup.sh` installs `python3-matplotlib` on the cluster; locally `pip install matplotlib`. |
| OpenMPI C++ bindings warnings | Noisy build | `-DOMPI_SKIP_MPICXX` in the Makefile. |

## 4. Open issues / risks
- **CloudLab availability** is the biggest schedule risk; reserve 4 nodes early.
- Node-to-node SSH on CloudLab requires connecting to `node0` with `ssh -A`
  for the first setup run (the script then installs its own cluster key).
- **Superlinear speedup at P = 2–4: explained (memory hierarchy), still to
  confirm on the cluster.** BrainWeb on the laptop (Core Ultra 7 155H, 24 MB L3),
  median of 3, speedup vs. the sequential IFT:

  | P | watershed | EDT |
  |---|---|---|
  | 1 | 1.02 | 1.03 |
  | 2 | 2.39 | 2.47 |
  | 4 | 5.12 | 5.32 |
  | 8 | 7.46 | 8.87 |
  | 16 | 12.68 | 10.92 |

  P = 1 MPI ≈ sequential, so this is not an overhead artifact. The sequential
  cost **per voxel** grows with the volume even though the work per voxel is
  constant: 85 ns/voxel at 48³ (3 MiB of maps) → 313 at 128³ (64 MiB) → 514 at
  256³ (512 MiB). The IFT's memory access (queue pops jump around the image) is
  cache- and TLB-unfriendly, so smaller blocks per process run faster per voxel.
  For the report: present speedup over the sequential baseline *and* this
  ns/voxel curve, so the superlinear part isn't mistaken for algorithmic gain.
  Laptop numbers with 16 processes on 11 hybrid cores (P/E/LP-E) are not
  reliable for scaling; use CloudLab.
- **Slices vs. blocks:** with the old synthetic image, slices needed many more
  rounds (13 vs. 6 at P = 8); with the new cell image both need the same (4, 6, 7).
  The round count depends on the input, so the proposal no longer claims it.
- Not done (out of time scope): sending only changed border voxels,
  communication/computation overlap, hybrid MPI+OpenMP.
