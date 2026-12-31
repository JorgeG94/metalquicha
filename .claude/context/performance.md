# Performance

Measured facts to know before optimising or benchmarking anything. Read from `AGENTS.md`, which says when.

Things worth knowing before optimising anything here, all of them measured.
`benchmarks/run_benchmarks.py` checks them on the machine it runs on; see `benchmarks/README.md`.

* **The exchange-correlation quadrature dominates a DFT run** -- 89 per cent of
  an LDA one and 98 of a meta-GGA one, against a Fock build under two per cent.
  It is threaded, and scales -- 32 s on one thread, 8 s on four, PBE on ten
  waters in 6-31G -- **provided the BLAS is sequential**. It calls `dgemm` from
  inside its own OpenMP threads, so a pthreads OpenBLAS left threaded (what a
  Debian or Ubuntu system library is) contends with them and the quadrature
  does not speed up at all: 33 s on four threads. `tools/run.sh` and
  `benchmarks/run_benchmarks.py` set `OPENBLAS_NUM_THREADS=1` for this; calling
  `mqc` directly does not. Held to one, PBE costs 3.4x Hartree-Fock on four
  threads.
* **Only xTB is pinned to one thread, and not for speed.** `needs_serial_execution`
  in `src/mqc_method_types.f90` names GFN1 and GFN2 and nothing else: threaded,
  tblite corrupts a result rather than failing. Every other method -- the whole
  cenzontle ab initio path -- keeps the threads the launcher gave it, on
  the unfragmented path and on the fragment workers alike, and a Fock build
  threads its own quartet loop. Clamping those was an old bug, not a policy:
  raising `OMP_NUM_THREADS` did nothing and the cause was nowhere near the
  command line. The measured "threaded MKL competes with the ranks" result --
  five times faster on one molecule, thirty-one per cent slower on four --
  was taken on that clamped xTB path; do not carry it over to ab initio.
* **The CI is its sigma product, and the product is one small matrix multiply
  per piece of the vector.** `sigma_vector` contracts over *unordered*
  orbital pairs -- `S_pq = E_pq + E_qp` in place of `E_pq`, 105 of them where
  there were 196 for fourteen orbitals, so the multiply is 3.5 times smaller
  -- and, for a vector even or odd under exchanging the two spins' strings,
  over half the vector. Each piece (one beta string by sixteen alpha strings)
  is gathered, multiplied and scattered by one thread out of buffers that fit
  its cache. CAS(14,14), 11.8 million determinants, four cores: 14.8 s a
  product before (27 s with the BLAS sequential, since the multiply sat
  outside the OpenMP regions), 2.0 s for a general vector and 0.95 s for a
  singlet's now. **The BLAS is called from inside the threads**, so it should
  be sequential; the piece is kept to sixteen rows because a pthreads
  OpenBLAS left threaded does not split a multiply that small (at 128 rows it
  did, and the product took 7 s instead of 2). The spin penalty of
  `davidson_lowest_of_spin` breaks `g(pq,rs) = g(qp,rs)` and keeps
  `g(pq,rs) = g(qp,sr)`: it is a diagonal on the antisymmetric pairs, costs a
  scaling and not a second multiply, and a tensor without even that symmetry
  goes down the old route (`sigma_general`), slowly and correctly.
* **A restricted (ORMAS) CI is not dense, and what it saves is orbital pairs,
  not determinants.** The old product (`ormas_sigma_tiled`, still the reference
  and the route for an unsymmetric tensor) multiplied all 576 ordered pairs of
  24 orbitals over the whole closure, on one thread. `ormas_product` takes one
  alpha string by a run of beta strings that agree on every subspace but the
  last, and most `<K|E_pq|c>` are zero for all of such a piece: a determinant
  outside the space is reached only by what repairs it. Finding the pairs a
  piece has, and multiplying the tensor cut down to them, is the whole gain.
  C2F4 with one lone-pair hole (18.4 million determinants, closure 169 million)
  is 305 Gflop for an even vector where it was 112 Tflop. Seconds a product,
  12 and 12 orbitals: no hole, 336 before and 0.3 now on four cores; one hole,
  3712 before (gather 629, multiply 2424 with the BLAS on four threads, scatter
  594, on a machine with other work) and now, on four cores, 13 for a general
  vector and 4.7 for an even one; two holes (169 million, closure 880 million)
  68 for an even one. One thread takes two and a half to three times as long.
  Half of it is the multiply, 23 per cent the gather, 19 the
  scatter. The density matrices went the same way, over ordered pairs: 3.2 s to
  0.04 on 8 and 8 orbitals with one hole.
* **A penalty on spin costs the restricted product 1.4 times the plain one.** Its
  tensor is diagonal over the antisymmetric orbital pairs, so it takes a second
  gather and scatter and no second multiply. On ten electrons in ten orbitals
  beside four lone pairs with one hole (486,864 determinants), one thread:
  0.23 s plain and 0.32 with it for a general vector, 0.13 and 0.18 for an even
  one. `ormas_sigma_tiled`, where such a tensor used to go, takes 8.2.
* **Reordering the products so that no intermediate leaves the space was not
  worth writing.** It was the plan before the pairs of a piece were counted. The
  outer shell is 151 of those 169 million determinants and 46 of the 305 Gflop,
  about a third of the time with its gather and scatter, and the reordering
  would pay for it with ordered pairs beside the symmetric ones and a fallback
  for windows closed on both sides.
* **The length of a run does not matter** between 128 and 1024 strings (14 to 17
  s on one thread, which is the noise), so it is held at 256 for the size of the
  threads' buffers. Which spin holds the run does: the even half is taken with
  the string that carries the holes as the single one, which follows from
  putting the lone pairs in the first subspace, as `lone_pair_holes` does. With
  the bonds first a run spans the holes and has more pairs; it is right, and
  slower, and has not been timed.
* **A small space pays for the threads' meetings, not for arithmetic.** There
  are two barriers in every run, and on a machine with other work the unit test
  that applies the product to each determinant of a small space sat in them for
  minutes. `ormas_team_size` starts a thread per 500 determinants.
* **An ORMAS solve is kept even to the bit, by averaging the diagonal.** The
  diagonal was even to rounding only. Close to convergence a correction is the
  small difference of long vectors, that rounding is then a large part of it,
  and the product finds no parity and works on the whole vector. With the
  diagonal averaged, everything the solver does is the same operation on both
  elements, and all 24 products of C2H4 with one lone-pair hole took the half.
  **The parity has to be exact**, since nothing imposes one: a solve that starts
  from an open-shell determinant converges on a state even to 1e-13 or so, takes
  the general route throughout, and hands that vector to the next solve.
  `ormas_product` used to call it even and drop the odd part, so the image was
  another vector's and the residual stopped at the energy times what was
  dropped: 87 of 120 reseeded solves on a small space, and stretched N2 in an
  ORMAS-SCF, never reached 1e-11. It is the mistake recorded below for the
  complete space, made a third time.
* **An ORMAS-SCF is counted in products of its CI Hamiltonian, and a CI response
  solved inside every orbital product is what makes them many.** Products of one
  optimisation from the Hartree-Fock orbitals, first with the response solved
  per product and the lowest curvature worked out every step, then with the
  orbitals and the CI vector stepped together (`mqc_ormas_coupled`,
  `methods.md`), all on one thread:

  | One hole in the lone pairs or first orbital | rotations | before | now |
  |---|---|---|---|
  | N2 STO-3G, 1.6 A | 23 | 3734 | 381 |
  | B2 STO-3G, 1.6 A, triplet | 23 | 5032 | 676 |
  | H2CO STO-3G | 36 | 5049 | 771 |
  | Water 6-31G | 56 | 14997 | 885 |
  | Water 6-31G, two holes | 56 | 11164 | 658 |
  | N2 6-31G, 2.0 A | 103 | 20044 | 670 |
  | O2 6-31G, triplet | 109 | 1208 | 172 |
  | H2CO 6-31G | 156 | 15794 | 495 |
  | H2O2 6-31G | 164 | 16504 | 644 |

  The first column is for its size: on two threads the same run of H2O2 took
  25523, a different way to the same minimum. The second is the same on one, two
  and three (`settle_vectors`, `methods.md`), except in 6-31G where the lone pairs
  are localized first: over fifteen runs H2CO took 463 to 606, F2 508 to 599 and
  H2O2 589 or 644.

  The transition densities went from 278 to 3325 builds to 43 to 262. The first
  CI from nothing, 40 products and up to 300 with the penalty, and the check of
  the curvature at the end, 70 to 180, are now half of a short run. The gain
  grows with the rotations, since a step no longer costs by how many there are.
  C2F4 in STO-3G with one hole and its core frozen (18.4 million determinants,
  144 rotations) took 557 products and 258 densities in 8 iterations, 271 and
  174 of them in the last check. The first step alone used to take 2 h 20 min.
  Of that check's time, some 60 per cent is products, 20 the densities and 8 the
  one-electron overlaps.
* **What limits an ORMAS solve now is the Davidson's memory**, and
  `mqc_ormas_memory` counts it before the first vector is allocated: the subspace
  and its images, and five vectors beside them. That is 37 of them with the usual
  subspace of 16. A coupled optimisation holds four more during a solve, and
  twice its room (12 to 64, by the free memory) and twenty during a step. Eleven
  are what a step has in the ordinary way; the other nine are there while
  `find_partner` looks for a degenerate state (four partners, the suspect, its
  iteration's two and the conjugate gradients' four, less two that are free by
  then), and are given back with the step (`forget_partners`). Checked by counting
  the live blocks of one vector's length under H2CO with one hole held to the
  least memory: 35 in the largest solve, for 35 planned, and 34 in the largest
  step, which met no partner. A run that holds its lone pairs to their atoms
  keeps one more through both, the state it goes back to once their hybrids are
  tried (`resting_point_t`, handed to the plan as `beside`): counted live under
  H2CO in 6-31G, 42 in the largest solve for 42 planned, and 34 in the largest step
  for 45. The
  threads' buffers and the tables come on top (`ormas_workspace_bytes`), of which
  `spill` is the most: 256 strings by the strings of the other spin, for each
  thread. In CF4, C2H3F and C2F4, STO-3G, one to four holes and 0.8 to 18.4
  million determinants, the count is 0.02 to 0.03 GB under the resident set,
  which is the program (C2F4 with one hole in a subspace of six: 3.03 and 3.06). A
  coupled step's count is what its room allows: CF4 with two holes used 0.54 GB
  of 0.95.
  For C2F4 with 12 lone pairs, one vector, a solve, a solve with the smallest
  subspace, and what 104 threads and the tables add, in GB: two holes 1.35, 50,
  23, 10; three 7.0, 260, 120, 21; four 23.4, 866, 398, 28.
* **A subspace of six costs almost nothing over sixteen**, so a run short of
  memory is given fewer vectors rather than refused. CF4 with two holes (809,284
  determinants, to 1e-11): 31 iterations with 6, 30 with 7 and 8, 29 with 10, 12
  and 16. C2F4 with one hole: 37 with 6 and 31 with 16, to the same energy. The
  half kept at a collapse is why; collapsed to one vector it would not be so.
* **The analysis of a restricted wave function holds four vectors at the most**,
  so what the solve had room for it has. That is `restrict_localization` with a
  rotation that stays in the subspaces. Everything else goes by way of the
  complete space, 18 billion determinants for C2F4, and is refused past
  `MAX_RECTANGLE`.
* **Determinant counts are 64-bit and strings are 32-bit.** A space may pass two
  to the 31, and its closure did long before: three holes in C2F4 are 880 million
  determinants with 2.9 billion in the closure, which nothing stores and which a
  32-bit limit on both refused. A length taken with `size(x)` is a default
  integer and wraps without a word; `size(x, kind=int64)`, or `mold=`, does not.
  No BLAS call is handed a length of determinants: the `tall_*` routines call it
  a few thousand rows at a time. Their sums, and the parity test on the addresses
  of the four-hole space, were run on 2,927,242,164 elements that were never
  written to (`MAP_NORESERVE`, so no memory is taken). A product there has not been.
* **One plan a run, made before its first vector** (`keep_ormas_plan`). A second
  one is made of what the run itself has left free by then, and at four holes that
  refuses a CI after hours. So `run_czt_ormas_ci` and `coupled_room` go by the plan
  in force for a space of that many determinants, without being told of it; a
  caller that wants another makes one and passes `max_subspace`. It is in force
  from the start of `run_czt_casscf` to its end. What new code there has to do:
  - *A new array of a vector's length is counted*: in `BESIDE_SUBSPACE` or
    `HELD_BY_OPTIMISER` if it is there during a CI solve, in `BESIDE_ROOM` if
    during a coupled step, with the number in `test_mqc_ormas_memory` changed by
    hand to match. One that is gone before either begins costs nothing.
  - *Its length is `space%n_determinants` or `size(x, kind=int64)`* and its loop
    counter 64-bit; `mold=` and `source=` are safe. `allocate (y(size(x)))` is the
    form that wraps, and compiles without a word.
  - *It is first written by `tall_store` or `tall_fill`*, next note but one.
  - *Whether a coupled step is planned at all* is `steps` in `run_czt_casscf`, which
    asks for a rotation in `rows` that the energy decides
    (`atomic_partition_t%n_parameters`, by the test `linearise` finds its parameters
    with). Lone pairs held to their atoms leave only those out of the active space,
    and in a minimal basis with its core held none. Such a run is a series of CI
    solves, 18 vectors at the least in place of 45, and makes no response: that
    kept three vectors through every solve to judge a curvature of nothing. In a
    larger basis there are virtual orbitals and the steps are back: four holes in
    C2F4 need 450 GB in STO-3G and 1082 in any other basis, on 104 threads, or
    473 with steps at a fixed CI vector.
  - *The room of a coupled step is half of the memory, the deck's figure or the
    machine's.* A deck's was taken whole, so three holes in C2F4 planned 478 GB of 480
    where the same run without the key planned 337, and the integrals and the
    orbital Hessian came on top. More room buys next to nothing: 12 vectors in
    place of 64 cost H2O2, CF2 and CH2O (6-31G, two holes) 3, 8 and 9 CI products
    of 390 to 550, and the energies are the same to the last digit.
  - *Steps at a fixed CI vector are two of the solver's subspace and seven*: 19 at
    the least, 27.8 GB of buffers and 444 of vectors for four holes in C2F4. They
    are taken where 45 do not fit. The seven are the solve's five, the vector of
    the last accepted orbitals (`HELD_BY_STEPS`) and the state gone back to.
    Counted live, 19 of 19 in CF2 and HOF with one hole, 18 in CH2O with two, which
    took no step while its lone pairs were tried. The difference curvature uses the
    same vectors.
  - *The threads that build the orbital Hessian have buffers as large as a CI
    vector*: `n^2` and `n a^3` for 48 columns, 1.36 GB each for C2F4 in
    6-311++G(3df,3pd), 142 on 104 threads. The vectors of the step are gone by then,
    so it is no part of the peak, but `memory_gb: 100` passed the plan of two holes
    (71) and would have been killed there. `hessian_buffer_bytes` counts them and
    fewer threads build it. The answer is the same on any number.
  - *A CI solve within a run* needs nothing said about memory. One after it, when
    the plan is dropped, plans anew with `beside=` the vectors its caller holds
    (`solve_in_partition`).
* **What is left on one thread over all determinants happens once a solve or a
  step and not once a product**: the pseudo-random part of a first starting vector,
  the copies of a vector at the ends of a solve, the scaling and turning round of
  the change that goes with a step, and a few norms and copies in the analysis. The
  diagonal was one of them, eighteen additions for each determinant, as long as a
  product on many threads.
* **What will not scale to a hundred threads, by reading**, none of it timed there.
  In a product, adding up the threads' buffers reads and clears up to 16 bytes for
  each determinant and thread, so it takes as long on any number of them: 1.5 TB a
  product for three holes on 104, 4.9 for four. `ROW_GROUPS` is 256 pieces, which
  on 104 threads go in three rounds where 2.5 would do. `OVERLAP_GROUPS` is 64, so
  the one-electron overlaps of a coupled step use no more threads than that. A
  thread's alpha strings are spread over the whole vector and their excitations
  over more, so on two sockets half of what a product gathers is across.
* **Who writes a long vector first decides which socket holds it.** Allocation does
  not: the kernel places a page where it is first written. The diagonal, the
  vector handed from one CI to the next, and the basis of a coupled step were
  written by one thread, and lay on one socket for every thread to read.
  `tall_store` and `tall_fill` write them with the static schedule the solver reads
  them with. What the analysis is handed is still copied by one thread, and is
  read a few times.
* **What more holes cost**, counted as the pairs each piece has, against one hole
  (0.32 Tflop for an even vector counted so, 0.305 measured): two holes 13 times
  the multiply and 9 the gather and scatter, three 92 and 48, four 384 and 159.
  Two holes measured 14.5 times one.
* **Once the product was fast, the Davidson around it was a third of the
  time**: its subspace arithmetic was serial `dot_product`s and whole-vector
  BLAS calls on a sequential BLAS. It is threaded by hand over rows now, with
  sums cut into pieces that do not depend on the thread count and added in
  order, so the solver's own arithmetic is the same to the bit on one thread
  and on fifty (`thread_count_changes_nothing` holds it to that). **The
  product is not**: a beta excitation is scattered through one buffer per
  thread, what a buffer holds depends on how many threads there are, and a
  product differs in its last digit between thread counts. It is the same
  from run to run at one count.
* **A solve started from a converged vector used to run to its iteration limit
  and stop unconverged**, and the cause was the length of the starting
  vector. A CI vector is one coefficient near one and millions near nothing;
  a plain sum of squares loses the small ones against the large one, the
  length came out wrong in the eleventh digit, the subspace was not
  orthonormal by that much, and the residual kept a component along the
  vector itself -- 4e-10 for ethane, against a tolerance of 1e-11 -- that no
  correction removes, because a correction is orthogonalised against the
  vector. Every CI of a CASSCF after its first did this: 200 iterations each.
  The sums are compensated now (`tall_dot`). It had been read as the noise
  floor of the sigma product, which for ethane is two orders lower. Checked
  with gfortran only: a compiler that reassociates floating point may take
  the compensation out.
* **The half-vector product needs the vector's parity to be exact, and the
  Davidson was twice made to guess it, wrongly both times.** A solve from an
  open-shell determinant has no parity under exchanging the spins' strings
  and settles on a triplet or an even state by rounding. First the solver
  took a starting vector within 1e-12 of a parity for that parity without
  projecting it: what it carried of the other parity was never corrected, and
  13 of 48 reseeded solves on small spaces stopped unconverged. Then it
  projected and locked: a CASSCF whose first CI had landed on a triplet was
  held there, and B2 (CAS(6,8), 6-31G) ended on the triplet at -49.196410
  where main ends on the quintet at -49.198804. Two reviews found the two.
  Nothing is detected now. `run_czt_casci` starts even whenever the two
  spins have as many electrons, which is what a multiplicity of one asks
  for, through the `symmetrize_singlet` the state-averaged solves already
  used. What it leaves in, a quintet below the singlet, is found afterwards
  from `<S^2>` and solved out with a penalty (`.claude/context/methods.md`).
* **Collapsing the Davidson subspace to one vector throws away what it
  learnt**, and the residual sits on a plateau for ten iterations after every
  collapse. Half the subspace is kept now, as the lowest Ritz vectors: 501
  iterations to 337 over the nine solves of an N2 full valence CASSCF. The
  Olsen correction and a subspace of 24 in place of 16 changed that by under
  three per cent and were not kept.
* **What is left of a CASSCF's CI time is its tolerance.** `solve_ci` asks
  for a residual of 1e-11 at every macro iteration, a few times the noise
  floor of the product, and about half the iterations of each solve go on the
  last five orders. PySCF stops at an energy change of 1e-10, a residual near
  1e-5. Tying the tolerance to the orbital gradient is the next factor of
  two and has not been done: gradients and NEVPT2 are first order in the
  vector and their references are pinned tighter than a loose CI would hold.
* **The closed-shell CCSD ladder works on pairs, and needs its argument
  symmetric.** `rcc_ladder` reads `x(i,j,c,d)` for i >= j alone and takes the
  rest from `x(j,i,d,c)`; an argument without that symmetry gives a wrong
  number and no message. The even and odd parts in the virtuals, and the
  symmetry of `(ac|bd) +/- (bc|ad)` in its two pairs, take a factor of four off
  both the assembly and the contraction. Measured on four threads: 1.15 s to
  0.33 for 15 occupied, 93 virtual, 372 auxiliary.
* **An operation in the ladder that assembles `(ac|bd)` costs twice one in the
  ladder that does not** (`ASSEMBLED_COST`). Choosing on bare counts made 5
  occupied by 100 virtual slower than before the ladder was split, 0.48 s to
  0.82. The assembly's rate is that of its small products: copying the rows of
  `b_vv` together, transposing it, or taking eight `d` to a product were each
  tried and none was faster.
* **Structure is a poor guide to where time goes.** Two separate optimisation
  attempts here were aimed at the wrong file on the strength of reading the
  code; one VTune hotspots collection settled it in minutes. `perf_event_paranoid`
  is 4 on the development box, so PMU counters are unavailable -- use
  `-collect hotspots -knob sampling-mode=sw`.
* **Repeat before believing a timing.** DFT energies repeat to under one per
  cent; gradients used to vary by sixteen, and a single-shot comparison across
  that produced a phantom twenty per cent regression during this work.
* **On Perlmutter, do not let Cray libsci be the BLAS.** The `ftn` wrapper
  links it whatever `BLAS_LIBRARIES` says; its `dgetrf` gets slower with every
  thread (3.8 s on one, 70 s on 64) and is not re-entrant, which segfaulted
  MakeFP at 128 threads. Use the `perlmutter-cpu` preset (sequential MKL, put
  ahead of libsci and checked after every link); see `CMAKE_STYLE.md`. The BLAS being
  sequential means a big GEMM on the unfragmented path has to be split over
  threads by hand -- `gemm_over_columns` and `gemm_over_inner` in
  `mqc_czt_gemm_threads`, and `getrf_threaded` for an LU -- or it runs on one
  core while 127 wait. `perf record -F 49` and binning the samples per second
  by symbol finds every such phase in minutes; `perf_event_paranoid` is 2 on
  Perlmutter compute nodes.
* **Memory decisions read the machine, or the deck.** `memory_budget` in
  `mqc_memory` returns `system.memory_gb` when the deck set it, else a share of
  MemAvailable from /proc/meminfo, else the caller's blind constant. The
  response solver plans on `RESPONSE_BUDGET_SHARE` of the machine's figure.
  The machine's figure is divided among the ranks sharing the node
  (`set_memory_sharers`, called once in `main` and in a session), because
  every fragment worker plans against the same free memory; the deck's figure
  is per rank and taken whole.
  Fixed laptop-sized limits sent a 545-function MakeFP on a 500 GB node down a
  fourteen-hour column build when the transform it refused needed a hundred
  gigabytes and forty seconds.
* **`tools/run.sh` runs `build/mqc` unless told otherwise.** `-b <exe>` or
  `MQC_BINARY` picks another. A LibSci-linked `build/mqc` segfaults in the
  fitted Coulomb build at 956 functions, because that build calls the BLAS from
  every thread; the same deck runs on the `perlmutter-cpu` build.
