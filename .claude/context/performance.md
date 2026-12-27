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
  `davidson_lowest_singlet` breaks `g(pq,rs) = g(qp,rs)` and keeps
  `g(pq,rs) = g(qp,sr)`: it is a diagonal on the antisymmetric pairs, costs a
  scaling and not a second multiply, and a tensor without even that symmetry
  goes down the old route (`sigma_general`), slowly and correctly.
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
  used; C2, B2 and CH2 then give PySCF's lowest even-spin state at one, two
  and four threads. A quintet below the singlet is still returned for a
  multiplicity of one, as on main: `davidson_lowest_singlet` is the solve
  that would not, and a CASSCF does not use it yet.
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
