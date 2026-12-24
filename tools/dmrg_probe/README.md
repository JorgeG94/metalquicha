# dmrg_probe

A feasibility probe, kept as it was run: whether a DMRG wave function can stand
in for the full valence CI in the quasi-atomic bonding analysis, for molecules
whose full valence space is past a determinant CI. It is not a tool yet.

It drives `tools/cpu_validation/ieda_formation_reference.py` with only its CI
block replaced: the ground state is solved by DMRG directly in the quasi-atomic
orbitals, with each atom's orbitals contiguous on the chain, and the no-sharing
wave function is taken by deleting, at each bond between atoms, the sectors
whose electron count is not the neutral one. That projection is exact for the
stored state, costs under a second, and does not grow the bond dimension.

What it found, in STO-3G on Hartree-Fock orbitals:

- Ethane, CAS(14,14), against the exact CI: at bond dimension 500 every row's
  E is within 0.02 millihartree and every T and V within 0.06; at 1000,
  within 0.001.
- C2F4, CAS(36,24), 1.8e10 determinants: ran to bond dimension 500 on two
  threads in 4.3 GB. Between 250 and 500 the rows still move by up to 0.7
  millihartree in E and 2.9 in T or V, so 1000 to 1500 is the estimate for
  rows good to 0.1, which was not run (13 to 17 GB).

The kinetic and potential parts converge more slowly with bond dimension than
the energy does, so the energy alone does not say a table is converged.

## Running

It needs PySCF, numpy and `block2` (`pip install block2`; 0.5.4 was used).
**block2 is GPL-3.0 and this repository is MIT**: it is imported here as an
optional package the user installs, and is not bundled or linked.

- `exact.py`: the exact CI of ethane, one root.
- `run.py CASE M1,M2,...`: DMRG at each bond dimension beside the exact rows.
- `scale.py`: C2F4.
- `dmrgwf.py`: the DMRG, the site ordering and the projection.
- `hook.py`: swaps the reference's CI block.
