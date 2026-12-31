# libfint -- the all-Fortran port of libcint, and the CPU integrals.
#
# Pinned, because the integrals are every job: tracking `main` would redden the
# whole matrix on an upstream commit that touched nothing here, with a signal
# indistinguishable from a real break.
#
# A commit on libfint's main until the release after v0.11.1, which is the first
# to have `libcint_2e_grad4_*` and range separation on the rotated-axis and
# Head-Gordon-Pople paths. v0.11.0 is the first release whose `libcint_fortran`
# carries everything `backends/cenzontle/` calls directly: the gauge-including
# and nuclear-moment integrals a shielding needs (`libcint_1e_igovlp` through
# `libcint_2e_ig1`), the X2C integrals (`libcint_1e_pnucp_*` and their
# derivatives), the third derivatives of 1/r an EFP gradient needs
# (`libcint_1e_ipipiprinv_*` and `libcint_1e_ipiprinvip_*`), the multipoles, the
# point-charge field, the grid integral, the one- and two-electron second
# derivatives, `int1e_irp`, and the fitting integrals' second derivatives
# (`libcint_3c2e_ipip1` and the rest), which the RI-MP2 Hessian used to reach
# through libfint's internal modules. Its module is called `libcint_fortran` and
# its procedures and constants keep libcint's `libcint_*` and `LIBCINT_*`
# spelling.
#
# Overridable through MQC_LIBFINT_REPOSITORY and MQC_LIBFINT_TAG, which is the
# point of doing it that way rather than editing the literal:
# `-DMQC_LIBFINT_TAG=<tag>` builds against another release, so a bisect over an
# unrelated failure has a way back. Anything older than the pin lacks procedures
# this backend calls and will not link: the ECP of a whole molecule
# (`libcint_ecp_mol_*`) is in no release up to v0.11.2.
include("${CMAKE_CURRENT_LIST_DIR}/MqcFetch.cmake")

mqc_fetch(
  NAME
  libfint
  GIT_REPOSITORY
  "${MQC_LIBFINT_REPOSITORY}"
  GIT_TAG
  "${MQC_LIBFINT_TAG}"
  PROVIDES
  fint)
