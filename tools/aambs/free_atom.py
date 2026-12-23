"""The free atom a term-averaged set was generated from, as the program reads it.

Every element of a generated set carries a ``free_atom`` block:

    "free_atom": {"term": "3P", "energy": -37.688303456,
                  "kinetic": 37.688..., "potential": -75.376..., "virial_ratio": 2.0000,
                  "shell_occupations": {"1s": 2.0, "2s": 2.0, "2p": 2.0},
                  "state_averaged_energy": -37.688303456}

It is the lowest term of the element in the set's own orbitals -- the reference
an energy of formation is balanced against when the molecule is
multiconfigurational (Del Angel Cruz, Gordon, Ruedenberg, J. Am. Chem. Soc.
147, 42262 (2025), eq 5.7). ``mqc_aambs:aambs_free_atom`` reads ``term``,
``energy``, ``kinetic`` and ``potential``.

For an element whose shells were optimised for an average over several terms
(the transition metals) the energy of the lowest term in those orbitals is
above the energy that term has in orbitals of its own; ``state_averaged_energy``
is what the orbitals minimise.

The kinetic energy needs no integrals program: the one-particle density of a
term is diagonal in the shells, so <T> is the sum over shells of the electrons
in each times <shell|T|shell>, and between normalised Gaussian primitives of
angular momentum l

    <a|T|b> = (2l + 3) * a*b / (a + b) * <a|b>,   <a|b> = (2 sqrt(a*b) / (a + b))**(l + 3/2)

It is written for a non-relativistic set only. Under sf-X2C-1e the kinetic
energy is that of the decoupled Hamiltonian, which the shells alone do not
determine.
"""
import numpy as np

LCHAR = "spdfgh"


def parse_shell(label):
    return int(label[:-1]), LCHAR.index(label[-1])


def radial_overlap(exponents, l):
    a = np.asarray(exponents, float)[:, None]
    b = np.asarray(exponents, float)[None, :]
    return (2.0 * np.sqrt(a * b) / (a + b)) ** (l + 1.5)


def radial_kinetic(exponents, l):
    a = np.asarray(exponents, float)[:, None]
    b = np.asarray(exponents, float)[None, :]
    return (2 * l + 3) * a * b / (a + b) * radial_overlap(exponents, l)


def shell_kinetic(exponents, coefficients, l):
    """<shell|T|shell> for one m component, the shell normalised first."""
    c = np.asarray(coefficients, float)
    return float(c @ radial_kinetic(exponents, l) @ c) / float(c @ radial_overlap(exponents, l) @ c)


def free_atom_block(exponents, shells, first_step, relativistic):
    """The ``free_atom`` block of one element.

    exponents   {l: exponents}, as the shells' coefficients are over
    shells      {label: coefficients over normalised primitives}
    first_step  the first step of the element's provenance: the calculation
                that optimised the shells occupied in the ground state
    relativistic  the set's top-level value, "none" or "sfx2c1e"
    """
    occupations = {}
    for label in first_step["core"]:
        _, l = parse_shell(label)
        occupations[label] = 2.0 * (2 * l + 1)
    lowest = first_step.get("lowest_terms_in_ci_space") or []
    if first_step.get("active") and lowest:
        ground = min(lowest, key=lambda t: t["energy"])
        term, energy = ground["term"], float(ground["energy"])
        for label, n in zip(first_step["active"], ground["shell_occupations"]):
            occupations[label] = float(n)
    else:
        # closed shells only
        term, energy = "1S", float(first_step["e_sa"])
    block = {"term": term, "energy": energy,
             "state_averaged_energy": float(first_step["e_sa"]),
             "shell_occupations": occupations}
    if relativistic == "none":
        kinetic = 0.0
        for label, n in occupations.items():
            _, l = parse_shell(label)
            kinetic += n * shell_kinetic(exponents[l], shells[label], l)
        block["kinetic"] = kinetic
        block["potential"] = energy - kinetic
        block["virial_ratio"] = -(energy - kinetic) / kinetic
    return block
