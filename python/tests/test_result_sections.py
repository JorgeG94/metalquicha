"""Tests for how a run's bonding sections are read back, without a build.

    python3 python/tests/test_result_sections.py

`Result` is the real one, lifted out of `mqc/__init__.py`, over an output file
written here in the shape the Fortran writer gives it. That the writer gives
it that shape is `test_mqc_json_writer`'s and the validation manifest's to
hold; what is held here is that each section the analysis writes has an
accessor that returns it, and None where the run did not produce it. The
energy of formation was written for a while with no accessor at all.
"""

import ast
import contextlib
import json
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
INIT = os.path.join(HERE, "..", "mqc", "__init__.py")

FORMATION = {
    "free_atom": "unrestricted Hartree-Fock at the multiplicity of the ground term",
    "energy": -1.15,
    "energy_no_sharing": -0.95,
    "s2": 0.0,
    "neutral_weight": 0.8,
    "energy_of_formation": {"energy": -0.15, "kinetic": 0.15, "potential": -0.3},
    "rows": [{"name": "interference", "energy": -0.2, "kinetic": -0.3, "potential": 0.1}],
    "atoms": [{"index": 0, "free_atom": -0.5, "quasi_atom": -0.45}],
}

CORRELATING = {
    "correlating_basis": "caambs-correlating",
    "electrons": 10.0,
    "quasi_atomic_electrons": 9.92,
    "correlating_electrons": 0.068,
    "remainder": 0.012,
    "atoms": [
        {"index": 0, "has_shells": True, "orbitals": 9, "electrons": 0.068, "weakest_overlap": 0.54},
        {"index": 1, "has_shells": False, "orbitals": 0, "electrons": 0.0, "weakest_overlap": 0.0},
    ],
}


def result_class():
    """The real `Result`, without the library it is usually handed results by."""
    with open(INIT) as handle:
        tree = ast.parse(handle.read())
    keep = [n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "Result"]
    assert len(keep) == 1
    namespace = {"json": json, "os": os}
    exec(compile(ast.Module(body=keep, type_ignores=[]), INIT, "exec"), namespace)
    return namespace["Result"]


@contextlib.contextmanager
def output_document(label, sections):
    """A directory holding `output_<label>.json` with these sections, as the cwd."""
    before = os.getcwd()
    with tempfile.TemporaryDirectory() as scratch:
        os.chdir(scratch)
        try:
            with open(f"output_{label}.json", "w") as handle:
                json.dump({label: dict({"total_energy": -76.0}, **sections)}, handle)
            yield
        finally:
            os.chdir(before)


def test_formation_resolution_is_returned():
    Result = result_class()
    with output_document("run", {"bonding_formation": FORMATION}):
        section = Result(-76.0, "run", True).bonding_formation
    assert section == FORMATION
    assert section["rows"][0]["name"] == "interference"


def test_correlating_orbitals_are_returned():
    Result = result_class()
    with output_document("run", {"bonding_correlating": CORRELATING}):
        section = Result(-76.0, "run", True).bonding_correlating
    assert section == CORRELATING
    # The three shares add up to the trace of the density analysed.
    total = section["quasi_atomic_electrons"] + section["correlating_electrons"] + section["remainder"]
    assert abs(total - section["electrons"]) < 1.0e-12
    assert [atom["orbitals"] for atom in section["atoms"]] == [9, 0]


def test_a_run_without_them_gives_none():
    Result = result_class()
    with output_document("run", {}):
        result = Result(-76.0, "run", True)
        assert result.bonding_formation is None
        assert result.bonding_correlating is None
        assert result.bonding is None
        assert result.quao_bond_index is None


def test_a_run_that_wrote_nothing_gives_none():
    Result = result_class()
    with output_document("run", {"bonding_formation": FORMATION, "bonding_correlating": CORRELATING}):
        result = Result(-76.0, "run", False)
        assert result.bonding_formation is None
        assert result.bonding_correlating is None


def test_each_section_is_its_own():
    # One accessor returning another's section would pass every test above
    # that asks for a single one.
    Result = result_class()
    sections = {
        "bonding_energy": {"energy_of_formation": -0.3},
        "bonding_formation": FORMATION,
        "bonding_correlating": CORRELATING,
        "quao_bond_index": {"matrix": [[0.0]]},
    }
    with output_document("run", sections):
        result = Result(-76.0, "run", True)
        assert result.bonding == sections["bonding_energy"]
        assert result.bonding_formation == FORMATION
        assert result.bonding_correlating == CORRELATING
        assert result.quao_bond_index == sections["quao_bond_index"]


def main():
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    for name, function in tests:
        function()
        print(f"ok {name}")
    print(f"{len(tests)} tests passed")


if __name__ == "__main__":
    sys.exit(main())
