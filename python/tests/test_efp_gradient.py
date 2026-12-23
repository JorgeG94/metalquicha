"""Tests for how a run's rigid-fragment gradient is read back, without a build.

    python3 python/tests/test_efp_gradient.py

`_fragment_gradients` is the real one, lifted out of `mqc/__init__.py`; the call
into Fortran is replaced by one that fills the three buffers the way
`mqc_run_fragment_gradient` does. That the library fills them so is
`test_mqc_czt_efp_run`'s to hold.
"""

import ast
import ctypes
import os
import sys
import types

HERE = os.path.dirname(os.path.abspath(__file__))
INIT = os.path.join(HERE, "..", "mqc", "__init__.py")


def reader(n_fragments):
    """The real `_fragment_gradients` over a library that holds `n_fragments`."""

    def run_fragment_gradient(capacity, translational, rotational, reference):
        if n_fragments <= capacity:
            for offset, buffer in ((100, translational), (200, rotational), (300, reference)):
                for k in range(3 * n_fragments):
                    buffer[k] = offset + k
        return n_fragments

    ffi = types.SimpleNamespace(
        doubles=lambda values: (ctypes.c_double * max(len(values), 1))(*values),
        run_fragment_gradient=run_fragment_gradient,
    )
    with open(INIT) as handle:
        tree = ast.parse(handle.read())
    keep = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_fragment_gradients"]
    assert len(keep) == 1
    namespace = {"_ffi": ffi}
    exec(compile(ast.Module(body=keep, type_ignores=[]), INIT, "exec"), namespace)
    return namespace["_fragment_gradients"]


def test_none_without_a_gradient():
    assert reader(0)() is None


def test_each_vector_under_its_name():
    assert reader(2)() == [
        {
            "translational_gradient": [100.0, 101.0, 102.0],
            "rotational_gradient": [200.0, 201.0, 202.0],
            "reference_point": [300.0, 301.0, 302.0],
        },
        {
            "translational_gradient": [103.0, 104.0, 105.0],
            "rotational_gradient": [203.0, 204.0, 205.0],
            "reference_point": [303.0, 304.0, 305.0],
        },
    ]


def main():
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    for name, function in tests:
        function()
        print(f"ok {name}")
    print(f"{len(tests)} tests passed")


if __name__ == "__main__":
    sys.exit(main())
