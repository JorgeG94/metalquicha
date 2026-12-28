"""Compile variants of the bridge's submodule with nvfortran, to find what it refuses."""
import os
import re
import shlex
import subprocess
import concurrent.futures as cf

ROOT = os.getcwd()
D = "backends/cenzontle/"
BRIDGE = open(D + "mqc_czt_bridge.f90").read()
IMPL = open(D + "mqc_czt_bridge_implementation.f90").read()
XC = re.search(r"   pure module function xc_available.*?end function xc_available\n", IMPL, re.S)[0]
CON = "\ncontains\n"


def without(s):
    return s.replace(XC, "")


def first(s):
    return without(s).replace(CON, CON + "\n" + XC, 1)


def rename(s):
    return s.replace("xc_available", "libxc_available")


def last(s):
    i = s.rindex("end submodule")
    return without(s)[: without(s).rindex("end submodule")] + XC + "\n" + s[i:]


IFACE = re.search(r"      pure module function xc_available.*?end function xc_available\n", BRIDGE, re.S)[0]
PROC = "   module procedure xc_available\n      available = XC_IN_BUILD\n   end procedure xc_available\n"
V = {
    "base": (BRIDGE, IMPL),
    "defined_first": (BRIDGE, first(IMPL)),
    "defined_last": (BRIDGE, last(IMPL)),
    "renamed": (rename(BRIDGE), rename(IMPL)),
    "module_procedure": (BRIDGE, IMPL.replace(XC, PROC)),
    "not_pure": (BRIDGE.replace(IFACE, IFACE.replace("pure ", "")), IMPL.replace(XC, XC.replace("pure ", ""))),
    "interface_first": (BRIDGE.replace(IFACE, "").replace("   interface\n", "   interface\n" + IFACE, 1), IMPL),
    "removed": (BRIDGE.replace(IFACE, "").replace("   public :: xc_available\n", ""), without(IMPL)),
}

cmd = [c for c in subprocess.run(["ninja", "-C", "build", "-t", "commands", "mqc"], capture_output=True,
                                 text=True).stdout.split("\n")
       if "mqc_czt_bridge_implementation.f90-pp.f90 -o" in c][0]
cmd = [x for x in re.findall(r"\S*nvfortran .*?-c ", cmd) if "-pp.f90" not in x][-1]
flags = [x for x in shlex.split(cmd) if x not in ("-c", "-O3", "-fast", "-Minfo=mp")]
i = flags.index("-module")
del flags[i:i + 2]
print(" ".join(flags))


def run(item):
    name, (b, s) = item
    w = f"{ROOT}/probe_{name}"
    os.makedirs(w, exist_ok=True)
    open(w + "/b.f90", "w").write(b)
    open(w + "/s.f90", "w").write(s)
    out = []
    for f in "bs":
        r = subprocess.run(flags + ["-O0", "-module", w, "-I" + w, "-I" + ROOT + "/build/modules", "-c", w + f"/{f}.f90",
                                    "-o", w + f"/{f}.o"], cwd=ROOT + "/build", capture_output=True, text=True)
        out.append(f"{f} rc={r.returncode} " + " | ".join(
            x for x in (r.stdout + r.stderr).split("\n") if "-S-" in x or "-F-" in x or "severes" in x)[:900])
    return name, out


with cf.ThreadPoolExecutor(4) as ex:
    for n, o in ex.map(run, V.items()):
        print("PROBE", n, *o, sep="\n   ", flush=True)
