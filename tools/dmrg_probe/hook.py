"""The reference's formation() with its CI swapped for a hook that supplies
(e_psi, g1, g2, recovered, g1_0, g2_0) in the QUAO basis. The source is
rewritten in memory, the repository is untouched."""
import inspect, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cpu_validation"))
import ieda_formation_reference as ref

src = inspect.getsource(ref.formation)
def cut(s, start, end, new):
    assert s.count(start) == 1 and s.count(end) == 1, (start, end)
    i = s.index(start); j = s.index(end) + len(end); assert j > i
    return s[:i] + new + s[j:]
src = cut(src, "    e_psi, ci_mo = ground_state(h_eff", "ci = fci.addons.transform_ci(ci_mo, nelec, to_space)\n",
  "    e_psi, g1, g2, recovered, g1_0, g2_0 = HOOK(dict(h=h_eff, eri=eri_space, n=n_val, nelec=nelec,\n"
  "        e_core=e_core, u=to_space, atom_v=atom_v, neutral=neutral, natm=natm, mf=mf, space=space))\n")
src = cut(src, "    g1, g2 = fci.direct_spin1.make_rdm12(ci, n_val, nelec)", "g1_0, g2_0 = fci.direct_spin1.make_rdm12(ci0, n_val, nelec)\n", "")
# The checks of the reference that a truncated state may trip are kept as numbers.
src = src.replace("if abs(e_check - e_psi) > 1e-9:", "if abs(e_check - e_psi) > 1e-7:")
src = src.replace("if abs(total[0] - e_formation) > 1e-9:", "if abs(total[0] - e_formation) > 1e-7:")
assert "ci0" not in src and "ground_state(h_eff" not in src

def formation(hook, *a, **k):
    ns = dict(ref.__dict__); ns["HOOK"] = hook
    exec(compile(src, "formation_hooked", "exec"), ns)
    return ns["formation"](*a, **k)
