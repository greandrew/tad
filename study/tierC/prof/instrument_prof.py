#!/usr/bin/env python3
"""Profiling copy of the Tier C forward and adjoint headers (experimenter tool, Session C3; the numerics are
unchanged): copies src/forward/tierC/*.hpp and the twelve src/adjoint/<name>_adj.hpp to <out>/src/... and
inserts `TIERC_PROF(<id>);` as the first statement of every Tier C function body — the forward (`<name>`,
any scalar type) and the adjoint (`<name>_adj`). The macro (prof.hpp, force-included) counts calls and
accumulates exclusive time (rdtsc, own time minus the time of profiled callees) per id and scalar path.

  instrument_prof.py <repo> <out>
"""
import re
import sys
from pathlib import Path

NAMES = ["debye3", "rkf45_hnew", "mode8_loglik", "eos_press", "eos_dP", "eos_density", "eos_dTdm", "hydro_rhs",
         "rkf45_step", "evolve_step", "integrate_layer", "shot_residual"]

repo, out = Path(sys.argv[1]), Path(sys.argv[2])


def insert(text, fname, pid, adj):
    # the definition: "AAD_HD|AAD_HOST <ret> <fname>(" at the start of a line, then the first "{" after it
    m = re.search(r"^(AAD_HD|AAD_HOST)\s+[\w:<>]+\s+" + re.escape(fname) + r"\(", text, re.M)
    assert m, fname
    b = text.index("{", m.end())
    kind = "1" if adj else "tierc_prof_kind<S>()"
    return text[:b + 1] + f" TIERC_PROF({pid}, {kind});" + text[b + 1:]


(out / "src/forward/tierC").mkdir(parents=True, exist_ok=True)
(out / "src/adjoint").mkdir(parents=True, exist_ok=True)
for p in (repo / "src/forward/tierC").glob("*.hpp"):
    t = p.read_text()
    if p.stem in NAMES:
        t = insert(t, p.stem, NAMES.index(p.stem), False)
    (out / "src/forward/tierC" / p.name).write_text(t)
for i, n in enumerate(NAMES):
    t = (repo / f"src/adjoint/{n}_adj.hpp").read_text()
    (out / f"src/adjoint/{n}_adj.hpp").write_text(insert(t, f"{n}_adj", i, True))
(out / "names.txt").write_text("\n".join(NAMES) + "\n")
