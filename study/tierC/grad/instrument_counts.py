#!/usr/bin/env python3
"""Copies src/forward/tierC/*.hpp to <out>/src/forward/tierC/ with event counters (experimenter tool; the
numerics are unchanged). tierc_cnt[k] counts:
  0 evolve_step: an attempt or start derivative not finite (GSL_EBADFUNC return)
  1 integrate_layer: retry of a non-finite adaptive step with half the step
  2 integrate_layer: a non-finite fixed step in the phase-boundary halving
  3 rkf45_step: a stage whose density is not finite (the guess is not updated)
  4 shot_residual: inside-out extrapolation (P reached P0 before the fitting mass)
  5 shot_residual: outside-in extrapolation (r reached 0 before the fitting mass)

  instrument_counts.py <repo> <out>
"""
import re, sys
from pathlib import Path

repo, out = Path(sys.argv[1]), Path(sys.argv[2])
src = repo / "src/forward/tierC"
dst = out / "src/forward/tierC"
dst.mkdir(parents=True, exist_ok=True)


def edit(name, fn):
    s = (src / name).read_text()
    t = fn(s)
    (dst / name).write_text(t)
    return t


for p in src.glob("*.hpp"):
    (dst / p.name).write_text(p.read_text())


def params(s):
    a = '#include <aad/aad.hpp>\n'
    assert a in s
    return s.replace(a, a + 'inline long tierc_cnt[8] = {};   // event counters (instrumented copy)\n', 1)


def evolve(s):
    n = s.count('status = badfunc;')
    assert n == 2
    return s.replace('status = badfunc;', 'status = badfunc; ++tierc_cnt[0];')


def layer(s):
    a = 'if (status == badfunc && h / S(ME) > S(1E-13)) {'
    assert s.count(a) == 1
    s = s.replace(a, a + ' ++tierc_cnt[1];')
    assert s.count('status = badfunc;') == 2
    return s.replace('status = badfunc;', 'status = badfunc; ++tierc_cnt[2];')


def step(s):
    s2, n = re.subn(r'if \(magrathea_finite\((rho\d)\)\) g = \1;', r'if (magrathea_finite(\1)) g = \1; else ++tierc_cnt[3];', s)
    assert n == 6, n
    return s2


def shot(s):
    a = '// pressure reached P0 before the fitting mass: extrapolate to it\n'
    b = '// radius reached 0 before the fitting mass: extrapolate to it\n'
    assert s.count(a) == 1 and s.count(b) == 1
    return s.replace(a, a + '        ++tierc_cnt[4];\n').replace(b, b + '        ++tierc_cnt[5];\n')


edit('magrathea_params.hpp', params)
edit('evolve_step.hpp', evolve)
edit('integrate_layer.hpp', layer)
edit('rkf45_step.hpp', step)
edit('shot_residual.hpp', shot)
print('instrumented copy in', dst)
