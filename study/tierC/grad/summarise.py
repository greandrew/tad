#!/usr/bin/env python3
"""Summarises tierC_grad check outputs (one file per D6 point) into the GRADIENT.md numbers."""
import re, sys, glob
files = sorted(glob.glob(sys.argv[1] + '/p*.txt'), key=lambda f: int(re.search(r'p(\d+)', f).group(1)))
fd = {}; worst = {'adjlam': 0, 'dual3': 0, 'implicit': 0, 'J': 0, 'dir': 0}; counts = [0] * 6; fin = True; ok = True
rounds = []; dirs = 0
for f in files:
    t = open(f).read()
    ok &= ' ok 1 ' in t
    rounds.append(int(re.search(r'rounds (\d+)', t).group(1)))
    fin &= t.count('finite 1') == 2
    worst['adjlam'] = max(worst['adjlam'], float(re.search(r'adj\(-lam\).*rel (\S+)', t).group(1)))
    worst['dual3'] = max(worst['dual3'], float(re.search(r'grad dual3.*rel (\S+)', t).group(1)))
    worst['implicit'] = max(worst['implicit'], float(re.search(r'grad implicit.*rel (\S+)', t).group(1)))
    worst['J'] = max(worst['J'], float(re.search(r'J adj rows vs dual columns: max rel (\S+)', t).group(1)))
    for h, r in re.findall(r'fd h=(\S+)\s+\S+ \S+\s+rel (\S+)', t):
        fd.setdefault(h, []).append(float(r))
    for r in re.findall(r'vs \|grad\|·\|du\| (\S+)\)', t):
        worst['dir'] = max(worst['dir'], float(r)); dirs += 1
    c = re.search(r'counts .*?: evolve badfunc (\d+), layer non-finite retry (\d+), fixed-step badfunc (\d+), stage density non-finite (\d+), extrap inside-out (\d+), extrap outside-in (\d+)', t)
    for i in range(6): counts[i] += int(c.group(i + 1))
print(f'points {len(files)}, all solves ok {ok}, rounds {rounds}, all adjoints/gradients finite {fin}')
print('AD (adj3) vs: -lambda-seeded adjoint %.2g, dual3 %.2g, dual implicit %.2g; J rows vs columns %.2g' % (worst['adjlam'], worst['dual3'], worst['implicit'], worst['J']))
print('central differences of the full solve, |g_fd - g_ad| / |g_ad|: max (median) over the 18 points')
for h, v in fd.items():
    v2 = sorted(v); print(f'  h = {h}: {max(v):.2g} ({v2[len(v2)//2]:.2g})')
print(f'directional ({dirs} directions, h 1e-4): max |D_fd - D_ad| / (|g|·|du|) = {worst["dir"]:.2g}')
print('counts (evolve badfunc, layer non-finite retry, fixed-step badfunc, stage density non-finite, extrap in, extrap out):', counts)
