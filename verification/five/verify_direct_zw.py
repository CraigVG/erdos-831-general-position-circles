"""Completely independent characteristic-0 Groebner basis proof of Erdos #831 (n=5)
directly in complex-conjugate point coordinates (z2, z3, z4, w2, w3, w4) with z0=w0=0, z1=w1=1
using Singular over Q -- NO slope variables t_{ij}, NO Laurent elimination, NO custom solver,
NO modular primes, NO floating point!

Covers ALL 36 exhaustive <=3-colour orbits + positive control (4-radius witness):
- Proves 35/36 orbits reduce to the unit ideal <1> over Q after exact saturation by
  distinctness (z_i != z_j, w_i != w_j), non-collinearity (Delta_{ijk} != 0), and
  non-concyclicity (circle_det_{ijkl} != 0).
- Confirms 36th orbit (0011221220) is NON-UNIT over Q (positive dimension over C,
  requiring the separate real positivity proof).
- Confirms positive control WITNESS_4RAD is NON-UNIT over Q and that the exact Q(i)
  normalized coordinates of (0,0),(0,7),(2,6),(4,3),(6,9) annihilate EVERY generator
  of the saturated ideal while keeping EVERY guard nonzero.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations, permutations, product
import json
import os
import subprocess
import tempfile
import time
import sympy as sp

VERTS = tuple(range(5))
TRIPLES = tuple(combinations(VERTS, 3))
EDGES = tuple(combinations(VERTS, 2))
QUADS = tuple(combinations(VERTS, 4))

z2, z3, z4, w2, w3, w4 = sp.symbols('z2 z3 z4 w2 w3 w4')
Z = [sp.Integer(0), sp.Integer(1), z2, z3, z4]
W = [sp.Integer(0), sp.Integer(1), w2, w3, w4]
SYMS = {'z2': z2, 'z3': z3, 'z4': z4, 'w2': w2, 'w3': w3, 'w4': w4}


def canonical_partition(coloring):
    mp = {}
    return tuple(mp.setdefault(c, len(mp)) for c in coloring)


def enumerate_36_orbits():
    chord_triples = [[i for i, t in enumerate(TRIPLES) if set(e).issubset(t)] for e in EDGES]
    perms = [tuple(TRIPLES.index(tuple(sorted(p[v] for v in t))) for t in TRIPLES)
             for p in permutations(VERTS)]
    valid = set()
    for col in product(range(3), repeat=10):
        if all(len({col[i] for i in ct}) > 1 for ct in chord_triples):
            valid.add(canonical_partition(col))
    orbits = set()
    for part in valid:
        rep = min(canonical_partition(tuple(part[idx] for idx in pm)) for pm in perms)
        orbits.add(rep)
    return sorted(orbits)


def dz(i, j):
    return Z[i] - Z[j]


def dw(i, j):
    return W[i] - W[j]


def delta(i, j, k):
    return sp.expand(dz(j, i) * dw(k, i) - dw(j, i) * dz(k, i))


def circle_det_zw(i, j, k, l):
    M = sp.Matrix([[Z[u] * W[u], Z[u], W[u], 1] for u in (i, j, k, l)])
    return sp.expand(M.det())


def build_zw_polys(lab):
    parent = list(range(10))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    eqs = []
    same = [(i, j) for i, j in combinations(range(10), 2) if lab[i] == lab[j]]
    for i, j in same:
        ti, tj = set(TRIPLES[i]), set(TRIPLES[j])
        chord = sorted(ti & tj)
        if len(chord) == 2:
            p, q = chord
            r, = ti - tj
            s, = tj - ti
            # Reflected-angle polynomial in (z, w) directly:
            poly = sp.expand(dw(r, p)*dw(s, p)*dz(r, q)*dz(s, q) -
                             dw(r, q)*dw(s, q)*dz(r, p)*dz(s, p))
            eqs.append(str(poly).replace('**', '^'))
            parent[find(i)] = find(j)

    def r2_num_den(tri):
        a, b, c = tri
        num = sp.expand(dz(a,b)*dw(a,b)*dz(b,c)*dw(b,c)*dz(c,a)*dw(c,a))
        den = sp.expand(delta(a, b, c)**2)
        return num, den

    for i, j in same:
        if find(i) != find(j):
            parent[find(i)] = find(j)
            n1, d1 = r2_num_den(TRIPLES[i])
            n2, d2 = r2_num_den(TRIPLES[j])
            eqs.append(str(sp.expand(n1 * d2 - n2 * d1)).replace('**', '^'))

    guards = []
    for a, b in combinations(range(5), 2):
        if (a, b) != (0, 1):
            guards.append(str(sp.expand(dz(a, b))).replace('**', '^'))
            guards.append(str(sp.expand(dw(a, b))).replace('**', '^'))
    for a, b, c in TRIPLES:
        guards.append(str(delta(a, b, c)).replace('**', '^'))
    for q in QUADS:
        guards.append(str(circle_det_zw(*q)).replace('**', '^'))
    return eqs, guards


def run_zw_case(args):
    name, lab, dump_gens, timeout_s = args
    t0 = time.time()
    eqs, guards = build_zw_polys(lab)
    eqs_str = ",\n  ".join(eqs)
    guards_str = ", ".join(guards)
    script = f"""
LIB "elim.lib";
ring R = 0, (z2, z3, z4, w2, w3, w4), dp;
ideal I =
  {eqs_str};
list G = {guards_str};
I = std(I);
for (int k = 1; k <= size(G); k++) {{
  if (reduce(1, I) == 0) {{ break; }}
  I = std(sat(I, ideal(G[k]))[1]);
}}
if (reduce(1, I) == 0) {{
  printf("RESULT: UNIT_ZW_AT_GUARD_%s", k);
}} else {{
  printf("RESULT: NON_UNIT_ZW dim=%s ngens=%s", dim(I), ncols(I));
}}
"""
    if dump_gens:
        script += """
for (int m = 1; m <= ncols(I); m++) {
  printf("GEN: %s", I[m]);
}
"""
    script += "quit;\n"

    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as tf:
        tf.write(script)
        path = tf.name
    try:
        proc = subprocess.run(['Singular', '-q', path], capture_output=True, text=True, timeout=timeout_s)
        elapsed = round(time.time() - t0, 3)
        res = [l for l in proc.stdout.splitlines() if l.startswith("RESULT:")]
        gens = [l[5:].strip() for l in proc.stdout.splitlines() if l.startswith("GEN:")]
        return {
            'name': name,
            'result': res[0] if res else proc.stdout[-200:],
            'elapsed_s': elapsed,
            'gens': gens if dump_gens else None,
            'eq_count': len(eqs),
        }
    except subprocess.TimeoutExpired:
        return {'name': name, 'result': f'TIMEOUT_{timeout_s}s', 'elapsed_s': timeout_s, 'gens': None, 'eq_count': len(eqs)}
    finally:
        os.unlink(path)


def verify_witness_zw(gens):
    pts = [(0,0), (0,7), (2,6), (4,3), (6,9)]
    z = [sp.Integer(x) + sp.I * sp.Integer(y) for x, y in pts]
    unit = z[1] - z[0]
    zn = [sp.cancel((zi - z[0]) / unit) for zi in z]
    wn = [sp.conjugate(zi) for zi in zn]
    sub = {z2: zn[2], z3: zn[3], z4: zn[4], w2: wn[2], w3: wn[3], w4: wn[4]}
    _, guards = build_zw_polys((0,0,1,2,3,3,1,0,0,2))
    for g in guards:
        val = sp.cancel(sp.sympify(g.replace('^', '**'), locals=SYMS).subs(sub))
        assert val != 0, f"Witness violated guard {g}"
    for g in gens:
        val = sp.cancel(sp.sympify(g.replace('^', '**'), locals=SYMS).subs(sub))
        assert val == 0, f"Witness failed generator {g}: got {val}"
    return len(gens)


def main():
    orbits = enumerate_36_orbits()
    assert len(orbits) == 36
    witness_lab = (0, 0, 1, 2, 3, 3, 1, 0, 0, 2)
    jobs = [('WITNESS_4RAD', witness_lab, True, 300)]
    for lab in orbits:
        key = ''.join(map(str, lab))
        jobs.append((key, lab, False, 300))

    t_all = time.time()
    results = {}
    with ProcessPoolExecutor(max_workers=37) as ex:
        futs = {ex.submit(run_zw_case, job): job[0] for job in jobs}
        for fut in as_completed(futs):
            r = fut.result()
            results[r['name']] = r
            print(f"[{r['elapsed_s']:6.2f}s] {r['name']:12s} -> {r['result']} (eqs={r['eq_count']})", flush=True)

    unit_count = 0
    for lab in orbits:
        key = ''.join(map(str, lab))
        res = results[key]['result']
        if key == '0011221220':
            assert res.startswith('RESULT: NON_UNIT_ZW'), f"Expected 0011221220 non-unit, got {res}"
        else:
            assert res.startswith('RESULT: UNIT_ZW_'), f"Orbit {key} did NOT hit unit in (z,w): {res}"
            unit_count += 1

    w = results['WITNESS_4RAD']
    assert w['result'].startswith('RESULT: NON_UNIT_ZW'), f"Witness falsely killed: {w['result']}"
    ng = verify_witness_zw(w['gens'])
    print(f"\n[PASS] Positive control WITNESS_4RAD survived full (z,w) saturation ({w['result']}) and exact Q(i) witness coordinates annihilate all {ng} generators!")
    print(f"[PASS] ALL 35/35 algebraic orbits proved UNIT IDEAL over Q directly in point coordinates (z2,z3,z4,w2,w3,w4)!")
    print(f"[PASS] 36th orbit 0011221220 confirmed NON-UNIT over C ({results['0011221220']['result']})!")
    print(f"Total wall time: {time.time() - t_all:.2f}s")

    summary = {k: {fk: fv for fk, fv in v.items() if fk != 'gens'} for k, v in sorted(results.items())}
    with open('direct_zw_all36_results.json', 'w') as f:
        json.dump({'unit_orbits_over_Q': unit_count, 'total_orbits': 36, 'results': summary}, f, indent=2)


if __name__ == '__main__':
    main()
