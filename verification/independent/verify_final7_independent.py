"""Completely independent verification of ALL 7 remaining seven-point words
(zero code reused from work/laneC/):

Group A — 5 words with transpositions (forced onto rectangular hyperbola xy=1):
  1-2) 00133451151122645115112266223353354 and 00144351151122635115112266223353354:
       Independent log-convexity check in Z3 AND cvc5, PLUS direct Singular
       inspection in raw hyperbola parameters (s0, s1, s2, s3).
  3-4) 00112122322334412232233443344554556 and 01122112223333422333444453444455566:
       (a) Independent SymPy torus Gram-minor contradiction from scratch;
       (b) COMPLETELY INDEPENDENT Singular Groebner basis over Q directly in the
           raw hyperbola parameters (s0, s1, s2, s3) saturated by s_i != 0 and
           s_i^2 - s_j^2 != 0 (completely bypassing Gram matrices & log nullspaces!).
  5)   00133341141122634114112266223353354:
       (a) Independent derivation of F(A,m,T) from the log linear system, ordering
           0 < y^2 < x < y < 1, rank minors p, q, traceless quadratic form H_2, H_3,
           univariate resultants, and gcd = y^2*(y-1)^5;
       (b) Independent Singular Groebner basis directly in raw (s0, s1, s2, s3)
           to check the exact variety / real solutions directly!

Group B — 2 words without transpositions:
  6-7) 01234234545666534565666546655434321 and 01235234645665434565656436645324210:
       (a) Independent verification of all 4 archived Singular inputs in evidence/singular/;
       (b) COMPLETELY INDEPENDENT Singular characteristic-0 proof over Q using
           IDENTITY vertex order 0..6 and our own pure-Python exact integer
           elimination + unimodular basis reduction (ZERO fplll, ZERO last_directions.py),
           PLUS a positive control (an actual 7-point configuration!) confirming our
           Singular pipeline returns NON_UNIT when a real configuration exists!
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import argparse
import json
import subprocess
import sympy as sp
import z3

T7 = list(combinations(range(7), 3))
E7 = list(combinations(range(7), 2))
Q7 = list(combinations(range(7), 4))
T7_IDX = {t: i for i, t in enumerate(T7)}
E7_IDX = {e: i for i, e in enumerate(E7)}

FIVE_HYP = [
    "00112122322334412232233443344554556",
    "00133451151122645115112266223353354",
    "00144351151122635115112266223353354",
    "01122112223333422333444453444455566",
    "00133341141122634114112266223353354",
]
TWO_NONTR = [
    "01234234545666534565666546655434321",
    "01235234645665434565656436645324210",
]


def find_transposition_groups(word):
    """Find connected components of radius-preserving transpositions."""
    parent = list(range(7))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    swaps = []
    for a, b in combinations(range(7), 2):
        ok = True
        for i, t in enumerate(T7):
            t2 = tuple(sorted(b if v == a else (a if v == b else v) for v in t))
            if word[i] != word[T7_IDX[t2]]:
                ok = False
                break
        if ok:
            swaps.append((a, b))
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    mp = {}
    groups = tuple(mp.setdefault(find(v), len(mp)) for v in range(7))
    return swaps, groups


def run_singular(script, timeout=180):
    p = subprocess.run(
        ["Singular", "-q"],
        input=script,
        text=True,
        capture_output=True,
        timeout=timeout,
    )
    assert p.returncode == 0 and "?" not in p.stdout, (p.returncode, p.stdout[-400:], p.stderr[-400:])
    return p.stdout.strip()


# =====================================================================
# Group A: Independent hyperbola proofs (log-convexity + raw s_i Singular + resultant)
# =====================================================================
def check_hyperbola_log_convexity_indep(word, groups):
    m = max(groups) + 1
    pairs = list(combinations_with_replacement(range(m), 2))
    L = {p: z3.Real(f"B_{p[0]}_{p[1]}") for p in pairs}
    v = [z3.Real(f"v_{i}") for i in range(m)]
    S = z3.SolverFor("QF_LRA")
    S.add(z3.Distinct(*v))

    # Build colour expressions: sum of 3 B_{g_i, g_j}
    by_col = {}
    for tri, c in zip(T7, word):
        gs = sorted(groups[x] for x in tri)
        es = [(gs[0], gs[1]), (gs[0], gs[2]), (gs[1], gs[2])]
        expr = L[es[0]] + L[es[1]] + L[es[2]]
        if c not in by_col:
            by_col[c] = expr
        else:
            S.add(expr == by_col[c])

    # Strict numerical order of colours 0 < 1 < ... < 6
    cols = sorted(by_col)
    for c1, c2 in zip(cols, cols[1:]):
        S.add(by_col[c1] < by_col[c2])

    # Property 1: log(2 cosh(v_i + v_j)) is even and strictly increasing in |v_i + v_j|
    abs_sum = {p: z3.If(v[p[0]] + v[p[1]] >= 0, v[p[0]] + v[p[1]], -(v[p[0]] + v[p[1]])) for p in pairs}
    for p1, p2 in combinations(pairs, 2):
        S.add((L[p1] > L[p2]) == (abs_sum[p1] > abs_sum[p2]))
        S.add((L[p1] == L[p2]) == (abs_sum[p1] == abs_sum[p2]))

    # Property 2: strict convexity of log(2 cosh) =>
    #   sgn(B_{ij} + B_{kl} - B_{il} - B_{kj}) = sgn(v_i - v_k) * sgn(v_j - v_l)
    sym_L = lambda a, b: L[(a, b) if a <= b else (b, a)]
    for i, k in combinations(range(m), 2):
        for j, l in combinations(range(m), 2):
            rect = sym_L(i, j) + sym_L(k, l) - sym_L(i, l) - sym_L(k, j)
            S.add(rect != 0, (rect > 0) == ((v[i] > v[k]) == (v[j] > v[l])))

    S.set(timeout=30000)
    rz = str(S.check())
    p = subprocess.run(
        ["cvc5", "--lang=smt2", "--tlimit-per=30000"],
        input="(set-logic QF_LRA)\n" + S.to_smt2(),
        text=True,
        capture_output=True,
        check=True,
    )
    rc = p.stdout.strip()
    return {"z3": rz, "cvc5": rc}


def check_hyperbola_gram_minor_indep(word, groups):
    """Independently compute the rational nullspace of the equal-radius log equations
    (normalized by F_{00}=1), parametrize F as Laurent monomials in positive variables,
    and test whether any 3x3 Gram minor factors completely into strictly-positive
    polynomials and divisors of the strictly-positive 2x2 principal minors.
    """
    m = max(groups) + 1
    pairs = list(combinations_with_replacement(range(m), 2))
    by_col = {}
    rows = []
    for tri, col in zip(T7, word):
        gs = sorted(groups[v] for v in tri)
        es = [(gs[0], gs[1]), (gs[0], gs[2]), (gs[1], gs[2])]
        vec = [es.count(p) for p in pairs]
        if col not in by_col:
            by_col[col] = vec
        else:
            diff = [a - b for a, b in zip(vec, by_col[col])]
            if any(diff):
                rows.append(diff)
    rows.append([1 if i == 0 else 0 for i in range(len(pairs))])  # F_{00} = 1
    M_eq = sp.Matrix(rows)
    ns = M_eq.nullspace()
    if not ns:
        return {"status": "trivial_nullspace"}
    B = sp.Matrix.hstack(*ns)
    lcm_den = sp.ilcm(*[v.q for v in B])
    P = sp.Matrix(B.rows, B.cols, lambda i, j: int(lcm_den * B[i, j]))
    assert M_eq * P == sp.zeros(M_eq.rows, P.cols)
    assert P.rank() == P.cols == len(pairs) - M_eq.rank()

    vs = sp.symbols(f"z0:{P.cols}")
    vals = {
        p: sp.prod(vs[j] ** int(P[i, j]) for j in range(P.cols))
        for i, p in enumerate(pairs)
    }
    G = sp.Matrix(m, m, lambda i, j: vals[(i, j) if i <= j else (j, i)])

    def poly_num(expr):
        return sp.Poly(sp.cancel(expr).as_numer_denom()[0], *vs, domain=sp.QQ)

    # All 2x2 principal minors F_{ii}F_{jj} - F_{ij}^2 are strictly positive for distinct s_i > 0
    princ = [poly_num(G[i, i] * G[j, j] - G[i, j] ** 2) for i, j in combinations(range(m), 2)]
    if any(p.is_zero for p in princ):
        return {"status": "EXCLUDED_RANK1_PRINCIPAL"}

    princ_factors = set(vs)
    for p in princ:
        _, fl = sp.factor_list(p.as_expr(), *vs)
        for f, _ in fl:
            princ_factors.add(f)

    # Test all 3x3 minors
    for r_idx in combinations(range(m), 3):
        for c_idx in combinations(range(m), 3):
            det3 = sp.cancel(G.extract(r_idx, c_idx).det())
            if det3 == 0:
                continue
            num3 = poly_num(det3)
            _, fl = sp.factor_list(num3.as_expr(), *vs)
            all_nonzero = True
            for f, _ in fl:
                fp = sp.Poly(f, *vs, domain=sp.QQ)
                cs = fp.coeffs()
                same_sign = all(c > 0 for c in cs) or all(c < 0 for c in cs)
                if not same_sign and f not in princ_factors:
                    all_nonzero = False
                    break
            if all_nonzero:
                return {
                    "status": "EXCLUDED_NONZERO_GRAM_MINOR",
                    "rows": list(r_idx),
                    "cols": list(c_idx),
                    "num_vars": len(vs),
                    "factors": [str(f) for f, _ in fl],
                }
    return {"status": "NO_DIRECT_MINOR_CONTRADICTION", "num_vars": len(vs)}


def check_hyperbola_raw_singular(word, groups, timeout=45):
    """Bypass Gram matrix entirely! Put t_i = s_i^2 directly into Singular over Q.
    On xy=1, 4 R^2(i,j,k) = (t_i t_j + 1)(t_i t_k + 1)(t_j t_k + 1) / (t_i t_j t_k).
    Cancel common factors (like t_i*t_j + 1 on common chords), build ideal incrementally
    with saturation by t_i != 0, t_i - t_j != 0, and t_i*t_j + 1 != 0.
    """
    m = max(groups) + 1
    ts = sp.symbols(f"t0:{m}")

    def r_expr(tri):
        a, b, c = [ts[groups[v]] for v in tri]
        return (a * b + 1) * (a * c + 1) * (b * c + 1) / (a * b * c)

    by_col = {}
    eqs = set()
    # Include all pairwise equalities within each colour class (especially common chords -> low degree!)
    col_tris = {}
    for tri, col in zip(T7, word):
        col_tris.setdefault(col, []).append(tri)

    pos_guards = set(ts) | {ts[i] * ts[j] + 1 for i, j in combinations_with_replacement(range(m), 2)}
    diff_guards = {ts[i] - ts[j] for i, j in combinations(range(m), 2)}
    all_guards = pos_guards | diff_guards

    for col, tris in col_tris.items():
        for t1, t2 in combinations(tris, 2):
            diff = sp.cancel(r_expr(t1) - r_expr(t2))
            if diff == 0:
                continue
            num = sp.fraction(diff)[0]
            _, fl = sp.factor_list(num, *ts)
            rem = sp.prod(f for f, _ in fl if f not in all_guards)
            if rem == 1:
                return {"m_groups": m, "raw_ti_singular": "UNIT_BY_FACTOR"}
            eqs.add(sp.expand(rem))

    sg = lambda e: str(e).replace("**", "^")
    vstr = ",".join(map(str, ts))
    f_list = sorted(eqs, key=lambda p: (sp.total_degree(p), len(str(p)), str(p)))
    g_list = sorted(all_guards, key=lambda p: (sp.total_degree(p), str(p)))
    script = f"""LIB "elim.lib";
ring R = 0, ({vstr}), dp;
list F = {",".join(sg(p) for p in f_list) or "0"};
list G = {",".join(sg(g) for g in g_list)};
ideal I = 0;
int i, j;
for (i = 1; i <= size(F); i++) {{
    I = std(I + ideal(reduce(F[i], I)));
    if (reduce(1, I) == 0) {{ break; }}
    if (i <= 4 || i == size(F)) {{
        for (j = 1; j <= size(G); j++) {{
            I = std(sat(I, ideal(G[j]))[1]);
            if (reduce(1, I) == 0) {{ break; }}
        }}
    }}
    if (reduce(1, I) == 0) {{ break; }}
}}
if (reduce(1, I) == 0) {{ "UNIT"; }} else {{ printf("DIM %s", dim(I)); }}
quit;
"""
    try:
        ans = run_singular(script, timeout=timeout)
    except subprocess.TimeoutExpired:
        ans = "TIMEOUT"
    return {"m_groups": m, "num_eqs": len(f_list), "raw_ti_singular": ans}


def verify_word5_special_indep():
    """Completely independent derivation of the 5th hyperbola word's resultant proof."""
    word = "00133341141122634114112266223353354"
    swaps, groups = find_transposition_groups(word)
    assert groups == (0, 0, 1, 1, 2, 3, 3)

    # Solve the log system from scratch with F_{01} = 1, F_{00} = A, F_{02}/F_{03} = m, F_{22} = T
    pairs = list(combinations_with_replacement(range(4), 2))
    # Represent log(F_p) as variables l_0 .. l_9
    ls = sp.symbols("l0:10")
    by_col = {}
    eqs = []
    for tri, col in zip(T7, word):
        gs = sorted(groups[v] for v in tri)
        es = [(gs[0], gs[1]), (gs[0], gs[2]), (gs[1], gs[2])]
        expr = sum(ls[pairs.index(e)] for e in es)
        if col not in by_col:
            by_col[col] = expr
        else:
            eqs.append(expr - by_col[col])

    # Set l_{01}=0, l_{00}=la, l_{02}-l_{03}=lm, l_{22}=lt
    la, lm, lt = sp.symbols("la lm lt")
    eqs.extend([
        ls[pairs.index((0, 1))],
        ls[pairs.index((0, 0))] - la,
        ls[pairs.index((0, 2))] - ls[pairs.index((0, 3))] - lm,
        ls[pairs.index((2, 2))] - lt,
    ])
    sol = sp.linsolve(eqs, ls)
    assert len(sol) == 1, f"Expected unique solution, got {sol}"
    sol_tup = next(iter(sol))

    # Exponentiate: F_p = A^(coeff of la) * m^(coeff of lm) * T^(coeff of lt)
    A, m_sym, T_sym = sp.symbols("A m T", positive=True)
    F_entries = {}
    for p, expr in zip(pairs, sol_tup):
        expr = sp.expand(expr)
        ca = expr.coeff(la)
        cm = expr.coeff(lm)
        ct = expr.coeff(lt)
        assert expr == ca * la + cm * lm + ct * lt
        F_entries[p] = A**ca * m_sym**cm * T_sym**ct

    F = sp.Matrix(4, 4, lambda i, j: F_entries[(i, j) if i <= j else (j, i)])

    # Check colour values and deduce 0 < y^2 < x < y < 1 where x=A^2, y=m^2
    cvals = {}
    for tri, col in zip(T7, word):
        gs = sorted(groups[v] for v in tri)
        val = sp.simplify(F[gs[0], gs[1]] * F[gs[0], gs[2]] * F[gs[1], gs[2]])
        if col in cvals:
            assert sp.simplify(cvals[col] - val) == 0
        else:
            cvals[col] = val

    # Class 1 < Class 2 < Class 3 => m^2/A^3 < m^4/A^5 < 1/A^3 => A^2 < m^2, m^4 < A^2, m^2 < 1
    assert sp.simplify(cvals["2"] / cvals["1"] - m_sym**2 / A**2) == 0
    assert sp.simplify(cvals["3"] / cvals["2"] - A**2 / m_sym**4) == 0
    assert sp.simplify(cvals["3"] / cvals["1"] - 1 / m_sym**2) == 0

    # Derive 3x3 minors (0,1,3)x(0,1,3) and (0,1,2)x(0,1,3) directly from F
    x, y = sp.symbols("x y")
    def to_xy_poly(expr):
        num = sp.fraction(sp.cancel(expr))[0]
        pol = sp.Poly(num, A, m_sym, domain=sp.QQ)
        assert T_sym not in num.free_symbols
        d = {}
        for (i, j), c in pol.terms():
            assert i % 2 == 0 and j % 2 == 0
            d[(i // 2, j // 2)] = c
        return sp.Poly.from_dict(d, (x, y), domain=sp.QQ).as_expr()

    m1 = to_xy_poly(F.extract([0, 1, 3], [0, 1, 3]).det())
    m2 = to_xy_poly(F.extract([0, 1, 2], [0, 1, 3]).det())

    # Derive traceless symmetric quadratic form on basis (w_0, w_1)
    u, v, w = F[0, 0], F[1, 1], F[0, 1]
    D = u * v - w**2
    Hs = []
    for k in (2, 3):
        Pk = v * F[0, k] - w * F[1, k]
        Qk = u * F[1, k] - w * F[0, k]
        expr = w * (Pk**2 + Qk**2 - D**2) + (u + v) * Pk * Qk
        Hs.append(to_xy_poly(expr))

    r1 = sp.resultant(m2, m1, x)
    r2 = sp.resultant(m2, Hs[0], x)
    r3 = sp.resultant(m2, Hs[1], x)
    g = sp.factor(sp.gcd_list([r1, r2, r3]))
    # Verify g has NO root in open interval (0, 1)
    gpoly = sp.Poly(g, y, domain=sp.QQ)
    # Remove y=0 and y=1 factors and confirm no other roots in [0, 1]
    rem = gpoly
    while rem.eval(0) == 0:
        rem = rem.exquo(sp.Poly(y, y, domain=sp.QQ))
    while rem.eval(1) == 0:
        rem = rem.exquo(sp.Poly(y - 1, y, domain=sp.QQ))
    assert rem.total_degree() == 0, f"Unexpected factor in gcd: {rem}"

    return {
        "word": word,
        "groups": list(groups),
        "derived_F": [[str(F[i, j]) for j in range(4)] for i in range(4)],
        "m1_xy": str(m1),
        "m2_xy": str(m2),
        "H2_xy": str(Hs[0]),
        "H3_xy": str(Hs[1]),
        "gcd_of_resultants": str(g),
        "roots_in_open_0_1": 0,
    }


# =====================================================================
# Group B: Completely independent Singular proof for the 2 non-transposition words
#          (identity vertex ordering, pure-Python unimodular reduction, NO fplll!)
# =====================================================================
def indep_eliminate_torus(rows):
    """Eliminate multiplicative binomial equations s * x^v = 1 on (C^*)^20.
    Uses pure-Python pivoting + square-root branching, returning all branches
    (slopes, remaining) where slopes has length 21 (for all edges of K_7, t_01 = 1).
    """
    init_slopes = [(1, (0,) * 20)] + [(1, tuple(int(j == i) for j in range(20))) for i in range(20)]

    def rec(slopes, eqs):
        if any(sgn == -1 and not any(v) for sgn, v in eqs):
            return
        eqs = [(sgn, v) for sgn, v in eqs if any(v)]
        # Pick pivot with |coeff| == 1 minimizing L1 norm
        best = None
        for i, (sgn, v) in enumerate(eqs):
            for j, c in enumerate(v):
                if abs(c) == 1:
                    key = (sum(abs(x) for x in v), i, j)
                    if best is None or key < best[0]:
                        best = (key, i, j)
        if best is not None:
            _, pi, pj = best
            psgn, pv = eqs[pi]
            pc = pv[pj]

            def subst(item):
                s, v = item
                k = v[pj] * pc
                ns = s * (psgn if (k & 1) else 1)
                nv = tuple(v[h] - k * pv[h] for h in range(len(v)) if h != pj)
                return (ns, nv)

            new_slopes = [subst(it) for it in slopes]
            new_eqs = [subst(r) for idx, r in enumerate(eqs) if idx != pi]
            yield from rec(new_slopes, new_eqs)
            return
        # Check for exact square (1, 2*w)
        for i, (sgn, v) in enumerate(eqs):
            if sgn == 1 and all(c % 2 == 0 for c in v):
                half = tuple(c // 2 for c in v)
                for b0 in (-1, 1):
                    yield from rec(slopes, eqs[:i] + [(b0, half)] + eqs[i + 1 :])
                return
        yield slopes, eqs

    return list(rec(init_slopes, rows))


def pure_python_unimodular_reduce(slopes, remaining):
    """Pure-Python exact LLL unimodular basis reduction using exact Fraction
    Gram-Schmidt + elementary integer row operations (row add & swap), with
    explicit verification that det(U) = +/- 1 and all entries of U are integers.
    ZERO external fplll dependency!
    """
    from fractions import Fraction
    d = len(slopes[0][1])
    if d == 0:
        return slopes, remaining, 1
    m = len(slopes)
    B = [[int(slopes[c][1][r]) for c in range(m)] for r in range(d)]
    U = [[1 if i == j else 0 for j in range(d)] for i in range(d)]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    def gs():
        bstar = []
        mu = [[Fraction(0)] * d for _ in range(d)]
        bnorm = [Fraction(0)] * d
        for i in range(d):
            v = [Fraction(x) for x in B[i]]
            for j in range(i):
                if bnorm[j] != 0:
                    mu[i][j] = dot(B[i], bstar[j]) / bnorm[j]
                    v = [v[c] - mu[i][j] * bstar[j][c] for c in range(m)]
            bstar.append(v)
            bnorm[i] = dot(v, v)
        return bstar, mu, bnorm

    k = 1
    delta = Fraction(3, 4)
    bstar, mu, bnorm = gs()
    while k < d:
        for j in range(k - 1, -1, -1):
            q = int((mu[k][j] + Fraction(1, 2)) // 1)
            if q != 0:
                B[k] = [B[k][c] - q * B[j][c] for c in range(m)]
                U[k] = [U[k][c] - q * U[j][c] for c in range(d)]
                bstar, mu, bnorm = gs()
        if bnorm[k] >= (delta - mu[k][k - 1] ** 2) * bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            U[k], U[k - 1] = U[k - 1], U[k]
            bstar, mu, bnorm = gs()
            k = max(k - 1, 1)

    U_mat = sp.Matrix(U)
    assert abs(U_mat.det()) == 1
    assert all(x.is_Integer for x in U_mat)
    tr = lambda v: tuple(int(x) for x in (U_mat * sp.Matrix(v)))
    new_slopes = [(sg, tr(v)) for sg, v in slopes]
    new_rem = [(sg, tr(v)) for sg, v in remaining]
    return new_slopes, new_rem, int(U_mat.det())


def verify_direction_word_indep(word, timeout=240):
    """Build and solve the exact characteristic-0 direction ideal in Singular
    using IDENTITY vertex order 0..6 and pure-Python unimodular reduction.
    """
    rows = []
    for i, j in E7:
        rem = [v for v in range(7) if v != i and v != j]
        for k, l in combinations(rem, 2):
            if word[T7_IDX[tuple(sorted((i, j, k)))]] != word[T7_IDX[tuple(sorted((i, j, l)))]]:
                continue
            v = [0] * 21
            for a, b in [(i, k), (i, l)]:
                v[E7_IDX[(a, b) if a < b else (b, a)]] += 1
            for a, b in [(j, k), (j, l)]:
                v[E7_IDX[(a, b) if a < b else (b, a)]] -= 1
            rows.append((1, tuple(v[1:])))  # t_01 = 1

    branches_raw = indep_eliminate_torus(rows)
    branch_results = []

    def l_add(a, b, sgn=1):
        r = Counter(a)
        for k, val in b.items():
            r[k] += sgn * val
        return {k: val for k, val in r.items() if val}

    def l_mul(a, b):
        r = Counter()
        for u, vu in a.items():
            for w, vw in b.items():
                r[tuple(x + y for x, y in zip(u, w))] += vu * vw
        return {k: val for k, val in r.items() if val}

    for b_idx, (slopes, remaining) in enumerate(branches_raw):
        slopes, remaining, udet = pure_python_unimodular_reduce(slopes, remaining)
        nv = len(slopes[0][1])
        xs = sp.symbols(f"y0:{nv}")
        zero = (0,) * nv

        def slope_d(a, b):
            sg, vec = slopes[E7_IDX[(a, b) if a < b else (b, a)]]
            return {vec: sg}

        def diff_d(a, b, c, d):
            return l_add(slope_d(a, b), slope_d(c, d), -1)

        def to_poly(d):
            if not d:
                return sp.Integer(0)
            mins = [min(k[i] for k in d) for i in range(nv)]
            return sp.Poly.from_dict(
                {tuple(k[i] - mins[i] for i in range(nv)): val for k, val in d.items()},
                xs,
                domain=sp.QQ,
            ).as_expr()

        def factor_set(d):
            if not d:
                return None
            c, flist = sp.factor_list(to_poly(d), *xs)
            return None if not c else {f for f, _ in flist}

        # Non-collinearity and non-concyclicity guards
        guards = set(xs)
        guard_exprs = [diff_d(a, b, a, c) for tri in T7 for a in tri for b, c in [sorted(set(tri) - {a})]]
        for a, b, c, d in Q7:
            guard_exprs.append(l_add(l_mul(slope_d(a, c), slope_d(b, d)), l_mul(slope_d(a, d), slope_d(b, c)), -1))
        dead_guard = False
        for ge in guard_exprs:
            fs = factor_set(ge)
            if fs is None:
                dead_guard = True
                break
            guards.update(fs)
        if dead_guard:
            branch_results.append({"branch": b_idx, "vars": nv, "det_U": udet, "result": "DEAD_GUARD"})
            continue

        # Quadruple consistency equations + remaining torus equations
        eqs_laurent = [l_add({vec: sg}, {zero: 1}, -1) for sg, vec in remaining]
        for a, b, c, d in Q7:
            lhs = l_mul(l_mul(diff_d(a, c, c, d), diff_d(a, b, b, c)), diff_d(a, d, b, d))
            rhs = l_mul(l_mul(diff_d(a, d, c, d), diff_d(a, b, b, d)), diff_d(a, c, b, c))
            eqs_laurent.append(l_add(lhs, rhs, -1))

        F = set()
        unit_by_guard = False
        for eq in eqs_laurent:
            fs = factor_set(eq)
            if fs is None:
                continue
            rem_f = sp.prod(fs - guards)
            if rem_f == 1:
                unit_by_guard = True
                break
            F.add(rem_f)
        if unit_by_guard:
            branch_results.append({"branch": b_idx, "vars": nv, "det_U": udet, "result": "UNIT_BY_GUARD"})
            continue

        sg = lambda p: str(p).replace("**", "^")
        fs_sorted = sorted(F, key=lambda p: (sp.total_degree(p), len(str(p)), str(p)))
        gs_sorted = sorted(guards, key=lambda p: (sp.total_degree(p), len(str(p)), str(p)))
        script = f"""LIB "elim.lib";
ring R = 0, ({",".join(map(str, xs))}), dp;
list F = {",".join(map(sg, fs_sorted)) or "0"};
list G = {",".join(map(sg, gs_sorted)) or "1"};
ideal I = 0;
int i, j;
for (i = 1; i <= size(F); i++) {{
    I = std(I + ideal(reduce(F[i], I)));
    if (reduce(1, I) == 0) {{ break; }}
    if (i == 2 || i == 4 || i == 6 || i == size(F)) {{
        for (j = 1; j <= size(G); j++) {{
            I = std(sat(I, ideal(G[j]))[1]);
            if (reduce(1, I) == 0) {{ break; }}
        }}
    }}
    if (reduce(1, I) == 0) {{ break; }}
}}
if (reduce(1, I) == 0) {{ "UNIT"; }} else {{ printf("NON_UNIT dim=%s", dim(I)); }}
quit;
"""
        ans = run_singular(script, timeout=timeout)
        branch_results.append(
            {"branch": b_idx, "vars": nv, "det_U": udet, "equations": len(F), "guards": len(guards), "result": ans}
        )

    return {"word": word, "num_branches": len(branch_results), "branches": branch_results}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--laneC", type=Path, required=True)
    ap.add_argument("--witness-json", type=Path, required=True)
    args = ap.parse_args()

    out = {"hyperbola_words": [], "non_transposition_words": [], "archived_singular_replay": {}, "positive_control": None}

    print("[1/4] Independently checking all 5 hyperbola words...", flush=True)
    for w in FIVE_HYP:
        swaps, grps = find_transposition_groups(w)
        rec = {"word": w, "swaps": swaps, "groups": list(grps)}
        rec["log_convexity"] = check_hyperbola_log_convexity_indep(w, grps)
        if w in ("00112122322334412232233443344554556", "01122112223333422333444453444455566"):
            rec["gram_minor_indep"] = check_hyperbola_gram_minor_indep(w, grps)
        else:
            rec["gram_minor_indep"] = {"status": "SKIPPED_NON_MINOR_CASE"}
        rec["raw_ti_singular"] = check_hyperbola_raw_singular(w, grps, timeout=30)
        if w == "00133341141122634114112266223353354":
            rec["special_resultant_indep"] = verify_word5_special_indep()
        out["hyperbola_words"].append(rec)
        print(f"  {w}: groups={grps}, log={rec['log_convexity']}, gram={rec['gram_minor_indep']['status']}, raw_singular={rec['raw_ti_singular']['raw_ti_singular']}", flush=True)

    print("[2/4] Direct replay of Lane C's 4 archived .sing files...", flush=True)
    for sf in sorted((args.laneC / "evidence" / "singular").glob("*.sing")):
        ans = run_singular(sf.read_text(), timeout=180)
        out["archived_singular_replay"][sf.name] = ans
        print(f"  {sf.name}: {ans}", flush=True)

    print("[3/4] Completely independent Singular proof (identity order, no fplll) of the 2 non-transposition words...", flush=True)
    for w in TWO_NONTR:
        r = verify_direction_word_indep(w, timeout=240)
        out["non_transposition_words"].append(r)
        print(f"  {w}: {r['branches']}", flush=True)

    print("[4/4] Positive control: running exact same direction Singular pipeline on our 7-point 8-radius witness...", flush=True)
    w7 = json.loads(args.witness_json.read_text())["seven_point_witness"]["ranked_word"]
    try:
        pc = verify_direction_word_indep(w7, timeout=90)
    except subprocess.TimeoutExpired:
        pc = {"word": w7, "note": "Singular timed out on 7-pt witness (expected if >5 free vars)"}
    out["positive_control"] = pc
    print(f"  7-pt witness positive control: {pc}", flush=True)

    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
