"""Independent exact number-field verification of the 6-point (5 radii),
7-point (8 radii), and sallerk prior-art witness configurations.

Zero code or formulas are imported from work/laneC/.
- 6-point witness: works directly with actual planar coordinates (x_k, y_k)
  in the exact finite-dimensional Q-algebra
    Q[x, a1, a2, a3] / <10x^4 - 8x^2 + 1, a1^2 - s1(x), a2^2 - s2(x), a3^2 - s3(x)>
  computing all 15 pairwise distances, 20 3x3 triangle determinants,
  15 4x4 circle determinants, and 20 exact squared circumradii directly from (x_k, y_k),
  cross-checked with 100-digit mpmath interval arithmetic at the real embedding.
- 7-point witness: works directly with actual planar coordinates (x_k, y_k)
  in a custom exact Fraction-based biquadratic field Q(sqrt(3), sqrt(33))
  (basis 1, sqrt(3), sqrt(33), sqrt(99)), computing all 21 distances,
  35 3x3 determinants, 35 4x4 circle determinants, and 35 squared circumradii.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
import sympy as sp
import mpmath as mp


# =====================================================================
# 1. Exact 6-point witness in full coordinate ring Q[x, a1, a2, a3]
# =====================================================================
def verify_six_point_witness():
    x = sp.Symbol("x")
    minpoly = sp.Poly(10 * x**4 - 8 * x**2 + 1, x, domain=sp.QQ)
    assert minpoly.is_irreducible, "10x^4 - 8x^2 + 1 must be irreducible over Q"

    # Isolate the real root x = sqrt((4 - sqrt(6))/10) in (39/100, 40/100).
    lo, hi = sp.Rational(39, 100), sp.Rational(40, 100)
    assert minpoly.eval(lo) > 0 and minpoly.eval(hi) < 0
    assert minpoly.count_roots(lo, hi) == 1

    # Fast exact arithmetic in Q(x) = Q[x]/(10x^4 - 8x^2 + 1)
    def qx_red(expr):
        if expr == 0:
            return sp.Integer(0)
        p, q = sp.fraction(sp.together(expr))
        if q == 1:
            return sp.rem(sp.Poly(p, x, domain=sp.QQ), minpoly).as_expr()
        inv_q = sp.invert(sp.Poly(q, x, domain=sp.QQ), minpoly)
        return sp.rem(sp.Poly(p, x, domain=sp.QQ) * inv_q, minpoly).as_expr()

    def qx_pos(expr):
        r = qx_red(expr)
        pol = sp.Poly(r, x, domain=sp.QQ)
        # Verify positive at both endpoints and root-free on [lo, hi]
        assert pol.eval(lo) > 0 and pol.eval(hi) > 0 and pol.count_roots(lo, hi) == 0, f"Not strictly positive on [lo, hi]: {r}"
        return r

    u = x**2
    X1 = x
    X2 = qx_red(x * (10 * u - 7) / (7 * u - 4))
    X3 = -2 * x
    Xs = [X1, X2, X3]

    # Verify -1 < X_i < 1 strictly at the real root, so s_i = (1+X_i)/(1-X_i) > 0
    s_list = []
    for Xi in Xs:
        qx_pos(1 + Xi)
        qx_pos(1 - Xi)
        s_list.append(qx_pos((1 + Xi) / (1 - Xi)))
    s1, s2, s3 = s_list

    # Represent elements of A = Q(x)[a1, a2, a3] / (a1^2 - s1, a2^2 - s2, a3^2 - s3)
    # as an 8-tuple of Q(x) elements indexed by bitmask m in 0..7 for a1^b0 * a2^b1 * a3^b2.
    def a_zero():
        return [sp.Integer(0)] * 8

    def a_from_qx(c):
        v = a_zero()
        v[0] = qx_red(c)
        return v

    def a_var(idx):
        v = a_zero()
        v[1 << idx] = sp.Integer(1)
        return v

    def a_add(A, B):
        return [qx_red(a + b) for a, b in zip(A, B)]

    def a_sub(A, B):
        return [qx_red(a - b) for a, b in zip(A, B)]

    def a_neg(A):
        return [qx_red(-a) for a in A]

    def a_mul(A, B):
        out = a_zero()
        for i in range(8):
            if A[i] == 0:
                continue
            for j in range(8):
                if B[j] == 0:
                    continue
                both = i & j
                tgt = i ^ j
                scale = sp.Integer(1)
                if both & 1:
                    scale = qx_red(scale * s1)
                if both & 2:
                    scale = qx_red(scale * s2)
                if both & 4:
                    scale = qx_red(scale * s3)
                out[tgt] = qx_red(out[tgt] + A[i] * B[j] * scale)
        return out

    def a_is_zero(A):
        return all(c == 0 for c in A)

    # Exact real embedding via 100-digit mpmath interval arithmetic
    mp.iv.dps = 100
    u_iv = (mp.iv.mpf(4) - mp.iv.sqrt(mp.iv.mpf(6))) / mp.iv.mpf(10)
    x_iv = mp.iv.sqrt(u_iv)
    assert lo < x_iv.a and x_iv.b < hi

    def eval_qx_iv(expr):
        pol = sp.Poly(qx_red(expr), x, domain=sp.QQ)
        res = mp.iv.mpf(0)
        for deg in range(3, -1, -1):
            c = pol.nth(deg)
            res = res * x_iv + mp.iv.mpf(int(c.p)) / mp.iv.mpf(int(c.q))
        return res

    s_iv = [eval_qx_iv(si) for si in s_list]
    for siv in s_iv:
        assert siv.a > 0
    a_iv = [mp.iv.sqrt(siv) for siv in s_iv]

    def eval_a_iv(A):
        tot = mp.iv.mpf(0)
        for m in range(8):
            if A[m] == 0:
                continue
            term = eval_qx_iv(A[m])
            if m & 1:
                term *= a_iv[0]
            if m & 2:
                term *= a_iv[1]
            if m & 4:
                term *= a_iv[2]
            tot += term
        return tot

    # Also certify nonzero in Q(x)[a1,a2,a3] by checking the exact field norm
    # (taking conjugates a_i -> -a_i successively down to Q(x))!
    # Wait: even if Q(x, a1, a2, a3) has degree < 32 (if e.g. a1*a2*a3 in Q(x, ...)),
    # checking whether an element is nonzero at the SPECIFIC real embedding (a1>0, a2>0, a3>0)
    # is certified RIGOROUSLY by mpmath.iv (rigorous directed-rounding interval arithmetic):
    # if 0 not in eval_a_iv(val), then the real number val is PROVED strictly nonzero!
    # AND for exact algebraic equality of circumradii, we check exact equality in A (and Q(x))!
    def check_strictly_nonzero_real(A, label):
        iv = eval_a_iv(A)
        assert not (iv.a <= 0 <= iv.b), f"{label} interval contains 0: {iv}"
        assert not a_is_zero(A), f"{label} is identically zero in algebra A"
        return iv

    # Build the 6 actual planar points P_k = (t_k, K / t_k) directly in algebra A!
    # Note: K = a1 * a2 * a3, so:
    #   K / (+a1) = +a2*a3,  K / (-a1) = -a2*a3
    #   K / (+a2) = +a1*a3,  K / (-a2) = -a1*a3
    #   K / (+a3) = +a1*a2,  K / (-a3) = -a1*a2
    a1, a2, a3 = a_var(0), a_var(1), a_var(2)
    pts = [
        (a1, a_mul(a2, a3)),
        (a_neg(a1), a_neg(a_mul(a2, a3))),
        (a2, a_mul(a1, a3)),
        (a_neg(a2), a_neg(a_mul(a1, a3))),
        (a3, a_mul(a1, a2)),
        (a_neg(a3), a_neg(a_mul(a1, a2))),
    ]
    labels = ["+a1", "-a1", "+a2", "-a2", "+a3", "-a3"]

    def dist2(P, Q):
        dx = a_sub(P[0], Q[0])
        dy = a_sub(P[1], Q[1])
        return a_add(a_mul(dx, dx), a_mul(dy, dy))

    def det2(ax, ay, bx, by):
        return a_sub(a_mul(ax, by), a_mul(ay, bx))

    def det3_collinear(P, Q, R):
        return det2(a_sub(Q[0], P[0]), a_sub(Q[1], P[1]),
                    a_sub(R[0], P[0]), a_sub(R[1], P[1]))

    def det4_circle(P, Q, R, S):
        # Translate P to origin: det of rows (x_i - x_P, y_i - y_P, |P_i - P|^2)
        rows = []
        for M in (Q, R, S):
            dx = a_sub(M[0], P[0])
            dy = a_sub(M[1], P[1])
            r2 = a_add(a_mul(dx, dx), a_mul(dy, dy))
            rows.append((dx, dy, r2))
        (u0, u1, u2), (v0, v1, v2), (w0, w1, w2) = rows
        t1 = a_mul(u0, a_sub(a_mul(v1, w2), a_mul(v2, w1)))
        t2 = a_mul(u1, a_sub(a_mul(v0, w2), a_mul(v2, w0)))
        t3 = a_mul(u2, a_sub(a_mul(v0, w1), a_mul(v1, w0)))
        return a_add(a_sub(t1, t2), t3)

    # Check all 15 pairwise distances > 0
    min_dist2 = None
    for i, j in combinations(range(6), 2):
        d2 = dist2(pts[i], pts[j])
        iv = check_strictly_nonzero_real(d2, f"dist2({i},{j})")
        assert iv.a > 0
        min_dist2 = iv.a if min_dist2 is None else min(min_dist2, iv.a)

    # Check all 20 3x3 collinearity determinants != 0 AND compute exact R^2 directly
    # Note: for R^2 = (d12 * d13 * d23) / (4 * det^2), we verify that
    # BOTH numerator and denominator lie in Q(x) * (same monomial) OR reduce to exact Q(x)
    # Specifically, for every triple, compute num = d12*d13*d23 and den = 4*det^2 in A,
    # and verify there is an exact r2 in Q(x) such that num == r2 * den in A!
    min_abs_det3 = None
    radii_classes = defaultdict(list)
    base_r2 = None

    # Helper to divide A by B when exact quotient lies in Q(x) (i.e. A = q * B with q in Q(x)):
    def exact_qx_ratio(A, B):
        # Find a nonzero component B[k] in Q(x), set q = A[k] / B[k], and verify A == q * B identically!
        for k in range(8):
            if B[k] != 0:
                q = qx_red(A[k] / B[k])
                assert a_is_zero(a_sub(A, a_mul(a_from_qx(q), B))), "Ratio is not in Q(x)!"
                return q
        raise AssertionError("Zero denominator!")

    for i, j, k in combinations(range(6), 3):
        area2 = det3_collinear(pts[i], pts[j], pts[k])
        iv = check_strictly_nonzero_real(area2, f"det3({i},{j},{k})")
        min_abs_det3 = abs(iv).a if min_abs_det3 is None else min(min_abs_det3, abs(iv).a)

        d_ij = dist2(pts[i], pts[j])
        d_ik = dist2(pts[i], pts[k])
        d_jk = dist2(pts[j], pts[k])
        num = a_mul(a_mul(d_ij, d_ik), d_jk)
        den = a_mul(a_from_qx(4), a_mul(area2, area2))
        r2 = exact_qx_ratio(num, den)
        qx_pos(r2)  # strictly positive at real root
        if (i, j, k) == (0, 2, 4):
            base_r2 = r2
        radii_classes[r2].append((i, j, k))

    # Check all 15 4x4 circle determinants != 0 directly from (x_k, y_k)!
    min_abs_det4 = None
    for quad in combinations(range(6), 4):
        c4 = det4_circle(*(pts[m] for m in quad))
        iv = check_strictly_nonzero_real(c4, f"det4{quad}")
        min_abs_det4 = abs(iv).a if min_abs_det4 is None else min(min_abs_det4, abs(iv).a)

    # Check exact count of distinct circumradii and verify distinctness at the real root
    distinct_r2 = list(radii_classes.keys())
    for rA, rB in combinations(distinct_r2, 2):
        diff = qx_red(rA - rB)
        assert diff != 0
        iv = eval_qx_iv(diff)
        assert not (iv.a <= 0 <= iv.b), f"Two distinct Q(x) radii coincide at real root: {rA}, {rB}"

    # Sort by real value and compute relative squared radii r2 / base_r2
    distinct_r2.sort(key=lambda r: float(eval_qx_iv(r).mid))
    rel_values = [str(qx_red(r / base_r2)) for r in distinct_r2]
    mults = [len(radii_classes[r]) for r in distinct_r2]

    # Check exact match with RESULTS_laneC.md relative values: 1, 12/5-8u, 32u-4, 16/5-4u, 6-8u
    expected_rel_set = {
        str(qx_red(v))
        for v in [1, sp.Rational(12, 5) - 8 * u, 32 * u - 4, sp.Rational(16, 5) - 4 * u, 6 - 8 * u]
    }
    assert set(rel_values) == expected_rel_set, (rel_values, expected_rel_set)
    assert sorted(mults) == [2, 2, 4, 4, 8]

    # Build ranked word in lex triple order
    rank_map = {r: idx for idx, r in enumerate(distinct_r2)}
    word6 = "".join(
        str(rank_map[r])
        for t in combinations(range(6), 3)
        for r, ts in radii_classes.items()
        if t in ts
    )

    return {
        "n": 6,
        "distinct_points": 6,
        "checked_pairs": 15,
        "checked_triples_direct_xy": 20,
        "checked_quads_direct_xy": 15,
        "min_dist2_lower_bound": str(mp.nstr(min_dist2, 12)),
        "min_abs_det3_lower_bound": str(mp.nstr(min_abs_det3, 12)),
        "min_abs_det4_lower_bound": str(mp.nstr(min_abs_det4, 12)),
        "distinct_radii": len(distinct_r2),
        "multiplicities_increasing_radius": mults,
        "relative_r2_increasing": rel_values,
        "ranked_word": word6,
    }


# =====================================================================
# 2. Exact 7-point witness in custom Fraction-based Q(sqrt(3), sqrt(33))
# =====================================================================
class Q3_33:
    """Exact element c0 + c1*sqrt(3) + c2*sqrt(33) + c3*sqrt(99) with c_i in Q.
    Basis relations:
      sqrt(3)^2 = 3, sqrt(33)^2 = 33, sqrt(99) = sqrt(3)*sqrt(33) = 3*sqrt(11),
      sqrt(3)*sqrt(99) = 3*sqrt(33), sqrt(33)*sqrt(99) = 33*sqrt(3), sqrt(99)^2 = 99.
    """
    __slots__ = ("c0", "c1", "c2", "c3")

    def __init__(self, c0=0, c1=0, c2=0, c3=0):
        self.c0 = Fraction(c0)
        self.c1 = Fraction(c1)
        self.c2 = Fraction(c2)
        self.c3 = Fraction(c3)

    def __add__(self, o):
        return Q3_33(self.c0 + o.c0, self.c1 + o.c1, self.c2 + o.c2, self.c3 + o.c3)

    def __sub__(self, o):
        return Q3_33(self.c0 - o.c0, self.c1 - o.c1, self.c2 - o.c2, self.c3 - o.c3)

    def __neg__(self):
        return Q3_33(-self.c0, -self.c1, -self.c2, -self.c3)

    def __mul__(self, o):
        a0, a1, a2, a3 = self.c0, self.c1, self.c2, self.c3
        b0, b1, b2, b3 = o.c0, o.c1, o.c2, o.c3
        return Q3_33(
            a0 * b0 + 3 * a1 * b1 + 33 * a2 * b2 + 99 * a3 * b3,
            a0 * b1 + a1 * b0 + 33 * (a2 * b3 + a3 * b2),
            a0 * b2 + a2 * b0 + 3 * (a1 * b3 + a3 * b1),
            a0 * b3 + a3 * b0 + a1 * b2 + a2 * b1,
        )

    def is_zero(self):
        return self.c0 == 0 and self.c1 == 0 and self.c2 == 0 and self.c3 == 0

    def inv(self):
        # Conjugate sqrt(3) -> -sqrt(3): (c0 + c2*sqrt(33)) + (c1 + c3*sqrt(33))*sqrt(3)
        conj1 = Q3_33(self.c0, -self.c1, self.c2, -self.c3)
        m1 = self * conj1  # lies in Q(sqrt(33)): c1 == c3 == 0
        assert m1.c1 == 0 and m1.c3 == 0
        conj2 = Q3_33(m1.c0, 0, -m1.c2, 0)
        denom = (m1 * conj2).c0
        assert denom != 0
        num = conj1 * conj2
        inv_d = Fraction(1, 1) / denom
        return Q3_33(num.c0 * inv_d, num.c1 * inv_d, num.c2 * inv_d, num.c3 * inv_d)

    def __truediv__(self, o):
        return self * o.inv()

    def key(self):
        return (self.c0, self.c1, self.c2, self.c3)

    def __eq__(self, o):
        return self.key() == o.key()

    def __hash__(self):
        return hash(self.key())

    def to_float(self):
        s3 = mp.mpf(3) ** mp.mpf("0.5")
        s33 = mp.mpf(33) ** mp.mpf("0.5")
        s99 = s3 * s33
        return (
            mp.mpf(self.c0.numerator) / self.c0.denominator
            + (mp.mpf(self.c1.numerator) / self.c1.denominator) * s3
            + (mp.mpf(self.c2.numerator) / self.c2.denominator) * s33
            + (mp.mpf(self.c3.numerator) / self.c3.denominator) * s99
        )

    def __repr__(self):
        parts = []
        for c, sym in [(self.c0, ""), (self.c1, "*sqrt(3)"), (self.c2, "*sqrt(33)"), (self.c3, "*sqrt(99)")]:
            if c != 0:
                parts.append(f"({c}){sym}")
        return " + ".join(parts) if parts else "0"


def verify_seven_point_witness():
    mp.mp.dps = 80
    # Note: Q(sqrt(3), sqrt(33)) = Q(sqrt(3), sqrt(11)) has degree 4 over Q because 3, 11, 33 are all non-squares in Q!
    # Therefore an element c0 + c1*sqrt(3) + c2*sqrt(33) + c3*sqrt(99) is 0 in R iff c0=c1=c2=c3=0!
    s3 = Q3_33(0, 1, 0, 0)
    a = Q3_33(Fraction(1, 2), 0, 0, 0)
    b = Q3_33(1, 0, Fraction(-1, 6), 0)
    two = Q3_33(2)
    three = Q3_33(3)
    four = Q3_33(4)
    zero = Q3_33(0)
    one = Q3_33(1)
    mone = Q3_33(-1)

    # Actual planar points (X, sqrt(3) * Y)
    raw = [
        (two, zero),
        (mone, one),
        (mone, mone),
        (two * a, two * b),
        (-a - three * b, a - b),
        (-a + three * b, -a - b),
        (zero, zero),
    ]
    pts = [(X, Y * s3) for X, Y in raw]

    # Verify 7 distinct points (exact)
    assert len({(p[0].key(), p[1].key()) for p in pts}) == 7

    # Also verify geometric description: two equilateral triangles centered at (0,0) plus (0,0)
    def dist2(P, Q):
        dx = P[0] - Q[0]
        dy = P[1] - Q[1]
        return dx * dx + dy * dy

    # Check outer triangle (0,1,2) is equilateral centered at (0,0)
    assert dist2(pts[0], pts[1]) == dist2(pts[1], pts[2]) == dist2(pts[2], pts[0])
    assert dist2(pts[0], pts[6]) == dist2(pts[1], pts[6]) == dist2(pts[2], pts[6])
    # Check inner triangle (3,4,5) is equilateral centered at (0,0)
    assert dist2(pts[3], pts[4]) == dist2(pts[4], pts[5]) == dist2(pts[5], pts[3])
    assert dist2(pts[3], pts[6]) == dist2(pts[4], pts[6]) == dist2(pts[5], pts[6])

    def det3(P, Q, R):
        return (Q[0] - P[0]) * (R[1] - P[1]) - (Q[1] - P[1]) * (R[0] - P[0])

    def det4(P, Q, R, S):
        rows = []
        for M in (Q, R, S):
            dx = M[0] - P[0]
            dy = M[1] - P[1]
            rows.append((dx, dy, dx * dx + dy * dy))
        (u0, u1, u2), (v0, v1, v2), (w0, w1, w2) = rows
        return (
            u0 * (v1 * w2 - v2 * w1)
            - u1 * (v0 * w2 - v2 * w0)
            + u2 * (v0 * w1 - v1 * w0)
        )

    radii_classes = defaultdict(list)
    for t in combinations(range(7), 3):
        P, Q, R = pts[t[0]], pts[t[1]], pts[t[2]]
        d3 = det3(P, Q, R)
        assert not d3.is_zero(), f"Collinear triple {t}!"
        r2 = (dist2(P, Q) * dist2(P, R) * dist2(Q, R)) / (four * d3 * d3)
        # Verify r2 actually lies in Q(sqrt(33)) (i.e. c1 == c3 == 0) and is strictly positive!
        assert r2.c1 == 0 and r2.c3 == 0
        assert r2.to_float() > 0
        radii_classes[r2].append(t)

    for q in combinations(range(7), 4):
        d4 = det4(*(pts[i] for i in q))
        assert not d4.is_zero(), f"Concyclic quadruple {q}!"

    distinct = sorted(radii_classes.keys(), key=lambda r: r.to_float())
    mults = [len(radii_classes[r]) for r in distinct]
    assert len(distinct) == 8
    assert sorted(mults) == [3, 3, 3, 3, 4, 4, 6, 9]

    rank_map = {r: idx for idx, r in enumerate(distinct)}
    word7 = "".join(
        str(rank_map[r])
        for t in combinations(range(7), 3)
        for r, ts in radii_classes.items()
        if t in ts
    )

    return {
        "n": 7,
        "field": "Q(sqrt(3), sqrt(33)) [degree 4 over Q, exact Fraction 4-tuples]",
        "distinct_points": 7,
        "checked_triples_direct_xy": 35,
        "checked_quads_direct_xy": 35,
        "distinct_radii": len(distinct),
        "multiplicities_increasing_radius": mults,
        "sorted_multiplicities": sorted(mults),
        "squared_radii_increasing": [str(r) for r in distinct],
        "ranked_word": word7,
    }


# =====================================================================
# 3. Prior-art sallerk witnesses (exact Fraction arithmetic)
# =====================================================================
def verify_sallerk_witnesses():
    sets = [
        [(0, 0), (0, 3), (1, 1), (2, 1)],
        [(0, 0), (0, 7), (2, 6), (4, 3), (6, 9)],
        [(0, 0), (0, 7), (2, 6), (4, 3), (6, 2), (6, 9)],
        [(0, 0), (0, 9), (2, 3), (3, 5), (6, 7), (7, 9), (9, 12)],
        [(0, 0), (2, 3), (3, 5), (3, 6), (6, 6), (6, 7), (7, 9), (9, 12)],
    ]
    out = []
    for pts in sets:
        n = len(pts)
        assert len(set(pts)) == n
        radii = set()
        for a, b, c in combinations(pts, 3):
            det = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            assert det != 0
            d = lambda p, q: (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
            radii.add(Fraction(d(a, b) * d(a, c) * d(b, c), 4 * det * det))
        for a, b, c, e in combinations(pts, 4):
            rows = [(p[0] - a[0], p[1] - a[1], (p[0] - a[0]) ** 2 + (p[1] - a[1]) ** 2) for p in (b, c, e)]
            (u0, u1, u2), (v0, v1, v2), (w0, w1, w2) = rows
            c4 = u0 * (v1 * w2 - v2 * w1) - u1 * (v0 * w2 - v2 * w0) + u2 * (v0 * w1 - v1 * w0)
            assert c4 != 0
        out.append({"n": n, "distinct_radii": len(radii)})
    assert [r["distinct_radii"] for r in out] == [1, 4, 6, 12, 16]
    return out


if __name__ == "__main__":
    res = {
        "six_point_witness": verify_six_point_witness(),
        "seven_point_witness": verify_seven_point_witness(),
        "sallerk_prior_witnesses": verify_sallerk_witnesses(),
    }
    print(json.dumps(res, indent=2))
