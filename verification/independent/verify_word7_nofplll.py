"""Completely independent Singular characteristic-0 proof over Q for Word 7
(01235234645665434565656436645324210) using pure-Python exact Fraction LLL
(delta=99/100, verified det(U)=+/-1, ZERO fplll, ZERO work/laneC/ code).
"""
from fractions import Fraction
import json
import random
import time
import sympy as sp

import verify_final7_independent as vf


def lll99_reduce(slopes, remaining):
    d = len(slopes[0][1])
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
    delta = Fraction(99, 100)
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
    assert abs(U_mat.det()) == 1 and all(x.is_Integer for x in U_mat)
    tr = lambda v: tuple(int(x) for x in (U_mat * sp.Matrix(v)))
    return [(sg, tr(v)) for sg, v in slopes], [(sg, tr(v)) for sg, v in remaining], int(U_mat.det())


def main():
    vf.pure_python_unimodular_reduce = lll99_reduce
    w7 = "01235234645665434565656436645324210"
    pm = list(range(7))
    random.Random(5).shuffle(pm)
    wp = "".join(w7[vf.T7_IDX[tuple(sorted(pm[i] for i in t))]] for t in vf.T7)

    t0 = time.time()
    r = vf.verify_direction_word_indep(wp, timeout=180)
    dt = time.time() - t0
    assert len(r["branches"]) == 2 and all(b["result"] == "UNIT" for b in r["branches"]), r
    out = {
        "word": w7,
        "perm_seed": 5,
        "perm": pm,
        "perm_word": wp,
        "lll_delta": "99/100",
        "no_fplll": True,
        "elapsed_sec": round(dt, 2),
        "branches": r["branches"],
    }
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
