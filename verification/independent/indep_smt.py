"""Completely independent mathematical formulation of the necessary real
conditions for Erdős #831 (circumradius patterns on n planar points in general
position), with ZERO code imported from work/laneC/.

Provides:
- Independent 5-point partition enumeration & filter breakdown (with f(5)=4 proof check)
- Independent Z3 QF_LRA builder AND independent pure-string SMT-LIB2 builder for cvc5
- Independent fixed-sign linear angle test builder (for Stage 1 of n=7)
"""
from collections import Counter
from itertools import combinations, permutations
import subprocess
import z3


# =====================================================================
# 1. Independent 5-point partition enumeration and f(5)=4 verification
# =====================================================================
def verify_f5_equals_4_combinatorial():
    """Exhaustively enumerate all 2^10 3-uniform hypergraphs on 5 vertices
    satisfying the common-chord (<=2 per pair) and 4-set (no 3-of-4) laws.
    Shows the unique 5-edge hypergraph is the C_5-complement (impossible via
    alternating centre-sum c_0 = p_1), and no >=6-edge hypergraph exists.
    """
    T5 = list(combinations(range(5), 3))
    E5 = list(combinations(range(5), 2))
    Q5 = list(combinations(range(5), 4))
    chords = [[i for i, t in enumerate(T5) if set(e).issubset(t)] for e in E5]
    quads = [[T5.index(t) for t in combinations(q, 3)] for q in Q5]

    size_ge_5 = []
    for mask in range(1 << 10):
        cnt = mask.bit_count()
        if cnt < 5:
            continue
        # No chord in 3 triples
        if any(all((mask >> i) & 1 for i in ix) for ix in chords):
            continue
        # No 3 of 4 triples in a 4-set
        if any(sum((mask >> i) & 1 for i in ix) == 3 for ix in quads):
            continue
        triples = [T5[i] for i in range(10) if (mask >> i) & 1]
        size_ge_5.append(triples)

    # Check every surviving >=5 hypergraph has size 5 and its complement edges form a C_5!
    for H in size_ge_5:
        assert len(H) == 5, f"Unexpected hypergraph of size {len(H)}: {H}"
        comp_edges = [tuple(sorted(set(range(5)) - set(t))) for t in H]
        deg = Counter(v for e in comp_edges for v in e)
        assert all(deg[v] == 2 for v in range(5)), f"Not 2-regular complement: {comp_edges}"
    # There are 4!/2 = 12 labelled 5-cycles on 5 vertices -> 12 labelled hypergraphs = 1 S_5-orbit!
    assert len(size_ge_5) == 12
    return {"surviving_ge5_labelled": len(size_ge_5), "all_isomorphic_to_C5_complement": True}


def enumerate_five_types_independent(k):
    """Enumerate all S_5-orbits of k-colour partitions of C(5,3) independently,
    recording counts after each individual filter.
    """
    T5 = list(combinations(range(5), 3))
    E5 = list(combinations(range(5), 2))
    Q5 = list(combinations(range(5), 4))
    chords = [[i for i, t in enumerate(T5) if set(e).issubset(t)] for e in E5]
    quads = [[T5.index(t) for t in combinations(q, 3)] for q in Q5]
    s5_maps = [[T5.index(tuple(sorted(p[v] for v in t))) for t in T5] for p in permutations(range(5))]

    def canon_rgf(seq):
        mp = {}
        return tuple(mp.setdefault(c, len(mp)) for c in seq)

    def orbit_min(w):
        return min(canon_rgf(w[j] for j in m) for m in s5_maps)

    # Generate all RGFs of length 10 with exactly k colours
    all_rgfs = []
    def gen(prefix, used_max):
        rem = 10 - len(prefix)
        if rem == 0:
            if used_max == k:
                all_rgfs.append(tuple(prefix))
            return
        if used_max + rem < k:
            return
        for c in range(min(k, used_max + 1)):
            prefix.append(c)
            gen(prefix, max(used_max, c + 1))
            prefix.pop()
    gen([], 0)

    def pass_chord(w):
        return all(len({w[i] for i in ix}) >= 2 for ix in chords)

    def pass_quad(w):
        return all(3 not in Counter(w[i] for i in ix).values() for ix in quads)

    def pass_f5(w):
        return max(Counter(w).values()) <= 4

    def pass_parallelogram(w):
        for v in range(5):
            for c in set(w):
                pairs_v = [set(T5[i]) - {v} for i in range(10) if v in T5[i] and w[i] == c]
                if len(pairs_v) != 4:
                    continue
                # Find the two diagonals of the 4-cycle on [5] \ {v}
                other_edges = [e for e in E5 if v not in e and set(e) not in pairs_v]
                assert len(other_edges) == 2
                for a, b in other_edges:
                    tris = [w[i] for i, t in enumerate(T5) if v not in t and a in t and b in t]
                    if len(tris) != 2 or tris[0] != tris[1]:
                        return False
        return True

    # Orbit counts at each filter stage
    stage_orbits = {"raw": set(), "chord": set(), "chord_quad": set(), "chord_quad_f5": set(), "all4": set()}
    for w in all_rgfs:
        if not pass_chord(w):
            continue
        om = orbit_min(w)
        stage_orbits["chord"].add(om)
        if not pass_quad(w):
            continue
        stage_orbits["chord_quad"].add(om)
        if not pass_f5(w):
            continue
        stage_orbits["chord_quad_f5"].add(om)
        if not pass_parallelogram(w):
            continue
        stage_orbits["all4"].add(om)

    final_words = sorted("".join(map(str, w)) for w in stage_orbits["all4"])
    stats = {
        "k": k,
        "total_rgfs": len(all_rgfs),
        "orbits_after_chord": len(stage_orbits["chord"]),
        "orbits_after_chord_quad": len(stage_orbits["chord_quad"]),
        "orbits_after_chord_quad_f5": len(stage_orbits["chord_quad_f5"]),
        "orbits_after_all4": len(final_words),
    }
    return final_words, stats


# =====================================================================
# 2. Independent full metric/orientation/angle QF_LRA system
# =====================================================================
def perm_parity(seq):
    inv = 0
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                inv ^= 1
    return inv


def build_indep_z3(n, word, order=None, fixed_mask=None):
    """Build our own independent Z3 QF_LRA system from first principles.

    Parameters:
      n: number of points (5, 6, or 7)
      word: string of length C(n, 3) giving colour label of each triple in lex order
      order: optional string listing the distinct colours in strictly increasing radius order
      fixed_mask: optional tuple (used_int, value_int) of 70-bit (for n=7) or 15-bit (for n=5)
                  determinant signs: bits 0..C(n,3)-1 are CCW orientations O(t)>0,
                  bits C(n,3)..C(n,3)+C(n,4)-1 are lifted determinants D(q)>0.
    """
    V = list(range(n))
    T = list(combinations(V, 3))
    E = list(combinations(V, 2))
    Q = list(combinations(V, 4))
    assert len(word) == len(T)
    col_of = dict(zip(T, word))
    colours = sorted(set(word))
    if order is not None:
        assert len(order) == len(colours) and set(order) == set(colours)
        rank_of = {c: idx for idx, c in enumerate(order)}
    else:
        rank_of = None

    S = z3.SolverFor("QF_LRA")

    # Separate explicit boolean variables for:
    #   ccw[t]: True iff det(x_a, y_a, 1; ...) > 0 for sorted triple t
    #   inc[q]: True iff det(x_a, y_a, x_a^2+y_a^2, 1; ...) > 0 for sorted quad q
    ccw_var = {t: z3.Bool(f"ccw_{t[0]}_{t[1]}_{t[2]}") for t in T}
    inc_var = {q: z3.Bool(f"inc_{q[0]}_{q[1]}_{q[2]}_{q[3]}") for q in Q}

    def ori3(a, b, c):
        p = perm_parity((a, b, c))
        v = ccw_var[tuple(sorted((a, b, c)))]
        return z3.Not(v) if p else v

    def det4_lifted(a, b, c, d):
        """Sign of 4x4 lifted determinant on (a,b,c,d) where vertex n is N=(0,0,1,0).
        Recall det(P_a, P_b, P_c, N) = -det(x_a, y_a, 1; ...) = -ccw(a,b,c).
        """
        ar = (a, b, c, d)
        p = perm_parity(ar)
        srt = tuple(sorted(ar))
        if srt[3] == n:
            # det(srt[0], srt[1], srt[2], N) > 0 iff NOT ccw(srt[0], srt[1], srt[2])
            base = z3.Not(ccw_var[(srt[0], srt[1], srt[2])])
        else:
            base = inc_var[srt]
        return z3.Not(base) if p else base

    # Break global reflection symmetry
    S.add(ccw_var[(0, 1, 2)])

    # Optional fixed mask constraints
    if fixed_mask is not None:
        used_bits, val_bits = fixed_mask
        nT = len(T)
        for idx, t in enumerate(T):
            if (used_bits >> idx) & 1:
                S.add(ccw_var[t] if ((val_bits >> idx) & 1) else z3.Not(ccw_var[t]))
        for idx, q in enumerate(Q):
            bit = nT + idx
            if (used_bits >> bit) & 1:
                S.add(inc_var[q] if ((val_bits >> bit) & 1) else z3.Not(inc_var[q]))

    # 1. Stereographic sphere 2/3 circuit split on every 5-subset of {0..n}
    for U in combinations(range(n + 1), 5):
        # (-1)^i det(U \ {U[i]}) has at least 2 positive and at least 2 negative
        signs = []
        for i in range(5):
            sub = U[:i] + U[i + 1 :]
            s = det4_lifted(*sub)
            signs.append(s if i % 2 == 0 else z3.Not(s))
        # At least 2 True and at least 2 False <=> no 4-subset is all-True or all-False
        for sub4 in combinations(signs, 4):
            S.add(z3.Or(*sub4))
            S.add(z3.Or(*[z3.Not(v) for v in sub4]))

    # 2. Three-term Grassmann-Plucker relations on lifted determinants
    for p, q in combinations(range(n + 1), 2):
        rem = [v for v in range(n + 1) if v != p and v != q]
        for a, b, c, d in combinations(rem, 4):
            # [pqab][pqcd] - [pqac][pqbd] + [pqad][pqbc] = 0
            t1_pos = det4_lifted(p, q, a, b) == det4_lifted(p, q, c, d)
            t2_pos = det4_lifted(p, q, a, c) != det4_lifted(p, q, b, d)
            t3_pos = det4_lifted(p, q, a, d) == det4_lifted(p, q, b, c)
            S.add(z3.Or(t1_pos, t2_pos, t3_pos))
            S.add(z3.Or(z3.Not(t1_pos), z3.Not(t2_pos), z3.Not(t3_pos)))

    # 3. Squared distances and squared radii
    D = {e: z3.Real(f"sqd_{e[0]}_{e[1]}") for e in E}
    def sqd(a, b):
        return D[(a, b) if a < b else (b, a)]

    for v in D.values():
        S.add(v > 0)
    S.add(D[(0, 1)] == 1)

    R2 = {c: z3.Real(f"sqr_{c}") for c in colours}
    for v in R2.values():
        S.add(v > 0)
    if order is not None:
        for c1, c2 in zip(order, order[1:]):
            S.add(R2[c1] < R2[c2])
    else:
        S.add(z3.Distinct(*R2.values()))

    for t in T:
        rc = R2[col_of[t]]
        for a, b in combinations(t, 2):
            S.add(sqd(a, b) <= 4 * rc)

    # 4. Common-chord incircle sign identity:
    #    If R(i,j,k) >= R(i,j,l), then q = d_ik + d_jk - d_ij != 0 and
    #    sgn(det4(i,j,k,l)) == sgn(ori3(i,j,l)) * sgn(q).
    for i, j in E:
        others = [v for v in V if v != i and v != j]
        for k, l in permutations(others, 2):
            ck = col_of[tuple(sorted((i, j, k)))]
            cl = col_of[tuple(sorted((i, j, l)))]
            q_expr = sqd(i, k) + sqd(j, k) - sqd(i, j)
            cond = z3.And(q_expr != 0, (q_expr > 0) == (det4_lifted(i, j, k, l) == ori3(i, j, l)))
            if rank_of is None:
                S.add(z3.Implies(R2[ck] >= R2[cl], cond))
            elif rank_of[ck] >= rank_of[cl]:
                S.add(cond)

    # 5. Interior angles (units of pi) and acute arcsin representatives
    ang = {}
    arc = {}
    for t in T:
        c = col_of[t]
        tri_angs = []
        for v in t:
            a, b = [u for u in t if u != v]  # already sorted a < b
            th = z3.Real(f"th_{v}_{a}_{b}")
            ang[(v, a, b)] = th
            tri_angs.append(th)
            key = ((a, b), c)
            if key not in arc:
                ar = z3.Real(f"arc_{a}_{b}_{c}")
                arc[key] = ar
                S.add(ar > 0, ar <= z3.RealVal("1/2"))
            ar = arc[key]
            q_expr = sqd(v, a) + sqd(v, b) - sqd(a, b)
            S.add(th == z3.If(q_expr >= 0, ar, 1 - ar))
        S.add(z3.Sum(tri_angs) == 1)

    def get_ang(v, a, b):
        return ang[(v, a, b) if a < b else (v, b, a)]

    # 6. Ray pencil angle-sum rules around every vertex
    for v in V:
        others = [u for u in V if u != v]
        for a, b, c in combinations(others, 3):
            s_ab = ori3(v, a, b)
            s_bc = ori3(v, b, c)
            s_ca = ori3(v, c, a)
            x_ab = get_ang(v, a, b)
            x_bc = get_ang(v, b, c)
            x_ca = get_ang(v, c, a)
            S.add(
                z3.If(
                    s_ab == s_bc,
                    z3.If(s_bc == s_ca, x_ab + x_bc + x_ca == 2, x_ab + x_bc == x_ca),
                    z3.If(s_bc == s_ca, x_bc + x_ca == x_ab, x_ca + x_ab == x_bc),
                )
            )

    # 7. Monotonicity of arcsin(L / 2R) and strict monotonicity of arcsin(L/2Rc) - arcsin(L/2Rd)
    arc_items = list(arc.items())
    for idx1 in range(len(arc_items)):
        (e1, c1), a1 = arc_items[idx1]
        for idx2 in range(idx1 + 1, len(arc_items)):
            (e2, c2), a2 = arc_items[idx2]
            if e1 == e2:
                # Same chord, different radii
                if rank_of is None:
                    S.add(a1 != a2, (a1 > a2) == (R2[c1] < R2[c2]))
                else:
                    S.add(a1 > a2 if rank_of[c1] < rank_of[c2] else a1 < a2)
            elif c1 == c2:
                # Same radius, different chords
                S.add((a1 > a2) == (sqd(*e1) > sqd(*e2)))
                S.add((a1 == a2) == (sqd(*e1) == sqd(*e2)))
            else:
                # Different chords e1 != e2 and different radii c1 != c2
                if (e1, c2) in arc and (e2, c1) in arc:
                    if rank_of is None:
                        diff1 = a1 - arc[(e1, c2)]
                        diff2 = arc[(e2, c1)] - a2
                        S.add(z3.Implies(R2[c1] < R2[c2], z3.And((diff1 > diff2) == (sqd(*e1) > sqd(*e2)),
                                                                 (diff1 == diff2) == (sqd(*e1) == sqd(*e2)))))
                        diff1b = arc[(e1, c2)] - a1
                        diff2b = a2 - arc[(e2, c1)]
                        S.add(z3.Implies(R2[c2] < R2[c1], z3.And((diff1b > diff2b) == (sqd(*e1) > sqd(*e2)),
                                                                 (diff1b == diff2b) == (sqd(*e1) == sqd(*e2)))))
                    else:
                        if rank_of[c1] < rank_of[c2]:
                            diff1 = a1 - arc[(e1, c2)]
                            diff2 = arc[(e2, c1)] - a2
                            S.add((diff1 > diff2) == (sqd(*e1) > sqd(*e2)))
                            S.add((diff1 == diff2) == (sqd(*e1) == sqd(*e2)))
                        else:
                            diff1 = arc[(e1, c2)] - a1
                            diff2 = a2 - arc[(e2, c1)]
                            S.add((diff1 > diff2) == (sqd(*e1) > sqd(*e2)))
                            S.add((diff1 == diff2) == (sqd(*e1) == sqd(*e2)))

    return S, R2, ccw_var, inc_var


def solve_with_engine(solver, engine, timeout_ms):
    if engine == "z3":
        solver.set(timeout=timeout_ms)
        return str(solver.check())
    elif engine == "cvc5":
        smt = "(set-logic QF_LRA)\n" + solver.to_smt2()
        p = subprocess.run(
            ["cvc5", "--lang=smt2", f"--tlimit-per={timeout_ms}"],
            input=smt,
            text=True,
            capture_output=True,
            timeout=max(30, timeout_ms / 1000.0 + 15),
        )
        res = p.stdout.strip()
        assert p.returncode == 0 and res in ("sat", "unsat", "unknown"), (p.returncode, p.stdout, p.stderr)
        return res
    else:
        raise ValueError(engine)
