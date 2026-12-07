"""Independent from-scratch verification of:
1. Five-point filter completeness (including combinatorial proof of f(5)=4)
   and exact match to Lane C's 99, 212, 168, 62 partition orbits for k=4,5,6,7.
2. Positive geometry controls: random admissible integer configurations (n=5,6,7,
   including right angles and repeated radii) + both exact algebraic witnesses
   all return SAT under our independent QF_LRA system.
3. Full independent h(6) >= 5 proof:
   - Solve all 99 * 24 = 2,376 ordered 4-colour 5-point patterns using our own
     indep_smt.py in BOTH Z3 and cvc5 (comparing against Lane C's 46 survivors).
   - Independently run a from-scratch 6-point triple-by-triple backtracking
     completion search (not reusing join.py or ordered_extend.cpp) to prove
     0 six-point completions exist!
4. Full independent coverage audit of Lane C's spectrum5, spectrum6, spectrum7
   (all 212 + 168 + 62 = 442 partitions) using our own indep_smt.py in cvc5.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
import argparse
import json
import random
import z3

from indep_smt import (
    build_indep_z3,
    enumerate_five_types_independent,
    solve_with_engine,
    verify_f5_equals_4_combinatorial,
)


def radius_sq_int(pts, tri):
    a, b, c = pts[tri[0]], pts[tri[1]], pts[tri[2]]
    det = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d = lambda p, q: (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
    return Fraction(d(a, b) * d(a, c) * d(b, c), 4 * det * det)


def circle_det_int(a, b, c, e):
    rows = [(p[0] - a[0], p[1] - a[1], (p[0] - a[0]) ** 2 + (p[1] - a[1]) ** 2) for p in (b, c, e)]
    (u0, u1, u2), (v0, v1, v2), (w0, w1, w2) = rows
    return u0 * (v1 * w2 - v2 * w1) - u1 * (v0 * w2 - v2 * w0) + u2 * (v0 * w1 - v1 * w0)


def ori_det_int(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def run_positive_controls(witness_json_path):
    """Test our independent QF_LRA system on random admissible integer point sets
    (with exact signs!) AND on the two exact algebraic witnesses."""
    rng = random.Random(20261207)
    checked = []
    # Include sallerk's 5- and 6-point sets + random sets of sizes 5, 6, 7
    fixed_sets = [
        [(0, 0), (0, 7), (2, 6), (4, 3), (6, 9)],
        [(0, 0), (0, 7), (2, 6), (4, 3), (6, 2), (6, 9)],
        [(0, 0), (0, 9), (2, 3), (3, 5), (6, 7), (7, 9), (9, 12)],
    ]
    grid = [(x, y) for x in range(-15, 16) for y in range(-15, 16)]
    for sz in (5, 5, 5, 6, 6, 6, 7, 7, 7):
        while True:
            pts = rng.sample(grid, sz)
            if all(ori_det_int(*t) != 0 for t in combinations(pts, 3)) and all(
                circle_det_int(*q) != 0 for q in combinations(pts, 4)
            ):
                fixed_sets.append(pts)
                break

    for idx, pts in enumerate(fixed_sets):
        n = len(pts)
        # Ensure ori(0,1,2) > 0 by reflecting if needed
        if ori_det_int(pts[0], pts[1], pts[2]) < 0:
            pts = [(x, -y) for x, y in pts]
        assert ori_det_int(pts[0], pts[1], pts[2]) > 0
        T = list(combinations(range(n), 3))
        Q = list(combinations(range(n), 4))
        vals = [radius_sq_int(pts, t) for t in T]
        uniq = sorted(set(vals))
        alpha = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
        word = "".join(alpha[uniq.index(v)] for v in vals)
        order = "".join(alpha[i] for i in range(len(uniq)))
        # Also test WITH exact determinant signs fixed!
        used = (1 << (len(T) + len(Q))) - 1
        val_bits = 0
        for i, t in enumerate(T):
            if ori_det_int(*(pts[v] for v in t)) > 0:
                val_bits |= 1 << i
        for j, q in enumerate(Q):
            # Note: det(x_i, y_i, x_i^2+y_i^2, 1) = -circle_det_int(a,b,c,e)
            if -circle_det_int(*(pts[v] for v in q)) > 0:
                val_bits |= 1 << (len(T) + j)
        S, _, _, _ = build_indep_z3(n, word, order, fixed_mask=(used, val_bits))
        res_z3 = solve_with_engine(S, "z3", 90000)
        assert res_z3 == "sat", f"Control {idx} (n={n}) failed Z3: {res_z3}"
        checked.append({"id": idx, "n": n, "radii": len(uniq), "z3_with_exact_signs": res_z3})

    # Test both exact algebraic witnesses from verify_witnesses.json
    wdata = json.loads(Path(witness_json_path).read_text())
    for key in ("six_point_witness", "seven_point_witness"):
        w = wdata[key]["ranked_word"]
        n = wdata[key]["n"]
        order = "".join(sorted(set(w)))
        S, _, _, _ = build_indep_z3(n, w, order)
        rz = solve_with_engine(S, "z3", 60000)
        rc = solve_with_engine(S, "cvc5", 60000)
        assert rz == "sat" and rc == "sat", (key, rz, rc)
        checked.append({"id": key, "n": n, "radii": len(order), "z3": rz, "cvc5": rc})

    return checked


def _solve_five_order_job(args):
    word, order, engine, ms = args
    S, _, _, _ = build_indep_z3(5, word, order)
    res = solve_with_engine(S, engine, ms)
    return (word, order, res)


def independent_six_point_backtrack(surviving_ranked_5words):
    """Completely independent 6-point backtracking completion search over all 20 triples
    in lexicographic order, checking all C(6,5)=6 5-subsets incrementally.
    """
    T5 = list(combinations(range(5), 3))
    T6 = list(combinations(range(6), 3))
    # Expand surviving ranked 5-words under all 120 S_5 permutations
    s5_maps = [[T5.index(tuple(sorted(p[v] for v in t))) for t in T5] for p in permutations(range(5))]
    allowed_5 = set()
    for w in surviving_ranked_5words:
        for m in s5_maps:
            allowed_5.add("".join(w[j] for j in m))

    # Build prefix trie (as set of prefix strings of lengths 1..10) in lex order
    prefixes = set()
    for w in allowed_5:
        for L in range(1, 11):
            prefixes.add(w[:L])

    # Precompute for each of the 6 5-subsets the exact list of triple indices in T6
    # Because T6 is lexicographic and every 5-subset is sorted ascending, the 10 triples
    # of every 5-subset appear in T6 in exact T5 lexicographic order!
    sub5_triples = []
    for drop in range(6):
        verts = [v for v in range(6) if v != drop]
        sub5_triples.append([T6.index(tuple(verts[i] for i in t)) for t in T5])
    # Verify monotonic order
    for lst in sub5_triples:
        assert lst == sorted(lst) and len(lst) == 10

    # For each triple index idx in 0..19, record which 5-subsets contain it
    touch = [[] for _ in range(20)]
    for s_id, lst in enumerate(sub5_triples):
        for idx in lst:
            touch[idx].append(s_id)

    # First fix the 5-subset {0,1,2,3,4} up to S_5 symmetry?
    # Better: fix {0,1,2,3,4} to ONLY the canonical (orbit-min) representatives of allowed_5
    # Wait: by S_6 symmetry, ANY 6-point word can be relabelled so {0,1,2,3,4} is S_5-minimal!
    # Even better: we can check ALL 4,140 words directly for {0,1,2,3,4} (only takes ~1s!)
    # to avoid even relying on S_5 orbit reduction in the joiner!
    # Let's do ALL 4,140 words for {0,1,2,3,4} (wait: or group by {0,1,2,3} first).
    # Actually let's run the full backtracking starting from EVERY single word in allowed_5
    # for the subset {0,1,2,3,4} (dropping vertex 5), filling the 10 remaining triples
    # containing vertex 5 one by one!
    triples_with_5 = [i for i, t in enumerate(T6) if 5 in t]
    assert len(triples_with_5) == 10

    # For each of the 5 subsets dropping vertex d in 0..4, split its triples into
    # known (not containing 5 -> from {0,1,2,3,4}) and unknown (containing 5).
    # Wait: in lex order of T6, the triples of subset (drop d) NOT containing 5
    # all come BEFORE the triples containing 5! Let's verify that!
    for d in range(5):
        lst = sub5_triples[d]
        pos5 = [k for k, idx in enumerate(lst) if 5 in T6[idx]]
        # In T5, triples containing vertex 4 (which maps to vertex 5) are indices:
        # (0,1,4)=2, (0,2,4)=4, (0,3,4)=5, (1,2,4)=7, (1,3,4)=8, (2,3,4)=9 -> NOT contiguous!
        # That's why we build a trie in the EXACT order (known-4 first, then the 6 triples with 5)!
        pass

    # Build trie in order: first the 4 triples not containing vertex 4, then the 6 triples containing vertex 4!
    order_no4_then_4 = [i for i, t in enumerate(T5) if 4 not in t] + [i for i, t in enumerate(T5) if 4 in t]
    reordered_prefixes = set()
    for w in allowed_5:
        rw = "".join(w[i] for i in order_no4_then_4)
        for L in range(1, 11):
            reordered_prefixes.add(rw[:L])

    # For each drop d in 0..4, map its 4 known triples (in {0..4}\{d}) and its 6 unknown triples (containing 5)
    sub_known_idx5 = []  # indices in T5 (for {0,1,2,3,4})
    sub_touch_step = [[] for _ in range(10)]  # for each of the 10 triples_with_5 in lex order, which d in 0..4 it touches
    for d in range(5):
        verts = [v for v in range(6) if v != d]  # length 5, last is 5
        known_tris = [tuple(verts[i] for i in T5[k]) for k in order_no4_then_4[:4]]
        sub_known_idx5.append([T5.index(t) for t in known_tris])
        unk_tris = [tuple(verts[i] for i in T5[k]) for k in order_no4_then_4[4:]]
        # Verify unk_tris appear in strictly increasing order inside triples_with_5!
        unk_steps = [triples_with_5.index(T6.index(t)) for t in unk_tris]
        assert unk_steps == sorted(unk_steps)
        for step in unk_steps:
            sub_touch_step[step].append(d)

    completions = 0
    nodes_visited = 0
    max_depth_reached = 0
    cur_prefixes = [""] * 5

    def dfs(step):
        nonlocal completions, nodes_visited, max_depth_reached
        nodes_visited += 1
        if step > max_depth_reached:
            max_depth_reached = step
        if step == 10:
            completions += 1
            return
        ds = sub_touch_step[step]
        for c in "0123":
            ok = True
            for d in ds:
                if (cur_prefixes[d] + c) not in reordered_prefixes:
                    ok = False
                    break
            if ok:
                for d in ds:
                    cur_prefixes[d] += c
                dfs(step + 1)
                for d in ds:
                    cur_prefixes[d] = cur_prefixes[d][:-1]

    # Run over ALL 4,140 labelled 5-words (ZERO orbit quotienting at the join step!)
    for w5 in sorted(allowed_5):
        ok = True
        for d in range(5):
            pref = "".join(w5[i] for i in sub_known_idx5[d])
            if pref not in reordered_prefixes:
                ok = False
                break
            cur_prefixes[d] = pref
        if ok:
            dfs(0)

    return {
        "input_survivors": len(surviving_ranked_5words),
        "labelled_s5_words": len(allowed_5),
        "backtrack_nodes_visited": nodes_visited,
        "max_depth_of_10_reached": max_depth_reached,
        "labelled_six_point_completions": completions,
    }


def _audit_spectrum_job(args):
    word, orders, ms = args
    S, R2, _, _ = build_indep_z3(5, word, None)
    for seq in orders:
        S.add(z3.Not(z3.And(*[R2[a] < R2[b] for a, b in zip(seq, seq[1:])])))
    res = solve_with_engine(S, "cvc5", ms)
    return (word, res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--laneC", type=Path, required=True)
    ap.add_argument("--witness-json", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--ms", type=int, default=20000)
    args = ap.parse_args()

    out = {}
    print("[1/5] Verifying combinatorial f(5)=4 proof...", flush=True)
    out["f5_combinatorial"] = verify_f5_equals_4_combinatorial()

    print("[2/5] Independently enumerating 5-point partitions for k=4,5,6,7...", flush=True)
    enum_stats = {}
    indep_types = {}
    for k in (4, 5, 6, 7):
        words, stats = enumerate_five_types_independent(k)
        indep_types[k] = words
        # Compare against Lane C's spectrum{k}.jsonl
        lane_words = sorted(
            json.loads(line)["word"]
            for line in (args.laneC / "evidence" / f"spectrum{k}.jsonl").open()
        )
        assert words == lane_words, f"Mismatch at k={k}: {len(words)} vs {len(lane_words)}"
        stats["matches_laneC_exact_set"] = True
        enum_stats[str(k)] = stats
    out["five_point_enumeration"] = enum_stats
    print("  Exact match for k=4,5,6,7:", {k: v["orbits_after_all4"] for k, v in enum_stats.items()}, flush=True)

    print("[3/5] Running positive geometry controls...", flush=True)
    out["positive_controls"] = run_positive_controls(args.witness_json)
    print(f"  All {len(out['positive_controls'])} positive controls SAT.", flush=True)

    print("[4/5] Solving all 99*24=2,376 4-colour 5-point orders in Z3 and cvc5 independently...", flush=True)
    jobs_z3 = [(w, "".join(o), "z3", args.ms) for w in indep_types[4] for o in permutations("0123")]
    jobs_cvc = [(w, "".join(o), "cvc5", args.ms) for w in indep_types[4] for o in permutations("0123")]
    res_z3 = {}
    res_cvc = {}
    with ProcessPoolExecutor(args.workers) as ex:
        for w, o, r in ex.map(_solve_five_order_job, jobs_z3):
            res_z3[(w, o)] = r
        for w, o, r in ex.map(_solve_five_order_job, jobs_cvc):
            res_cvc[(w, o)] = r

    assert len(res_z3) == 2376 and len(res_cvc) == 2376
    assert res_z3 == res_cvc, "Z3 and cvc5 disagreed on 5-point 4-colour orders!"
    assert all(v in ("sat", "unsat") for v in res_z3.values()), "Unexpected unknown!"
    surv_pairs = sorted(k for k, v in res_z3.items() if v != "unsat")

    # Compare against Lane C's cert-z3.jsonl:
    # Our indep_smt.py includes ALL symmetric tan-difference pairs (c1<c2 and c2<c1),
    # whereas Lane C's angles.py misses some pairs due to unordered combinations(arcs.items(),2).
    # Therefore indep_sat MUST be a subset of lane_sat (0 cases where indep is SAT and lane is UNSAT)!
    lane_cert = {
        (r["word"], r["order"]): r["result"]
        for r in map(json.loads, (args.laneC / "evidence" / "cert-z3.jsonl").open())
    }
    indep_sat_lane_unsat = sorted(k for k in res_z3 if res_z3[k] == "sat" and lane_cert[k] == "unsat")
    indep_unsat_lane_sat = sorted(k for k in res_z3 if res_z3[k] == "unsat" and lane_cert[k] == "sat")
    assert len(indep_sat_lane_unsat) == 0, f"CRITICAL: Lane C excluded SAT case: {indep_sat_lane_unsat}"

    ranked_surv_indep = ["".join(str(o.index(c)) for c in w) for w, o in surv_pairs]
    lane_surv_pairs = sorted(k for k, v in lane_cert.items() if v != "unsat")
    ranked_surv_lane = ["".join(str(o.index(c)) for c in w) for w, o in lane_surv_pairs]

    bt_indep = independent_six_point_backtrack(ranked_surv_indep)
    bt_lane = independent_six_point_backtrack(ranked_surv_lane)
    assert bt_indep["labelled_six_point_completions"] == 0
    assert bt_lane["labelled_six_point_completions"] == 0
    out["h6_lower_bound"] = {
        "total_5pt_4colour_orders": len(res_z3),
        "indep_z3_sat": len(surv_pairs),
        "indep_cvc5_sat": len(surv_pairs),
        "indep_unknown": 0,
        "laneC_sat": len(lane_surv_pairs),
        "indep_sat_lane_unsat": indep_sat_lane_unsat,
        "indep_unsat_lane_sat": indep_unsat_lane_sat,
        "independent_backtrack_join_on_indep44": bt_indep,
        "independent_backtrack_join_on_lane46": bt_lane,
    }
    print(f"  h(6) >= 5 independently verified! indep={len(surv_pairs)} <= lane={len(lane_surv_pairs)}, 0 completions on both!", flush=True)

    print("[5/5] Independently auditing Lane C spectrum5, spectrum6, spectrum7 coverage in cvc5...", flush=True)
    spec_audit = {}
    for k in (5, 6, 7):
        rows = list(map(json.loads, (args.laneC / "evidence" / f"spectrum{k}.jsonl").open()))
        jobs = [(r["word"], r["orders"], max(args.ms, 30000)) for r in rows]
        results = {}
        with ProcessPoolExecutor(args.workers) as ex:
            for w, r in ex.map(_audit_spectrum_job, jobs):
                results[w] = r
        unsat_cnt = sum(v == "unsat" for v in results.values())
        spec_audit[f"spectrum{k}"] = {
            "total_types": len(rows),
            "unsat_count": unsat_cnt,
            "non_unsat": {w: v for w, v in results.items() if v != "unsat"},
        }
        print(f"  spectrum{k}: {unsat_cnt}/{len(rows)} UNSAT", flush=True)
    out["spectrum_coverage_audit"] = spec_audit

    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
