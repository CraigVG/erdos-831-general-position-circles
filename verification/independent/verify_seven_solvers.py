"""Independent verification of the seven-point solver stages:
1. All 26 six-colour seven-point words (100%) in Z3 and cvc5 via indep_smt.py.
2. Exact set equality of all 105,213 (word, mask_set) records produced by our
   independent verify_orient_join.cpp vs Lane C's seven-decisions.tsv.gz.
3. Independent cvc5 coverage audit of a random sample of certified 5-point
   orientation tables in oriented-certified.jsonl.gz via indep_smt.py.
4. Independent fixed-sign linear angle test (from scratch!) on all 4 'sign'
   words + a random sample of Stage-1 excluded words in BOTH Z3 and cvc5.
5. Independent FULL metric test (via indep_smt.py) on ALL 842 Stage-2 excluded
   words (100%) in BOTH Z3 and cvc5!
6. Full integrity audit of seven-decisions.tsv.gz & metric-recheck.jsonl.
"""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, permutations
from pathlib import Path
import argparse
import gzip
import json
import random
import z3

from indep_smt import build_indep_z3, perm_parity, solve_with_engine


def parse_mask_str(ms):
    uh, ul, vh, vl = [int(x, 16) for x in ms.split(",")]
    return ((uh << 64) | ul, (vh << 64) | vl)


# =====================================================================
# Independent fixed-sign linear angle checker (Stage 1)
# =====================================================================
T7 = list(combinations(range(7), 3))
Q7 = list(combinations(range(7), 4))
E7 = list(combinations(range(7), 2))
T7_IDX = {t: i for i, t in enumerate(T7)}
Q7_IDX = {q: 35 + i for i, q in enumerate(Q7)}


def get_sign_from_mask(used, val, tup):
    """Return +1, -1, or None for 3-tuple CCW orientation or 4-tuple lifted det (7 = N)."""
    p = perm_parity(tup)
    if len(tup) == 3:
        idx = T7_IDX[tuple(sorted(tup))]
        if not ((used >> idx) & 1):
            return None
        bit = (val >> idx) & 1
        return (1 if bit else -1) * (-1 if p else 1)
    elif len(tup) == 4:
        srt = tuple(sorted(tup))
        if srt[3] == 7:
            # det(a,b,c,N) = -ccw(a,b,c)
            idx = T7_IDX[srt[:3]]
            if not ((used >> idx) & 1):
                return None
            bit = (val >> idx) & 1
            return (-1 if bit else 1) * (-1 if p else 1)
        else:
            idx = Q7_IDX[srt]
            if not ((used >> idx) & 1):
                return None
            bit = (val >> idx) & 1
            return (1 if bit else -1) * (-1 if p else 1)
    raise ValueError(tup)


def check_stage1_fixed_indep(word, mask_str, engine, ms):
    used, val = parse_mask_str(mask_str)
    # 1. Check all 3-term Grassmann-Plucker sign relations on {0..7}
    for u, v in combinations(range(8), 2):
        rem = [x for x in range(8) if x != u and x != v]
        for a, b, c, d in combinations(rem, 4):
            s = [
                get_sign_from_mask(used, val, (u, v, a, b)),
                get_sign_from_mask(used, val, (u, v, c, d)),
                get_sign_from_mask(used, val, (u, v, a, c)),
                get_sign_from_mask(used, val, (u, v, b, d)),
                get_sign_from_mask(used, val, (u, v, a, d)),
                get_sign_from_mask(used, val, (u, v, b, c)),
            ]
            if None in s:
                continue
            terms = (s[0] * s[1], -s[2] * s[3], s[4] * s[5])
            if terms[0] == terms[1] == terms[2]:
                return "gp"

    S = z3.SolverFor("QF_LRA")
    D = {e: z3.Real(f"d_{e[0]}_{e[1]}") for e in E7}
    sqd = lambda a, b: D[(a, b) if a < b else (b, a)]
    for v in D.values():
        S.add(v > 0)

    ang = {}
    for t in T7:
        xs = []
        for v in t:
            a, b = [x for x in t if x != v]
            th = z3.Real(f"a_{v}_{a}_{b}")
            ang[(v, a, b)] = th
            S.add(th > 0, th < 1)
            xs.append(th)
        S.add(z3.Sum(xs) == 1)

    get_ang = lambda v, a, b: ang[(v, a, b) if a < b else (v, b, a)]

    # 2. Ray pencil angle-sum rules
    for v in range(7):
        others = [u for u in range(7) if u != v]
        for a, b, c in combinations(others, 3):
            s1 = get_sign_from_mask(used, val, (v, a, b))
            s2 = get_sign_from_mask(used, val, (v, b, c))
            s3 = get_sign_from_mask(used, val, (v, c, a))
            if None in (s1, s2, s3):
                continue
            x1, x2, x3 = get_ang(v, a, b), get_ang(v, b, c), get_ang(v, c, a)
            if s1 == s2 == s3:
                S.add(x1 + x2 + x3 == 2)
            elif s1 == s2:
                S.add(x1 + x2 == x3)
            elif s2 == s3:
                S.add(x2 + x3 == x1)
            else:
                S.add(x3 + x1 == x2)

    # 3. Common-chord acuteness + angle order inequalities
    acute_map = {}
    for i, j in E7:
        rem = [v for v in range(7) if v != i and v != j]
        for k, l in permutations(rem, 2):
            rk = int(word[T7_IDX[tuple(sorted((i, j, k)))]])
            rl = int(word[T7_IDX[tuple(sorted((i, j, l)))]])
            if rk < rl:
                continue
            s_inc = get_sign_from_mask(used, val, (i, j, k, l))
            s_ori = get_sign_from_mask(used, val, (i, j, l))
            if s_inc is None or s_ori is None:
                continue
            is_acute = (s_inc * s_ori) > 0
            key = (k, (i, j))
            if key in acute_map:
                if acute_map[key] != is_acute:
                    return "sign"
            else:
                acute_map[key] = is_acute
                th_k = get_ang(k, i, j)
                q_k = sqd(i, k) + sqd(j, k) - sqd(i, j)
                if is_acute:
                    S.add(2 * th_k < 1, q_k > 0)
                else:
                    S.add(2 * th_k > 1, q_k < 0)
            folded_k = get_ang(k, i, j) if is_acute else (1 - get_ang(k, i, j))
            th_l = get_ang(l, i, j)
            if rk > rl:
                S.add(folded_k < th_l, folded_k < 1 - th_l)
            else:
                s_inc2 = get_sign_from_mask(used, val, (i, j, l, k))
                s_ori2 = get_sign_from_mask(used, val, (i, j, k))
                if s_inc2 is not None and s_ori2 is not None:
                    l_acute = (s_inc2 * s_ori2) > 0
                    folded_l = th_l if l_acute else (1 - th_l)
                    S.add(folded_k == folded_l)

    return solve_with_engine(S, engine, ms)


def _job_six_col_7(args):
    word, engine, ms = args
    order = "".join(sorted(set(word)))
    S, _, _, _ = build_indep_z3(7, word, order)
    return (word, engine, solve_with_engine(S, engine, ms))


def _job_orient_audit(args):
    word, order, masks, ms = args
    S, _, ccw_var, inc_var = build_indep_z3(5, word, order)
    T5 = list(combinations(range(5), 3))
    Q5 = list(combinations(range(5), 4))
    bits = [ccw_var[t] for t in T5] + [inc_var[q] for q in Q5]
    for m in masks:
        S.add(z3.Or(*[(z3.Not(b) if ((m >> i) & 1) else b) for i, b in enumerate(bits)]))
    return (word, order, solve_with_engine(S, "cvc5", ms))


def _job_stage1(args):
    word, masks, ms = args
    rz = []
    rc = []
    for m in masks:
        r1 = check_stage1_fixed_indep(word, m, "z3", ms)
        r2 = check_stage1_fixed_indep(word, m, "cvc5", ms)
        rz.append(r1)
        rc.append(r2)
    z_exc = all(r in ("gp", "sign", "unsat") for r in rz)
    c_exc = all(r in ("gp", "sign", "unsat") for r in rc)
    return (word, z_exc, c_exc, rz, rc)


def _job_stage2(args):
    word, masks, engine, ms = args
    order = "".join(sorted(set(word)))
    res_list = []
    for m in masks:
        fm = None if m == "*" else parse_mask_str(m)
        S, _, _, _ = build_indep_z3(7, word, order, fixed_mask=fm)
        r = solve_with_engine(S, engine, ms)
        res_list.append(r)
        if r != "unsat":
            break
    return (word, engine, res_list)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--laneC", type=Path, required=True)
    ap.add_argument("--indep-masks", type=Path, required=True)
    ap.add_argument("--indep-seven6", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--orient-sample", type=int, default=2000)
    ap.add_argument("--stage1-sample", type=int, default=2000)
    ap.add_argument("--ms", type=int, default=30000)
    args = ap.parse_args()

    e = args.laneC / "evidence"
    out = {}

    # 1. Six-colour 7-point words (all 26)
    print("[1/5] Checking all 26 six-colour 7-point words in Z3 and cvc5...", flush=True)
    lane_s6 = set((e / "sevenfrom6.txt").read_text().split())
    indep_s6 = set(args.indep_seven6.read_text().split())
    assert len(lane_s6) == 26 and lane_s6 == indep_s6, (len(lane_s6), len(indep_s6))
    jobs = [(w, eng, args.ms) for w in sorted(indep_s6) for eng in ("z3", "cvc5")]
    s6_res = {"z3": {}, "cvc5": {}}
    with ProcessPoolExecutor(args.workers) as ex:
        for w, eng, r in ex.map(_job_six_col_7, jobs):
            s6_res[eng][w] = r
    assert all(v == "unsat" for v in s6_res["z3"].values())
    assert all(v == "unsat" for v in s6_res["cvc5"].values())
    out["six_colour_seven_point"] = {
        "exact_set_match_26": True,
        "z3_unsat": len(s6_res["z3"]),
        "cvc5_unsat": len(s6_res["cvc5"]),
    }
    print("  All 26/26 UNSAT in both Z3 and cvc5!", flush=True)

    # 2. Exact comparison of independent orientation join (105,213 words + exact mask sets)
    print("[2/5] Comparing independent orientation join against seven-decisions.tsv.gz...", flush=True)
    indep_map = {}
    with args.indep_masks.open() as f:
        for line in f:
            parts = line.split()
            w, ms = parts[0], frozenset(parts[1:])
            assert w not in indep_map
            indep_map[w] = ms

    lane_map = {}
    stage1_excluded = []
    stage1_sign_excluded = []
    stage2_excluded = []
    stage2_remaining = []
    mr = {(r["word"], r["engine"]): r for r in map(json.loads, (e / "metric-recheck.jsonl").open())}

    with gzip.open(e / "seven-decisions.tsv.gz", "rt") as f:
        for line in f:
            shard, row, a, b, x, y = line.rstrip("\n").split("\t")
            parts = row.split()
            w, ms = parts[0], parts[1:]
            assert w not in lane_map
            lane_map[w] = frozenset(ms)

            # Verify no hidden timeout treated as UNSAT!
            a_exc = (len(a) == len(ms) and all(c in "ugi" for c in a))
            b_exc = (len(b) == len(ms) and all(c in "ugi" for c in b))
            assert a_exc == b_exc, f"Stage 1 disagreement on {w}: {a} vs {b}"
            if a_exc:
                assert x == "-" and y == "-"
                if "i" in a or "i" in b:
                    stage1_sign_excluded.append((w, ms))
                else:
                    stage1_excluded.append((w, ms))
            else:
                x_exc = (len(x) == len(ms) and all(c == "u" for c in x))
                y_exc = (len(y) == len(ms) and all(c == "u" for c in y))
                # Check rechecks if only one solver excluded initially
                x_final = x_exc or ((w, "z3") in mr and mr[(w, "z3")]["statuses"] == ["unsat"] * len(ms))
                y_final = y_exc or ((w, "cvc5") in mr and mr[(w, "cvc5")]["statuses"] == ["unsat"] * len(ms))
                assert x_final == y_final, f"Unresolved Stage 2 disagreement on {w}"
                if x_final:
                    stage2_excluded.append((w, ms))
                else:
                    stage2_remaining.append((w, ms))

    assert len(lane_map) == 105213
    assert indep_map == lane_map, f"Mask map mismatch! indep={len(indep_map)} lane={len(lane_map)}"
    assert len(stage1_excluded) + len(stage1_sign_excluded) == 104364
    assert len(stage2_excluded) == 842
    assert len(stage2_remaining) == 7
    out["orientation_join_comparison"] = {
        "total_oriented_words": len(indep_map),
        "exact_word_and_mask_set_match_all_105213": True,
        "stage1_excluded_count": len(stage1_excluded) + len(stage1_sign_excluded),
        "stage1_sign_excluded_count": len(stage1_sign_excluded),
        "stage2_excluded_count": len(stage2_excluded),
        "stage2_remaining_count": len(stage2_remaining),
        "stage2_remaining_words": sorted(w for w, _ in stage2_remaining),
    }
    print("  EXACT 105,213/105,213 word & mask-set match with zero discrepancies!", flush=True)

    # 3. Independent cvc5 audit of random sample of oriented-certified.jsonl.gz
    print(f"[3/5] Auditing {args.orient_sample} random certified 5-pt orientation tables in cvc5...", flush=True)
    with gzip.open(e / "oriented-certified.jsonl.gz", "rt") as f:
        cert_rows = [json.loads(ln) for ln in f]
    restricted = [r for r in cert_rows if r["complete"]]
    rng = random.Random(8312026)
    sample_orient = rng.sample(restricted, min(args.orient_sample, len(restricted)))
    ojobs = [(r["word"], r["order"], r["masks"], args.ms) for r in sample_orient]
    o_unsat = 0
    o_non_unsat = []
    with ProcessPoolExecutor(args.workers) as ex:
        for w, o, r in ex.map(_job_orient_audit, ojobs):
            if r == "unsat":
                o_unsat += 1
            else:
                o_non_unsat.append((w, o, r))
    out["five_point_orientation_audit_sample"] = {
        "total_restricted": len(restricted),
        "sample_size": len(sample_orient),
        "indep_cvc5_unsat": o_unsat,
        "non_unsat": o_non_unsat,
    }
    print(f"  5-pt orientation sample: {o_unsat}/{len(sample_orient)} UNSAT (non-unsat: {len(o_non_unsat)})", flush=True)

    # 4. Stage 1 independent sample (all 4 'sign' + random sample of 'unsat')
    print(f"[4/5] Re-checking all {len(stage1_sign_excluded)} 'sign' + {args.stage1_sample} random Stage-1 words in Z3 & cvc5...", flush=True)
    sample_s1 = stage1_sign_excluded + rng.sample(stage1_excluded, min(args.stage1_sample, len(stage1_excluded)))
    s1_jobs = [(w, ms, args.ms) for w, ms in sample_s1]
    s1_z_ok = 0
    s1_c_ok = 0
    s1_fail = []
    with ProcessPoolExecutor(args.workers) as ex:
        for w, ze, ce, rz, rc in ex.map(_job_stage1, s1_jobs):
            if ze:
                s1_z_ok += 1
            if ce:
                s1_c_ok += 1
            if not (ze and ce):
                s1_fail.append({"word": w, "z3": rz, "cvc5": rc})
    out["stage1_independent_sample"] = {
        "checked_words": len(sample_s1),
        "includes_all_sign_excluded": len(stage1_sign_excluded),
        "indep_z3_excluded": s1_z_ok,
        "indep_cvc5_excluded": s1_c_ok,
        "failures": s1_fail,
    }
    print(f"  Stage-1 sample: Z3={s1_z_ok}/{len(sample_s1)}, cvc5={s1_c_ok}/{len(sample_s1)}", flush=True)

    # 5. Stage 2 independent verification of ALL 842 words (100%!) in BOTH Z3 and cvc5
    print(f"[5/5] Re-checking ALL {len(stage2_excluded)} Stage-2 words (100%) in BOTH Z3 and cvc5...", flush=True)
    s2_z_jobs = [(w, ms, "z3", 90000) for w, ms in stage2_excluded]
    s2_c_jobs = [(w, ms, "cvc5", 90000) for w, ms in stage2_excluded]
    s2_z = {}
    s2_c = {}
    with ProcessPoolExecutor(args.workers) as ex:
        for w, eng, rl in ex.map(_job_stage2, s2_z_jobs):
            s2_z[w] = rl
        for w, eng, rl in ex.map(_job_stage2, s2_c_jobs):
            s2_c[w] = rl

    s2_z_ok = sum(all(x == "unsat" for x in v) and len(v) == len(lane_map[w]) for w, v in s2_z.items())
    s2_c_ok = sum(all(x == "unsat" for x in v) and len(v) == len(lane_map[w]) for w, v in s2_c.items())
    s2_z_fail = {w: v for w, v in s2_z.items() if not (all(x == "unsat" for x in v) and len(v) == len(lane_map[w]))}
    s2_c_fail = {w: v for w, v in s2_c.items() if not (all(x == "unsat" for x in v) and len(v) == len(lane_map[w]))}
    out["stage2_independent_all_842"] = {
        "total_words": len(stage2_excluded),
        "indep_z3_excluded": s2_z_ok,
        "indep_cvc5_excluded": s2_c_ok,
        "z3_non_excluded": s2_z_fail,
        "cvc5_non_excluded": s2_c_fail,
    }
    print(f"  Stage-2 ALL 842: Z3={s2_z_ok}/842, cvc5={s2_c_ok}/842", flush=True)

    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
