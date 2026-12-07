"""Independent 100% verification of ALL 104,364 Stage-1 excluded 7-point words
using an independent incremental cvc5 QF_LRA encoding (zero code reused from work/laneC/).
"""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, permutations
from pathlib import Path
import argparse
import gzip
import json
import subprocess
import time

T7 = list(combinations(range(7), 3))
Q7 = list(combinations(range(7), 4))
E7 = list(combinations(range(7), 2))
T7_IDX = {t: i for i, t in enumerate(T7)}
Q7_IDX = {q: 35 + i for i, q in enumerate(Q7)}


def parity(seq):
    inv = 0
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                inv ^= 1
    return inv


def sign_spec(tup):
    p = parity(tup)
    if len(tup) == 3:
        return T7_IDX[tuple(sorted(tup))], p
    srt = tuple(sorted(tup))
    if srt[3] == 7:
        return T7_IDX[srt[:3]], 1 - p
    return Q7_IDX[srt], p


def v_dist(a, b):
    return f"sqd_{a}_{b}" if a < b else f"sqd_{b}_{a}"


def v_ang(v, a, b):
    return f"ang_{v}_{a}_{b}" if a < b else f"ang_{v}_{b}_{a}"


GP_SPECS = [
    [sign_spec((u, v, p, q)) for p, q in ((a, b), (c, d), (a, c), (b, d), (a, d), (b, c))]
    for u, v in combinations(range(8), 2)
    for a, b, c, d in combinations([x for x in range(8) if x != u and x != v], 4)
]

PENCIL_SPECS = [
    (
        sign_spec((v, a, b)),
        sign_spec((v, b, c)),
        sign_spec((v, c, a)),
        v_ang(v, a, b),
        v_ang(v, b, c),
        v_ang(v, c, a),
    )
    for v in range(7)
    for a, b, c in combinations([x for x in range(7) if x != v], 3)
]

CHORD_SPECS = [
    (
        T7_IDX[tuple(sorted((i, j, k)))],
        T7_IDX[tuple(sorted((i, j, l)))],
        sign_spec((i, j, k, l)),
        sign_spec((i, j, l)),
        sign_spec((i, j, k)),
        (k, i, j),
        v_ang(k, i, j),
        v_ang(l, i, j),
        v_dist(i, k),
        v_dist(j, k),
        v_dist(i, j),
    )
    for i, j in E7
    for k, l in permutations([x for x in range(7) if x != i and x != j], 2)
]


def header_smt():
    lines = ["(set-logic QF_LRA)"]
    for a, b in E7:
        nm = v_dist(a, b)
        lines.append(f"(declare-const {nm} Real)")
        lines.append(f"(assert (> {nm} 0))")
    for t in T7:
        names = []
        for v in t:
            a, b = [x for x in t if x != v]
            nm = v_ang(v, a, b)
            names.append(nm)
            lines.append(f"(declare-const {nm} Real)")
            lines.append(f"(assert (> {nm} 0))")
            lines.append(f"(assert (< {nm} 1))")
        lines.append(f"(assert (= (+ {names[0]} {names[1]} {names[2]}) 1))")
    return "\n".join(lines) + "\n"


HEADER = header_smt()


def build_mask_assertions(word, mask_str):
    uh, ul, vh, vl = [int(x, 16) for x in mask_str.split(",")]
    used = (uh << 64) | ul
    val = (vh << 64) | vl

    def get(spec):
        idx, flip = spec
        if not ((used >> idx) & 1):
            return None
        return ((val >> idx) & 1) ^ flip

    for gp in GP_SPECS:
        s = [get(x) for x in gp]
        if None in s:
            continue
        t1 = s[0] ^ s[1]
        t2 = 1 ^ s[2] ^ s[3]
        t3 = s[4] ^ s[5]
        if t1 == t2 == t3:
            return "gp", None

    asserts = []
    for sp1, sp2, sp3, a1, a2, a3 in PENCIL_SPECS:
        s1, s2, s3 = get(sp1), get(sp2), get(sp3)
        if None in (s1, s2, s3):
            continue
        if s1 == s2 == s3:
            asserts.append(f"(assert (= (+ {a1} {a2} {a3}) 2))")
        elif s1 == s2:
            asserts.append(f"(assert (= (+ {a1} {a2}) {a3}))")
        elif s2 == s3:
            asserts.append(f"(assert (= (+ {a2} {a3}) {a1}))")
        else:
            asserts.append(f"(assert (= (+ {a3} {a1}) {a2}))")

    seen_acute = {}
    for tk, tl, s_inc_sp, s_ol_sp, s_ok_sp, key, ak, al, dik, djk, dij in CHORD_SPECS:
        ck, cl = word[tk], word[tl]
        if ck < cl:
            continue
        si = get(s_inc_sp)
        so = get(s_ol_sp)
        if si is None or so is None:
            continue
        acute = si == so
        if key in seen_acute:
            if seen_acute[key] != acute:
                return "sign", None
        else:
            seen_acute[key] = acute
            if acute:
                asserts.append(f"(assert (< (* 2 {ak}) 1))")
                asserts.append(f"(assert (> (+ {dik} {djk}) {dij}))")
            else:
                asserts.append(f"(assert (> (* 2 {ak}) 1))")
                asserts.append(f"(assert (< (+ {dik} {djk}) {dij}))")
        folded_k = ak if acute else f"(- 1 {ak})"
        if ck > cl:
            asserts.append(f"(assert (< {folded_k} {al}))")
            asserts.append(f"(assert (< {folded_k} (- 1 {al})))")
        else:
            sk = get(s_ok_sp)
            if sk is not None:
                l_acute = (1 - si) == sk
                folded_l = al if l_acute else f"(- 1 {al})"
                asserts.append(f"(assert (= {folded_k} {folded_l}))")

    return "solve", asserts


def worker_chunk(args):
    chunk, ms = args
    excluded = 0
    methods = {"unsat": 0, "sign": 0, "gp": 0}
    failures = []
    proc = subprocess.Popen(
        ["cvc5", "--lang=smt2", "--incremental", f"--tlimit-per={ms}"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    )
    proc.stdin.write(HEADER)
    proc.stdin.flush()
    for word, masks in chunk:
        ok_all = True
        word_reasons = []
        for m in masks:
            tag, asserts = build_mask_assertions(word, m)
            if tag == "solve":
                proc.stdin.write("(push 1)\n" + "\n".join(asserts) + "\n(check-sat)\n(pop 1)\n")
                proc.stdin.flush()
                tag = proc.stdout.readline().strip()
                assert tag in ("unsat", "sat", "unknown"), tag
            word_reasons.append(tag)
            if tag in methods:
                methods[tag] += 1
            else:
                ok_all = False
                break
        if ok_all:
            excluded += 1
        else:
            failures.append((word, word_reasons))
    proc.stdin.write("(exit)\n")
    proc.stdin.flush()
    proc.wait()
    assert proc.returncode == 0
    return excluded, methods, failures


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--decisions", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=52)
    ap.add_argument("--ms", type=int, default=15000)
    args = ap.parse_args()

    t0 = time.time()
    items = []
    with gzip.open(args.decisions, "rt") as f:
        for line in f:
            shard, row, a, b, x, y = line.rstrip("\n").split("\t")
            if x == "-" and y == "-":
                parts = row.split()
                items.append((parts[0], parts[1:]))
    assert len(items) == 104364
    print(f"Loaded ALL {len(items)} Stage-1 excluded words. Running incremental cvc5 across {args.workers} workers...", flush=True)

    chunk_sz = 256
    chunks = [(items[i : i + chunk_sz], args.ms) for i in range(0, len(items), chunk_sz)]
    tot_exc = 0
    tot_methods = {"unsat": 0, "sign": 0, "gp": 0}
    tot_fail = []
    with ProcessPoolExecutor(args.workers) as ex:
        for exc, meth, fail in ex.map(worker_chunk, chunks):
            tot_exc += exc
            for k in tot_methods:
                tot_methods[k] += meth[k]
            tot_fail.extend(fail)

    out = {
        "total_stage1_words": len(items),
        "indep_cvc5_excluded": tot_exc,
        "mask_methods": tot_methods,
        "failures": tot_fail,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
