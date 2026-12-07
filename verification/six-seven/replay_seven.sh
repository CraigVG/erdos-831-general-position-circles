#!/usr/bin/env bash
# Run on Debian Linux with python3-sympy, python3-z3, cvc5,
# g++, libgomp1, singular, and fplll-tools. The full option rebuilds all eliminations.
set -euo pipefail
lane="$(cd "$(dirname "$0")" && pwd)"
e="$lane/evidence"
scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT
cd "$scratch"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$lane"
py=/usr/bin/python3
workers="${LANEC_WORKERS:-32}"
timeout="${LANEC_SOLVER_MS:-30000}"
"$py" "$lane/seven_receipts.py" "$e" > coverage.json
cmp coverage.json "$e/verified-seven.json"
spec=("$e"/spectrum{4,5,6,7}.jsonl)
g++ -std=c++17 -O3 -fopenmp "$lane/orientation_join.cpp" -o orientation_join
"$py" "$lane/orientation_inputs.py" "$e/oriented-certified.jsonl.gz" signs.txt "${spec[@]}"
"$py" "$lane/orientation_control.py" ./orientation_join signs.txt > orientation-control.json
cmp orientation-control.json "$e/orientation-control.json"
"$py" "$lane/prior_witnesses.py" > prior-witnesses.json
cmp prior-witnesses.json "$e/prior-witnesses.json"
"$py" - "$e" <<'PY'
import sys,json
from pathlib import Path
from seven_receipts import objects,byword,loadj
e=Path(sys.argv[1])
cases=[*objects(e/"hyperbola-four.jsonl"),*objects(e/"last-directions-final.jsonl"),loadj(e/"last-special.json")]
assert len(byword(cases))==7
for name,n in (("hyperbola-four",4),("last-directions-final",2)):
    rows=objects(e/(name+".jsonl"));assert len(rows)==n
    Path(name+".txt").write_text("".join(r["word"]+"\n" for r in rows))
    Path(name+".jsonl").write_text("".join(json.dumps(dict(word=r["word"],result="KEEP"))+"\n" for r in rows))
PY
"$py" "$lane/last_hyperbola.py" > special.json
cmp special.json "$e/last-special.json"
"$py" "$lane/verify_hyperbola_four.py" "$e/hyperbola-four.jsonl" --ms "$timeout" > four.jsonl
"$py" "$lane/last_directions.py" last-directions-final.txt --seed 5 --seconds 180 --workers 2 --dump ideals > two.jsonl
"$py" - "$e" <<'PY'
from seven_receipts import byword,objects
from pathlib import Path
import sys
e=Path(sys.argv[1])
for actual,source in [("four","hyperbola-four"),("two","last-directions-final")]:
    assert byword(objects(Path(actual+".jsonl")))==byword(objects(e/(source+".jsonl")))
for f in Path("ideals").glob("*.sing"):assert f.read_bytes()==(e/"singular"/f.name).read_bytes()
assert len(list(Path("ideals").glob("*.sing")))==4
PY
echo "The seven algebraic exclusions and the archived decisions agree."
if [[ "${1:-}" != "--full" ]]; then exit 0; fi
"$py" "$lane/spectrum.py" audit "$e/spectrum7.jsonl" --workers "$workers" --ms "$timeout" > full-orders.jsonl
"$py" "$lane/audit_oriented.py" "$e/oriented-certified.jsonl.gz" --workers "$workers" --ms "$timeout" > sign-audit.jsonl
"$py" - "$e" <<'PY'
from pathlib import Path
from seven_receipts import objects
import sys
e=Path(sys.argv[1])
for new,old in [("full-orders.jsonl","spectrum7-audit.jsonl"),("sign-audit.jsonl","oriented-cvc5.jsonl.gz")]:
    a,b=objects(Path(new)),objects(e/old)
    keys=lambda rows:{(r["word"],r.get("order"),r["result"]) for r in rows}
    assert len(a)==len(b) and keys(a)==keys(b) and all(r["result"]=="unsat" for r in a)
PY
"$py" "$lane/palette.py" 7 "${spec[@]}" > five.txt
g++ -std=c++17 -O3 "$lane/higher.cpp" -o higher
mkdir whole7
seq 0 15 | xargs -P "${LANEC_SHARDS:-16}" -n 1 bash -c './higher 7 five.txt 0 7 16 "$1" >"whole7/words-$1.txt" 2>"whole7/count-$1.txt"' _
"$py" "$lane/shape_receipt.py" whole7 16 > shape.json
cmp shape.json "$e/seven7-shapes.json"
LANEC_MASKS=1 OMP_NUM_THREADS=16 ./orientation_join signs.txt whole7/words-*.txt
"$py" "$lane/fixed_cvc5.py" whole7/*.masks --workers "$workers" --ms "$timeout" > cvc-fixed.jsonl
"$py" "$lane/fixed_angles.py" whole7/*.masks --workers "$workers" --ms "$timeout" > z3-fixed.jsonl
"$py" "$lane/reconcile7.py" whole7 z3-fixed.jsonl cvc-fixed.jsonl keep.jsonl stages.json
"$py" - "$e" <<'PY'
import sys,json
from pathlib import Path
from seven_receipts import loadj
actual=loadj(Path("stages.json"));prior=loadj(Path(sys.argv[1])/"seven7-reconciled.json")
assert actual["masks"]==prior["masks"]
PY
for engine in cvc5 z3; do
  "$py" "$lane/full_masked.py" keep.jsonl "$engine" whole7/*.masks --workers "$workers" --ms "$timeout" > "full-$engine.jsonl"
done
"$py" - "$e" "$workers" "$timeout" <<'PY'
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
from seven_receipts import byword,objects,loadj
from full_masked import run
e=Path(sys.argv[1]);workers=int(sys.argv[2]);ms=max(int(sys.argv[3]),90000)
kept=set(byword(objects(Path("keep.jsonl"))))
checked=set(loadj(e/"verified-seven.json")["remaining_algebraic_cases"])
needs={}
for engine in ("cvc5","z3"):
    results=byword(objects(Path("full-"+engine+".jsonl")));assert set(results)==kept
    for w,r in results.items():
        if w not in checked and r["result"]!="EXCLUDED":needs.setdefault(w,[]).append(engine)
jobs=[]
for f in Path("whole7").glob("*.masks"):
    for line in f.open():
        w,*m=line.split()
        jobs.extend((w,m,engine,ms) for engine in needs.get(w,[]))
assert len(jobs)==sum(map(len,needs.values()))
with ProcessPoolExecutor(workers) as pool:
    for r in pool.map(run,jobs):assert r["result"]=="EXCLUDED",r
print("Both solvers exclude every residual word outside the verified algebraic cases.")
PY
