#!/usr/bin/env bash
# Run on Debian Linux with python3-sympy, python3-z3, cvc5 and g++.
set -euo pipefail
lane_dir="$(cd "$(dirname "$0")" && pwd)"
out_dir="$(mktemp -d)"
trap 'rm -rf "$out_dir"' EXIT
cd "$out_dir"
py=/usr/bin/python3
workers="${LANEC_WORKERS:-24}"
export PYTHONDONTWRITEBYTECODE=1
"$py" "$lane_dir/witness.py" > witness.json
"$py" "$lane_dir/witness7.py" > witness7.json
cmp witness.json "$lane_dir/witness.json"
cmp witness7.json "$lane_dir/evidence/witness7.json"
"$py" "$lane_dir/audit_geometry.py" > geometry.json
cmp geometry.json "$lane_dir/evidence/geometry-controls.json"
for engine in z3 cvc5; do
  "$py" "$lane_dir/certificate.py" "$engine" "$engine.jsonl" --workers "$workers"
  "$py" "$lane_dir/certificate.py" join "$engine.jsonl" > "$engine-join.json"
  cmp "$engine-join.json" "$lane_dir/evidence/cert-$engine-join.json"
done
for k in 5 6; do
  "$py" "$lane_dir/spectrum.py" audit "$lane_dir/evidence/spectrum$k.jsonl" --workers "$workers" --ms 20000 > "audit$k.jsonl"
  "$py" - "$lane_dir/evidence/spectrum$k.jsonl" "audit$k.jsonl" <<'PY'
import json,sys
source=list(map(json.loads,open(sys.argv[1])));audit=list(map(json.loads,open(sys.argv[2])))
assert len(source)==len(audit) and {r['word'] for r in source}=={r['word'] for r in audit}
assert all(r['result']=='unsat' for r in audit)
PY
done
"$py" "$lane_dir/palette.py" 6 "$lane_dir/evidence/spectrum4.jsonl" "$lane_dir/evidence/spectrum5.jsonl" "$lane_dir/evidence/spectrum6.jsonl" > five.txt
g++ -std=c++17 -O3 "$lane_dir/higher.cpp" -o higher
./higher 7 five.txt 0 6 > active.txt
sort active.txt > active.sorted
sort "$lane_dir/evidence/sevenfrom6.txt" > prior.sorted
cmp active.sorted prior.sorted
for engine in z3 cvc5; do
  "$py" "$lane_dir/check_words.py" 7 active.txt "$engine" --ms 30000 > check.jsonl
  "$py" - <<'PY'
import json
ws=set(open('active.txt').read().split());r=list(map(json.loads,open('check.jsonl')))
assert len(r)==len(ws) and {s['word'] for s in r}==ws and all(s['result']=='unsat' for s in r)
PY
done
"$py" "$lane_dir/verify_evidence.py"
