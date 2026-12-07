#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
GEM=$(cd "$(dirname "$0")" && pwd)
LANEC="$GEM/../six-seven"
OUT=$(mktemp -d)
echo "Writing independent replay to $OUT"
workers=${LANEC_WORKERS:-4}
orient_sample=${ORIENT_SAMPLE:-2000}
export OMP_NUM_THREADS=$workers
for program in verify_seven_enum verify_orient_join; do
  g++ -std=c++17 -O3 -fopenmp "$GEM/$program.cpp" -o "$OUT/$program"
done
# Build independent ranked 5-point palette files for P=6 and P=7 from audited spectra
/usr/bin/python3 - "$LANEC/evidence" "$OUT" <<'PY'
import sys, json
from itertools import combinations
from pathlib import Path
e, out = Path(sys.argv[1]), Path(sys.argv[2])
for P in (6, 7):
    words = set()
    for k in range(4, P + 1):
        for ln in (e / f"spectrum{k}.jsonl").open():
            r = json.loads(ln)
            w = r["word"]
            for seq in r["orders"]:
                for used in combinations("01234567"[:P], k):
                    words.add("".join(used[seq.index(c)] for c in w))
    (out / f"indep_five_p{P}.txt").write_text("\n".join(sorted(words)) + "\n")
    print(f"Palette {P}: {len(words)} ranked 5-pt words")
PY

"$OUT/verify_seven_enum" 6 "$OUT/indep_five_p6.txt" "$OUT/indep_seven_p6.txt" | tee "$OUT/seven_enum_p6.json"
"$OUT/verify_seven_enum" 7 "$OUT/indep_five_p7.txt" "$OUT/indep_seven_p7.txt" | tee "$OUT/seven_enum_p7.json"

echo "=== STEP 4: Independent C++ orientation join on 2,578,120 words ==="
date -u
/usr/bin/python3 - "$LANEC/evidence/oriented-certified.jsonl.gz" "$OUT/indep_signs.txt" <<'PY'
import gzip, json, sys
with gzip.open(sys.argv[1], "rt") as fin, open(sys.argv[2], "w") as fout:
    for ln in fin:
        r = json.loads(ln)
        w, s = r["word"], r["order"]
        rw = "".join(str(s.index(c)) for c in w)
        ms = r["masks"]
        cnt = len(ms) if r["complete"] else -1
        print(rw, cnt, *ms, file=fout)
PY
"$OUT/verify_orient_join" "$OUT/indep_signs.txt" "$OUT/indep_seven_p7.txt" "$OUT/indep_seven_p7.masks" | tee "$OUT/orient_join_indep.json"

echo "=== STEP 5: Independent solver verification (26 6-col + 105,213 masks + 2000 orient + 2004 stage1 + ALL 842 stage2) ==="
date -u
/usr/bin/python3 "$GEM/verify_seven_solvers.py" \
  --laneC "$LANEC" \
  --indep-masks "$OUT/indep_seven_p7.masks" \
  --indep-seven6 "$OUT/indep_seven_p6.txt" \
  --workers "$workers" --orient-sample "$orient_sample" --stage1-sample 2000 --ms 30000 \
  | tee "$OUT/seven_solvers.log"
