"""Replay the small computations and check consistency of the archived large decisions."""
import json
import sys
from collections import Counter
from pathlib import Path
from time import monotonic

ROOT = Path(__file__).resolve().parent
SIX = ROOT / "six-seven"
sys.path[:0] = [str(ROOT / "five"), str(SIX), str(ROOT / "independent")]
import five
import join
import last_hyperbola
import seven_receipts
import verify831
import verify_witnesses
import witness
import witness7


def read(path):
    return json.loads(path.read_text())


def main():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    start = monotonic()
    five_result = verify831.verify()
    prior = read(ROOT / "five/evidence/geometry.json")
    assert set(five_result["patterns"]) == set(prior["patterns"])
    assert len(five_result["patterns"]) == five_result["orbits"] == 36
    assert five_result["labelled_unordered_colours"] == 2856
    control = five_result["controls"]
    assert control["named_colourings_after_chord_filter"] == 17136
    assert Counter(control["squared_radii_in_triple_order"]) == {
        "25/2": 4, "65/2": 2, "1625/162": 2, "1625/18": 2}
    print("Five points: 17136 named colourings, 2856 partitions, 36 excluded orbits; 4 radii.", flush=True)
    witness_logs = read(ROOT / "independent/witnesses_indep.json")
    for name, proof, expected in [
        ("six", verify_witnesses.verify_six_point_witness, [2, 8, 4, 4, 2]),
        ("seven", verify_witnesses.verify_seven_point_witness, [4, 3, 3, 9, 4, 3, 6, 3]),
    ]:
        result = proof()
        assert result["multiplicities_increasing_radius"] == expected
        assert result["ranked_word"] == witness_logs[name + "_point_witness"]["ranked_word"]
        print(f"{name.capitalize()}-point witness: {len(expected)} radii, multiplicities {expected}.", flush=True)
    evidence = SIX / "evidence"
    assert witness.proof() == read(SIX / "witness.json")
    assert json.loads(json.dumps(witness7.proof())) == read(evidence / "witness7.json")
    assert verify_witnesses.verify_sallerk_witnesses() == witness_logs["sallerk_prior_witnesses"]
    orders = []
    for k, count in [(4, 99), (5, 212), (6, 168), (7, 62)]:
        rows = [json.loads(s) for s in (evidence / f"spectrum{k}.jsonl").read_text().splitlines()]
        computed = five.types(k)
        assert set(computed) == {r["word"] for r in rows} and len(computed) == len(rows) == count
        if k == 4:
            orders = ["".join(str(seq.index(c)) for c in r["word"]) for r in rows for seq in r["orders"]]
    result = join.join(orders)
    assert result == read(evidence / "cert-z3-join.json") == read(evidence / "cert-cvc5-join.json")
    print("Five-point partitions: 99, 212, 168, 62. Six-point join:", result["base_pairs_and_survivors"], flush=True)
    assert last_hyperbola.run() == read(evidence / "last-special.json")
    report = seven_receipts.audit(evidence)
    assert report == read(evidence / "verified-seven.json")
    print("Archived seven-point decisions: 2578120 -> 105213 -> 849 -> 7 -> 0.")
    print(f"Passed in {monotonic() - start:.1f} s.")


if __name__ == "__main__":
    main()
