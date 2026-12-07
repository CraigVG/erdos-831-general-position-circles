"""Check coverage, both exact witnesses, and equivalence of independently generated representatives."""
from itertools import combinations,permutations
from pathlib import Path
import argparse,json
from certificate import certify
from five import types
import witness,witness7
def lines(p):return list(map(json.loads,open(p)))
def byword(rows):
    assert len(rows)==len({r['word'] for r in rows})
    return {r['word']:r for r in rows}
def canonical_seven(words):
    ts=list(combinations(range(7),3))
    maps=[[ts.index(tuple(sorted(pm[i] for i in t))) for t in ts] for pm in permutations(range(7))]
    def image(w,pm):return ''.join(w[i] for i in pm)
    return {min(image(w,p) for p in maps) for w in words}
def main(d):
    z=lines(d/'cert-z3.jsonl');c=lines(d/'cert-cvc5.jsonl')
    named=lambda rows:{(r['word'],r['order'],r['result']) for r in rows}
    assert named(z)==named(c)
    assert certify(z)==certify(c)==json.load(open(d/'cert-z3-join.json'))==json.load(open(d/'cert-cvc5-join.json'))
    spectra={4:byword(lines(d/'spectrum4.jsonl')),5:byword(lines(d/'spectrum5.jsonl')),6:byword(lines(d/'spectrum6.jsonl'))}
    for k,db in spectra.items():
        assert set(db)==set(types(k))
    parents={(r['word'],o) for r in spectra[4].values() for o in r['orders']}
    assert parents=={(r['word'],r['order']) for r in z if r['result']!='unsat'}
    for k,f in [(5,'spectrum5-audit-fixed.jsonl'),(6,'spectrum6-audit.jsonl')]:
        audit=byword(lines(d/f));assert set(audit)==set(spectra[k])
        assert {r['result'] for r in audit.values()}=={'unsat'}
    words=set((d/'sevenfrom6.txt').read_text().split());alt=set((d/'alt-seven6.txt').read_text().split())
    assert len(words)==26 and canonical_seven(words)==alt and len(alt)==26
    for name in ('seven6-z3.jsonl','seven6-cvc5.jsonl'):
        verdicts=byword(lines(d/name));assert set(verdicts)==words
        assert {r['result'] for r in verdicts.values()}=={'unsat'}
    assert witness.proof()==json.load(open(d.parent/'witness.json'))
    assert json.loads(json.dumps(witness7.proof()))==json.load(open(d/'witness7.json'))
    return dict(five_four_colour_systems=len(z),five_four_colour_satisfiable=sum(r['result']=='sat' for r in z),
                five_table_sizes={k:sum(len(r['orders']) for r in db.values()) for k,db in spectra.items()},
                six_colour_seven_point_candidates=len(words),remaining_at_six_colours=0,
                six_point_upper=5,seven_point_upper=8)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('evidence',type=Path,nargs='?',default=Path(__file__).resolve().parent/'evidence');a=ap.parse_args()
    print(json.dumps(main(a.evidence),indent=2))
