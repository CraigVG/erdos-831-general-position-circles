"""Archive compact decisions and check coverage from five-point signs to the final contradictions."""
from collections import Counter
from hashlib import sha256
from itertools import chain
from pathlib import Path
import argparse, gzip, json, shutil

FIXED = {"unsat":"u", "sat":"s", "unknown":"?", "sign":"i", "gp":"g", "multiple":"m"}
FULL = {"unsat":"u", "sat":"s", "unknown":"?"}
def objects(path):
    with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as f:
        return list(map(json.loads,f))
def byword(rows):
    d={r["word"]:r for r in rows}
    assert len(d)==len(rows)
    return d
def loadj(path):
    return json.loads(path.read_text())
def compressed(path,lines):
    with path.open("wb") as raw, gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0) as f:
        for line in lines:f.write(line.encode())
def pack(run,out):
    out.mkdir(exist_ok=True,parents=True)
    for name in ("oriented-certified.jsonl.gz","signature-summary.json","seven7-shapes.json","seven7-reconciled.json",
                 "hyperbola-four.jsonl","last-directions-final.jsonl","last-special.json","metric-recheck.jsonl"):
        shutil.copyfile(run/name,out/name)
    shutil.copyfile(run/"orient-replayed.log",out/"orient-replayed.txt")
    with (run/"oriented-cvc5.jsonl").open() as f:compressed(out/"oriented-cvc5.jsonl.gz",f)
    prim=byword(objects(run/"seven7-fixed-final.jsonl"))
    sec=byword(objects(run/"seven7-fixed-cvc5.jsonl"))
    full1=byword(objects(run/"full7-z3.jsonl"))
    full2=byword(objects(run/"full7-cvc5.jsonl"))
    def rows():
        for i in range(16):
            for line in (run/"whole7"/f"words-{i}.txt.masks").read_text().splitlines():
                w,*m=line.split()
                def code(table,source,field):
                    row=table.pop(w)
                    val="".join(source[t] for t in row[field])
                    exclusion=all(c in "ugi" for c in val)
                    assert (row["result"]=="EXCLUDED")==exclusion
                    return val
                a,b=code(prim,FIXED,"reasons"),code(sec,FIXED,"reasons")
                extra=["-","-"]
                if any(j[-1] not in "ugi" for j in (a,b)):
                    extra=[code(full1,FULL,"statuses"),code(full2,FULL,"statuses")]
                yield "\t".join([str(i),line,a,b,*extra])+"\n"
    compressed(out/"seven-decisions.tsv.gz",rows())
    assert not any((prim,sec,full1,full2))
def check_codes(codes,total,excludes,early):
    assert codes and len(codes)<=total
    if all(c in excludes for c in codes):
        assert len(codes)==total
        return True
    # The full model continues after an unknown; an early return only follows SAT.
    if len(codes)<total:assert codes[-1] in early
    return False
def audit(d):
    from five import types
    spectra=[objects(d/f"spectrum{k}.jsonl") for k in (4,5,6,7)]
    for k,rs in zip((4,5,6,7),spectra):
        assert set(byword(rs))==set(types(k))
    db7=byword(objects(d/"spectrum7-audit.jsonl"))
    assert set(db7)==set(byword(spectra[-1])) and all(r["result"]=="unsat" for r in db7.values())
    projection={(r["word"],order) for r in chain.from_iterable(spectra) for order in r["orders"]}
    signs=objects(d/"oriented-certified.jsonl.gz")
    keys=lambda rows:{(r["word"],r["order"]) for r in rows}
    assert len(signs)==len(projection) and keys(signs)==projection
    cert=[r for r in signs if r["complete"]];aud=objects(d/"oriented-cvc5.jsonl.gz")
    assert len(cert)==len(aud) and keys(cert)==keys(aud) and all(r["result"]=="unsat" for r in aud)
    assert all(r["complete"] or not r["masks"] for r in signs)
    assert all(len(set(r["masks"]))==len(r["masks"]) and all(0<=v<32768 for v in r["masks"]) for r in signs)
    stats=dict(ranked_inputs=len(signs),restricted=len(cert),wildcards=len(signs)-len(cert),masks=sum(len(r["masks"]) for r in cert))
    assert stats==loadj(d/"signature-summary.json")
    shape=loadj(d/"seven7-shapes.json");matching=loadj(d/"seven7-reconciled.json");groups=matching["masks"]
    assert len(groups)==shape["shards"]==16 and sum(r["count"] for r in shape["detail"])==shape["total_seven_words"]
    n=[0]*16; hashes=[sha256() for _ in n]; seen=set(); after=0;last=set()
    full_count=Counter();fixed_count=Counter();disagree=0;single_solver={}
    with gzip.open(d/"seven-decisions.tsv.gz","rt") as f:
        for l in f:
            i,line,a,b,x,y=l.rstrip("\n").split("\t");i=int(i)
            w,*m=line.split();assert w not in seen and m and len(set(m))==len(m);seen.add(w)
            assert len(w)==35 and set(w)<=set("0123456")
            n[i]+=1;hashes[i].update((line+"\n").encode())
            assert set(a+b)<=set(FIXED.values())
            ae=check_codes(a,len(m),"ugi","s?m");be=check_codes(b,len(m),"ugi","s?m")
            fixed_count["z3_excluded"]+=ae;fixed_count["cvc5_excluded"]+=be;disagree+=ae!=be
            if ae and be:
                assert x==y=="-";continue
            after+=1
            assert set(x+y)<=set(FULL.values())
            xe=check_codes(x,len(m),"u","s");ye=check_codes(y,len(m),"u","s")
            assert not (xe and "s" in y or ye and "s" in x)
            full_count["z3_excluded"]+=xe;full_count["cvc5_excluded"]+=ye
            if not(xe or ye):last.add(w)
            if xe!=ye:single_solver[w,("cvc5" if xe else "z3")]=len(m)
    assert all(r["shard"]==i and r["count"]==n[i] and r["sha256"]==hashes[i].hexdigest() for i,r in enumerate(groups))
    assert matching["disagreements"]==disagree and matching["remain_after_both"]==after and matching["oriented_words"]==len(seen)
    rechecked=objects(d/"metric-recheck.jsonl")
    assert len(rechecked)==len(single_solver) and {(r["word"],r["engine"]) for r in rechecked}==set(single_solver)
    for r in rechecked:
        assert r["result"]=="EXCLUDED" and r["statuses"]==["unsat"]*single_solver[r["word"],r["engine"]]
    dir_rows=objects(d/"last-directions-final.jsonl");hyp=objects(d/"hyperbola-four.jsonl")
    special=loadj(d/"last-special.json")
    allcases=dir_rows+hyp+[special]
    assert set(byword(allcases))==last and all(r["result"]=="EXCLUDED" for r in allcases)
    for r in dir_rows:
        assert len(r["branches"])==2 and all(b["result"]=="UNIT" for b in r["branches"])
    assert special["gcd_of_resultants"]=="y**2*(y - 1)**5"
    return dict(five_point_projections=stats,seven_point_orbits=shape["total_seven_words"],compatible_orientations=len(seen),
                first_linear_pass=dict(fixed_count),fixed_disagreements=disagree,full_metric_pass_inputs=after,
                full_metric_initial=dict(full_count),second_solver_rechecks=len(rechecked),
                full_metric_excluded_by_both=after-len(last),remaining_algebraic_cases=sorted(last),
                algebraic_cases_excluded=len(allcases),seven_radius_words_remaining=0)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("evidence",type=Path);p.add_argument("--pack",type=Path);a=p.parse_args()
    if a.pack:pack(a.pack,a.evidence)
    print(json.dumps(audit(a.evidence),indent=2))
