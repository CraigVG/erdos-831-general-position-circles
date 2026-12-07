"""Check actual determinant signs of the exact eight-radius witness after all 7! relabellings."""
from functools import cmp_to_key
from itertools import combinations,permutations
from pathlib import Path
import argparse,json,os,subprocess,tempfile
import sympy as s
import witness7
from seven import points,det,circle
from fixed_cvc5 import batch
from full_masked import run
def sign(v):
    q=s.Poly(witness7.red(v),witness7.u)
    a,b=q.nth(0),q.nth(1)
    if not b:return int(s.sign(a))
    if not a or s.sign(a)==s.sign(b):return int(s.sign(b))
    return int(s.sign(a)*s.sign(a*a-33*b*b))
def control(executable,table):
    seven=range(7);tri=list(combinations(seven,3));quad=list(combinations(seven,4))
    pts=points(s.Rational(1,2),1-witness7.u/6,1)
    classes=witness7.proof()["squared_radii"]
    radii=sorted(classes,key=cmp_to_key(lambda a,b:sign(s.sympify(a)-s.sympify(b))))
    colour={t:str(rank) for rank,k in enumerate(radii) for t in classes[k]}
    signs={q:sign(fn(*(pts[i] for i in q))) for seq,fn in [(tri,det),(quad,lambda *p:-circle(*p))] for q in seq}
    assert set(signs.values())=={-1,1}
    expected={}
    for perm in permutations(seven):
        w="".join(colour[tuple(sorted(perm[i] for i in t))] for t in tri)
        bits=0
        for j,t in enumerate(tri+quad):
            v=[perm[i] for i in t];odd=sum(i>k for p,i in enumerate(v) for k in v[p+1:])%2
            if signs[tuple(sorted(v))]*(-1)**odd>0:bits|=1<<j
        if not bits&1:bits^=(1<<70)-1
        expected.setdefault(w,set()).add(bits)
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/"witness.txt";p.write_text("\n".join(sorted(expected))+"\n")
        subprocess.run([str(executable),str(table),str(p)],env={**os.environ,"LANEC_MASKS":"1","OMP_NUM_THREADS":"1"},check=True)
        result={row.split()[0]:row.split()[1:] for row in Path(str(p)+".masks").read_text().splitlines()}
    assert set(result)==set(expected)
    wildcards=sum(m==["*"] for m in result.values());matched=0
    for w,bits in expected.items():
        for values in bits:
            for m in result[w]:
                if m=="*":break
                uh,ul,vh,vl=[int(u,16) for u in m.split(",")]
                if (values & ((uh<<64)|ul)) == ((vh<<64)|vl):break
            else:raise AssertionError((w,values))
            matched+=1
    w=next(iter(expected));value=min(expected[w]);mask=(1<<70)-1;low=(1<<64)-1
    encoded=",".join(format(i,"x") for i in (mask>>64,mask&low,value>>64,value&low))
    fixed=batch(([(w,[encoded])],60000))[0]
    full=[run((w,[encoded],engine,60000)) for engine in ("cvc5","z3")]
    assert fixed["reasons"]==["sat"] and all(r["statuses"]==["sat"] for r in full)
    return {"permutations":5040,"distinct_ordered_words":len(expected),"actual_signatures_matched":matched,
            "unrestricted_words":wildcards,"fixed_cvc5":fixed["reasons"],"full_cvc5":full[0]["statuses"],"full_z3":full[1]["statuses"]}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("executable",type=Path);p.add_argument("table",type=Path);a=p.parse_args()
    print(json.dumps(control(a.executable.resolve(),a.table.resolve()),indent=2))
