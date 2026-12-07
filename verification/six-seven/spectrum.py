"""Enumerate orders admitted by one rational linear formula, then exclude all others in one query."""
import argparse,json,subprocess
from concurrent.futures import ProcessPoolExecutor,as_completed
from itertools import permutations
import z3
from five import types
from angles import formula

def unit(w):
    r={c:z3.Real('r'+c) for c in sorted(set(w))}
    S=formula(5,w,None)
    def order(s):return z3.And(*[r[a]<r[b] for a,b in zip(s,s[1:])])
    return S,r,order
def search(task):
    w,ms=task;S,r,order=unit(w);ls=[]
    S.set(timeout=ms)
    while True:
        result=S.check()
        if result!=z3.sat:break
        m=S.model()
        sq={c:m.eval(t) for c,t in r.items()}
        seq=''.join(sorted(r,key=lambda c:sum(z3.is_true(z3.simplify(sq[c]>s)) for s in sq.values())))
        assert seq not in ls and z3.is_true(m.eval(order(seq)))
        ls.append(seq);S.add(z3.Not(order(seq)))
    if result==z3.unknown:
        # Check the rest separately, keeping every timeout.
        unknown=[]
        for perm in permutations(r):
            seq=''.join(perm)
            if seq in ls:continue
            S.push();S.add(order(seq));s=S.check();S.pop()
            if s!=z3.unsat:ls.append(seq)
            if s==z3.unknown:unknown.append(seq)
    else:unknown=[]
    return {'word':w,'orders':sorted(ls),'unknown':unknown}
def audit(task):
    row,ms=task;S,r,order=unit(row['word'])
    for seq in row['orders']:S.add(z3.Not(order(seq)))
    p=subprocess.run(['cvc5','--lang=smt2','--tlimit-per='+str(ms)],input='(set-logic QF_LRA)\n'+S.to_smt2(),capture_output=True,text=True)
    res=p.stdout.strip()
    assert p.returncode==0 and res in ('sat','unknown','unsat'),(p.returncode,p.stdout,p.stderr)
    return {'word':row['word'],'result':res}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('command',choices=['search','audit']);a.add_argument('source');a.add_argument('--workers',type=int,default=32);a.add_argument('--ms',type=int,default=6000)
    p=a.parse_args()
    items=types(int(p.source)) if p.command=='search' else list(map(json.loads,open(p.source)))
    fn=search if p.command=='search' else audit
    with ProcessPoolExecutor(p.workers) as ex:
        fs=[ex.submit(fn,(w,p.ms)) for w in items]
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
