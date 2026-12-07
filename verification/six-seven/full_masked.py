"""Apply all metric and angular restrictions to the orientations that passed the angle-sum test."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from itertools import combinations
import argparse,json,z3,subprocess
from angles import formula
def run(task):
    word,masks,engine,ms=task;n=7
    S=formula(n,word,''.join(sorted(set(word))))
    O=[z3.Not(z3.Bool('o'+''.join(map(str,t))+str(n))) for t in combinations(range(n),3)]
    O += [z3.Bool('o'+''.join(map(str,q))) for q in combinations(range(n),4)]
    S.set(timeout=ms);results=[]
    for sig in masks:
        S.push()
        if sig!='*':
            uh,ul,vh,vl=[int(x,16) for x in sig.split(',')];used=(uh<<64)|ul;value=(vh<<64)|vl
            S.add(*[(b if (value>>i)&1 else z3.Not(b)) for i,b in enumerate(O) if (used>>i)&1])
        if engine=='z3':result=str(S.check())
        else:
            p=subprocess.run(['cvc5','--lang=smt2','--tlimit-per='+str(ms)],input='(set-logic QF_LRA)\n'+S.to_smt2(),text=True,capture_output=True)
            assert not p.returncode,(p.stdout,p.stderr)
            result=p.stdout.strip()
        S.pop();assert result in ('sat','unsat','unknown')
        results.append(result)
        if result=='sat':break
    return {'word':word,'result':'EXCLUDED' if set(results)=={'unsat'} else 'KEEP','statuses':results}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('prior');p.add_argument('engine');p.add_argument('files',nargs='+');p.add_argument('--workers',type=int,default=30);p.add_argument('--ms',type=int,default=9000);a=p.parse_args()
    keep={r['word'] for r in map(json.loads,open(a.prior)) if r['result']!='EXCLUDED'}
    jobs=[]
    for fname in a.files:
        for l in open(fname):
            w,*m=l.split()
            if w in keep:jobs.append((w,m,a.engine,a.ms))
    assert {x[0] for x in jobs}==keep
    with ProcessPoolExecutor(a.workers) as ex:
        fs=[ex.submit(run,j) for j in jobs]
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
