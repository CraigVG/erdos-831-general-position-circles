"""Independently ask cvc5 whether a five-point order admits an unlisted signature."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from itertools import combinations
import argparse,json,subprocess,z3
from angles import formula
from orientation_inputs import read
def audit(job):
    row,ms=job;w,s=row['word'],row['order'];S=formula(5,w,s)
    bits=[z3.Not(z3.Bool('o'+''.join(map(str,t))+'5')) for t in combinations(range(5),3)]
    bits += [z3.Bool('o'+''.join(map(str,t))) for t in combinations(range(5),4)]
    for mask in row['masks']:
        S.add(z3.Or(*[(z3.Not(b) if (mask>>i)&1 else b) for i,b in enumerate(bits)]))
    p=subprocess.run(['cvc5','--lang=smt2','--tlimit-per='+str(ms)],input='(set-logic QF_LRA)\n'+S.to_smt2(),text=True,capture_output=True)
    res=p.stdout.strip();assert p.returncode==0 and res in ('sat','unsat','unknown'),(p.returncode,p.stdout,p.stderr)
    return dict(word=w,order=s,result=res)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source');a.add_argument('--workers',type=int,default=28);a.add_argument('--ms',type=int,default=7000);p=a.parse_args()
    with read(p.source) as f:r=[row for row in map(json.loads,f) if row['complete']]
    with ProcessPoolExecutor(p.workers) as ex:
        fs=[ex.submit(audit,(row,p.ms)) for row in r]
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
