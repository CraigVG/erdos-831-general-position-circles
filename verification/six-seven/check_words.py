"""Exact fixed-order checks of complete ranked words, with a second-solver option."""
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,subprocess,json
from angles import formula
def check(job):
    n,word,engine,ms=job
    s=formula(n,word,''.join(sorted(set(word))))
    if engine=='z3':
        s.set(timeout=ms);res=str(s.check())
    else:
        p=subprocess.run(['cvc5','--lang=smt2','--tlimit-per='+str(ms)],input='(set-logic QF_LRA)\n'+s.to_smt2(),text=True,capture_output=True)
        assert p.returncode==0,(p.stdout,p.stderr)
        res=p.stdout.strip()
    assert res in ('sat','unsat','unknown')
    return dict(word=word,result=res)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('n',type=int);p.add_argument('words');p.add_argument('engine');p.add_argument('--ms',type=int,default=10000);p.add_argument('--workers',type=int,default=24);a=p.parse_args()
    with ProcessPoolExecutor(a.workers) as ex:
        fs=[ex.submit(check,(a.n,w,a.engine,a.ms)) for w in open(a.words).read().split()]
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
