"""Rebuild all of the five-point ordered linear tests. Every unknown remains possible."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from itertools import permutations
import json,subprocess
from angles import formula
from five import types
from join import join
def check(job):
    word,order,engine,ms=job
    f=formula(5,word,order)
    if engine=='z3':
        f.set(timeout=ms);result=str(f.check())
    else:
        script='(set-logic QF_LRA)\n'+f.to_smt2()
        run=subprocess.run(['cvc5','--lang=smt2',f'--tlimit-per={ms}'],input=script,text=True,capture_output=True,timeout=max(20,ms/1000+10))
        result=run.stdout.strip()
        if run.returncode or result not in ('sat','unsat','unknown'):raise ValueError((run.returncode,run.stdout,run.stderr))
    return {'word':word,'order':order,'result':result}
def certify(rows):
    expected={(w,''.join(order)) for w in types(4) for order in permutations('0123')}
    assert len(rows)==len(expected) and {(r['word'],r['order']) for r in rows}==expected
    assert all(r['result'] in ('sat','unsat','unknown') for r in rows)
    survivors=[''.join(str(r['order'].index(c)) for c in r['word']) for r in rows if r['result']!='unsat']
    result=join(survivors)
    assert result['labelled_six_completions']==0,result
    return result
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('engine',choices=['z3','cvc5','join']);ap.add_argument('file');ap.add_argument('--workers',type=int,default=24);ap.add_argument('--ms',type=int,default=8000)
    a=ap.parse_args()
    if a.engine=='join':
        with open(a.file) as f: print(json.dumps(certify(list(map(json.loads,f))),indent=2))
    else:
        jobs=[(w,''.join(o),a.engine,a.ms) for w in types(4) for o in permutations('0123')]
        with open(a.file,'w',buffering=1) as f,ProcessPoolExecutor(a.workers) as ex:
            futures=[ex.submit(check,j) for j in jobs]
            for res in as_completed(futures): print(json.dumps(res.result()),file=f)
