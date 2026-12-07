"""Exact angle inequalities conditional on a compatible orientation signature."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from functools import lru_cache
from itertools import combinations,permutations
import argparse,json,z3
n=7;tri=list(combinations(range(n),3));quad=list(combinations(range(n),4))
indices={s:i for i,s in enumerate(tri)}|{q:35+i for i,q in enumerate(quad)}
@lru_cache(None)
def entry(args):
    sign=sum(a>b for i,a in enumerate(args) for b in args[i+1:])%2
    if n in args:
        # For a sorted triple and N, the lifted minor is negative of the ordinary orientation.
        return indices[tuple(sorted(set(args)-{n}))],not bool(sign)
    return indices[tuple(sorted(args))],bool(sign)
@lru_cache(None)
def gpforms():
    out=[]
    for a,b in combinations(range(n+1),2):
        for i,j,k,l in combinations(sorted(set(range(n+1))-{a,b}),4):
            out.append([entry((a,b,*pq)) for pq in [(i,j),(k,l),(i,k),(j,l),(i,l),(j,k)]])
    return out
def check(word,mask,timeout):
    uh,ul,vh,vl=[int(s,16) for s in mask.split(',')];used=(uh<<64)|ul;value=(vh<<64)|vl
    def sg(info):
        i,flip=info
        return (bool((value>>i)&1)^flip) if (used>>i)&1 else None
    for items in gpforms():
        v=[sg(item) for item in items]
        if None not in v and (v[0]==v[1])==(v[2]!=v[3])==(v[4]==v[5]):return 'gp'
    S=z3.SolverFor('QF_LRA');S.set(timeout=timeout)
    T={};sgn={}
    L={e:z3.Real('d'+''.join(map(str,e))) for e in combinations(range(n),2)}
    d=lambda a,b:L[tuple(sorted((a,b)))]
    def angle(a,b,c):return T[a,tuple(sorted((b,c)))]
    for v in L.values():S.add(v>0)
    for tr in tri:
        xs=[]
        for i in tr:
            jk=tuple(v for v in tr if v!=i)
            x=T[i,jk]=z3.Real('t'+str(i)+''.join(map(str,jk)))
            xs.append(x);S.add(x>0,x<1)
        S.add(z3.Sum(xs)==1)
    for i in range(n):
        for a,b,c in combinations(sorted(set(range(n))-{i}),3):
            signs=[sg(entry((i,u,v))) for u,v in [(a,b),(b,c),(c,a)]]
            if None in signs:continue
            u,v,w=[angle(i,p,q) for p,q in [(a,b),(b,c),(c,a)]]
            A,B,C=signs
            S.add((u+v+w==2 if B==C else u+v==w) if A==B else (v+w==u if B==C else w+u==v))
    for i,j in combinations(range(n),2):
        for k,l in permutations(sorted(set(range(n))-{i,j}),2):
            ck,cl=(word[indices[tuple(sorted((i,j,v)))]] for v in (k,l))
            if ck<cl:continue
            m=sg(entry((i,j,k,l)));o=sg(entry((i,j,l)))
            if m is None or o is None:continue
            acute=m==o;key=(k,(i,j))
            if key in sgn and sgn[key]!=acute:return 'sign'
            if key not in sgn:
                sgn[key]=acute;ang=angle(k,i,j);q=d(i,k)+d(j,k)-d(i,j)
                S.add(2*ang<1 if acute else 2*ang>1,q>0 if acute else q<0)
            a=angle(k,i,j) if acute else 1-angle(k,i,j)
            b=angle(l,i,j)
            if ck>cl:S.add(a<b,a<1-b)
            else:
                mm=sg(entry((i,j,l,k)));oo=sg(entry((i,j,k)))
                if mm is not None and oo is not None:S.add(a==(b if mm==oo else 1-b))
    return str(S.check())
def job(args):
    word,masks,timeout=args
    if masks==['*']:return {'word':word,'result':'KEEP','reasons':['multiple']}
    methods=[]
    for m in masks:
        r=check(word,m,timeout);methods.append(r)
        if r not in ('gp','sign','unsat'):return {'word':word,'result':'KEEP','reasons':methods}
    return {'word':word,'result':'EXCLUDED','reasons':methods}
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('files',nargs='+');ap.add_argument('--workers',type=int,default=32);ap.add_argument('--ms',type=int,default=4000);args=ap.parse_args()
    with ProcessPoolExecutor(args.workers) as ex:
        fs=[]
        for f in args.files:
            for line in open(f):
                w,*m=line.split();fs.append(ex.submit(job,(w,m,args.ms)))
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
