"""Exact rational linear necessities for a fixed radius order, including angle addition on every pencil."""
from itertools import combinations,permutations
from concurrent.futures import ProcessPoolExecutor,as_completed
import json,sys,z3
from signs import build

def formula(n,w,seq):
    S,r=build(n,w,seq)
    rank={c:i for i,c in enumerate(seq)} if seq is not None else None
    if seq is not None:
        S.add(*[r[a]<r[b] for a,b in zip(seq,seq[1:])])
    T=list(combinations(range(n),3)); col=dict(zip(T,w))
    def orient(i,j,k):
        a=(i,j,k,n);b=z3.Bool('o'+''.join(map(str,sorted(a))))
        return b if sum(x>y for l,x in enumerate(a) for y in a[l+1:])%2 else z3.Not(b)
    def edge(a,b):return tuple(sorted((a,b)))
    def D(a,b):return z3.Real('d'+''.join(map(str,edge(a,b))))
    def theta(a,b,c): # Angle at a, measured in units of pi.
        j,k=edge(b,c)
        return z3.Real(f't{a}{j}{k}')
    arcs={}
    for tri in T:
        rad=col[tri]
        S.add(z3.Sum([theta(i,*[v for v in tri if v!=i]) for i in tri])==1)
        for i in tri:
            j,k=sorted(set(tri)-{i})
            a=theta(i,j,k);m=arcs.setdefault(((j,k),rad),z3.Real(f'a{j}{k}_{rad}'))
            S.add(m>0,m<=z3.RealVal('1/2'))
            q=D(i,j)+D(i,k)-D(j,k)
            S.add(a==z3.If(q>=0,m,1-m))
    for i in range(n):
        for a,b,c in combinations([v for v in range(n) if i!=v],3):
            am,bm,cm=[theta(i,u,v) for u,v in [(a,b),(b,c),(c,a)]]
            A,B,C=orient(i,a,b),orient(i,b,c),orient(i,c,a)
            S.add(z3.If(A==B,z3.If(B==C,am+bm+cm==2,am+bm==cm),
                        z3.If(B==C,bm+cm==am,cm+am==bm)))
    for ((e,c),a),((f,d),b) in combinations(arcs.items(),2):
        if e==f:
            if rank is None:S.add(a!=b)
            S.add((a>b)==(r[c]<r[d]) if rank is None else (a>b if rank[c]<rank[d] else a<b))
        if c==d:
            S.add((a>b)==(D(*e)>D(*f)),(a==b)==(D(*e)==D(*f)))
        if c!=d and e!=f and (e,d) in arcs and (f,c) in arcs and (rank is None or rank[c]<rank[d]):
            # d alpha / d log(chord) = tan(alpha) in radian units.
            de=a-arcs[e,d]; df=arcs[f,c]-b
            eqs=z3.And((de>df)==(D(*e)>D(*f)),(de==df)==(D(*e)==D(*f)))
            S.add(z3.Implies(r[c]<r[d],eqs) if rank is None else eqs)
    return S

def test(job):
    n,w,seq,ms=job
    S=formula(n,w,seq)
    S.set(timeout=ms)
    ret=S.check()
    return dict(word=w,order=seq,result=str(ret))
if __name__=='__main__':
    n=int(sys.argv[1]);focus=json.load(open(sys.argv[2]));orders=json.load(open(sys.argv[3]))
    jobs=[(n,w,order,int(sys.argv[4])) for w in focus for order in orders[w]]
    with ProcessPoolExecutor(24) as ex:
        fs=[ex.submit(test,j) for j in jobs]
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
