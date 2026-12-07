"""Necessary real sign constraints. A size/order comparison on a common chord fixes an incircle sign."""
from itertools import combinations,permutations
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,json,z3

def build(n,word,order=None):
    V=range(n); T=list(combinations(V,3)); E=list(combinations(V,2))
    label=dict(zip(T,word)); infinity=n
    S=z3.Solver(); O={t:z3.Bool('o'+''.join(map(str,t))) for t in combinations(range(n+1),4)}
    def ori(ar):
        sign=sum(x>y for i,x in enumerate(ar) for y in ar[i+1:])%2
        t=O[tuple(sorted(ar))]
        return z3.Not(t) if sign else t
    # Choose the lift (x,y,x*x+y*y,1) and its vertical point at infinity (0,0,1,0).
    # det(A,B,C,infinity) = -det(A_xy,B_xy,C_xy), so the Euclidean
    # CCW orientation is the negative of this 4x4 determinant.
    def orientation(a,b,c):return z3.Not(ori((a,b,c,infinity)))
    S.add(orientation(0,1,2))
    for U in combinations(range(n+1),5):
        # In the projective chart for stereographic projection all homogeneous
        # representatives, including infinity, have positive final chart coordinate.
        # The sphere points are extreme, so each affine circuit has a 2/3 sign split.
        circuit=[ori(U[:i]+U[i+1:]) if i%2==0 else z3.Not(ori(U[:i]+U[i+1:])) for i in range(5)]
        for four in combinations(circuit,4):
            S.add(z3.Or(*four),z3.Or(*[z3.Not(t) for t in four]))
    for ij in combinations(range(n+1),2):
        for a,b,c,d in combinations([v for v in range(n+1) if v not in ij],4):
            op=lambda x,y: ori(ij+(x,y))
            gp=[op(a,b)==op(c,d),op(a,c)!=op(b,d),op(a,d)==op(b,c)]
            S.add(z3.Or(gp),z3.Or([z3.Not(t) for t in gp]))
    D={t:z3.Real('d'+''.join(map(str,t))) for t in E}
    dist=lambda a,b:D[tuple(sorted((a,b)))]
    for v in D.values():S.add(v>0)
    S.add(D[0,1]==1)
    colours=sorted(set(word));r={c:z3.Real('r'+c) for c in colours}
    S.add(z3.Distinct(list(r.values())))
    for t in T:
        for a,b in combinations(t,2): S.add(4*r[label[t]]>=D[a,b])
    for i,j in E:
        others=[v for v in V if v!=i and v!=j]
        for k,l in permutations(others,2):
            ck,cl=(label[tuple(sorted((i,j,v)))] for v in [k,l])
            q=dist(i,k)+dist(j,k)-dist(i,j)
            # If |centre_k|>=|centre_l|, the centre_k offset is nonzero and
            # the incircle determinant has sign orient(i,j,l)*sign(q).
            eq=ori((i,j,k,l))==orientation(i,j,l)
            required=z3.And(q!=0,(q>0)==eq)
            if order is None:
                S.add(z3.Implies(r[ck]>=r[cl],required))
            elif order.index(ck)>=order.index(cl):
                S.add(required)
    return S,r

def worker(args):
    n,w,ms,ordered=args
    S,r=build(n,w);S.set(timeout=ms)
    if ordered:
        keep=[];unknown=[]
        for seq in permutations(sorted(r)):
            S.push(); S.add(*[r[a]<r[b] for a,b in zip(seq,seq[1:])]);v=S.check();S.pop()
            if v!=z3.unsat:keep.append(''.join(seq))
            if v==z3.unknown:unknown.append(''.join(seq))
        return dict(word=w,result='KEEP' if keep else 'EXCLUDED',orders=keep,unknown=unknown)
    v=S.check()
    return dict(word=w,result='EXCLUDED' if v==z3.unsat else 'KEEP',method=str(v))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('n',type=int);ap.add_argument('words');ap.add_argument('--workers',type=int,default=24);ap.add_argument('--ms',type=int,default=3000);ap.add_argument('--ordered',action='store_true')
    a=ap.parse_args();ws=json.load(open(a.words))
    with ProcessPoolExecutor(a.workers) as ex:
        fs=[ex.submit(worker,(a.n,w,a.ms,a.ordered)) for w in ws]
        for f in as_completed(fs): print(json.dumps(f.result()),flush=True)
