"""Positive torus and exact rank-two Gram tests for a configuration with swappable vertices."""
from itertools import combinations,combinations_with_replacement
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,json,subprocess,sympy as s,z3
T=list(combinations(range(7),3))
def groups(w):
    roots=list(range(7))
    for a,b in combinations(range(7),2):
        swap={a:b,b:a}
        if all(w[i]==w[T.index(tuple(sorted(swap.get(v,v) for v in t)))] for i,t in enumerate(T)): roots[b]=roots[a]
    named={};return tuple(named.setdefault(i,len(named)) for i in roots)
def case(args):
    w,ms=args;g=groups(w);n=max(g)+1
    if n==7:return dict(word=w,result='KEEP',method='no transposition')
    if any(g.count(i)>2 for i in set(g)):return dict(word=w,result='EXCLUDED',method='three antipodes')
    pairs=list(combinations_with_replacement(range(n),2));L={e:z3.Real(f'l{e[0]}{e[1]}') for e in pairs};u=z3.Reals(' '.join('u'+str(i) for i in range(n)))
    ix=lambda i,j:tuple(sorted((i,j)))
    def row(t):
        a,b,c=sorted(g[i]for i in t);d=[0]*len(pairs)
        for e in (ix(a,b),ix(a,c),ix(b,c)):d[pairs.index(e)]+=1
        return tuple(d)
    B={};eq=[];S=z3.SolverFor('QF_LRA');S.set(timeout=ms)
    for t,c in zip(T,w):
        a=row(t)
        if c in B:
            r=tuple(x-y for x,y in zip(a,B[c]))
            if any(r):eq.append(r)
        else:B[c]=a
    lrad=lambda row:z3.Sum([q*L[e] for q,e in zip(row,pairs) if q])
    for r in eq:S.add(lrad(r)==0)
    for a,b in zip(sorted(B),sorted(B)[1:]):S.add(lrad(B[a])<lrad(B[b]))
    S.add(z3.Distinct(*u))
    ab=lambda x:z3.If(x>=0,x,-x)
    for (i,j),(k,l) in combinations(pairs,2):
        a,b=L[i,j],L[k,l];c,d=ab(u[i]+u[j]),ab(u[k]+u[l])
        S.add((a>b)==(c>d),(a==b)==(c==d))
    for i,k in combinations(range(n),2):
        for j,l in combinations(range(n),2):
            det=L[ix(i,j)]+L[ix(k,l)]-L[ix(i,l)]-L[ix(k,j)]
            S.add((det>0)==((u[i]>u[k])==(u[j]>u[l])),det!=0)
    if S.check()==z3.unsat:
        q=subprocess.run(['cvc5','--lang=smt2','--tlimit-per='+str(ms)],input='(set-logic QF_LRA)\n'+S.to_smt2(),text=True,capture_output=True,check=True)
        assert q.stdout.strip()=='unsat'
        return dict(word=w,result='EXCLUDED',method='hyperbola log convexity',engines=['z3','cvc5'])
    eq.append(tuple(int(i==0)for i in range(len(pairs)))) # homogeneous common scale
    basis=s.Matrix.hstack(*s.Matrix(eq).nullspace())
    vs=s.symbols('x:'+str(basis.cols));den=s.ilcm(*[v.q for v in basis]) if basis.rows*basis.cols>1 else 1
    mon=[s.prod(x**int(den*basis[i,j]) for j,x in enumerate(vs)) for i in range(len(pairs))]
    M=s.Matrix(n,n,lambda i,j:mon[pairs.index(ix(i,j))])
    def num(a):return s.together(a).as_numer_denom()[0].expand()
    def terms(a):
        a=num(a);f,fs=s.factor_list(a,*vs);return (f,{p for p,count in fs})
    guard=set(vs)
    pos=list(vs)
    for i,j in combinations(range(n),2):
        v=num(M[i,i]*M[j,j]-M[i,j]**2);pos.append(v)
        coef,fs=terms(v)
        if not coef:return dict(word=w,result='EXCLUDED',method='rank-one pair')
        guard.update(fs)
    triples=list(combinations(range(n),3))
    for i,a in enumerate(triples):
        for b in triples[i:]:
            det=M.extract(a,b).det();coef,fs=terms(det)
            if not coef:continue
            h=s.prod(fs-guard)
            if h==1:return dict(word=w,result='EXCLUDED',method='nonzero Gram minor',rows=a,cols=b,
                                variables=list(map(str,vs)),exponent_matrix=[[int(den*t) for t in basis.row(i)] for i in range(basis.rows)],
                                factors=sorted(map(str,fs)),principal_minor_numerators=list(map(str,pos[len(vs):])))
    return dict(word=w,result='KEEP',method='no contradiction in these minors or log inequalities')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('prior');a.add_argument('--ms',type=int,default=9000);a.add_argument('--workers',type=int,default=12);p=a.parse_args()
    ws=[r['word'] for r in map(json.loads,open(p.prior)) if r['result']=='KEEP']
    with ProcessPoolExecutor(p.workers)as ex:
        fs=[ex.submit(case,(w,p.ms))for w in ws]
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
