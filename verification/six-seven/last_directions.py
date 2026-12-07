"""Characteristic-zero tests of the last words using common-chord directions alone."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from itertools import combinations
from collections import Counter
import argparse,json,random,re,subprocess
from pathlib import Path
import sympy as s
V=range(7);T=list(combinations(V,3));E=list(combinations(V,2));Q=list(combinations(V,4))
def eliminate(slopes,rows):
    """A row (s,v) means s*x**v=1 on the complex torus. Preserve both signs of square roots."""
    if any(b==-1 and not any(v) for b,v in rows):return
    rows=[(b,v)for b,v in rows if any(v)]
    pivots=[(sum(map(abs,v)),abs(sum(v)),i,j)for i,(sg,v)in enumerate(rows)for j,k in enumerate(v)if abs(k)==1]
    if pivots:
        *_,i,j=min(pivots);a,p=rows[i]
        def sub(t):
            b,v=t;k=v[j]*p[j]
            return b*a**(k%2),tuple(x-k*y for h,(x,y)in enumerate(zip(v,p))if h!=j)
        yield from eliminate(list(map(sub,slopes)),[sub(r) for h,r in enumerate(rows) if h!=i]);return
    for i,(b,p) in enumerate(rows):
        if b==1 and all(k%2==0 for k in p):
            for b0 in (-1,1):yield from eliminate(slopes,rows[:i]+[(b0,tuple(k//2 for k in p))]+rows[i+1:])
            return
    yield slopes,rows

def reduce_basis(slopes,rows):
    """Shorten monomial exponents. The checked integer inverse makes this a change of variables."""
    M=s.Matrix([v for sign,v in slopes])
    B=M.T
    raw='['+'\n'.join('['+' '.join(map(str,B.row(i)))+']'for i in range(B.rows))+']'
    p=subprocess.run(['fplll','-a','lll'],input=raw,text=True,capture_output=True,check=True)
    rr=s.Matrix([[int(k)for k in line.split()] for line in re.findall(r'\[([^\[\]]+)\]',p.stdout)])
    U=rr*B.T*(B*B.T).inv()
    assert U*B==rr and abs(U.det())==1 and all(t.is_Integer for t in U)
    tr=lambda v:tuple(int(q) for q in (U*s.Matrix(v)))
    return [(sg,tr(v))for sg,v in slopes],[(sg,tr(v))for sg,v in rows]

def add(a,b,neg=1):
    r=Counter(a)
    for k,v in b.items():r[k]+=neg*v
    return {k:v for k,v in r.items() if v}
def mul(a,b):
    r=Counter()
    for u,v in a.items():
        for x,y in b.items():r[tuple(i+j for i,j in zip(u,x))]+=v*y
    return {k:v for k,v in r.items() if v}
def data(w,seed):
    pm=list(V)
    if seed:random.Random(seed).shuffle(pm)
    w=''.join(w[T.index(tuple(sorted(pm[i] for i in t)))] for t in T)
    ed=lambda a,b:E.index(tuple(sorted((a,b))))
    rows=[]
    for i,j in E:
        for k,l in combinations(sorted(set(V)-{i,j}),2):
            if w[T.index(tuple(sorted((i,j,k))))]!=w[T.index(tuple(sorted((i,j,l))))]:continue
            v=[0]*len(E)
            for a,b in [(i,k),(i,l)]:v[ed(a,b)]+=1
            for a,b in [(j,k),(j,l)]:v[ed(a,b)]-=1
            rows.append((1,tuple(v[1:])))
    start=[(1,tuple(int(j==i) for j in range(20)))for i in range(-1,20)]
    for slopes,remaining in eliminate(start,rows):
        slopes,remaining=reduce_basis(slopes,remaining)
        nv=len(slopes[0][1]);xs=s.symbols('x:'+str(nv));zero=(0,)*nv
        def t(a,b):
            sg,v=slopes[ed(a,b)];return {v:sg}
        def diff(a,b,c,d):return add(t(a,b),t(c,d),-1)
        def aspoly(d):
            # Subtracting the minimum exponents removes an everywhere-nonzero Laurent monomial.
            if not d:return s.Integer(0)
            shift=[min(k[i] for k in d)for i in range(nv)]
            return s.Poly.from_dict({tuple(n-x for n,x in zip(k,shift)):v for k,v in d.items()},xs).as_expr()
        def fac(d):
            if not d:return None
            c,ff=s.factor_list(aspoly(d),*xs);return None if not c else {f for f,e in ff}
        # The three lines of a triangle have distinct directions. Concyclicity would
        # make the two opposite angle directions in the cross ratio agree.
        guards=set(xs)
        G=[diff(a,b,a,c)for tri in T for a in tri for b,c in [sorted(set(tri)-{a})]]
        for a,b,c,d in Q:G.append(add(mul(t(a,c),t(b,d)),mul(t(a,d),t(b,c)),-1))
        for gd in G:
            fs=fac(gd)
            if fs is None:break
            guards.update(fs)
        else:
            eq=[add({v:sg},{zero:1},-1)for sg,v in remaining]
            for a,b,c,d in Q:
                p=mul(mul(diff(a,c,c,d),diff(a,b,b,c)),diff(a,d,b,d))
                q=mul(mul(diff(a,d,c,d),diff(a,b,b,d)),diff(a,c,b,c))
                eq.append(add(p,q,-1))
            # Their multiplicities do not change the zero set of an equation. Only
            # factors already proved nonzero are dropped before the Singular saturation.
            F=set()
            for p in eq:
                f=fac(p)
                if f is None:continue
                v=s.prod(f-guards)
                if v==1:break
                F.add(v)
            else:
                yield xs,F,guards
def case(args):
    w,seed,ms,dump=args;rr=[]
    for xs,F,G in data(w,seed):
        sg=lambda p:str(p).replace('**','^')
        fs=sorted(F,key=lambda p:(s.total_degree(p),len(str(p)),str(p)))
        gs=sorted(G,key=lambda p:(s.total_degree(p),len(str(p)),str(p)))
        fx=','.join(map(sg,fs)) or '0';gx=','.join(map(sg,gs)) or '1'
        script=f'''LIB "elim.lib";ring R=0,({','.join(map(str,xs))}),dp;list F={fx};list G={gx};
ideal I=0;int i,j;
for(i=1;i<=size(F);i++){{
 I=std(I+ideal(reduce(F[i],I)));if(reduce(1,I)==0){{break;}}
 if(i==2 || i==4 || i==6 || i==size(F)){{
  for(j=1;j<=size(G);j++){{I=std(sat(I,ideal(G[j]))[1]);if(reduce(1,I)==0){{break;}}}}
 }}if(reduce(1,I)==0){{break;}}
}}
if(reduce(1,I)==0){{"UNIT";}}else{{printf("OPEN %s",dim(I));I;}}quit;'''
        if dump:
            dest=Path(dump);dest.mkdir(parents=True,exist_ok=True)
            (dest/f"{w}-seed{seed}-branch{len(rr)}.sing").write_text(script+"\n")
        try:
            q=subprocess.run(['Singular','-q'],input=script,text=True,capture_output=True,timeout=ms)
            assert q.returncode==0 and '?' not in q.stdout,(q.stdout[-300:],q.stderr)
            ans=q.stdout.strip()
        except subprocess.TimeoutExpired:ans='TIMEOUT'
        rr.append({'variables':len(xs),'equations':len(F),'result':ans})
    return {'word':w,'permutation_seed':seed,'result':'EXCLUDED' if all(q['result']=='UNIT'for q in rr)else 'KEEP','branches':rr}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('words');a.add_argument('--seconds',type=int,default=55);a.add_argument('--seeds',type=int,default=6);a.add_argument('--seed',type=int);a.add_argument('--dump');a.add_argument('--workers',type=int,default=12);p=a.parse_args()
    with ProcessPoolExecutor(p.workers) as ex:
        fs=[ex.submit(case,(w,k,p.seconds,p.dump))for w in open(p.words).read().split()for k in ([p.seed] if p.seed is not None else range(p.seeds))]
        for f in as_completed(fs):print(json.dumps(f.result()),flush=True)
