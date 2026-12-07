"""Second, direct SMT-LIB implementation of the fixed-sign linear angle test."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from itertools import combinations,permutations
import argparse,json,subprocess

V=range(7);T=list(combinations(V,3));Q=list(combinations(V,4));E=list(combinations(V,2))
def flag(args):
    perm=sum(a>b for j,a in enumerate(args) for b in args[j+1:])%2
    if 7 in args:
        key=tuple(sorted(a for a in args if a!=7));return T.index(key),1-perm
    key=tuple(sorted(args));return (T.index(key) if len(key)==3 else 35+Q.index(key)),perm
def th(i,j,k):return 'a'+str(i)+''.join(map(str,sorted((j,k))))
def ds(i,j):return 'd'+''.join(map(str,sorted((i,j))))
def assert_(body):return '(assert '+body+')'
def basic():
    out=['(set-logic QF_LRA)']
    for e in E:
        d=ds(*e);out+=['(declare-const '+d+' Real)',assert_('(> '+d+' 0)')]
    for t in T:
        al=[th(v,*[i for i in t if i!=v]) for v in t]
        for a in al:out+=['(declare-const '+a+' Real)',assert_('(and (> '+a+' 0) (< '+a+' 1))')]
        out.append(assert_('(= (+ '+' '.join(al)+') 1)'))
    return out
pencils=[([flag((i,a,b)),flag((i,b,c)),flag((i,c,a))],(th(i,a,b),th(i,b,c),th(i,c,a)))
    for i in V for a,b,c in combinations([v for v in V if v!=i],3)]
grassmann=[[flag(ab+p) for p in [(i,j),(k,l),(i,k),(j,l),(i,l),(j,k)]]
    for ab in combinations(range(8),2) for i,j,k,l in combinations([v for v in range(8) if v not in ab],4)]
chords=[(T.index(tuple(sorted((i,j,k)))),T.index(tuple(sorted((i,j,l)))),
         flag((i,j,k,l)),flag((i,j,l)),flag((i,j,k)),(i,j,k),th(k,i,j),th(l,i,j),ds(i,k),ds(j,k),ds(i,j))
    for i,j in E for k,l in permutations([v for v in V if v not in (i,j)],2)]

def query(w,mask):
    uh,ul,oh,ol=[int(x,16) for x in mask.split(',')]
    used=uh<<64|ul;positive=oh<<64|ol
    def get(f):
        i,p=f
        return (((positive>>i)&1)^p) if ((used>>i)&1) else None
    for gp in grassmann:
        a,b,c,d,e,f=map(get,gp)
        if None not in (a,b,c,d,e,f) and len({a^b,1^c^d,e^f})==1:return 'gp',[]
    constraints=[]
    for f,angs in pencils:
        a,b,c=map(get,f)
        if None in (a,b,c):continue
        x,y,z=angs
        if a==b==c:expr=f'(= (+ {x} {y} {z}) 2)'
        else:
            if a==b:lhs,rhs=(x,y),z
            elif b==c:lhs,rhs=(y,z),x
            else:lhs,rhs=(z,x),y
            expr=f'(= (+ {lhs[0]} {lhs[1]}) {rhs})'
        constraints.append(assert_(expr))
    seen={}
    for u,v,I,ol_,ok,key,angle,other,ik,jk,ij in chords:
        if w[u]<w[v]:continue
        i=get(I);o=get(ol_)
        if None in (i,o):continue
        acute=i==o
        if key in seen and seen[key]!=acute:return 'sign',[]
        if key not in seen:
            op,cmp=('<','>') if acute else ('>','<')
            constraints.append(assert_(f'({op} (* 2 {angle}) 1)'))
            constraints.append(assert_(f'({cmp} (+ {ik} {jk}) {ij})'))
            seen[key]=acute
        folded=angle if acute else f'(- 1 {angle})'
        if w[u]>w[v]:constraints.extend([assert_(f'(< {folded} {other})'),assert_(f'(< {folded} (- 1 {other}))')])
        else:
            k=get(ok)
            if k is not None:
                same=(1-i)==k
                rhs=other if same else f'(- 1 {other})'
                constraints.append(assert_(f'(= {folded} {rhs})'))
    return 'solve',constraints
def batch(arg):
    jobs,ms=arg
    result=[]
    with subprocess.Popen(['cvc5','--lang=smt2','--incremental','--tlimit-per='+str(ms)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as p:
        p.stdin.write('\n'.join(basic())+'\n')
        for word,masks in jobs:
            counted=[]
            for mask in masks:
                if mask=='*':reason='multiple'
                else:
                    reason,eq=query(word,mask)
                    if reason=='solve':
                        p.stdin.write('(push 1)\n'+'\n'.join(eq)+'\n(check-sat)\n(pop 1)\n');p.stdin.flush()
                        reason=p.stdout.readline().strip();assert reason in ('unsat','sat','unknown'),reason
                counted.append(reason)
                if reason not in ('gp','sign','unsat'):break
            result.append(dict(word=word,result='EXCLUDED' if all(q in ('gp','sign','unsat') for q in counted) else 'KEEP',reasons=counted))
        p.stdin.write('(exit)\n');p.stdin.flush()
    return result
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('files',nargs='+');a.add_argument('--workers',type=int,default=20);a.add_argument('--ms',type=int,default=6000);args=a.parse_args()
    jobs=[]
    for f in args.files:
        for row in open(f):
            w,*m=row.split();jobs.append((w,m))
    with ProcessPoolExecutor(args.workers) as ex:
        fs=[ex.submit(batch,(jobs[i:i+64],args.ms)) for i in range(0,len(jobs),64)]
        for f in as_completed(fs):
            for r in f.result():print(json.dumps(r),flush=True)
