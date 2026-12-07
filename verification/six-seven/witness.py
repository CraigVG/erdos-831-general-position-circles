"""Exact six-point witness. All squared-radius arithmetic is in Q[x]/(10x^4-8x^2+1)."""
from itertools import combinations
from collections import defaultdict
import json
import sympy as sp

x=sp.Symbol('x')
P=10*x**4-8*x**2+1
lo,hi=sp.Rational(39,100),sp.Rational(40,100)
def red(expr):
    a,b=sp.cancel(expr).as_numer_denom()
    return sp.rem(a*sp.invert(b,P,x),P,x).expand()
def positive_at_root(expr):
    pol=sp.Poly(red(expr),x)
    assert pol.eval(lo)>0 and pol.eval(hi)>0 and pol.count_roots(lo,hi)==0
def proof():
    p,q,r,K=sp.symbols('p q r K',nonzero=True)
    length=lambda u,v:(u-v)**2+(K/u-K/v)**2
    det=(q-p)*(K/r-K/p)-(r-p)*(K/q-K/p)
    expected=(p*p*q*q+K*K)*(p*p*r*r+K*K)*(q*q*r*r+K*K)/(4*K*K*p*p*q*q*r*r)
    assert sp.cancel(length(p,q)*length(p,r)*length(q,r)/(4*det**2)-expected)==0
    assert sp.Poly(P,x).is_irreducible and sp.Poly(P,x).count_roots(lo,hi)==1
    X=[x,red(x*(10*x*x-7)/(7*x*x-4)),-2*x]
    for a in X:
        positive_at_root(1+a)
        positive_at_root(1-a)
    s=[red((1+a)/(1-a)) for a in X]
    B=red(sp.prod(s))
    # Coordinates +/- (sqrt(s_i), sqrt(B/s_i)). A line meets xy=sqrt(B)
    # at most twice, and a circle cuts the parameter t=x in a monic quartic
    # with constant B. Squaring the forbidden product is sufficient here.
    for a,b in combinations(s,2): assert red(a-b)!=0
    labels=['a','-a','b','-b','c','-c']
    squares=[e for e in s for _ in range(2)]
    for quad in combinations(squares,4):
        assert red(sp.prod(quad)-B**2)!=0
    def radius(a,b,c):
        # For (t,K/t) use the exact triangle radius formula. It depends only on t^2.
        return red(red(a*b+B)*red(a*c+B)*red(b*c+B)*sp.invert(red(4*B*a*b*c),P,x))
    base=radius(*s)
    classes=defaultdict(list)
    for i,j,k in combinations(range(6),3):
        val=red(radius(squares[i],squares[j],squares[k])/base)
        classes[str(val)].append([labels[a] for a in (i,j,k)])
    assert sorted(map(len,classes.values()))==[2,2,4,4,8]
    return {'relative_squared_radii':dict(classes),'root_polynomial':str(P),
            'isolating_interval':[str(lo),str(hi)],'checked_triples':20,'checked_quadruples':15}
if __name__=='__main__':print(json.dumps(proof(),indent=2))
