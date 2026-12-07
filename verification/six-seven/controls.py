"""Exact coordinate controls for equality, ordering, and the complete relaxation."""
from fractions import Fraction as F
from itertools import combinations
import json
from angles import test
from signs import build
def radius(P,t):
    a,b,c=[P[v] for v in t]
    ds=lambda p,q:(p[0]-q[0])**2+(p[1]-q[1])**2
    det=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    return F(ds(a,b)*ds(a,c)*ds(b,c),4*det**2)
def word(P):
    vals=[radius(P,k) for k in combinations(range(len(P)),3)]
    s=sorted(set(vals));return ''.join(str(s.index(v)) for v in vals)
def main():
    out=[]
    configs=[[(0,0),(0,7),(2,6),(4,3),(6,9)],
             [(0,0),(0,7),(2,6),(4,3),(6,2),(6,9)],
             [(0,0),(0,3),(1,1),(2,1)]]
    for p in configs:
        for pp in [p,list(reversed(p))]:
            w=word(pp);seq=''.join(sorted(set(w)))
            check=test((len(pp),w,seq,12000))
            assert check['result']=='sat',check
            out.append(check)
    return out
if __name__=='__main__':print(json.dumps(main(),indent=2))
