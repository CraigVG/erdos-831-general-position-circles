"""Exact seven-point search in two rotated equilateral triangles and their centre."""
from fractions import Fraction
from itertools import combinations
from math import gcd
import json
import sys
T=list(combinations(range(7),3))
Q=list(combinations(range(7),4))
def det(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])
def d(a,b):return (a[0]-b[0])**2+3*(a[1]-b[1])**2
def circle(a,b,c,e):
    v=[(p[0]-a[0],p[1]-a[1],d(p,a)) for p in (b,c,e)]
    i,j,k=v
    return i[0]*(j[1]*k[2]-j[2]*k[1])-i[1]*(j[0]*k[2]-j[2]*k[0])+i[2]*(j[0]*k[1]-j[1]*k[0])
def points(p,r,q):
    return [(2*q,0),(-q,q),(-q,-q),(2*p,2*r),(-p-3*r,p-r),(-p+3*r,-p-r),(0,0)]
def inspect(P):
    if any(det(*(P[i] for i in t))==0 for t in T) or any(circle(*(P[i] for i in t))==0 for t in Q):return None
    vals={}
    for i,j,k in T:
        a,b,c=[P[v] for v in (i,j,k)]
        sq=Fraction(d(a,b)*d(b,c)*d(c,a),12*det(a,b,c)**2)
        vals.setdefault(str(sq),[]).append([i,j,k])
    return vals
def search(N):
    best=12;chosen=None
    # Each of the seven orbits of non-central triples and mixed central triples
    # is cheap to evaluate. Check all determinants and all radii on every record.
    for q in range(2,N+1):
        for p in range(2,q):
            for r in range(1,p):
                if p*p+3*r*r>=q*q or gcd(gcd(p,r),q)>1:continue
                P=points(p,r,q)
                vals=inspect(P)
                if vals and len(vals)<best:
                    best=len(vals)
                    chosen={'parameters':[p,r,q],'points_x_y_over_sqrt3':P,'squared_radii':vals}
    return chosen
if __name__=='__main__':print(json.dumps(search(int(sys.argv[1])),indent=2))
