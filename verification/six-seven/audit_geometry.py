"""Adversarial controls on metric signs, handedness, right angles and exact witness orders."""
from itertools import permutations,combinations
from random import Random
import json
import sympy as sp
from controls import radius
from angles import test
from five import filters
import witness,witness7

def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def ds(a,b):return sum((p-q)**2 for p,q in zip(a,b))
def power(a,b,c,d):
    # det rows (x,y,x*x+y*y,1), after translating the first point to the origin.
    u,v,w=[(p[0]-a[0],p[1]-a[1],ds(p,a)) for p in (b,c,d)]
    return -(u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]))
def sign(v):return int(v>0)-int(v<0)
def order_of_exact_classes(obj,coordinate,subs,rlabels):
    keys=sorted(obj,key=lambda expr:object_key(expr,subs))
    ranks={tuple(sorted(rlabels[v] for v in t)):str(i) for i,e in enumerate(keys) for t in obj[e]}
    return ''.join(ranks[t] for t in combinations(range(coordinate),3))
def object_key(expr,subs):
    # SymPy compares real radicals by exact signs; no decimal conversion is requested.
    return sp.sympify(expr).subs(subs)
def main():
    rng=Random(831)
    configurations=[[(0,0),(0,7),(2,6),(4,3),(6,2),(6,9)]]
    while len(configurations)<17:
        p=rng.sample([(x,y) for x in range(-12,13) for y in range(-12,13)],7)
        if all(orient(*t) for t in combinations(p,3)) and all(power(*t) for t in combinations(p,4)):
            configurations.append(p)
    comparisons=ties=right=0
    for pts in configurations:
        r={t:radius(pts,t) for t in combinations(range(len(pts)),3)}
        for i,j,k,l in permutations(range(len(pts)),4):
            R,U=[r[tuple(sorted((i,j,s)))] for s in (k,l)]
            a,b,c,d=[pts[v] for v in (i,j,k,l)]
            q=ds(a,c)+ds(b,c)-ds(a,b)
            if q==0:right+=1
            if R>=U:
                comparisons+=1;ties+=int(R==U)
                assert sign(power(a,b,c,d))==sign(orient(a,b,d))*sign(q)
    assert ties and right
    w6=witness.proof()['relative_squared_radii']
    u=sp.Symbol('x');sub={u:sp.sqrt((4-sp.sqrt(6))/10)}
    s6=order_of_exact_classes(w6,6,sub,dict(zip(['a','-a','b','-b','c','-c'],range(6))))
    w7=witness7.proof()['squared_radii']
    s7=order_of_exact_classes(w7,7,{sp.Symbol('u'):sp.sqrt(33)},dict(enumerate(range(7))))
    checks=[]
    for n,w in ((6,s6),(7,s7)):
        res=test((n,w,''.join(sorted(set(w))),45000));assert res['result']=='sat',res
        checks.append(res)
        alltri=list(combinations(range(n),3))
        for u5 in combinations(range(n),5):
            w5=tuple(w[alltri.index(t)] for t in combinations(u5,3))
            assert filters(w5)
    return {'rational_point_sets':len(configurations),'ordered_larger_or_equal_comparisons':comparisons,
            'equal_radius_comparisons':ties,'right_angle_observations':right,'ranked_witness_controls':checks}
if __name__=='__main__':print(json.dumps(main(),indent=2))
