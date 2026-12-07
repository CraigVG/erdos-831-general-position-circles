"""Seven points in Q(sqrt(33)) x sqrt(3) Q(sqrt(33)), checked in exact arithmetic."""
from itertools import combinations
from collections import defaultdict
import json
import sympy as sp
from seven import points,det,d,circle
u=sp.Symbol('u');P=u*u-33
def red(v):
    n,b=sp.cancel(v).as_numer_denom()
    return sp.rem(n*sp.invert(b,P,u),P,u).expand()
def proof():
    # Here the second displayed coordinate is the true y-coordinate divided by sqrt(3).
    pts=points(sp.Rational(1,2),1-u/6,1)
    assert len({(red(a),red(b)) for a,b in pts})==7
    out=defaultdict(list)
    for t in combinations(range(7),3):
        a,b,c=[pts[k] for k in t]
        area=red(det(a,b,c));assert area!=0
        out[str(red(red(d(a,b))*red(d(a,c))*red(d(b,c))/(12*area**2)))].append(t)
    for t in combinations(pts,4):assert red(circle(*t))!=0
    assert len(out)==8
    return {'u':'positive square root of 33','coordinates_x_y_over_sqrt3':[[str(x),str(y)] for x,y in pts],
            'squared_radii':dict(out),'checked_triples':35,'checked_quadruples':35}
if __name__=='__main__':print(json.dumps(proof(),indent=2))
