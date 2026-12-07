"""Exact real inequality, upper-bound witness and independent combinatorial controls.

The real inequality is sallerk's common-point argument (NOTE.md section 5c,
commit 91416d132a251a9eb76dc2a2e8cf58ab05829d53). The identities below
recompute its inputs from the coordinates and its resultant from its equations.
"""
from collections import Counter
from itertools import combinations, permutations, product
import math
import sympy as sp


def real_case():
    # z_i are unit complex numbers, o_i=z_i^2 are the four circle centres.
    z = sp.symbols('u:4')
    z0, z1, z2, z3 = z
    centres = [t**2 for t in z]
    o0, o1, o2, o3 = centres
    coords = [0, o0+o1, o0+o2, o1+o3, o2+o3]
    conj = lambda f: sp.sympify(f).xreplace({t: 1/t for t in z})
    norm = lambda f: f*conj(f)
    cos = lambda e: (e+1/e)/2
    alpha, beta, gamma = map(cos, (z2*z3/(z0*z1), z1*z3/(z0*z2), z0*z3/(z1*z2)))
    delta1 = 4*(1-alpha*beta+gamma*(beta-alpha))
    delta2 = 4*(1-alpha*beta-gamma*(beta-alpha))
    assert sp.cancel(alpha-beta-(o0-o3)*(o1-o2)/(2*z0*z1*z2*z3)) == 0
    assert sp.cancel(norm(coords[1]-coords[4])-delta1) == 0
    assert sp.cancel(norm(coords[2]-coords[3])-delta2) == 0
    identities = [((0,1,2),1,1), ((0,1,3),1,1), ((0,2,4),1,1), ((0,3,4),1,1),
                  ((0,1,4),delta1,4*(1-alpha**2)), ((0,2,3),delta2,4*(1-beta**2)),
                  ((1,2,3),delta2,4*(1-gamma**2)), ((2,3,4),delta2,4*(1-gamma**2)),
                  ((1,2,4),delta1,4*(1-gamma**2)), ((1,3,4),delta1,4*(1-gamma**2))]
    for (i,j,k),numerator,denominator in identities:
        v, w = coords[j]-coords[i], coords[k]-coords[i]
        twice_i_area = v*conj(w)-w*conj(v)
        assert sp.cancel(norm(v)*norm(w)*norm(w-v)*denominator + twice_i_area**2*numerator) == 0
    a,b,c = sp.symbols('A B C')
    d1,d2 = 4*(1-a*b+c*(b-a)),4*(1-a*b-c*(b-a))
    e1,e2 = d1*(1-c**2)-d2*(1-a**2), d2*(1-c**2)-d1*(1-b**2)
    g1,g2 = sp.cancel((e1+e2)/4),sp.cancel((e1-e2)/(4*(b-a)))
    assert sp.denom(g2) == 1
    res = sp.resultant(g1, g2, c)
    p,q,u = (a-b)**2,(a+b)**2,4-(a+b)**2
    positive = 64*p+3*q*u**2+4*p**3+11*p**2*q+32*p**2+2*p*q*u
    assert sp.expand(2*res+(a**2-1)*(b**2-1)*(a*b-1)*positive) == 0
    assert sp.expand(u-(2*(1-a**2)+2*(1-b**2)+p)) == 0
    return {'proof': 'real positivity', 'squared_radius_identities': len(identities),
            'resultant_certificate': '64p+3qu^2+4p^3+11p^2q+32p^2+2pqu, p>0, q,u>=0'}


def witness_and_controls(representatives):
    from verify831 import EDGES, TRIPLES, CHORDS, orbit, rename
    # Independent enumeration uses missing pairs in K5 and named colours.
    # A vertex pair occurs in the three triples whose complementary edges
    # form a triangle, so the chord obstruction is a monochromatic triangle.
    triangle_edges = [[EDGES.index(e) for e in combinations(t,2)] for t in TRIPLES]
    complement = [EDGES.index(tuple(i for i in range(5) if i not in t)) for t in TRIPLES]
    raw = Counter()
    for colors in product(range(3), repeat=10):
        if all(len({colors[j] for j in indices}) > 1 for indices in triangle_edges):
            raw[rename(colors[j] for j in complement)] += 1
    expected = {member for rep in representatives for member in orbit(rep)}
    assert set(raw) == expected
    assert all(count == math.perm(3, len(set(lab))) for lab,count in raw.items())
    points = [(0,0), (0,7), (2,6), (4,3), (6,9)]
    triples = list(combinations(range(5),3))
    radii = []
    for i,j,k in triples:
        (ax,ay),(bx,by),(cx,cy) = points[i],points[j],points[k]
        u,v = (bx-ax,by-ay),(cx-ax,cy-ay)
        det = u[0]*v[1]-u[1]*v[0]
        assert det != 0
        sides = [(bx-ax,by-ay),(cx-bx,cy-by),(ax-cx,ay-cy)]
        radii.append(sp.Rational(math.prod(x*x+y*y for x,y in sides),4*det*det))
    for group in combinations(points,4):
        assert sp.det(sp.Matrix([[x*x+y*y,x,y,1] for x,y in group])) != 0
    assert len(set(radii)) == 4
    # Verify both possible common-chord angle choices against realizable
    # examples. A square is the excluded concyclic alternative.
    def geometry_sanity(pts, general):
        z = [sp.sympify(x)+sp.I*y for x,y in pts]
        def t(i,j):
            return sp.cancel(sp.conjugate(z[j]-z[i])/(z[j]-z[i]))
        def rr(i,j,k):
            return sp.cancel(-t(i,j)*t(i,k)*t(j,k)*(z[i]-z[j])**2/(t(i,k)-t(j,k))**2)
        for i,j,k,l in permutations(range(len(z)),4):
            same = rr(i,j,k) == rr(i,j,l)
            cyclic = sp.cancel(t(i,k)*t(j,l)-t(i,l)*t(j,k)) == 0
            reflected = sp.cancel(t(i,k)*t(i,l)-t(j,k)*t(j,l)) == 0
            assert same == (cyclic or reflected)
            if general:
                assert not cyclic
            identity = ((t(i,k)-t(k,l))*(t(i,j)-t(j,k))*(t(i,l)-t(j,l))
                        -(t(i,l)-t(k,l))*(t(i,j)-t(j,l))*(t(i,k)-t(j,k)))
            assert sp.cancel(identity) == 0
        return [rr(i,j,k) for i,j,k in combinations(range(len(z)),3)]
    assert geometry_sanity(points, True) == radii
    geometry_sanity([(0,0),(1,0),(1,1),(0,1)],False)
    # Feed the realizable pattern into the same Laurent elimination that is used
    # for exclusion. At least one branch must contain these exact Gaussian rationals.
    from verify831 import VARIABLES, chord_relations, slope_branches, equations
    rows,joins = chord_relations(rename(radii))
    z = [sp.sympify(x)+sp.I*y for x,y in points]
    unit = z[1]-z[0]
    z = [sp.cancel((w-z[0])/unit) for w in z]
    actual = [sp.cancel(sp.conjugate(z[j]-z[i])/(z[j]-z[i])) for i,j in EDGES]
    starting = [(1,tuple(int(i==j) for j in range(9))) for i in range(-1,9)]
    admissible_branches = 0
    for slopes,extra in slope_branches(starting,rows):
        nvars = len(slopes[0][1])
        unit_coordinates = [(1,tuple(int(i==j) for j in range(nvars))) for i in range(nvars)]
        values = [actual[slopes.index(e)] for e in unit_coordinates]
        def evaluate(item):
            sign,row = item
            return sp.cancel(sign*sp.prod(v**p for v,p in zip(values,row)))
        if list(map(evaluate,slopes)) != actual or any(evaluate(r)!=1 for r in extra):
            continue
        eqs,guards = equations(slopes,extra,joins)
        sub = dict(zip(VARIABLES,values))
        assert all(sp.cancel(p.xreplace(sub)) == 0 for p in eqs)
        assert all(sp.cancel(p.xreplace(sub)) != 0 for p in guards)
        admissible_branches += 1
    assert admissible_branches > 0
    return {'named_colourings_after_chord_filter': sum(raw.values()), 'witness_points':points,
            'witness_branches_recovered':admissible_branches,
            'squared_radii_in_triple_order':list(map(str,radii))}
