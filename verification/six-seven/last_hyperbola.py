"""Exact hyperbola obstruction for the remaining symmetric seven-point word."""
import json
from itertools import combinations, combinations_with_replacement
import sympy as s

WORD = "00133341141122634114112266223353354"
GROUPS = (0, 0, 1, 1, 2, 3, 3)

def run():
    triangles = list(combinations(range(7),3))
    swappable = set()
    for a,b in combinations(range(7),2):
        swap={a:b,b:a}
        if all(WORD[j]==WORD[triangles.index(tuple(sorted(swap.get(i,i) for i in tr)))] for j,tr in enumerate(triangles)):
            swappable.add((a,b))
    assert swappable=={(i,j) for i,j in combinations(range(7),2) if GROUPS[i]==GROUPS[j]}
    pairs = list(combinations_with_replacement(range(4), 2))
    aa, m, t = s.symbols("A m T", positive=True)
    x, y = s.symbols("x y")
    # Gram matrix divided by F01, written in terms of A=F00/F01 and m=F02/F03.
    gram = s.Matrix([
        [aa, 1, m/aa**2, 1/aa**2],
        [1, aa**-3, 1/(aa*m**5), m**2/aa],
        [m/aa**2, 1/(aa*m**5), t, m**3/aa],
        [1/aa**2, m**2/aa, m**3/aa, 1/(aa*m**10)]])
    classes, rows = {}, []
    for tri, colour in zip(combinations(range(7), 3), WORD):
        ijk = sorted(GROUPS[i] for i in tri)
        entries = list(combinations(ijk, 2))
        row = s.Matrix([[entries.count(e) for e in pairs]])
        value = s.factor(s.prod(gram[e] for e in entries))
        if colour in classes:
            ref, val = classes[colour]
            rows.append(row-ref)
            assert value == val
        else:
            classes[colour] = row, value
    unit = lambda e: s.Matrix([[int(p==e) for p in pairs]])
    rows += [unit((0,1)),unit((0,0)),unit((0,2))-unit((0,3)),unit((2,2))]
    # Taking logs, these prescriptions and the equalities uniquely fix every entry.
    assert s.Matrix.vstack(*rows).rank()==len(pairs)
    scale = s.diag(aa,1,1,1)
    S = aa*scale*gram*scale
    p = x**2*(1-x)-y**5+2*x**2*y**6-x**3*y**7
    q = x**2*(2-x)*y**4-y**3-x**3*y+x**2
    p0=s.factor(S.extract((0,1,3),(0,1,3)).det())
    q0=s.factor(S.extract((0,1,2),(0,1,3)).det())
    def monomial(num, den):
        v=s.factor(num/den.subs({x:aa**2,y:m**2}))
        assert len(s.expand(v).as_ordered_terms())==1 and t not in v.free_symbols
        c,rest=v.as_coeff_Mul()
        assert c and all(e.is_Integer and z in (aa,m) for z,e in rest.as_powers_dict().items())
        return str(v)
    factors=[monomial(p0,p),monomial(q0,q)]
    u,v,w=gram[0,0],gram[1,1],gram[0,1]
    D=u*v-w**2
    rect=[]
    for k in (2,3):
        P=v*gram[0,k]-w*gram[1,k]
        Q=u*gram[1,k]-w*gram[0,k]
        h=s.fraction(s.cancel(w*(P**2+Q**2-D**2)+(u+v)*P*Q))[0]
        terms={}
        for (i,j),coef in s.Poly(h,aa,m).terms():
            assert i%2==0 and j%2==0
            terms[i//2,j//2]=coef
        rect.append(s.Poly.from_dict(terms,(x,y)).as_expr())
    rp=s.resultant(p,q,x)
    extra=[s.resultant(q,h,x) for h in rect]
    common=s.factor(s.gcd_list([rp,*extra]))
    left=s.Poly(common,y)
    for k in (0,1,-1):
        while left.eval(k)==0:left=left.exquo(s.Poly(y-k,y))
    other=left.count_roots(0,1)
    assert other==0
    cvals=[classes[str(i)][1] for i in range(7)]
    assert s.simplify(cvals[3]/cvals[1]-1/m**2)==0
    assert s.simplify(cvals[2]/cvals[1]-m**2/aa**2)==0
    assert s.simplify(cvals[3]/cvals[2]-aa**2/m**4)==0
    return dict(word=WORD,result="EXCLUDED",method="rectangular hyperbola and univariate resultants",
                gram_log_rank=len(pairs),colour_products=list(map(str,cvals)),minor_factors=factors,
                rank_polynomials=list(map(str,(p,q))),rectangular_polynomials=list(map(str,rect)),
                gcd_of_resultants=str(common),remaining_roots_in_open_unit_interval=int(other))
if __name__=="__main__":print(json.dumps(run(),indent=2))
