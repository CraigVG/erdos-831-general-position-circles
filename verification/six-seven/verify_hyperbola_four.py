"""Check two convexity contradictions and two factored Gram minors without refactoring them."""
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import argparse,json
import sympy as s
from hyperbola_torus import case

def verify_minor(row):
    w=row["word"];vertices=range(7);triangles=list(combinations(vertices,3))
    groups=[]
    for v in vertices:
        for i,group in enumerate(groups):
            a=group[0];perm={v:a,a:v}
            if all(w[k]==w[triangles.index(tuple(sorted(perm.get(j,j) for j in t)))] for k,t in enumerate(triangles)):
                group.append(v);break
        else:groups.append([v])
    assert len(groups)<7 and all(len(group)<=2 for group in groups)
    groupof={v:i for i,g in enumerate(groups) for v in g}
    pairs=list(combinations_with_replacement(range(len(groups)),2))
    equal=[];seen={}
    for t,c in zip(triangles,w):
        g=sorted(groupof[i] for i in t)
        entries=list(combinations(g,2));exponents=s.Matrix([[entries.count(e) for e in pairs]])
        if c in seen:equal.append(exponents-seen[c])
        else:seen[c]=exponents
    equal.append(s.Matrix([[int(i==0) for i in range(len(pairs))]]))
    eq=s.Matrix.vstack(*equal);powers=s.Matrix(row["exponent_matrix"])
    assert eq*powers==s.zeros(eq.rows,powers.cols)
    assert powers.rank()==powers.cols==len(pairs)-eq.rank()
    variables=s.symbols(" ".join(row["variables"]),seq=True)
    assert len(variables)==powers.cols
    value={p:s.prod(x**int(k) for x,k in zip(variables,powers.row(i))) for i,p in enumerate(pairs)}
    gram=s.Matrix(len(groups),len(groups),lambda i,j:value[tuple(sorted((i,j)))])
    def numerator(v):return s.Poly(s.cancel(v).as_numer_denom()[0],*variables,domain=s.QQ)
    # The denominator of every Laurent expression below is a positive monomial.
    principal=[numerator(gram[i,i]*gram[j,j]-gram[i,j]**2) for i,j in combinations(range(len(groups)),2)]
    assert all(not p.is_zero for p in principal) and len(principal)==len(row["principal_minor_numerators"])
    for text,p in zip(row["principal_minor_numerators"],principal):
        # The two numerator conventions can differ by an everywhere-positive monomial.
        ratio=s.cancel(s.sympify(text)/p.as_expr())
        coefficient,monomial=ratio.as_coeff_Mul()
        assert coefficient>0 and (monomial==1 or all(z in variables and k.is_Integer for z,k in monomial.as_powers_dict().items()))
    original=gram.extract(row["rows"],row["cols"]).det()
    remaining=numerator(original)
    assert remaining and not remaining.is_zero
    for text in row["factors"]:
        f=s.Poly(s.sympify(text),*variables,domain=s.QQ)
        assert f.total_degree()>0 and not f.is_zero
        coefs=f.coeffs()
        always_nonzero=all(c>0 for c in coefs) or all(c<0 for c in coefs)
        assert always_nonzero or any(p.rem(f).is_zero for p in principal)
        while remaining.rem(f).is_zero:remaining=remaining.exquo(f)
    assert len(remaining.terms())==1 and not remaining.is_zero

def verify(rows,ms):
    assert len(rows)==4 and len({r["word"] for r in rows})==4
    for r in rows:
        if r["method"]=="nonzero Gram minor":
            verify_minor(r)
        else:
            assert r["method"]=="hyperbola log convexity"
            assert case((r["word"],ms))==r
        print(json.dumps(r))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("records",type=Path);p.add_argument("--ms",type=int,default=30000);a=p.parse_args()
    verify(list(map(json.loads,a.records.open())),a.ms)
