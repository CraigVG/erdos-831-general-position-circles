"""Independent exact symbolic verification of:
1. The exact algebraic bridge between real Cartesian coordinates (x_i, y_i), complex-conjugate
   coordinates (z_i, w_i), and complex direction variables t_{ij} = (w_i - w_j)/(z_i - z_j):
   - Collinearity equivalence
   - Concyclicity equivalence (circle det <-> t_{pr}*t_{qs} - t_{ps}*t_{qr} <-> det[[zw,z,w,1]])
   - Common-chord circumradius factorization in BOTH (x,y) and (z,w):
     R(pqr)^2 - R(pqs)^2 = 0 <=> concyclic(p,q,r,s)=0 OR reflected(p,q,r,s)=0
   - Quadruple consistency identity (2) and radius formula (3)
2. The 36th orbit (0011221220) real positivity proof, verified in PURE REAL ALGEBRA via
   exact reduction modulo the unit-circle ideal <a_j^2 + b_j^2 - 1 : j=1..4> in Singular/SymPy
   (where a_j = cos(th_j/2), b_j = sin(th_j/2), o_j = (a_j^2 - b_j^2, 2 a_j b_j)), checking:
   - All 10 squared circumradius identities
   - Exact real degeneracy identities: 16(A-B)^2 = |P2-P1|^2 |P3-P1|^2 and area2^2 identities
   - Exact resultant Res_C(G1, G2) and positivity certificate W >= 64p > 0
   - Independent verification of sallerk's second elementary proof.
"""
import subprocess
import tempfile
import os
import sympy as sp


def verify_bridge():
    print("=== 1. Bridge Theorem: Real Cartesian (x_i,y_i) <-> (z_i,w_i) <-> Slopes t_{ij} ===", flush=True)
    x1, y1, x2, y2, x3, y3 = sp.symbols('x1 y1 x2 y2 x3 y3', real=True)
    coords = [(sp.Integer(0), sp.Integer(0)), (x1, y1), (x2, y2), (x3, y3)]
    z = [x + sp.I * y for x, y in coords]
    w = [x - sp.I * y for x, y in coords]

    def t(i, j):
        return (w[i] - w[j]) / (z[i] - z[j])

    def dist2(i, j):
        return (coords[i][0] - coords[j][0])**2 + (coords[i][1] - coords[j][1])**2

    def area2(i, j, k):
        return (coords[j][0] - coords[i][0]) * (coords[k][1] - coords[i][1]) - \
               (coords[j][1] - coords[i][1]) * (coords[k][0] - coords[i][0])

    def R2(i, j, k):
        return dist2(i, j) * dist2(j, k) * dist2(k, i) / (4 * area2(i, j, k)**2)

    def circle_det_xy(i, j, k, l):
        M = sp.Matrix([[coords[u][0]**2 + coords[u][1]**2, coords[u][0], coords[u][1], 1]
                       for u in (i, j, k, l)])
        return M.det()

    def circle_det_zw(i, j, k, l):
        M = sp.Matrix([[z[u]*w[u], z[u], w[u], 1] for u in (i, j, k, l)])
        return M.det()

    # (i) Collinearity equivalence
    assert sp.cancel(t(0, 1) - t(0, 2) - 2 * sp.I * area2(0, 1, 2) / (z[1] * z[2])) == 0
    assert sp.expand((z[1] - z[0])*(w[2] - w[0]) - (w[1] - w[0])*(z[2] - z[0]) + 2*sp.I*area2(0, 1, 2)) == 0
    print("  [PASS] Collinearity: t01-t02 == 2i*area2/(z1*z2), Delta_zw == -2i*area2", flush=True)

    # (ii) Concyclicity equivalence (xy circle_det, zw circle_det, and slope cross-ratio)
    cdet_xy = sp.expand(circle_det_xy(0, 1, 2, 3))
    cdet_zw = sp.expand(circle_det_zw(0, 1, 2, 3))
    assert sp.expand(cdet_zw + 2 * sp.I * cdet_xy) == 0 or sp.expand(cdet_zw - 2 * sp.I * cdet_xy) == 0
    num_cyc, _ = sp.fraction(sp.cancel(t(0, 2) * t(1, 3) - t(0, 3) * t(1, 2)))
    ratio_cyc = sp.cancel(num_cyc / cdet_xy)
    assert ratio_cyc in (2*sp.I, -2*sp.I)
    print(f"  [PASS] Concyclicity: circle_det_zw == +-2i*circle_det_xy, num(t02*t13-t03*t12)/circle_det_xy == {ratio_cyc}", flush=True)

    # (iii) Exact common-chord factorization for R2(012) - R2(013) at p0=(0,0), p1=(1,0)
    sub01 = {x1: sp.Integer(1), y1: sp.Integer(0)}
    num_R2, _ = sp.fraction(sp.cancel(R2(0, 1, 2).subs(sub01) - R2(0, 1, 3).subs(sub01)))
    cyc_poly = sp.expand(circle_det_xy(0, 1, 2, 3).subs(sub01))
    ref_zw = sp.expand((w[2]*w[3]*(z[2]-1)*(z[3]-1) - (w[2]-1)*(w[3]-1)*z[2]*z[3]).subs(sub01))
    quot = sp.cancel(num_R2 / (cyc_poly * ref_zw))
    assert not quot.free_symbols and quot != 0, f"Unexpected quot: {quot}"
    print(f"  [PASS] Common-chord factorization: num(R2(012)-R2(013)) / (circle_det_xy * ref_zw) == {quot}", flush=True)

    # (iv) Quadruple point-consistency identity (2)
    eq2 = (t(0, 2) - t(2, 3)) * (t(0, 1) - t(1, 2)) * (t(0, 3) - t(1, 3)) - \
          (t(0, 3) - t(2, 3)) * (t(0, 1) - t(1, 3)) * (t(0, 2) - t(1, 2))
    assert sp.cancel(eq2) == 0
    print("  [PASS] Quadruple point-consistency identity (2) holds identically", flush=True)

    # (v) Coordinate reconstruction and squared circumradius formula (3)
    t_s = lambda i, j: t(i, j).subs(sub01)
    z2_s, z3_s = z[2].subs(sub01), z[3].subs(sub01)
    assert sp.cancel((1 - t_s(1, 2)) / (t_s(0, 2) - t_s(1, 2)) - z2_s) == 0
    assert sp.cancel((1 - t_s(1, 3)) / (t_s(0, 3) - t_s(1, 3)) - z3_s) == 0
    assert sp.cancel(R2(1, 2, 3).subs(sub01) - (-t_s(1,2)*t_s(1,3)*t_s(2,3)*(1 - z2_s)**2 / (t_s(1,3) - t_s(2,3))**2)) == 0
    assert sp.cancel(R2(0, 2, 3).subs(sub01) - (-t_s(0,2)*t_s(0,3)*t_s(2,3)*(0 - z2_s)**2 / (t_s(0,3) - t_s(2,3))**2)) == 0
    print("  [PASS] Coordinate reconstruction z_m and circumradius formula (3) verified identically", flush=True)


def verify_real_case_pure_real_singular():
    print("\n=== 2. Pure-Real Verification of 36th Orbit 0011221220 (Singular + SymPy over Q) ===", flush=True)
    # Use pure real half-angle variables (a1,b1,a2,b2,a3,b3,a4,b4) modulo unit-circle ideal
    # U = <a1^2+b1^2-1, a2^2+b2^2-1, a3^2+b3^2-1, a4^2+b4^2-1>,
    # where a_j = cos(th_j/2), b_j = sin(th_j/2), o_j = (a_j^2 - b_j^2, 2 a_j b_j).
    sing = r"""
ring R = 0, (a1,b1,a2,b2,a3,b3,a4,b4), dp;
ideal U = std(ideal(a1^2+b1^2-1, a2^2+b2^2-1, a3^2+b3^2-1, a4^2+b4^2-1));

// Unit centres o_j = (ox_j, oy_j)
poly ox1 = a1^2 - b1^2; poly oy1 = 2*a1*b1;
poly ox2 = a2^2 - b2^2; poly oy2 = 2*a2*b2;
poly ox3 = a3^2 - b3^2; poly oy3 = 2*a3*b3;
poly ox4 = a4^2 - b4^2; poly oy4 = 2*a4*b4;

// Points P0=(0,0), P1=o1+o2, P2=o1+o3, P3=o2+o4, P4=o3+o4
list Px = 0, ox1+ox2, ox1+ox3, ox2+ox4, ox3+ox4;
list Py = 0, oy1+oy2, oy1+oy3, oy2+oy4, oy3+oy4;

proc d2(int i, int j) {
  return ((Px[i]-Px[j])^2 + (Py[i]-Py[j])^2);
}
proc area2(int i, int j, int k) {
  return ((Px[j]-Px[i])*(Py[k]-Py[i]) - (Py[j]-Py[i])*(Px[k]-Px[i]));
}
// Verify R^2(i,j,k) == num / den  <=>  d2(i,j)*d2(j,k)*d2(k,i)*den - 4*area2(i,j,k)^2*num == 0 mod U
proc check_r2(int i, int j, int k, poly num, poly den) {
  poly df = reduce(d2(i,j)*d2(j,k)*d2(k,i)*den - 4*area2(i,j,k)^2*num, U);
  return (df == 0);
}

// Compute A = cos((th3+th4-th1-th2)/2), B = cos((th2+th4-th1-th3)/2), C = cos((th1+th4-th2-th3)/2)
proc cos4(int s1, int s2, int s3, int s4) {
  poly re = 1; poly im = 0;
  poly nre; poly nim;
  nre = re*a1 - im*(s1*b1); nim = re*(s1*b1) + im*a1; re = nre; im = nim;
  nre = re*a2 - im*(s2*b2); nim = re*(s2*b2) + im*a2; re = nre; im = nim;
  nre = re*a3 - im*(s3*b3); nim = re*(s3*b3) + im*a3; re = nre; im = nim;
  nre = re*a4 - im*(s4*b4); nim = re*(s4*b4) + im*a4; re = nre; im = nim;
  return (reduce(re, U));
}

poly A = cos4(-1, -1,  1,  1);
poly B = cos4(-1,  1, -1,  1);
poly C = cos4( 1, -1, -1,  1);

poly D1 = reduce(4*(1 - A*B) + 4*C*(B - A), U);
poly D2 = reduce(4*(1 - A*B) - 4*C*(B - A), U);

int ok = 1;
ok = ok * (reduce((Px[2]+Px[5]) - (Px[3]+Px[4]), U) == 0);
ok = ok * (reduce((Py[2]+Py[5]) - (Py[3]+Py[4]), U) == 0);
ok = ok * (reduce(d2(2,5) - D1, U) == 0);
ok = ok * (reduce(d2(3,4) - D2, U) == 0);

// 1-indexed points: 1=P0, 2=P1, 3=P2, 4=P3, 5=P4
ok = ok * check_r2(1,2,3, 1, 1);
ok = ok * check_r2(1,2,4, 1, 1);
ok = ok * check_r2(1,3,5, 1, 1);
ok = ok * check_r2(1,4,5, 1, 1);
ok = ok * check_r2(1,2,5, D1, 4*(1-A^2));
ok = ok * check_r2(1,3,4, D2, 4*(1-B^2));
ok = ok * check_r2(2,3,4, D2, 4*(1-C^2));
ok = ok * check_r2(3,4,5, D2, 4*(1-C^2));
ok = ok * check_r2(2,3,5, D1, 4*(1-C^2));
ok = ok * check_r2(2,4,5, D1, 4*(1-C^2));

// Exact real degeneracy identities
printf("check_para_x=%s", reduce((Px[2]+Px[5]) - (Px[3]+Px[4]), U) == 0);
printf("check_para_y=%s", reduce((Py[2]+Py[5]) - (Py[3]+Py[4]), U) == 0);
printf("check_D1=%s", reduce(d2(2,5) - D1, U) == 0);
printf("check_D2=%s", reduce(d2(3,4) - D2, U) == 0);
printf("check_4AB=%s", reduce(4*(A - B)^2 - d2(2,3)*d2(2,4), U) == 0);
printf("check_areaA=%s", reduce(area2(1,2,5)^2 - d2(1,2)*d2(1,5)*(1 - A^2), U) == 0);
printf("check_areaB=%s", reduce(area2(1,3,4)^2 - d2(1,3)*d2(1,4)*(1 - B^2), U) == 0);
printf("check_areaC=%s", reduce(area2(2,3,4)^2 - d2(2,3)*d2(2,4)*(1 - C^2), U) == 0);

ok = ok * (reduce(4*(A - B)^2 - d2(2,3)*d2(2,4), U) == 0);
ok = ok * (reduce(area2(1,2,5)^2 - d2(1,2)*d2(1,5)*(1 - A^2), U) == 0);
ok = ok * (reduce(area2(1,3,4)^2 - d2(1,3)*d2(1,4)*(1 - B^2), U) == 0);
ok = ok * (reduce(area2(2,3,4)^2 - d2(2,3)*d2(2,4)*(1 - C^2), U) == 0);

printf("SINGULAR_REAL_IDENTITIES_OK=%s", ok);
quit;
"""
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as tf:
        tf.write(sing)
        path = tf.name
    try:
        proc = subprocess.run(['Singular', '-q', path], capture_output=True, text=True, check=True)
        print(" ", proc.stdout.strip(), flush=True)
        assert "SINGULAR_REAL_IDENTITIES_OK=1" in proc.stdout
    finally:
        os.unlink(path)

    # Resultant & positivity certificate in BOTH SymPy and Singular!
    a, b, c = sp.symbols('a b c', real=True)
    d1 = 4 * (1 - a*b + c*(b - a))
    d2 = 4 * (1 - a*b - c*(b - a))
    E1 = sp.expand(d1 * (1 - c**2) - d2 * (1 - a**2))
    E2 = sp.expand(d2 * (1 - c**2) - d1 * (1 - b**2))
    G1 = sp.expand((E1 + E2) / 4)
    G2, rem = sp.div(sp.expand(E1 - E2), 4 * (b - a))
    assert rem == 0
    poly_G2 = sp.Poly(G2, c)
    assert poly_G2.degree() == 3 and poly_G2.LC() == -2
    poly_G1 = sp.Poly(G1, c)
    assert poly_G1.degree() == 2 and sp.expand(poly_G1.LC() - (-2*(1 - a*b))) == 0
    res = sp.resultant(G1, G2, c)
    p, q, u = (a - b)**2, (a + b)**2, 4 - (a + b)**2
    W = 64*p + 3*q*u**2 + 4*p**3 + 11*p**2*q + 32*p**2 + 2*p*q*u
    assert sp.expand(2 * res + (a**2 - 1) * (b**2 - 1) * (a*b - 1) * W) == 0
    assert sp.expand(u - (2*(1 - a**2) + 2*(1 - b**2) + p)) == 0
    assert sp.expand(2*(1 - a*b) - ((1 - a**2) + (1 - b**2) + p)) == 0
    print("  [PASS] SymPy resultant & positivity certificate W >= 64p > 0 verified!", flush=True)

    # Cross-check resultant in Singular too!
    sing_res = """
ring R = 0, (a, b, c), dp;
poly d1 = 4*(1 - a*b + c*(b - a));
poly d2 = 4*(1 - a*b - c*(b - a));
poly E1 = d1*(1 - c^2) - d2*(1 - a^2);
poly E2 = d2*(1 - c^2) - d1*(1 - b^2);
poly G1 = (E1 + E2) / 4;
poly G2 = (E1 - E2) / (4*(b - a));
poly Rpoly = resultant(G1, G2, c);
poly p = (a - b)^2;
poly q = (a + b)^2;
poly u = 4 - q;
poly W = 64*p + 3*q*u^2 + 4*p^3 + 11*p^2*q + 32*p^2 + 2*p*q*u;
printf("SINGULAR_RESULTANT_OK=%s", (2*Rpoly + (a^2 - 1)*(b^2 - 1)*(a*b - 1)*W == 0));
quit;
"""
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as tf:
        tf.write(sing_res)
        path = tf.name
    try:
        proc = subprocess.run(['Singular', '-q', path], capture_output=True, text=True, check=True)
        print(" ", proc.stdout.strip(), flush=True)
        assert "SINGULAR_RESULTANT_OK=1" in proc.stdout
    finally:
        os.unlink(path)

    # Second independent proof (sallerk §5c elementary sin^2(gamma)=sin(alpha)*sin(beta))
    X, Y = sp.symbols('X Y', real=True)
    assert sp.expand((X + Y)**2 * (1 - X) - 4 * X**2 * (1 - Y) * (1 - X + Y) -
                     (Y - X) * ((4*X**2 - X + 1)*Y + 3*X*(1 - X))) == 0
    assert sp.expand((4*X**2 - X + 1) - ((2*X - sp.Rational(1, 4))**2 + sp.Rational(15, 16))) == 0
    assert sp.expand(d1*d2*((1-c**2)**2 - (1-a**2)*(1-b**2)) - (d1*(1-c**2)*E2 + d2*(1-c**2)*E1 - E1*E2)) == 0
    print("  [PASS] Independent elementary proof (sallerk §5c second proof) verified!", flush=True)


if __name__ == '__main__':
    verify_bridge()
    verify_real_case_pure_real_singular()
    print("\nALL BRIDGE AND REAL-CASE CHECKS PASSED!", flush=True)
