"""Cold review: X_A, X_B, X_C for He-like 1s2p 3P_J at leading order (Z=1 scaled units).

Method: explicit Cartesian wavefunctions, sympy differentiation and exact integration,
explicit 9x9 (M_L x M_S) operator matrices, Clebsch-Gordan projection onto |J M_J>.
Conventions: p = -i grad; Y_lm Condon-Shortley; 1s = e^{-r}/sqrt(pi);
2p_M = R21 Y_1M, R21 = r e^{-r/2}/(2 sqrt 6); psi_M = [1s(1)2p_M(2) - 2p_M(1)1s(2)]/sqrt2.
"""
import sympy as sp
from sympy.physics.quantum.cg import CG

I = sp.I
pi = sp.pi

x1, y1, z1, x2, y2, z2 = sp.symbols('x1 y1 z1 x2 y2 z2', real=True)
X, Y, Zc = sp.symbols('X Y Z', real=True)      # centre of mass R
r, th, ph = sp.symbols('r theta phi', positive=True)

def rad(x, y, z):
    return sp.sqrt(x**2 + y**2 + z**2)

def s1(x, y, z):
    return sp.exp(-rad(x, y, z)) / sp.sqrt(pi)

def p2(M, x, y, z):
    # R21*Y1M = (1/(2 sqrt6)) e^{-r/2} * r*Y1M ; r*Y1M linear in coordinates
    if M == 1:
        lin = -sp.sqrt(sp.Rational(3, 8) / pi) * (x + I * y)
    elif M == -1:
        lin = sp.sqrt(sp.Rational(3, 8) / pi) * (x - I * y)
    else:
        lin = sp.sqrt(sp.Rational(3, 4) / pi) * z
    return sp.exp(-rad(x, y, z) / 2) * lin / (2 * sp.sqrt(6))

Ms = [1, 0, -1]

def sph(expr, x, y, z):
    return sp.simplify(expr.subs({x: r * sp.sin(th) * sp.cos(ph),
                                  y: r * sp.sin(th) * sp.sin(ph),
                                  z: r * sp.cos(th)}))

def int3(expr, x, y, z):
    e = sph(expr, x, y, z) * r**2 * sp.sin(th)
    e = sp.expand(e)
    return sp.simplify(sp.integrate(sp.integrate(sp.integrate(e, (ph, 0, 2 * pi)), (th, 0, pi)), (r, 0, sp.oo)))

# ---------- checks on orbitals ----------
print('norm 1s :', int3(s1(x1, y1, z1)**2, x1, y1, z1))
for M in Ms:
    f = p2(M, x1, y1, z1)
    print('norm 2p', M, ':', int3(sp.expand(f * sp.conjugate(f)), x1, y1, z1),
          ' <2p|1s> :', int3(sp.conjugate(f) * s1(x1, y1, z1), x1, y1, z1))

# ---------- spin space ----------
sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -I], [I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
id2 = sp.eye(2)
def kron(a, b):
    return sp.kronecker_product(a, b)
sig1 = [kron(s, id2) for s in (sx, sy, sz)]
sig2 = [kron(id2, s) for s in (sx, sy, sz)]
up = sp.Matrix([1, 0]); dn = sp.Matrix([0, 1])
trip = {1: kron(up, up), 0: (kron(up, dn) + kron(dn, up)) / sp.sqrt(2), -1: kron(dn, dn)}
ms = [1, 0, -1]
def spin_op(O):
    return sp.Matrix(3, 3, lambda a, b: sp.simplify((trip[ms[a]].H * O * trip[ms[b]])[0]))
S1t = [spin_op(s) for s in sig1]           # sigma_1 within triplet
S_t = [spin_op((sig1[k] + sig2[k]) / 2) for k in range(3)]
S12t = [[spin_op(sig1[i] * sig2[j]) for j in range(3)] for i in range(3)]

# orbital L in the M basis (from spherical-basis action), for checks
Lz = sp.diag(1, 0, -1)
Lp = sp.Matrix([[0, sp.sqrt(2), 0], [0, 0, sp.sqrt(2)], [0, 0, 0]])  # basis order M = 1,0,-1
Lm = Lp.T
Lx = (Lp + Lm) / 2; Ly = (Lp - Lm) / (2 * I)
Lv = [Lx, Ly, Lz]

def full(spatial, spin):  # 9x9 in |M>|m> basis, index 3*a+b
    return sp.kronecker_product(spatial, spin)

def project_J(O9):
    out = {}
    for J in (0, 1, 2):
        vals = []
        for MJ in range(-J, J + 1):
            v = sp.zeros(9, 1)
            for a, M in enumerate(Ms):
                for b, m in enumerate(ms):
                    c = CG(1, M, 1, m, J, MJ).doit()
                    v[3 * a + b] = c
            vals.append(sp.nsimplify(sp.simplify((v.H * O9 * v)[0])))
        assert all(sp.simplify(vv - vals[0]) == 0 for vv in vals), vals
        out[J] = sp.simplify(vals[0])
    return out

LS = sum((full(Lv[k], S_t[k]) for k in range(3)), sp.zeros(9, 9))
print('check <L.S>_J (expect -2,-1,1):', project_J(LS))
print('check spin: <sigma1.sigma2> triplet =', sp.simplify(sum((S12t[k][k] for k in range(3)), sp.zeros(3, 3))))

# ---------- X_A ----------
# grad_1 psi_M at r1 = 0, regular part only: -(1/sqrt2) grad 2p_M(0) * 1s(r2)
gradp0 = {}
for M in Ms:
    f = p2(M, x1, y1, z1)
    gradp0[M] = [sp.limit(sp.limit(sp.limit(sp.diff(f, v), x1, 0), y1, 0), z1, 0) for v in (x1, y1, z1)]
# cross term (cusp x slope) is multiplied by int 2p_{M'}^*(r2) 1s(r2) = 0 (checked above); cusp x cusp has eps_ijk rhat_i rhat_j = 0
eps = sp.LeviCivita
A_sp = []
for k in range(3):
    mat = sp.zeros(3, 3)
    for a, Mp in enumerate(Ms):
        for b, M in enumerate(Ms):
            val = 0
            for i in range(3):
                for j in range(3):
                    e = eps(i, j, k)
                    if e != 0:
                        val += I * e * sp.conjugate(gradp0[Mp][i]) * gradp0[M][j] / 2   # (1/sqrt2)^2, int|1s|^2 = 1
            mat[a, b] = sp.simplify(val)
    A_sp.append(mat)
print('X_A spatial operator vs L: ratio matrices')
for k in range(3):
    print('  k=', k, sp.simplify(A_sp[k] - (-Lv[k] / (64 * pi))))
XA9 = sum((full(A_sp[k], S1t[k]) for k in range(3)), sp.zeros(9, 9))
XA = project_J(XA9)
print('X_A(J):', XA, {J: sp.N(v) for J, v in XA.items()})

# ---------- X_B and X_C: direct 6D route with R, r coordinates ----------
rx, ry, rz = sp.symbols('rx ry rz', real=True)
Rv = (X, Y, Zc); rv = (rx, ry, rz)
def psi_Rr(M):
    a1 = [X + rx / 2, Y + ry / 2, Zc + rz / 2]
    a2 = [X - rx / 2, Y - ry / 2, Zc - rz / 2]
    return (s1(*a1) * p2(M, *a2) - p2(M, *a1) * s1(*a2)) / sp.sqrt(2)
psis = {M: psi_Rr(M) for M in Ms}
at0 = {rx: 0, ry: 0, rz: 0}
# X_B: int d^3R  d_i d_j (psi_{M'}^* psi_M) |_{r=0}
B_sp = [[sp.zeros(3, 3) for _ in range(3)] for _ in range(3)]
for a, Mp in enumerate(Ms):
    for b, M in enumerate(Ms):
        rho = sp.conjugate(psis[Mp]) * psis[M]
        for i in range(3):
            for j in range(i, 3):
                d = sp.diff(rho, rv[i], rv[j]).subs(at0)
                val = int3(sp.expand(d), X, Y, Zc)
                B_sp[i][j][a, b] = val
                B_sp[j][i][a, b] = val
XB9 = sp.zeros(9, 9)
for i in range(3):
    for j in range(3):
        XB9 += full(B_sp[i][j], S12t[i][j])
XB = project_J(XB9)
print('X_B(J):', XB, {J: sp.N(v) for J, v in XB.items()})

# X_C: i eps_ijk int d^3R (d_{1i} psi_{M'})^* (d_{1j} psi_M) at r1 = r2 = R ; sigma_1k
def psi_12(M):
    return (s1(x1, y1, z1) * p2(M, x2, y2, z2) - p2(M, x1, y1, z1) * s1(x2, y2, z2)) / sp.sqrt(2)
coal = {x1: X, y1: Y, z1: Zc, x2: X, y2: Y, z2: Zc}
grad1 = {M: [sp.diff(psi_12(M), v).subs(coal) for v in (x1, y1, z1)] for M in Ms}
C_sp = []
for k in range(3):
    mat = sp.zeros(3, 3)
    for a, Mp in enumerate(Ms):
        for b, M in enumerate(Ms):
            val = 0
            for i in range(3):
                for j in range(3):
                    e = eps(i, j, k)
                    if e != 0:
                        val += I * e * sp.conjugate(grad1[Mp][i]) * grad1[M][j]
            mat[a, b] = int3(sp.expand(val), X, Y, Zc)
    C_sp.append(mat)
for k in range(3):
    print('  X_C spatial k=', k, ' minus (-L/(162 pi)):', sp.simplify(C_sp[k] + Lv[k] / (162 * pi)))
XC9 = sum((full(C_sp[k], S1t[k]) for k in range(3)), sp.zeros(9, 9))
XC = project_J(XC9)
print('X_C(J):', XC, {J: sp.N(v) for J, v in XC.items()})
