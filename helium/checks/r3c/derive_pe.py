"""R3c (blind checker), run 2: SymPy derivations for the P-even intermediate states of E_B and E_C.

P06 (arXiv:physics/0610122v3) gives, for 2³S₁, E_B = (2/3) <Q_B^j (E - H)^{-1} Q_B^j> and
E_C = (1/3) <Q_C^j (E - H)^{-1} Q_C^j>, with H_B = Q_B . s, H_C = Q_C . (sigma1 - sigma2)/2 and

  Q_B = (Z/4) (r1/r1^3 x p1 + r2/r2^3 x p2) - (3/4) r/r^3 x (p1 - p2),
  Q_C = (Z/4) (r1/r1^3 x p1 - r2/r2^3 x p2) + (1/4) r/r^3 x (p1 + p2),      r = r1 - r2.

Acting on an S state psi(r1, r2, r) these give even-parity P functions (r1 x r2) g(r1, r2, r). This
script derives, for a generic function f of the three distances (no hand algebra), the identities the
next run needs:

 (0) control: lap1 f = f_11 + 2 f_1/r1 + f_rr + 2 f_r/r + 2 c1 f_1r, c1 = (r1^2 - r2^2 + r^2)/(2 r1 r),
     and the same for electron 2 with c2 = (r1^2 - r2^2 - r^2)/(2 r2 r) and the sign of f_2r reversed
     (the S-state forms used in ops.py and run_ea.py);
 (1) lap_a [(r1 x r2) f] = (r1 x r2) [lap_a f + 2 f_a/r_a + 2 f_r/r]  (a = 1, 2), hence
     H [(r1 x r2) f] = (r1 x r2) [H f - f_1/r1 - f_2/r2 - 2 f_r/r];
 (2) (r1/r1^3) x grad1 f = -(r1 x r2) f_r/(r1^3 r);   (r2/r2^3) x grad2 f = +(r1 x r2) f_r/(r2^3 r);
 (3) (r/r^3) x (grad1 - grad2) f = (r1 x r2) (f_1/r1 - f_2/r2)/r^3;
     (r/r^3) x (grad1 + grad2) f = (r1 x r2) (f_1/r1 + f_2/r2)/r^3.

Method: f's partials are independent symbols d_ijk; Cartesian derivatives act by the chain rule
through the three distances. After differentiating, the frame is fixed to r1 = (0, 0, a),
r2 = (b, e, c) (no loss of generality: every identity is rotation covariant) and the difference of the
two sides must simplify to zero, coefficient by coefficient of the d_ijk.
Run:  python helium/checks/r3c/derive_pe.py      (prints each identity and OK, or raises)
"""
import sympy as sp

X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
x1, y1, z1, x2, y2, z2 = X
R1v = sp.Matrix([x1, y1, z1])
R2v = sp.Matrix([x2, y2, z2])
Rv = R1v - R2v
D = [sp.sqrt(R1v.dot(R1v)), sp.sqrt(R2v.dot(R2v)), sp.sqrt(Rv.dot(Rv))]
CROSS = R1v.cross(R2v)
a, b, c, e = sp.symbols("a b c e", positive=True)
FRAME = {x1: 0, y1: 0, z1: a, x2: b, y2: e, z2: c}


def d(i, j, k):
    return sp.Symbol(f"d{i}{j}{k}")


def _is_d(s):
    n = s.name
    return len(n) == 4 and n[0] == "d" and n[1:].isdigit()


def diff(expr, x):
    """Total derivative with respect to a Cartesian coordinate; f's partials by the chain rule."""
    out = sp.diff(expr, x)
    for s in expr.free_symbols:
        if isinstance(s, sp.Symbol) and _is_d(s):
            i, j, k = (int(ch) for ch in s.name[1:])
            out += sp.diff(expr, s) * (d(i + 1, j, k) * sp.diff(D[0], x) + d(i, j + 1, k) * sp.diff(D[1], x)
                                       + d(i, j, k + 1) * sp.diff(D[2], x))
    return out


def grad(expr, which):
    v = X[0:3] if which == 1 else X[3:6]
    return sp.Matrix([diff(expr, q) for q in v])


def lap(expr, which):
    v = X[0:3] if which == 1 else X[3:6]
    return sum(diff(diff(expr, q), q) for q in v)


def check(name, lhs, rhs):
    delta = sp.expand(lhs - rhs)
    syms = sorted((s for s in delta.free_symbols if _is_d(s)), key=lambda s: s.name)
    poly = sp.Poly(delta, *syms) if syms else None
    coeffs = poly.coeffs() if poly is not None else [delta]
    for co in coeffs:
        z = sp.simplify(sp.together(co.subs(FRAME)))
        if z != 0:
            raise AssertionError(f"{name}: a coefficient does not vanish: {z}")
    print(f"{name}: OK")


def identities():
    r1, r2, r = D
    c1 = (r1 ** 2 - r2 ** 2 + r ** 2) / (2 * r1 * r)
    c2 = (r1 ** 2 - r2 ** 2 - r ** 2) / (2 * r2 * r)
    F = d(0, 0, 0)
    lap1_f = d(2, 0, 0) + 2 * d(1, 0, 0) / r1 + d(0, 0, 2) + 2 * d(0, 0, 1) / r + 2 * c1 * d(1, 0, 1)
    lap2_f = d(0, 2, 0) + 2 * d(0, 1, 0) / r2 + d(0, 0, 2) + 2 * d(0, 0, 1) / r - 2 * c2 * d(0, 1, 1)
    out = [("(0) lap1 f, S form", lap(F, 1), lap1_f), ("(0) lap2 f, S form", lap(F, 2), lap2_f)]
    for j in range(2):     # components x and y (z vanishes in the frame)
        G = CROSS[j] * F
        out.append((f"(1) lap1 (r1 x r2)_{j} f", lap(G, 1),
                    CROSS[j] * (lap1_f + 2 * d(1, 0, 0) / r1 + 2 * d(0, 0, 1) / r)))
        out.append((f"(1) lap2 (r1 x r2)_{j} f", lap(G, 2),
                    CROSS[j] * (lap2_f + 2 * d(0, 1, 0) / r2 + 2 * d(0, 0, 1) / r)))
    g1, g2 = grad(F, 1), grad(F, 2)
    A1 = (R1v / r1 ** 3).cross(g1)
    A2 = (R2v / r2 ** 3).cross(g2)
    Bm = (Rv / r ** 3).cross(g1 - g2)
    Bp = (Rv / r ** 3).cross(g1 + g2)
    for j in range(3):
        out.append((f"(2) (r1/r1^3 x grad1 f)_{j}", A1[j], -CROSS[j] * d(0, 0, 1) / (r1 ** 3 * r)))
        out.append((f"(2) (r2/r2^3 x grad2 f)_{j}", A2[j], CROSS[j] * d(0, 0, 1) / (r2 ** 3 * r)))
        out.append((f"(3) (r/r^3 x (grad1 - grad2) f)_{j}", Bm[j],
                    CROSS[j] * (d(1, 0, 0) / r1 - d(0, 1, 0) / r2) / r ** 3))
        out.append((f"(3) (r/r^3 x (grad1 + grad2) f)_{j}", Bp[j],
                    CROSS[j] * (d(1, 0, 0) / r1 + d(0, 1, 0) / r2) / r ** 3))
    return out


def main():
    for name, lhs, rhs in identities():
        check(name, lhs, rhs)


if __name__ == "__main__":
    main()
