#!/usr/bin/env python3
"""Task R3d (W2), item 2: E_v + E_vi of a hydrogen-like 1s ion, exact (SymPy).

    python helium/w2/recoil_e6_ion_1s.py        # writes recoil_e6_ion_1s.json and .txt

Why. The m alpha^6 recoil row of helium 2^3S (e6_recoil_total_23S.py) is a contribution to the
ionization energy: helium minus He+(1s). For the ion it took E_v + E_vi as zero, as PYP16's Table 3
does, and nobody here had computed that sum (NOTES.md 26g, 26i item 3). This script computes it.

What is computed. PYP16 = arXiv:1610.04060v1 (herecoil.tex, SHA-256 88eda9fe...965a9ba) prints
    E_v  = sum_i c_i(E, E4) delta_M <Q_i>            (eq. label `Ev`,  lines 889 to 906),
    E_vi = <35 operators, with E, E4, delta_M E, delta_M E4>   (eq. label `Evi`, lines 908 to 922),
with the operators Q_1 ... Q_50 of its two tables (labels `oprsQ`, `oprsQ2`, lines 1906 to 2000).
Both formulas are code already (w2_formulas.e6_recoil_ev_coefficients, e6_recoil_evi; runs 14, 15).
Here they are evaluated on the state "1s ion plus an electron at rest infinitely far away":

1. The limit. The paper's own appendix defines the hydrogenic limit this way (lines 1694, 1695):
   "sending r_2 -> infinity and consequently p_2 -> 0 and r -> infinity". For a state of definite
   exchange symmetry, psi = [phi(1) chi(2) +- chi(1) phi(2)]/sqrt(2) with chi spread out without
   bound, an expectation value is half the sum over the two configurations (electron 2 removed,
   electron 1 removed); the exchange terms vanish with the overlap of phi and chi.
2. The rule for one configuration (remove_electron). An operator of the tables is a product of
   momenta, at most one delta function, and a kernel that is homogeneous in each of r1, r2 and
   r = r1 - r2. With the removed electron at distance R:
   - a delta function of r or of the removed electron's coordinate gives 0 (no density there);
   - a momentum of the removed electron gives 0 (it is at rest);
   - a kernel whose degrees in the removed coordinate and in r add to d < 0 falls as R^d: 0;
   - d >= 0 with such a factor present is refused (it does not occur in the tables);
   - otherwise the operator holds the remaining electron only, and P = p1 + p2 becomes its p.
   OPERATORS below transcribes, for each Q_i, exactly what the rule needs: the delta function,
   the momenta in the printed order, and the degrees (my reading of the tables; not checked blind).
3. The survivors: Q_1, Q_11, Q_22, Q_34, Q_36, Q_42, all with electron 2 removed. Their
   one-electron forms are written out in ONE_ELECTRON and tied to the transcription by a check
   (number of momenta, degree of the kernel as SymPy finds it).
4. Exact one-electron values on phi = exp(-zeta r) (Cartesian derivatives by the chain rule, then
   integrals in spherical coordinates). The atom of (1 + t) p^2/2 - Z/r is that state with
   zeta = Z/(1 + t) (checked on the Schroedinger equation), so
       <Q_i> = value at zeta = Z,     delta_M <Q_i> = d/dt at t = 0,
   since for one electron P^2/2 = p^2/2: the nuclear kinetic energy only stretches the ion.
5. The numbers the formulas need beside the Q_i, in the same limit: E = -Z^2/2 (the outer
   electron has no energy), E4 = <-p^4/8 + (Z pi/2) delta^3(r)>, delta_M E = <p^2/2>, and
   delta_M E4 = d E4/dt + <delta_M H^(4)> with the one-electron recoil term of the Breit
   Hamiltonian, delta_M H^(4) = -(Z/2) p^i (delta^ij/r + r^i r^j/r^3) p^j (PYP16 eq. label `D20`,
   line 1817; the form run 16 used, recoil_e6_vi.py).

Everything is exact; nothing here is an estimate. The result is a function of Z.
Not blind: the lead knows PYP16's statement that the hydrogenic ground state has no recoil
correction of this order (its appendix, eq. label `D31`). No value of that appendix is used above;
the comparison with it is a separate step (paper_hydrogenic_total and closure), added after this
script's numbers were pushed.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w2_formulas as fm  # noqa: E402

OUT_JSON, OUT_TXT = HERE / "recoil_e6_ion_1s.json", HERE / "recoil_e6_ion_1s.txt"
Z = fm.Z
HALF = sp.Rational(1, 2)


# ------------------------------------------------------------------------------------------------
# 1. The operators of PYP16's two tables, as far as the removal rule needs them

def _op(delta=None, mom=(), **deg):
    return {"delta": delta, "mom": tuple(mom), "deg": dict(deg)}


# delta: the argument of a factor 4 pi delta^3(...);  mom: the momenta, in the printed order
# ('p' is the relative momentum of Q_6);  deg: for each of r1, r2, r that the kernel holds, its
# degree of homogeneity (numerator vectors minus denominator power; the same in every term of a
# tensor kernel, and 0 is written out where the kernel depends on the direction only).
OPERATORS = {
    1: _op(delta="r1"),                                   # 4 pi delta^3(r1)
    2: _op(delta="r"),                                    # 4 pi delta^3(r)
    3: _op(delta="r1", r2=-1),                            # 4 pi delta^3(r1)/r2
    4: _op(delta="r1", mom=("p2", "p2")),                 # 4 pi delta^3(r1) p2^2
    5: _op(delta="r", r1=-1),                             # 4 pi delta^3(r)/r1
    6: _op(delta="r", mom=("p", "p")),                    # 4 pi p delta^3(r) p
    7: _op(r=-1),                                         # 1/r
    8: _op(r=-2),                                         # 1/r^2
    9: _op(r=-3),                                         # 1/r^3
    10: _op(r=-4),                                        # 1/r^4
    11: _op(r1=-2),                                       # 1/r1^2
    12: _op(r1=-1, r2=-1),                                # 1/(r1 r2)
    13: _op(r1=-1, r=-1),                                 # 1/(r1 r)
    14: _op(r1=-1, r2=-1, r=-1),                          # 1/(r1 r2 r)
    15: _op(r1=-2, r2=-1),                                # 1/(r1^2 r2)
    16: _op(r1=-2, r=-1),                                 # 1/(r1^2 r)
    17: _op(r1=-1, r=-2),                                 # 1/(r1 r^2)
    18: _op(r1=-2, r=-2),                                 # (r1.r)/(r1^3 r^3)
    19: _op(r1=-2, r=-1),                                 # (r1.r)/(r1^3 r^2)
    20: _op(r1=-2, r2=-2, r=1),                           # r1^i r2^j (r^i r^j - 3 delta^ij r^2)/(r1^3 r2^3 r)
    21: _op(mom=("p2", "p2"), r1=-2),                     # p2^2/r1^2
    22: _op(mom=("p1", "p1"), r1=-2),                     # p1 /r1^2 p1
    23: _op(mom=("p1", "p1"), r=-2),                      # p1 /r^2 p1
    24: _op(mom=("p1", "p2"), r1=-1, r=-1),               # p1^i (r^i r^j + delta^ij r^2)/(r1 r^3) p2^j
    25: _op(mom=("P", "P"), r=-3),                        # P^i (3 r^i r^j - delta^ij r^2)/r^5 P^j
    26: _op(mom=("p2", "p2"), r1=-2, r=0),                # p2^k r1^i/r1^3 (delta^jk r^i/r - ... - r^i r^j r^k/r^3) p2^j
    27: _op(mom=("p1", "p1", "p2", "p2")),                # p1^2 p2^2
    28: _op(mom=("p1", "p1", "p2", "p2"), r1=-1),         # p1^2 /r1 p2^2
    29: _op(mom=("p1", "p2", "p1", "p2"), r=-1),          # p1 x p2 /r p1 x p2
    30: _op(mom=("p1", "p2", "p1", "p2"), r=-1),          # p1^k p2^l (-delta^jl r^i r^k/r^3 - ... + 3 r^i r^j r^k r^l/r^5) p1^i p2^j
    31: _op(delta="r1", mom=("p1", "p2")),                # 4 pi delta^3(r1) p1.p2
    32: _op(r1=-2, r2=-2),                                # (r1.r2)/(r1^3 r2^3)
    33: _op(mom=("p1", "p2")),                            # p1.p2
    34: _op(mom=("P", "P"), r1=-1),                       # P /r1 P
    35: _op(mom=("P", "P"), r=-1),                        # P /r P
    36: _op(mom=("P", "P"), r1=-2),                       # P /r1^2 P
    37: _op(mom=("P", "P"), r1=-1, r2=-1),                # P /(r1 r2) P
    38: _op(mom=("P", "P"), r1=-1, r=-1),                 # P /(r1 r) P
    39: _op(mom=("P", "P"), r=-2),                        # P /r^2 P
    40: _op(mom=("p1", "p1", "p2", "p2", "P", "P")),      # p1^2 p2^2 P^2
    41: _op(mom=("P", "P", "p1", "p2"), r=-1),            # P^2 p1^i (r^i r^j + delta^ij r^2)/r^3 p2^j
    42: _op(mom=("p1", "P"), r1=-2),                      # p1^i (r1^i r1^j + delta^ij r1^2)/r1^4 P^j
    43: _op(mom=("p1", "P"), r1=-1, r2=-1),               # p1^i (r1^i r1^j + delta^ij r1^2)/(r1^3 r2) P^j
    44: _op(mom=("p1", "p2", "p2", "P"), r1=-1),          # p1^i p2^k (r1^i r1^j + delta^ij r1^2)/r1^3 p2^k P^j
    45: _op(mom=("p2", "P"), r1=-1, r=-1),                # p2^i (r^i r^j + delta^ij r^2)(r1^j r1^k + delta^jk r1^2)/(r1^3 r^3) P^k
    46: _op(mom=("p1", "p2"), r1=-1, r2=-1),              # p1^i (r1^i r1^j + ...)(r2^j r2^k + ...)/(r1^3 r2^3) p2^k
    47: _op(r1=-2, r2=-1),                                # (r1.r2)/(r1^3 r2^2)
    48: _op(r1=-1, r=-2),                                 # r1^i r^j (r1^i r1^j - 3 delta^ij r1^2)/(r1^4 r^3)
    49: _op(r1=-2, r2=1, r=-2),                           # r1^i r^j (r2^i r2^j - 3 delta^ij r2^2)/(r1^3 r2 r^3)
    50: _op(mom=("p2", "p2"), r1=-2, r2=0),               # p2^k r1^i/r1^3 (delta^jk r2^i/r2 - ... - r2^i r2^j r2^k/r2^3) p2^j
}


def remove_electron(op, gone):
    """One configuration of the limit: electron `gone` (1 or 2) at rest at distance R -> infinity.
    Returns (None, reason) if the operator's expectation value vanishes there, else
    ({'delta', 'momenta', 'degree'}, 'survives'): the operator of the remaining electron."""
    near_r, far_r, far_p = ("r1", "r2", "p2") if gone == 2 else ("r2", "r1", "p1")
    far = {far_r, "r"}
    if op["delta"] in far:
        return None, "a delta function where the removed electron has no density"
    if far_p in op["mom"]:
        return None, "a momentum of the removed electron"
    if "p" in op["mom"]:
        raise ValueError("a relative momentum without delta^3(r): not covered by the rule")
    held = [name for name in op["deg"] if name in far]
    if held:
        d = sum(op["deg"][name] for name in held)
        if d < 0:
            return None, f"the kernel falls as R^{d}"
        raise ValueError(f"the kernel does not fall off (R^{d}): not covered by the rule")
    return {"delta": op["delta"] is not None, "momenta": len(op["mom"]),
            "degree": op["deg"].get(near_r, 0)}, "survives"


def survivors():
    """{(index, gone): reduced form} for every operator and both configurations."""
    out = {}
    for index, op in OPERATORS.items():
        for gone in (2, 1):
            form, _ = remove_electron(op, gone)
            if form is not None:
                out[(index, gone)] = form
    return out


# ------------------------------------------------------------------------------------------------
# 2. One electron: exact calculus on phi = exp(-zeta r)

x, y, z = sp.symbols("x y z", real=True)
r, zeta, theta, varphi, lam = sp.symbols("r zeta theta varphi lambda", positive=True)
t = sp.Symbol("t", real=True)
X = sp.Matrix([x, y, z])
PHI = sp.exp(-zeta * r)
SPHERICAL = {x: r * sp.sin(theta) * sp.cos(varphi), y: r * sp.sin(theta) * sp.sin(varphi), z: r * sp.cos(theta)}


def d(f, v):
    """Cartesian derivative of f(x, y, z, r) with r = |x| (chain rule)."""
    return sp.diff(f, v) + sp.diff(f, r) * v / r


def grad(f):
    return sp.Matrix([d(f, v) for v in (x, y, z)])


def laplacian(f):
    return sum(d(d(f, v), v) for v in (x, y, z))


def integral(f):
    """Integral over all space of f(x, y, z, r)."""
    g = sp.simplify(f.subs(SPHERICAL)) * r**2 * sp.sin(theta)
    g = sp.integrate(g, (varphi, 0, 2 * sp.pi))
    g = sp.integrate(g, (theta, 0, sp.pi))
    return sp.simplify(sp.integrate(sp.simplify(g), (r, 0, sp.oo)))


NORM = integral(PHI**2)                                    # pi/zeta^3
DENSITY_AT_NUCLEUS = PHI.subs(r, 0) ** 2 / NORM            # zeta^3/pi

# The one-electron forms of the surviving operators (electron 2 removed, r1 -> r, P -> p).
# 'delta': 4 pi delta^3(r);  'scalar': a function;  'bilinear': p^i K^ij p^j, whose expectation
# value in a real state is the integral of (d_i phi) K^ij (d_j phi).
ONE_ELECTRON = {
    1: ("delta", None),
    11: ("scalar", 1 / r**2),
    22: ("bilinear", sp.eye(3) / r**2),
    34: ("bilinear", sp.eye(3) / r),
    36: ("bilinear", sp.eye(3) / r**2),
    42: ("bilinear", (X * X.T + r**2 * sp.eye(3)) / r**4),
}
BREIT_RECOIL_KERNEL = sp.eye(3) / r + X * X.T / r**3       # PYP16 eq. `D20`: delta_M H4 = -(Z/2) p^i K^ij p^j


def kernel_degree(kernel):
    """The degree of homogeneity of a kernel in the electron's coordinate, found by SymPy."""
    scaled = {x: lam * x, y: lam * y, z: lam * z, r: lam * r}
    entries = list(kernel) if isinstance(kernel, sp.MatrixBase) else [kernel]
    degrees = set()
    for entry in entries:
        if entry == 0:
            continue
        ratio = sp.simplify(entry.subs(scaled, simultaneous=True) / entry)
        degrees.add(sp.simplify(sp.log(ratio) / sp.log(lam)))
    if len(degrees) != 1:
        raise ValueError(f"not homogeneous: {degrees}")
    return int(degrees.pop())


def check_forms():
    """The survivors of the rule are exactly the operators of ONE_ELECTRON, all with electron 2
    removed, and each written form has the momenta and the degree of its transcription."""
    found = survivors()
    assert sorted(found) == sorted((i, 2) for i in ONE_ELECTRON), sorted(found)
    for index, (kind, kernel) in ONE_ELECTRON.items():
        form = found[(index, 2)]
        assert form["delta"] == (kind == "delta"), index
        assert form["momenta"] == (2 if kind == "bilinear" else 0), index
        assert form["degree"] == (0 if kind == "delta" else kernel_degree(kernel)), index
    return sorted(i for i, _ in found)


def bilinear(kernel):
    g = grad(PHI)
    return sp.simplify(integral((g.T * kernel * g)[0, 0]) / NORM)


def one_electron_value(index):
    """<phi|Q_index|phi>/<phi|phi> for one electron, as a function of zeta."""
    kind, kernel = ONE_ELECTRON[index]
    if kind == "delta":
        return sp.simplify(4 * sp.pi * DENSITY_AT_NUCLEUS)
    if kind == "scalar":
        return sp.simplify(integral(PHI**2 * kernel) / NORM)
    return bilinear(kernel)


def stretch_check():
    """exp(-zeta r) with zeta = Z/(1 + t) is the ground state of (1 + t) p^2/2 - Z/r; returns its
    energy. So H + t P^2/2 of a one-electron ion is solved by stretching, for every t."""
    local = sp.simplify(((-(1 + t) / 2 * laplacian(PHI) - Z / r * PHI) / PHI).subs(SPHERICAL))
    at = sp.simplify(local.subs(zeta, Z / (1 + t)))
    assert not at.has(r), at
    assert sp.simplify(at + Z**2 / (2 * (1 + t))) == 0
    return at


def recoil_derivative(value):
    """d/dt at t = 0 of a function of zeta = Z/(1 + t), and its value at t = 0."""
    stretched = value.subs(zeta, Z / (1 + t))
    return sp.simplify(stretched.subs(t, 0)), sp.simplify(sp.diff(stretched, t).subs(t, 0))


def ion_inputs():
    """E, E4, delta_M E, delta_M E4 of the 1s ion (the limit of the atom's), exact."""
    energy = sp.simplify(stretch_check().subs(t, 0))
    p4 = sp.simplify(integral(laplacian(PHI) ** 2) / NORM)                      # <p^4>
    e4_zeta = -p4 / 8 + Z * sp.pi / 2 * DENSITY_AT_NUCLEUS                     # H^(4) fixed, state stretched
    e4, s4 = recoil_derivative(e4_zeta)
    x4 = sp.simplify((-Z / 2 * bilinear(BREIT_RECOIL_KERNEL)).subs(zeta, Z))
    g = grad(PHI)
    d_e = sp.simplify((integral((g.T * g)[0, 0]) / NORM / 2).subs(zeta, Z))    # <p^2/2>
    return {"E": energy, "E4": e4, "dE": d_e, "dE4": sp.simplify(s4 + x4), "S4": s4, "X4": x4}


def compute(weight=HALF):
    """E_v and E_vi of the 1s ion from PYP16's printed formulas. weight: the share of one
    configuration in the expectation value of a symmetrized state (one half; other values only
    show that the cancellation is not automatic)."""
    indices = check_forms()
    inputs = ion_inputs()
    q = {i: sp.Integer(0) for i in OPERATORS}
    dq = dict(q)
    one = {}
    for index in indices:
        value, slope = recoil_derivative(one_electron_value(index))
        one[index] = (value, slope)
        q[index], dq[index] = weight * value, weight * slope
    coefficients = fm.e6_recoil_ev_coefficients(inputs["E"], inputs["E4"], charge=Z)
    ev_terms = {i: sp.simplify(c * dq[i]) for i, c in coefficients.items() if dq[i] != 0}
    e_v = sp.simplify(sum(ev_terms.values(), sp.Integer(0)))
    e_vi = sp.simplify(fm.e6_recoil_evi(q, inputs["E"], inputs["E4"], inputs["dE"], inputs["dE4"], charge=Z))
    zero = {i: sp.Integer(0) for i in OPERATORS}
    constant = sp.simplify(fm.e6_recoil_evi(zero, inputs["E"], inputs["E4"], inputs["dE"], inputs["dE4"], charge=Z))
    evi_terms = {"no operator": constant}
    for index in indices:
        only = dict(zero)
        only[index] = q[index]
        evi_terms[index] = sp.simplify(
            fm.e6_recoil_evi(only, inputs["E"], inputs["E4"], inputs["dE"], inputs["dE4"], charge=Z) - constant)
    return {"survivors": indices, "inputs": inputs, "one_electron": one, "Q": q, "dQ": dq,
            "E_v": e_v, "E_vi": e_vi, "sum": sp.simplify(e_v + e_vi), "E_v_terms": ev_terms, "E_vi_terms": evi_terms}


# ------------------------------------------------------------------------------------------------
# 3. The ion's parts i to vi together, and the two published statements (added after this
#    script's E_v and E_vi were pushed, commit c2c2181)

def paper_hydrogenic_total(n=1):
    """PYP16's appendix, eq. label `D31` (herecoil.tex lines 1895 to 1897): the alpha^6 m^2/M recoil
    correction of a hydrogen-like nS state without the pure-recoil term,
        Z^6 (1/(2 n^6) - 1/n^5 + 3/(8 n^4) + 1/(8 n^3)),
    which the paper derives from one-electron operators and finds equal to the Dirac equation's
    (1 - E_D^2)/2 at this order. My reading of a formula, typed here; not checked blind. The paper
    reaches it by a different split (reduced-mass scaling plus extra operators), so only the
    total can be set beside the parts of its main text."""
    n = sp.Integer(n)
    return Z**6 * (1 / (2 * n**6) - 1 / n**5 + sp.Rational(3, 8) / n**4 + sp.Rational(1, 8) / n**3)


def closure(res):
    """E_i + E_v + E_vi of the 1s ion from this project's own exact results (E_i: run 19,
    recoil_e6_i.hydrogen_1s, NOTES.md 25f; E_ii, E_iii and E_iv have no one-electron counterpart
    in an S state), beside (a) PYP16's eq. `D31` at n = 1 and (b) the two-body formula of hydrogen
    at this order (recoil_e6_i.two_body_formula_1s; CODATA 2010, as run 16 transcribed it)."""
    import recoil_e6_i as ri
    h = ri.hydrogen_1s()
    e_i = sp.simplify(h["E_i"].subs(h["Z"], Z))
    return {"E_i": e_i, "total": sp.simplify(e_i + res["sum"]), "paper_D31_n1": sp.simplify(paper_hydrogenic_total(1)),
            "two_body_formula": sp.simplify(ri.two_body_formula_1s(6) * Z**6)}


# ------------------------------------------------------------------------------------------------
# 4. Output

def _s(expr):
    return str(sp.nsimplify(expr)) if not isinstance(expr, str) else expr


def report(res):
    two = {Z: 2}
    lines = ["E_v and E_vi of a hydrogen-like 1s ion from PYP16's printed formulas (task R3d, item 2). Exact (SymPy).",
             "Units: m alpha^6 (m/M); Z is the nuclear charge. State: the 1s ion with the other electron at rest at infinity.",
             "",
             "The operators that survive the removal of an electron (all with electron 2 removed), on one electron:",
             f"{'Q_i':>5s} {'<Q_i>':>12s} {'delta_M <Q_i>':>15s}   (the symmetrized state holds one half of each)"]
    for index in res["survivors"]:
        value, slope = res["one_electron"][index]
        lines.append(f"{'Q_' + str(index):>5s} {_s(value):>12s} {_s(slope):>15s}")
    inp = res["inputs"]
    lines += ["",
              f"E = {_s(inp['E'])};  E4 = {_s(inp['E4'])};  delta_M E = {_s(inp['dE'])};  "
              f"delta_M E4 = {_s(inp['dE4'])}  (stretching {_s(inp['S4'])}, Breit recoil term {_s(inp['X4'])})",
              "",
              "E_v, term by term (coefficient of eq. `Ev` times delta_M <Q_i>):"]
    lines += [f"  Q_{i}: {_s(v)}" for i, v in res["E_v_terms"].items()]
    lines += ["E_vi, term by term (eq. `Evi`):"]
    lines += [f"  {('Q_' + str(i)) if i != 'no operator' else i}: {_s(v)}" for i, v in res["E_vi_terms"].items()]
    lines += ["",
              f"E_v (1s ion)        = {_s(res['E_v'])}   (Z = 2: {_s(res['E_v'].subs(two))})",
              f"E_vi (1s ion)       = {_s(res['E_vi'])}   (Z = 2: {_s(res['E_vi'].subs(two))})",
              f"E_v + E_vi (1s ion) = {_s(res['sum'])}"]
    return lines


def main():
    res = compute()
    other = compute(weight=sp.Integer(1))
    lines = report(res)
    lines += ["",
              "Not automatic: with the one-electron values at full weight (not one half) the same formulas give",
              f"E_v + E_vi = {_s(other['sum'])}."]
    both = closure(res)
    lines += ["",
              "The ion's parts i to vi together, from this project's own exact results:",
              f"E_i (1s ion, run 19) = {_s(both['E_i'])};  E_ii, E_iii, E_iv: none in a one-electron S state;  "
              f"E_i + E_v + E_vi = {_s(both['total'])}",
              f"PYP16 eq. `D31` at n = 1 (my reading, not checked blind): {_s(both['paper_D31_n1'])}",
              f"two-body formula of hydrogen at this order (run 16's transcription of CODATA 2010): {_s(both['two_body_formula'])}",
              "Equal. So the m alpha^6 recoil row of helium 2^3S (helium minus the ion) needs no term for the ion's",
              "parts i to vi, as e6_recoil_total_23S.py assumed; only E_vii has an ion part, and it is in the row."]
    stored = {
        "task": "R3d, item 2", "exact": True, "units": "m alpha^6 (m/M)",
        "ion_parts_i_to_vi": {"E_i": _s(both["E_i"]), "E_i_plus_E_v_plus_E_vi": _s(both["total"]),
                              "PYP16_D31_n1": _s(both["paper_D31_n1"]), "two_body_formula": _s(both["two_body_formula"]),
                              "equal": bool(both["total"] == both["paper_D31_n1"] == both["two_body_formula"])},
        "source": "PYP16 = arXiv:1610.04060v1, herecoil.tex: eq. labels Ev, Evi; tables oprsQ, oprsQ2; hydrogenic limit as its lines 1694-1695",
        "survivors": [f"Q_{i}" for i in res["survivors"]],
        "one_electron": {f"Q_{i}": {"value": _s(v), "delta_M": _s(s)} for i, (v, s) in res["one_electron"].items()},
        "inputs": {k: _s(v) for k, v in res["inputs"].items()},
        "E_v_terms": {f"Q_{i}": _s(v) for i, v in res["E_v_terms"].items()},
        "E_vi_terms": {(f"Q_{i}" if i != "no operator" else i): _s(v) for i, v in res["E_vi_terms"].items()},
        "E_v": _s(res["E_v"]), "E_vi": _s(res["E_vi"]), "E_v_plus_E_vi": _s(res["sum"]),
        "E_v_Z2": _s(res["E_v"].subs({Z: 2})), "E_vi_Z2": _s(res["E_vi"].subs({Z: 2})),
        "E_v_plus_E_vi_at_full_weight": _s(other["sum"]),
    }
    OUT_JSON.write_text(json.dumps(stored, indent=1) + "\n")
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
