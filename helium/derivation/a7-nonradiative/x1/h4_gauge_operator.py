"""Task H4, item (iv), step 3: the one-photon gauge remainder as an OPERATOR, and what it does
inside the two-photon orderings (exploratory, DEVIATIONS.md D-003).

Step 1 (h4_gauge.py) showed that one longitudinal plus one scalar photon equal the instantaneous
Coulomb potential in EIGENSTATE expectation values. Step 2 (h4_gauge_allorders.py) showed that the
exact energies agree in the two gauges. The explicit Feynman-gauge build of the two-photon classes
needs more: inside a two-photon ordering the one-photon exchange acts between intermediate states
that are not eigenstates (photon 2 in flight, or the reference state projected out). This script
gives the exact operator form of the remainder, checks it in X1's kernel engine, and sums the mixed
two-photon class over every time ordering exactly (item 4). Standard NRQED at minimal coupling;
nothing is taken from PYP20 (arXiv:2004.12728v2).

Notation (as in h4_gauge.py). Photon 1 has momentum k, |k| = kappa; rho_1 = e^{ik.r1} (absorbed at
electron 1), rho2b = e^{-ik.r2} (emitted at electron 2). E' is the energy available to the
electrons (E' = E with no other photon in flight, E' = E - nu with photon 2 of energy nu in
flight), y = H - E', G = 1/(E' - H - kappa) = -1/(y + kappa). The one-photon exchange operator
(both time orderings, the photon measure and e^2 set to 1) is
    W_L = A G B + B G A,  A = k^.j_1(k) = [H, rho_1]/kappa,  B = k^.j_2(-k) = -[H, rho2b]/kappa
          (longitudinal; current conservation, step 1 item 1),
    W_S = -(rho_1 G rho2b + rho2b G rho_1)   (scalar, metric -1),
    V_C = 2 rho_1 rho2b / kappa              (instantaneous Coulomb, step 1 item 3).

The identity (exact, for every E', as operators):

    W_L + W_S - V_C = y X + X y + y B y,
    X = (M + N/kappa)/kappa,  B = M/kappa^2,  M = rho_1 G rho2b + rho2b G rho_1,  N = rho_1 rho2b.

It uses only [rho_1, rho2b] = 0 and [rho_1, [H, rho2b]] = 0 (true for any H = kinetic terms + a
multiplicative potential). Between eigenstates of H with E' = E the right side vanishes: that is
step 1's statement. As operators it does not vanish, and its form fixes what the remainder does in
every place where photon 1 is exchanged while the electrons are off shell:

 (a) nested (photon 1 exchanged entirely while photon 2 is in flight; G2 = 1/(E - H - nu), so
     y G2 = G2 y = -1 at E' = E - nu):
         G2 (W_L + W_S - V_C) G2 = B - X G2 - G2 X
     a contact term with photon 2's resolvent removed on one side, plus B;
 (b) reducible (photon 1 exchanged before or after photon 2, reference state projected out;
     R0 = Q/(E - H), y R0 = -Q, Q = 1 - |phi><phi|, E' = E):
         <phi| (W_L + W_S - V_C) R0 Y |phi> = -<phi| X Q Y |phi> = -<X Y> + <X><Y>   (any Y),
     so a "second-order" Feynman-gauge term is a local first-order term plus a product of
     expectation values;
 (c) the Rayleigh-Schroedinger normalization terms need the energy slope:
         d/dE' <phi| W_L + W_S |phi> at E' = E  =  -2 <X(E)>      (Coulomb gauge: 0).

These contact terms enter the two-photon classes. Item 4 sums every ordering exactly (only the
total; which ordering absorbs which term is not shown, and the expansion of the orderings in X1's
engine is not done), and item 5 shows where the sum sits. Items (b) and (c) also quantify the caveat of steps 1 and 2 (item 5, added in run 7). In the mixed class the
reducible orderings give -<X W2 + W2 X> + 2<X><W2> (W2: photon 2's exchange operator), a local
term plus a product of expectation values; the normalization terms give -2<X><W2> (photon 2's
energy shift <W2> times the slope (c)); so the orderings with a photon in flight add up to the
local term +<X W2 + W2 X>. So in a Feynman-gauge build the first-order terms (the orderings with
a photon in flight) contain the extra local operator X W2 + W2 X, and the reducible orderings plus
the normalization terms contain its negative; Coulomb gauge has neither. (If the normalization
terms are counted as first-order terms, the extra first-order part is +<X W2 + W2 X> - 2<X><W2>.)

What is checked:
 1. Random matrices (numpy, floating point): two "electrons" (tensor product), random Hermitian
    one-body parts, a random diagonal (multiplicative) potential, diagonal unitary rho's; the
    identity for several E' (agreement ~1e-15 relative), (a), (b) with a random Y and an exact
    eigenvector, (c) by a central difference and with the exact derivative dG/dE' = -G^2, and
    step 1's eigenstate statement. Controls fail:
    scalar metric +1; V_C dropped; X without N/kappa; a potential that does not commute with the
    charge densities (non-diagonal V).
 2. X1's kernel engine (SymPy, exact, words on plane waves with symbolic vectors, any d), order by
    order in 1/kappa as OPERATORS (no eigenstate identity used), to 1/kappa^6: y = T + V_N(r2) +
    V_ee - E' (E' a symbol), each y with its own e-e transfer, numbered by position from the left
    (A and B are step 1's current words k.j = [T, rho], standing for [y, rho] at the outermost
    positions, so W_L's resolvent y's take positions 2 .. n+1), every transfer group, words with
    at most one V_N. Controls: metric +1, X without N/kappa, W_L's y's given positions 1 .. n.
    (engine_identity(labels="single") repeats the check with one shared transfer.)
 3. The Z-linear content of X to order 1/kappa^5 (P-free s-degrees; one e-e transfer per
    position), for the bookkeeping of (b).
 4. The explicit two-photon build at the exact level: every time ordering of the mixed class
    (photon 1 longitudinal or scalar, photon 2 transverse), generated by Rayleigh-Schroedinger
    perturbation theory, not typed. Fock space: the two-electron matrices of item 1 times one
    photon-1 longitudinal state, one photon-1 scalar state (indefinite metric: a_S|1> = -|0>)
    and one photon-2 state, each with 0 or 1 quanta. Each coupling gets its own parameter:
    lambda_11, lambda_12 (photon 1 at electron 1, 2), lambda_21, lambda_22 (photon 2). Besides
    the two-electron structure of item 1 (operators of different electrons commute; potential and
    rho's diagonal), the vertices obey the Ward identities of step 1 and are otherwise generic:
    with chi_1 = -rho_1/kappa, chi_2 = rho2b/kappa (the gauge function's charge-density factors),
    the longitudinal
    vertex is [H, chi_a] (current conservation) and the seagull with one longitudinal leg is
    [V_T,a, chi_a] (the seagull Ward identity); V_T,a (photon 2's vertex) is a random matrix on
    electron a. The scalar vertex is rho_a, the counterterm -V_C carries lambda_11 lambda_12.
    The multilinear coefficient of lambda_11 lambda_12 lambda_21 lambda_22 in the energy contains
    every ordering of the four single vertices (crossed, uncrossed, nested), the seagull
    orderings on either electron, the double seagull, the counterterm inserted anywhere in photon
    2's exchange, the reducible orderings (reference state projected out) and the normalization
    terms. Coulomb gauge (V_ee in H, no photon 1) has no such term, so it must vanish. It does
    (relative to the largest part, 4e-16 to 1e-14 for three seeds and reference states); the
    longitudinal, scalar and counterterm parts are separately nonzero (0.3 to 160). Controls
    fail: half the seagull, no seagull, scalar metric +1, no counterterm, reducible orderings
    dropped, a longitudinal vertex at electron 1 that is not [H, chi_1], a potential that does not
    commute with the charge densities. The one-photon coefficient lambda_11 lambda_12 is zero too
    (step 1, now with the exact resolvent; at that order there are no normalization terms, since
    E_11 = E_12 = 0).
 5. (Run 7.) The split of item 4's mixed class into I (orderings with at least one photon in
    flight), R (reducible orderings: no photon in flight, reference state projected out) and N
    (the normalization terms -E_T psi_(S-T)), by switching R0's no-photon states or the
    normalization terms off: R = -<X W2 + W2 X> + 2<X><W2>, N = -2<X><W2>, I = +<X W2 + W2 X>,
    with W2 = V_T1 G_nu V_T2 + V_T2 G_nu V_T1 and X at E' = E (three seeds and reference states,
    relative residuals <= 2e-14; I, R, N separately 1.5 to 124; the product term 2<X><W2> is 0.2
    to 0.96 of the largest part). Control: with the scalar metric +1 the form of R fails.

Run:  python3 h4_gauge_operator.py   (writes h4_gauge_operator_output.txt; about 40 seconds)
"""

import importlib.util
import pathlib
from itertools import combinations

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def _load(name):
    spec = importlib.util.spec_from_file_location(f"{name}_for_h4_gauge_operator", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


g1 = _load("h4_gauge")      # step 1: its private engine copy, vertices, groups()
kn = g1.kn
op, add, mul, scale, vec = kn.op, kn.add, kn.mul, kn.scale, kn.vec
ml, prune, groups = g1.ml, g1.prune, g1.groups
RHO1, RHO2B, L1, L2 = g1.RHO1, g1.RHO2, g1.L1, g1.L2   # L1 = k.j_1(k) = kappa A, L2 = kappa B

KAP = sp.Symbol("kappa", positive=True)
EP = sp.Symbol("Ep")       # E', the energy available to the electrons


# ------------------------------------------------------------------ 1. random matrices

def _model(seed, n=4, commuting_potential=True):
    rng = np.random.default_rng(seed)

    def herm(m):
        a = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
        return (a + a.conj().T) / 2

    one = np.eye(n)
    if commuting_potential:
        pot = np.diag(rng.normal(size=n * n))
    else:
        pot = 0.3 * herm(n * n)
    H = np.kron(herm(n), one) + np.kron(one, herm(n)) + pot
    r1 = np.kron(np.diag(np.exp(1j * rng.uniform(0, 2 * np.pi, n))), one)
    r2b = np.kron(one, np.diag(np.exp(1j * rng.uniform(0, 2 * np.pi, n))))
    return H, r1, r2b


def _pieces(H, r1, r2b, kap, Ep, metric=-1.0, with_vc=True, n_over_kappa=True):
    """(W_L + W_S - V_C, y X + X y + y B y, X, B, G) for one E'."""
    Id = np.eye(H.shape[0])
    G = np.linalg.inv((Ep - kap) * Id - H)
    y = H - Ep * Id
    A = (H @ r1 - r1 @ H) / kap
    B = -(H @ r2b - r2b @ H) / kap
    M = r1 @ G @ r2b + r2b @ G @ r1
    N = r1 @ r2b
    WL = A @ G @ B + B @ G @ A
    WS = metric * M
    VC = 2 * N / kap if with_vc else 0 * N
    X = (M + (N / kap if n_over_kappa else 0 * N)) / kap
    Bm = M / kap**2
    return WL + WS - VC, y @ X + X @ y + y @ Bm @ y, X, Bm, G


def _rel(a, b):
    return float(np.abs(a - b).max() / max(np.abs(a).max(), np.abs(b).max(), 1e-300))


def matrix_checks(seed=1, kap=0.7, nu=0.45):
    """Item 1. Returns {name: relative residual}; the identity rows must be ~1e-13, the control
    rows O(1)."""
    H, r1, r2b = _model(seed)
    out = {}
    for Ep in (-0.3, 1.1, 2.5):
        lhs, rhs, *_ = _pieces(H, r1, r2b, kap, Ep)
        out[f"identity, E' = {Ep}"] = _rel(lhs, rhs)
    evals, evecs = np.linalg.eigh(H)
    j = 5
    E, phi = evals[j], evecs[:, j]
    Id = np.eye(H.shape[0])
    # (a) nested: E' = E - nu, G2 = 1/(E - H - nu)
    lhs, rhs, X, Bm, G = _pieces(H, r1, r2b, kap, E - nu)
    G2 = np.linalg.inv((E - nu) * Id - H)
    out["(a) G2 (W - V_C) G2 = B - X G2 - G2 X"] = _rel(G2 @ lhs @ G2, Bm - X @ G2 - G2 @ X)
    # (b) reducible: R0 = Q/(E - H) on the orthogonal complement of phi
    P = np.outer(phi, phi.conj())
    Q = Id - P
    R0 = sum(np.outer(evecs[:, i], evecs[:, i].conj()) / (E - evals[i])
             for i in range(len(evals)) if i != j)
    lhs0, _, X0, _, _ = _pieces(H, r1, r2b, kap, E)
    rng = np.random.default_rng(seed + 100)
    Y = rng.normal(size=H.shape) + 1j * rng.normal(size=H.shape)
    ev = lambda O: phi.conj() @ O @ phi  # noqa: E731
    out["(b) <(W - V_C) R0 Y> = -<X Q Y>"] = abs(ev(lhs0 @ R0 @ Y) + ev(X0 @ Q @ Y)) / abs(ev(X0 @ Q @ Y))
    out["(b) mirror: <Y R0 (W - V_C)> = -<Y Q X>"] = abs(ev(Y @ R0 @ lhs0) + ev(Y @ Q @ X0)) / abs(ev(Y @ Q @ X0))
    out["(b) -<X Q Y> = -<X Y> + <X><Y>"] = abs(ev(X0 @ Q @ Y) - ev(X0 @ Y) + ev(X0) * ev(Y)) / abs(ev(X0 @ Y))
    # (c) slope of the eigenstate expectation value
    h = 1e-5

    def wexp(Ep):
        lhs_, _, _, _, _ = _pieces(H, r1, r2b, kap, Ep)
        return ev(lhs_ + 2 * r1 @ r2b / kap)  # <W_L + W_S>

    slope = (wexp(E + h) - wexp(E - h)) / (2 * h)
    out["(c) d<W_L + W_S>/dE' = -2<X>, central difference"] = abs(slope + 2 * ev(X0)) / abs(2 * ev(X0))
    # the same with the exact derivative dG/dE' = -G^2 (A, B and the rho's do not depend on E')
    G0 = _pieces(H, r1, r2b, kap, E)[4]
    A0, B0 = (H @ r1 - r1 @ H) / kap, -(H @ r2b - r2b @ H) / kap
    G0sq = G0 @ G0
    exact = ev(-(A0 @ G0sq @ B0 + B0 @ G0sq @ A0) + r1 @ G0sq @ r2b + r2b @ G0sq @ r1)
    out["(c) d<W_L + W_S>/dE' = -2<X>, exact derivative dG/dE' = -G^2"] = (
        abs(exact + 2 * ev(X0)) / abs(2 * ev(X0)))
    out["step 1: <phi|W_L + W_S - V_C|phi> (absolute)"] = abs(ev(lhs0)) / np.abs(lhs0).max()
    # controls
    out["control: metric +1"] = _rel(*_pieces(H, r1, r2b, kap, 0.4, metric=+1.0)[:2])
    out["control: V_C dropped"] = _rel(*_pieces(H, r1, r2b, kap, 0.4, with_vc=False)[:2])
    out["control: X without N/kappa"] = _rel(*_pieces(H, r1, r2b, kap, 0.4, n_over_kappa=False)[:2])
    Hn, r1n, r2bn = _model(seed, commuting_potential=False)
    out["control: potential not commuting with rho"] = _rel(*_pieces(Hn, r1n, r2bn, kap, 0.4)[:2])
    return out


# ------------------------------------------------------------------ 2. the engine, order by order

TLAB = ("t", "t2", "t3", "t4", "t5")   # e-e transfers, one per position (left to right)


def _tlab(start, stop):
    """TLAB[start:stop], refusing to run past the available labels (no silent truncation)."""
    if stop > len(TLAB):
        raise ValueError(f"position {stop} needs more than the {len(TLAB)} e-e transfer labels")
    return TLAB[start:stop]


def y_op(name="t"):
    """y = H - E' = T + V_N(r2) + V_ee - E', the e-e potential with transfer `name`."""
    return add(g1.ham(name), scale(op(()), -EP))


def ypow(names):
    """y y ... y, one factor per name (its e-e transfer), left to right."""
    out = op(())
    for nm in names:
        out = ml(out, y_op(nm))
    return out


def g_coeff(n):
    """G = -1/(y + kappa) = sum_n g_n y^n, g_n = -(-1)^n / kappa^(n+1)."""
    return -(-1) ** n / KAP ** (n + 1)


def M_order(n, names=None):
    """The y^n term of M = rho_1 G rho2b + rho2b G rho_1 (with its coefficient g_n); names are
    the e-e transfers of its y's (default: one transfer t for all)."""
    yn = ypow(names if names is not None else ("t",) * n)
    return scale(add(ml(ml(RHO1, yn), RHO2B), ml(ml(RHO2B, yn), RHO1)), g_coeff(n))


def _labels(k, labels):
    """The e-e transfers of k y's: one shared transfer, or one per position (left to right)."""
    return ("t",) * k if labels == "single" else _tlab(0, k)   # "position" and "misplaced"


def lhs_order(m, metric=-1, labels="position"):
    """Terms of W_L + W_S - V_C with coefficient ~ 1/kappa^m (A = L1/kappa, B = L2/kappa). L1 and
    L2 are step 1's current words k.j = [T, rho] (they contain no H). They stand for [y, rho], whose
    y's occupy the outermost positions; so with position labels W_L's resolvent y's carry the
    transfers of positions 2 .. n+1."""
    parts = []
    n = m - 3                       # W_L = (1/kappa^2)(L1 G L2 + L2 G L1): y^n at 1/kappa^(n+3)
    if n >= 0:
        if labels == "position":
            yn = ypow(_tlab(1, n + 1))
        elif labels == "misplaced":             # control: positions 1 .. n instead
            yn = ypow(_tlab(0, n))
        else:
            yn = ypow(_labels(n, labels))
        parts.append(scale(add(ml(ml(L1, yn), L2), ml(ml(L2, yn), L1)), g_coeff(n) / KAP**2))
    n = m - 1                       # W_S = metric * M: y^n at 1/kappa^(n+1)
    if n >= 0:
        parts.append(scale(M_order(n, _labels(n, labels)), metric))
    if m == 1:
        parts.append(scale(ml(RHO1, RHO2B), -2 / KAP))
    return add(*parts) if parts else []


def rhs_order(m, n_over_kappa=True, labels="position"):
    """Terms of y X + X y + y B y with coefficient ~ 1/kappa^m. With position labels every y of
    a word gets the transfer of its position, counted from the left."""
    parts = []
    n = m - 2                       # (1/kappa)(y M + M y): y^n of M at 1/kappa^(n+2)
    if n >= 0:
        lab = _labels(n + 1, labels)
        yM = ml(y_op(lab[0]), M_order(n, lab[1:]))
        My = ml(M_order(n, lab[:n]), y_op(lab[n]))
        parts.append(scale(add(yM, My), 1 / KAP))
    if m == 2 and n_over_kappa:     # (1/kappa^2)(y N + N y)
        N = ml(RHO1, RHO2B)
        lab = _labels(1, labels)
        parts.append(scale(add(ml(y_op(lab[0]), N), ml(N, y_op(lab[0]))), 1 / KAP**2))
    n = m - 3                       # (1/kappa^2) y M y: y^n of M at 1/kappa^(n+3)
    if n >= 0:
        lab = _labels(n + 2, labels)
        parts.append(scale(ml(ml(y_op(lab[0]), M_order(n, lab[1:n + 1])), y_op(lab[n + 1])),
                           1 / KAP**2))
    return add(*parts) if parts else []


def engine_identity(mmax=5, metric=-1, n_over_kappa=True, labels="position"):
    """Rows (m, number of transfer groups, number of nonzero groups, Z-linear groups). Order m
    needs m - 1 position labels, so with labels per position mmax is at most len(TLAB) + 1."""
    if labels != "single" and mmax > len(TLAB) + 1:
        raise ValueError(f"mmax = {mmax} needs more than the {len(TLAB)} e-e transfer labels")
    rows = []
    for m in range(1, mmax + 1):
        diff = add(lhs_order(m, metric, labels), scale(rhs_order(m, n_over_kappa, labels), -1))
        gs = groups(prune(diff))
        bad = [key for key, v in gs.items() if sp.expand(v) != 0]
        nz = sum(1 for key in gs if key[1] == 1)
        rows.append((m, len(gs), len(bad), nz))
    return rows


# ------------------------------------------------------------------ 3. Z-linear content of X

def x_order(m):
    """The 1/kappa^m term of X = (M + N/kappa)/kappa."""
    parts = []
    n = m - 2
    if n >= 0:
        parts.append(scale(M_order(n, _tlab(0, n)), 1 / KAP))
    if m == 2:
        parts.append(scale(ml(RHO1, RHO2B), 1 / KAP**2))
    return add(*parts) if parts else []


def x_three_body(mmax=5):
    """Rows (m, number of Z-linear words, P-free s-degrees of the Z-linear group kernels, the
    P-free s^2 parts, E' allowed). Order m needs m - 2 position labels: mmax <= len(TLAB) + 2."""
    if mmax > len(TLAB) + 2:
        raise ValueError(f"mmax = {mmax} needs more than the {len(TLAB)} e-e transfer labels")
    rows = []
    for m in range(2, mmax + 1):
        o = prune(x_order(m))
        zl = groups(o, lambda wd: kn.count(wd, "VN2") == 1)
        nw = sum(1 for _, wd in o if kn.count(wd, "VN2") == 1)
        degs, s2 = set(), []
        for v in zl.values():
            parts = g1.p_free_s_parts(sp.expand(v))
            degs |= set(parts)
            if parts.get(2, 0) != 0:
                s2.append(sp.factor(parts[2]))
        rows.append((m, nw, sorted(degs), s2))
    return rows


# ------------------------------------------------------------------ 4. the mixed class, exactly

LABELS = ("11", "12", "21", "22")
FULL = frozenset(LABELS)


def mixed_sector(seed=1, kap=0.7, nu=0.45, n=3, jstate=2, seagull=1.0, metric=-1.0,
                 counterterm=1.0, use_L=1.0, use_S=1.0, reducible=True, random_L=False,
                 commuting_potential=True, normalization=True, ops=False):
    """Multilinear Rayleigh-Schroedinger energies {subset of LABELS: E_S} for the reference
    state |phi_j> x |no photons>. The keyword arguments switch parts off or on the controls;
    normalization=False drops the -E_T psi_(S-T) terms (used by split_checks only). With ops=True
    the electron-space operators are returned too: (E, {name: matrix})."""
    H, r1, r2b = _model(seed, n=n, commuting_potential=commuting_potential)
    D = H.shape[0]
    rng = np.random.default_rng(seed + 7)
    one = np.eye(n)

    def rnd(m):
        return rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))

    VT1, VT2 = np.kron(rnd(n), one), np.kron(one, rnd(n))   # photon 2's vertices (random)
    chi1, chi2 = -r1 / kap, r2b / kap
    VL1, VL2 = H @ chi1 - chi1 @ H, H @ chi2 - chi2 @ H      # current conservation
    if random_L:                                             # control: a vertex without it
        VL1 = VL1 + 0.3 * np.kron(rnd(n), one)
    Sg1, Sg2 = VT1 @ chi1 - chi1 @ VT1, VT2 @ chi2 - chi2 @ VT2  # seagull Ward identity
    VC = 2 * r1 @ r2b / kap
    a = np.array([[0.0, 1.0], [0.0, 0.0]])
    ad = a.T.copy()
    aS = np.array([[0.0, metric], [0.0, 0.0]])               # a_S|1> = metric |0>
    I2 = np.eye(2)

    def F(el, L=I2, S=I2, T=I2):
        return np.kron(np.kron(np.kron(el, L), S), T)

    xL, xS, xT = a + ad, aS + ad, a + ad
    V = {frozenset({"11"}): use_L * F(VL1, L=xL) + use_S * F(r1, S=xS),
         frozenset({"12"}): use_L * F(VL2, L=xL) + use_S * F(r2b, S=xS),
         frozenset({"21"}): F(VT1, T=xT),
         frozenset({"22"}): F(VT2, T=xT),
         frozenset({"11", "21"}): seagull * use_L * F(Sg1, L=xL, T=xT),
         frozenset({"12", "22"}): seagull * use_L * F(Sg2, L=xL, T=xT),
         frozenset({"11", "12"}): -counterterm * F(VC)}
    ev, U = np.linalg.eigh(H)
    E0 = ev[jstate]
    phi0 = np.kron(U[:, jstate], np.eye(8)[0])
    R0 = np.zeros((8 * D, 8 * D), complex)                   # Q/(E0 - H0)
    for i in range(D):
        for ph in range(8):
            if (i == jstate and ph == 0) or (ph == 0 and not reducible):
                continue
            nL, nS, nT = (ph >> 2) & 1, (ph >> 1) & 1, ph & 1
            v = np.kron(U[:, i], np.eye(8)[ph])
            R0 += np.outer(v, v.conj()) / (E0 - ev[i] - kap * (nL + nS) - nu * nT)
    subsets = [frozenset(c) for r in range(1, 5) for c in combinations(LABELS, r)]
    psi, E = {frozenset(): phi0}, {}
    for S in subsets:                     # (E0 - H0) psi_S = sum V_T psi_{S-T} - sum E_T psi_{S-T}
        rhs = np.zeros_like(phi0)
        es = 0.0
        for T, VT in V.items():
            if T <= S:
                w = VT @ psi[S - T]
                es += phi0.conj() @ w
                rhs = rhs + w
        E[S] = es
        if normalization:
            for T in subsets:
                if T < S:
                    rhs = rhs - E[T] * psi[S - T]
        psi[S] = R0 @ rhs
    if ops:
        return E, dict(H=H, r1=r1, r2b=r2b, VT1=VT1, VT2=VT2, E0=E0, phi=U[:, jstate])
    return E


def mixed_checks():
    """Item 4. Rows (name, value); the identity rows are |E| / scale, the others |E|."""
    rows = []
    for seed, j in ((1, 2), (2, 0), (3, 5)):
        E = mixed_sector(seed=seed, jstate=j)
        parts = {tag: mixed_sector(seed=seed, jstate=j, **kw)[FULL] for tag, kw in
                 (("longitudinal", dict(use_S=0.0, counterterm=0.0)),
                  ("scalar", dict(use_L=0.0, counterterm=0.0)),
                  ("counterterm", dict(use_L=0.0, use_S=0.0)))}
        scale_ = max(abs(v) for v in parts.values())
        rows.append((f"seed {seed}, state {j}: one photon (lambda_11 lambda_12), |E|",
                     abs(E[frozenset({"11", "12"})])))
        rows.append((f"seed {seed}, state {j}: mixed class, |E| / largest part",
                     abs(E[FULL]) / scale_))
        rows.append((f"seed {seed}, state {j}: parts L, S, counterterm",
                     ", ".join(f"{complex(v):.4f}" for v in parts.values())))
    for tag, kw in (("half the seagull", dict(seagull=0.5)), ("no seagull", dict(seagull=0.0)),
                    ("scalar metric +1", dict(metric=1.0)), ("no counterterm", dict(counterterm=0.0)),
                    ("reducible orderings dropped", dict(reducible=False)),
                    ("longitudinal vertex at electron 1 not [H, chi_1]", dict(random_L=True)),
                    ("potential not commuting with the charge densities",
                     dict(commuting_potential=False))):
        rows.append((f"control, {tag}: |E|", abs(mixed_sector(**kw)[FULL])))
    return rows


def split_checks(kap=0.7, nu=0.45):
    """Item 5. The mixed class split into I (orderings with at least one photon in flight), R
    (reducible orderings: no photon in flight, reference state projected out) and N (the
    normalization terms -E_T psi_(S-T)), each obtained by switching R0's no-photon states or the
    normalization terms off, compared with the operator forms: R = -<X W2 + W2 X> + 2<X><W2>
    (consequence (b) with Y = W2), N = -2<X><W2> (consequence (c): photon 2's energy shift <W2>
    times the slope of photon 1's exchange), I = +<X W2 + W2 X>. Here W2 = V_T1 G_nu V_T2 +
    V_T2 G_nu V_T1 with G_nu = 1/(E - H - nu), and X at E' = E. Rows (name, value)."""
    rows = []
    for seed, j in ((1, 2), (2, 0), (3, 5)):
        kw = dict(seed=seed, jstate=j, kap=kap, nu=nu)
        energies, o = mixed_sector(ops=True, **kw)
        full = energies[FULL]
        no_r = mixed_sector(reducible=False, **kw)[FULL]
        no_n = mixed_sector(normalization=False, **kw)[FULL]
        i_only = mixed_sector(reducible=False, normalization=False, **kw)[FULL]
        R, N, I = full - no_r, full - no_n, i_only
        H, phi, E0 = o["H"], o["phi"], o["E0"]
        Id = np.eye(H.shape[0])
        _, _, X, _, _ = _pieces(H, o["r1"], o["r2b"], kap, E0)
        Gnu = np.linalg.inv((E0 - nu) * Id - H)
        W2 = o["VT1"] @ Gnu @ o["VT2"] + o["VT2"] @ Gnu @ o["VT1"]
        ev = lambda O: phi.conj() @ O @ phi  # noqa: E731
        xw, x_w = ev(X @ W2 + W2 @ X), ev(X) * ev(W2)
        sc = max(abs(I), abs(R), abs(N))
        tag = f"seed {seed}, state {j}"
        rows.append((f"{tag}: I, R, N", ", ".join(f"{complex(v):.4f}" for v in (I, R, N))))
        rows.append((f"{tag}: R = -<X W2 + W2 X> + 2<X><W2>", abs(R + xw - 2 * x_w) / sc))
        rows.append((f"{tag}: N = -2<X><W2>", abs(N + 2 * x_w) / sc))
        rows.append((f"{tag}: I = +<X W2 + W2 X>", abs(I - xw) / sc))
        rows.append((f"{tag}: the two switches do not overlap (full - no R - no N + I)",
                     abs(full - no_r - no_n + i_only) / sc))
        rows.append((f"{tag}: E_(21,22) = <W2>", abs(energies[frozenset({"21", "22"})] - ev(W2))
                     / abs(ev(W2))))
        rows.append((f"{tag}: product term |2<X><W2>| / largest part (not small)", abs(2 * x_w) / sc))
        if seed == 1:     # control: with the scalar metric +1 the operator forms must fail
            kc = dict(kw, metric=1.0)
            fc = mixed_sector(**kc)[FULL]
            Rc = fc - mixed_sector(reducible=False, **kc)[FULL]
            Nc = fc - mixed_sector(normalization=False, **kc)[FULL]
            rows.append((f"control, {tag}, scalar metric +1: R = -<X W2 + W2 X> + 2<X><W2> fails by",
                         abs(Rc + xw - 2 * x_w) / max(abs(Rc), abs(Nc))))
    return rows


# ------------------------------------------------------------------ output

def main(path=None):
    lines = []

    def out(x=""):
        print(x)
        lines.append(str(x))

    out("Task H4, item (iv), step 3: the one-photon gauge remainder as an operator "
        "(h4_gauge_operator.py)")
    out("Exploratory (DEVIATIONS.md D-003). Standard NRQED at minimal coupling; no PYP20 input.")
    out()
    out("Identity: W_L + W_S - V_C = y X + X y + y B y, y = H - E', G = 1/(E' - H - kappa),")
    out("          X = (M + N/kappa)/kappa, B = M/kappa^2, M = rho_1 G rho2b + rho2b G rho_1, "
        "N = rho_1 rho2b")
    out()
    out("1. Random matrices (16 x 16, floating point; relative residuals)")
    for name, val in matrix_checks().items():
        out(f"   {name}: {val:.1e}")
    out()
    out("2. X1's engine, order by order in 1/kappa, as operators (every transfer group, at most one "
        "V_N;")
    out("   each y with its own e-e transfer, numbered by position from the left)")
    out("   rows: order m, transfer groups, nonzero groups, Z-linear groups")
    for m, ng, nbad, nz in engine_identity(mmax=6):
        out(f"   m = {m}: {ng} groups, {nbad} nonzero, {nz} Z-linear")
    out("   controls (nonzero groups must appear):")
    for tag, mm, kw in (("metric +1", 3, dict(metric=+1)),
                        ("X without N/kappa", 3, dict(n_over_kappa=False)),
                        ("W_L's resolvent y's given positions 1..n", 5, dict(labels="misplaced"))):
        rows = engine_identity(mmax=mm, **kw)
        out(f"   {tag}: nonzero groups per order m = 1..{mm}: {[r[2] for r in rows]}")
    out()
    out("3. Z-linear (three-body) content of X, nucleus at electron 2")
    out("   rows: order 1/kappa^m, Z-linear words, P-free s-degrees, P-free s^2 parts")
    for m, nw, degs, s2 in x_three_body():
        out(f"   m = {m}: {nw} words, P-free s-degrees {degs}")
        for v in s2:
            out(f"      P-free s^2 part: {v}")
    out()
    out("4. The mixed class (photon 1 longitudinal or scalar, photon 2 transverse), every time "
        "ordering,")
    out("   by multilinear Rayleigh-Schroedinger perturbation theory on random matrices whose "
        "vertices obey")
    out("   only the Ward identities (coefficient of lambda_11 lambda_12 lambda_21 lambda_22; "
        "Coulomb gauge: 0)")
    for name, val in mixed_checks():
        out(f"   {name}: {val if isinstance(val, str) else format(val, '.1e')}")
    out()
    out("5. Where the mixed class sits in a split into first- and second-order terms (same model;")
    out("   I = orderings with a photon in flight, R = reducible orderings, N = normalization terms;")
    out("   X and W2 = photon 2's exchange operator at E' = E; residuals relative to the largest part)")
    for name, val in split_checks():
        out(f"   {name}: {val if isinstance(val, str) else format(val, '.1e')}")
    out()
    out("Consequences (exact; item 1 checks them on random matrices):")
    out(" (a) nested: G2 (W - V_C) G2 = B - X G2 - G2 X (photon 2 in flight, E' = E - nu)")
    out(" (b) reducible: <(W - V_C) R0 Y> = -<X Q Y> = -<X Y> + <X><Y> (E' = E); in the mixed class")
    out("     the product term cancels against the normalization terms: R + N = -<X W2 + W2 X>, "
        "I = +<X W2 + W2 X>")
    out(" (c) d<W_L + W_S>/dE' at E' = E is -2<X> (Coulomb gauge: 0)")
    pathlib.Path(path or HERE / "h4_gauge_operator_output.txt").write_text("\n".join(lines) + "\n")
    return lines


if __name__ == "__main__":
    main()
