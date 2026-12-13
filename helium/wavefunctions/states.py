"""Triplet wave functions (2³S and 2³P) and the exact (arb) parts of their expectation values (task H3).

A `TripletState` holds a basis of primitives φ_f = r1^a r2^b r12^c exp(−α r1 − β r2), the
coefficient vector x from inverse iteration, and the symmetry:

- 'S': Ψ = Σ x_f [φ_f(r1, r2, r12) − φ_f(r2, r1, r12)]                  (solver.py, triplet)
- 'P': Ψ_m = Σ x_f [r1_m φ_f(r1, r2, r12) − r2_m φ_f(r2, r1, r12)]        (pstate.py), m = x, y, z

Write F(r1, r2, r12) = Σ x_f φ_f. Then Ψ = F(r1, r2, r12) − F(r2, r1, r12) for S, and
Ψ_m = r1_m F(r1, r2, r12) − r2_m F(r2, r1, r12) for P. For P, every expectation value is the
average over the three components m (the trace over the multiplet), which is what a scalar
operator gives for any M_L.

Norm: both solvers drop a common factor 2π², so ⟨Ψ|Ψ⟩ = 2π² xᵀSx (for P: for each m).

Exact operators (computed here in arb ball arithmetic from the rational basis data and x):
δ³(r1) sets r1 = 0, so r12 = r2 and only primitives with a = 0 or b = 0 survive. With
g(r) = Ψ(r1 = 0, r2) as a function of r = r2:

- S:  Ψ(0, r) = F(0, r, r) − F(r, 0, r)
- P:  Ψ_m(0, r) = −r_m F(r, 0, r), so the m-average of Ψ_m(0, r)² is r² F(r, 0, r)² / 3.

Then, with D(r) the m-averaged |Ψ(0, r)|² and s = xᵀSx,
  Q1  = ⟨4π δ³(r1)⟩            = 4π·4π ∫ r² D dr / (2π² s) = 8 ∫ r² D dr / s
  Q3  = ⟨4π δ³(r1)/r2⟩         = 8 ∫ r D dr / s
  Q52 = ⟨4π δ³(r1)(ln r2 + γ)/r2⟩ = 8 ∫ r (ln r + γ) D dr / s.
Every integral is of the form ∫ r^n e^(−λr) dr = n!/λ^(n+1), or with (ln r + γ),
n!/λ^(n+1) (H_n − ln λ), H_n the harmonic number (because ψ(n+1) = H_n − γ).

Q6T = ⟨4π p δ³(r) p⟩ = 4π ∫ d³R Σ_m |∇_r Ψ_m(R, r = 0)|² / 3 / ⟨Ψ|Ψ⟩, with r = r1 − r2,
R = (r1 + r2)/2 (Jacobian 1) and p = −i∇_r. At r = 0 only primitives with c = 0 contribute (for
c ≥ 1 the antisymmetric combination is O(r²), or O(r) times r12 with a vanishing coefficient).
With A(R) = F(R, R, 0) and B(R) = ½(∂1 − ∂2)(F − F_swapped) at (R, R, 0):
- S:  ∇_r Ψ = B(R) R̂, so Q6T = 8 ∫ R² B² dR / s
- P:  ∇_r Ψ_m = e_m A + R_m R̂ B, Σ_m |·|² = 3A² + 2R A B + R² B², so Q6T = 8 ∫ R² (3A² + 2RAB + R²B²)/3 dR / s
For one primitive, (∂1 − ∂2)φ at (R, R, 0) is ((a − b)/R − α + β) φ. These reductions are checked
against finite differences of the Cartesian wave function in tests/test_h3_operators.py, and Q6T
also against the r → 0 limit of the quadrature density (C4a: f₂ = Q6T/3).
"""

import math
from collections import defaultdict
from fractions import Fraction

import flint

from integrals import to_fmpq
from rayleigh import build_components
from solver import build_matrices, hylleraas_set, lowest_eigenvalue
from pstate import build_components_p, pstate_set

__all__ = ["TripletState", "solve_state", "STATE_SETUPS"]

# Basis choices (exponent pairs, rational). 2³S: double basis; 2³P: double basis chosen by a
# scan at Ω = 8 (helium/checks/h3/REPORT.md, section 2).
STATE_SETUPS = {
    "2^3S": {"sym": "S", "sets": [(Fraction(5, 2), Fraction(4, 5)), (Fraction(4), Fraction(4))],
             "shift": Fraction(-2175, 1000)},
    "2^3P": {"sym": "P", "sets": [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))],
             "shift": Fraction(-2133, 1000)},
}


def _harmonic(n):
    return sum((flint.fmpq(1, k) for k in range(1, n + 1)), flint.fmpq(0))


def _factorial(n):
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


class RadialSum:
    """g(r) = Σ c_k r^(n_k) exp(−λ_k r) with arb coefficients, rational λ, integer n ≥ 0."""

    def __init__(self):
        self.terms = defaultdict(lambda: flint.arb(0))

    def add(self, coeff, n, lam):
        if n < 0:
            raise ValueError("negative power in a radial sum")
        self.terms[(n, to_fmpq(lam))] += coeff

    def value(self, r):
        """g(r) in double precision (for tests)."""
        return sum(float(c.mid()) * r**n * math.exp(-float(lam) * r) for (n, lam), c in self.terms.items())

    def square_moment(self, other, extra_power, log=False):
        """∫₀^∞ r^extra g(r) h(r) dr [times (ln r + γ) if log], exactly up to arb rounding."""
        total = flint.arb(0)
        for (n1, l1), c1 in self.terms.items():
            for (n2, l2), c2 in other.terms.items():
                n = n1 + n2 + extra_power
                lam = l1 + l2
                base = flint.arb(flint.fmpq(_factorial(n)) / lam ** (n + 1))
                if log:
                    base *= flint.arb(_harmonic(n)) - flint.arb(lam).log()
                total += c1 * c2 * base
        return total


class TripletState:
    def __init__(self, name, sym, basis, x, S=None, energy=None, prec=512):
        self.name, self.sym, self.basis, self.prec = name, sym, basis, prec
        self.energy = energy
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            self.x = [x[k, 0] for k in range(x.nrows())]
            if S is None:
                S = self.overlap_matrix()
            xa = flint.arb_mat([[v] for v in self.x])
            self.s = (xa.transpose() * flint.arb_mat(S) * xa)[0, 0]
        finally:
            flint.ctx.prec = old

    def overlap_matrix(self):
        if self.sym == "S":
            _, S = build_matrices(self.basis, 2, triplet=True)
        else:
            S = build_components_p(self.basis)[0]
        return S

    # ---------------------------------------------------------------------------------------
    def _delta_r1_function(self):
        """Radial sum g with Ψ(0, r) = g(r) (S) or Ψ_m(0, r) = −r_m g(r) (P)."""
        g = RadialSum()
        for c, f in zip(self.x, self.basis):
            if self.sym == "S":
                if f.a == 0:
                    g.add(c, f.b + f.c, f.beta)    # F(0, r, r): r2^b r12^c e^(−β r)
                if f.b == 0:
                    g.add(-c, f.a + f.c, f.alpha)  # −F(r, 0, r)
            else:
                if f.b == 0:
                    g.add(c, f.a + f.c, f.alpha)   # F(r, 0, r)
        return g

    def _delta_moment(self, power, log=False):
        """8 ∫ r^power D(r) dr / s, D the m-averaged |Ψ(0, r)|²."""
        old = flint.ctx.prec
        flint.ctx.prec = self.prec
        try:
            g = self._delta_r1_function()
            if self.sym == "S":
                val = g.square_moment(g, power, log)
            else:
                val = g.square_moment(g, power + 2, log) / 3
            return 8 * val / self.s
        finally:
            flint.ctx.prec = old

    def Q1(self):
        return self._delta_moment(2)

    def Q3(self):
        return self._delta_moment(1)

    def Q52(self):
        return self._delta_moment(1, log=True)

    def q6t_radial(self):
        """Radial sums (A, B): A(R) = F(R, R, 0), B(R) = ½(∂1 − ∂2)(F − F_swapped) at (R, R, 0)."""
        A, B = RadialSum(), RadialSum()
        for c, f in zip(self.x, self.basis):
            if f.c != 0:
                continue
            lam = f.alpha + f.beta
            n = f.a + f.b
            A.add(c, n, lam)
            # (∂1 − ∂2)φ = ((a − b)/R − α + β) φ at (R, R, 0); the swapped term gives the negative.
            if f.a != f.b:
                B.add(c * (f.a - f.b), n - 1, lam)
            B.add(c * flint.arb(f.beta - f.alpha), n, lam)
        return A, B

    def Q6T(self):
        old = flint.ctx.prec
        flint.ctx.prec = self.prec
        try:
            A, B = self.q6t_radial()
            if self.sym == "S":
                val = B.square_moment(B, 2)
            else:
                val = (3 * A.square_moment(A, 2) + 2 * A.square_moment(B, 3) + B.square_moment(B, 4)) / 3
            return 8 * val / self.s
        finally:
            flint.ctx.prec = old

    # ---------------------------------------------------------------------------------------
    def float_coefficients(self):
        """{(alpha, beta): {(a, b, c): float}} for the numerical evaluator."""
        out = defaultdict(dict)
        for c, f in zip(self.x, self.basis):
            key = (f.alpha, f.beta)
            out[key][(f.a, f.b, f.c)] = out[key].get((f.a, f.b, f.c), 0.0) + float(c.mid())
        return dict(out)


def build_basis(sym, sets, omega):
    basis = []
    for alpha, beta in sets:
        if sym == "S":
            basis += hylleraas_set(omega, alpha, beta, triplet=True)
        else:
            basis += pstate_set(omega, alpha, beta)
    return basis


def solve_state(name, omega, prec=512, sets=None):
    """Solve 2³S or 2³P at basis size omega; returns a TripletState.

    The state also carries exact values from the matrices: s = xᵀSx and the expectation values
    of T (kinetic), 1/r1 (Q53, half of 1/r1 + 1/r2) and 1/r12 (Q7), used to check the quadrature.
    """
    setup = STATE_SETUPS[name]
    sets = sets if sets is not None else setup["sets"]
    basis = build_basis(setup["sym"], sets, omega)
    if setup["sym"] == "S":
        comp = build_components(basis, triplet=True)
        S, T, V, W = comp.S, comp.T, comp.V, comp.W
    else:
        S, T, V, W = build_components_p(basis)
    H = T - 2 * V + W
    energy, x = lowest_eigenvalue(H, S, setup["shift"], prec=prec)
    st = TripletState(name, setup["sym"], basis, x, S=S, energy=energy, prec=prec)
    st.omega, st.sets = omega, sets
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        xt = xa.transpose()

        def form(M):
            return (xt * flint.arb_mat(M) * xa)[0, 0] / st.s

        st.exact = {"T": form(T), "Q53": form(V) / 2, "Q7": form(W)}
    finally:
        flint.ctx.prec = old
    return st


def load_cached_state(path, prec=512):
    """Rebuild a TripletState from a cache file written by helium/checks/h5/solve_cache.py."""
    import json

    data = json.loads(open(path).read())
    setup = STATE_SETUPS[data["state"]]
    sets = [(Fraction(a), Fraction(b)) for a, b in data["sets"]]
    basis = build_basis(setup["sym"], sets, data["omega"])
    st = TripletState.__new__(TripletState)
    st.name, st.sym, st.basis, st.prec = data["state"], setup["sym"], basis, prec
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        st.x = [flint.arb(v) for v in data["x"]]
        st.s = flint.arb(data["s"])
        st.energy = flint.arb(data["E"])
        st.exact = {k: flint.arb(v) for k, v in data["exact"].items()}
    finally:
        flint.ctx.prec = old
    st.omega, st.sets = data["omega"], sets
    return st
