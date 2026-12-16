#!/usr/bin/env python3
"""Task R3 (W2), run 3: the Bethe-logarithm response J(k) of a basis, resolved in the photon
energy k, as a diagnostic of what a change of the basis does. Everything here is an **estimate**
and **convergence data**; no helium value is claimed by this script.

    python helium/w2/response.py p2 --omega-s 8 12 14          # p2_exact_23S.json
    python helium/w2/response.py closure                        # closure_output.txt
    python helium/w2/response.py compare --tri DIR --names A B C --out helium/w2/response_23S.json
    python helium/w2/response.py top --tri DIR --names A B C     # top_replaced_23S.json and .txt

Background (lanczos.py). With w_n = |<n|p1 + p2|0>|^2 and omega_n = E_n - E0 in a finite 3P basis,
    J_b(k) = sum_n w_n/(omega_n + k) = b^T (K + k S)^-1 b / <0|0>
is the value of a variational problem: for k >= 0 the exact J(k) = <P (H - E0 + k)^-1 P> is the
maximum of 2<f|P|0> - <f|H - E0 + k|f> over all f, and a finite basis gives the maximum over its
span. So for every k >= 0
    J_b(k) <= J(k),   and   J_b'(k) >= J_b(k) whenever basis b' contains basis b.
The sums of the pseudostate method, N_b/D_b with N_b = sum w omega ln(2 omega) and D_b = sum w omega,
have no such property. With the exact P2 = <(p1 + p2)^2> and D = 2 pi Z <delta(r1) + delta(r2)>
of the S state,
    sum_n w_n omega_n ln omega_n = int_0^inf g(k) dk,   g(k) = D/(1 + k) - P2 + k J(k),
and the basis integrand g_b(k) = D/(1 + k) - P2 + k J_b(k) is below g(k) at every k and grows
with the basis. A finite basis cannot be used up to k = infinity (g_b tends to P2_b - P2 < 0), so
the integral is cut at K: I_b(K) = int_0^K g_b(k) dk is a lower bound of the exact I(K) and grows
monotonically with the basis.

What this script does with the tridiagonal matrices that run_bethe_log.py --dump-tridiagonal
writes (not committed: about 100 kB each; each is reproduced by the command stored in the row):
1. the exact P2 of the S state (rational Hylleraas integrals; the kernel is derived in SymPy:
   (grad1 + grad2) phi has no r12 derivative, and
   (grad1 + grad2)g . (grad1 + grad2)f = d1g d1f + d2g d2f + cos(theta12) (d1g d2f + d2g d1f));
2. J_b(k) on a fixed grid of k for every basis, and I_b(K) for K = 1, 10, ..., by Gauss-Legendre
   panels in ln k;
3. for pairs of nested bases (`compare`): whether J grows at every grid point (it must), and the
   split of the change of ln k0 (basis) into the parts from pseudostates below and above K;
4. `top`: ln k0 with the pseudostates above K replaced by the scaled hydrogen-like tail
   (top_replaced), which does not use the weight a basis puts on its highest pseudostates;
5. `closure`: the sum-rule deficits of every stored run against the exact P2 and D.
Finding of run 3 (NOTES.md section 9): the cut integral with the exact D and P2 drifts by
-(P2 - P2_b) K, so it is a diagnostic only; a basis would have to close the P2 sum rule to 1e-10
before it could be used for a value.
"""

import argparse
import json
import pathlib
import sys
from functools import lru_cache

import flint
import mpmath
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
from integrals import IntegralTable  # noqa: E402

GRID_DECADES = (-6, 9)          # J_b(k) is tabulated for k = 10^(j/4), j/4 in this range
PANELS_PER_DECADE = 2           # Gauss-Legendre panels in ln k
NODES = 12
with mpmath.workdps(60):         # not at the precision of whoever imports this module first (run 12:
    K_LOW = mpmath.mpf(10) ** -24   # at 15 digits the cut integrals moved by 1e-17, and a test failed)
# int_0^K_LOW g dk < 1e-22 is dropped (|g| is bounded by D + P2)


# ------------------------------------------------------------------------------------------------
# 1. exact <(p1 + p2)^2> of an S state in a Hylleraas basis

@lru_cache(maxsize=None)
def p2_terms():
    """2 (grad1 + grad2)g . (grad1 + grad2)f / (g f) as [(coefficient function, p, q, s)]: a sum of
    coefficient * r1^p r2^q r12^s. g = r1^a r2^b r12^c exp(-al r1 - be r2), f the same primed."""
    r1, r2, r12 = sp.symbols("r1 r2 r12", positive=True)
    a, b, al, be, ap, bp, alp, bep = sp.symbols("a b al be ap bp alp bep")
    d1g, d2g = a / r1 - al, b / r2 - be
    d1f, d2f = ap / r1 - alp, bp / r2 - bep
    kernel = 2 * d1g * d1f + 2 * d2g * d2f + (r1**2 + r2**2 - r12**2) / (r1 * r2) * (d1g * d2f + d2g * d1f)
    poly = sp.Poly(sp.expand(kernel * r1**2 * r2**2), r1, r2, r12)
    out = []
    for (p, q, s), coeff in poly.terms():
        fn = sp.lambdify((a, b, al, be, ap, bp, alp, bep), sp.expand(coeff), modules=[])
        out.append((fn, p - 2, q - 2, s))
    return tuple(out)


class _P2Elements:
    def __init__(self, max_index):
        self.max_index = max_index
        self.tables = {}

    def table(self, p, q):
        t = self.tables.get((p, q))
        if t is None:
            t = self.tables[(p, q)] = IntegralTable(p, q, self.max_index)
        return t

    def pair(self, g, f):
        """(<g|f>, 2 <(grad1 + grad2) g . (grad1 + grad2) f>) / pi^2, exactly."""
        I = self.table(g.alpha + f.alpha, g.beta + f.beta).value
        A, B, C = g.a + f.a, g.b + f.b, g.c + f.c
        total = flint.fmpq(0)
        for fn, p, q, s in p2_terms():
            coeff = fn(g.a, g.b, g.alpha, g.beta, f.a, f.b, f.alpha, f.beta)
            if coeff != 0:
                total += coeff * I(A + p, B + q, C + s)
        return I(A, B, C), total


def p2_exact(s_basis, x, prec=320):
    """<(p1 + p2)^2> of Psi = sum_f x_f [phi_f - phi_f(swapped)] (arb midpoint; exact matrix elements).
    Also returns <Psi|Psi>/(2 pi^2) computed here, to compare with the solver's x^T S x."""
    top = 2 * max(f.a + f.b + f.c for f in s_basis) + 12
    el = _P2Elements(top)
    n = len(s_basis)
    M, S = flint.fmpq_mat(n, n), flint.fmpq_mat(n, n)
    for i, g in enumerate(s_basis):
        for j in range(i, n):
            f = s_basis[j]
            s_d, m_d = el.pair(g, f)
            s_x, m_x = el.pair(g, f.swapped())
            S[i, j] = S[j, i] = s_d - s_x
            M[i, j] = M[j, i] = (m_d - m_x) / 2
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in x])
        norm = (xa.transpose() * flint.arb_mat(S) * xa)[0, 0]
        return ((xa.transpose() * flint.arb_mat(M) * xa)[0, 0] / norm).mid(), norm.mid()
    finally:
        flint.ctx.prec = old


# ------------------------------------------------------------------------------------------------
# 2. J_b(k) from a stored tridiagonal matrix, and the cut integral I_b(K)

def load_tridiagonal(path):
    d = json.loads(pathlib.Path(path).read_text())
    return [mpmath.mpf(v) for v in d["alphas"]], [mpmath.mpf(v) for v in d["betas"]], mpmath.mpf(d["norm2"])


def resolvent(tri, k):
    """J_b(k) = norm2 [(T + k)^-1]_11, the continued fraction of lanczos.resolvent in mpmath."""
    alphas, betas, norm2 = tri
    d = alphas[-1] + k
    for a, x in zip(reversed(alphas[:-1]), reversed(betas)):
        d = a + k - x * x / d
    return norm2 / d


def grid():
    lo, hi = GRID_DECADES
    return [mpmath.mpf(10) ** (mpmath.mpf(j) / 4) for j in range(4 * lo, 4 * hi + 1)]


def cut_integrals(tri, pairs, k_cuts):
    """For each (D, P2) in pairs: {K: int_{K_LOW}^K [D/(1 + k) - P2 + k J_b(k)] dk}, by Gauss-Legendre
    panels in t = ln k (the integrand is analytic in |Im t| < pi). k_cuts: powers of ten."""
    nodes, weights = _gauss_legendre(NODES)
    step = mpmath.log(10) / PANELS_PER_DECADE
    lo = mpmath.log(K_LOW)
    n_panels = int(mpmath.nint((mpmath.log(max(k_cuts)) - lo) / step))
    at = {int(mpmath.nint((mpmath.log(K) - lo) / step)): K for K in k_cuts}
    totals = [mpmath.mpf(0) for _ in pairs]
    out = [{} for _ in pairs]
    for i in range(n_panels):
        a, b = lo + i * step, lo + (i + 1) * step
        half, mid = (b - a) / 2, (b + a) / 2
        for x, w in zip(nodes, weights):
            k = mpmath.exp(mid + half * x)
            kj = k * resolvent(tri, k)
            for n, (D, P2) in enumerate(pairs):
                totals[n] += w * half * k * (D / (1 + k) - P2 + kj)
        if i + 1 in at:
            for n in range(len(pairs)):
                out[n][at[i + 1]] = +totals[n]
    return out


@lru_cache(maxsize=None)
def _gauss_legendre(n):
    """Nodes and weights on [-1, 1]: numpy's double-precision nodes refined by Newton steps."""
    import numpy as np

    def dP(x):
        return n * (x * mpmath.legendre(n, x) - mpmath.legendre(n - 1, x)) / (x * x - 1)

    xs, ws = [], []
    for x0 in np.polynomial.legendre.leggauss(n)[0]:
        x = mpmath.mpf(float(x0))
        for _ in range(6):
            x = x - mpmath.legendre(n, x) / dP(x)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dP(x) ** 2))
    return tuple(xs), tuple(ws)


def analyse(tri_dir, names, p2_exact_value, log=print):
    """Rows for the stored runs `names` (nested bases, smallest first) and the comparison table."""
    mpmath.mp.dps = 50
    tri_dir = pathlib.Path(tri_dir)
    first = json.loads((HERE / "first_order_23S.json").read_text())
    P2 = mpmath.mpf(p2_exact_value)
    ks = grid()
    k_cuts = [mpmath.mpf(10) ** e for e in range(-2, 10)]
    rows, keep = [], []
    for name in names:
        run = json.loads((tri_dir / f"{name}.json").read_text())
        q1 = [mpmath.mpf(r["Q1"]) for r in first["runs"] if r["omega"] == run["omega_s"]][0]
        D = 2 * q1
        tri = load_tridiagonal(tri_dir / f"tri_{name}.json")
        P2b, Db = tri[2], tri[2] * tri[0][0]
        J = [resolvent(tri, k) for k in ks]
        exact, own = cut_integrals(tri, [(D, P2), (Db, P2b)], k_cuts)
        keep.append((name, run, J, exact, own, P2b, Db))
        rows.append({"name": name, "run": {k: v for k, v in run.items() if k != "checks"},
                     "D_exact": mpmath.nstr(D, 20), "P2_exact": mpmath.nstr(P2, 20),
                     "P2_basis": mpmath.nstr(P2b, 20), "D_basis": mpmath.nstr(Db, 20),
                     "closure_deficit": mpmath.nstr(P2 - P2b, 8), "D_deficit": mpmath.nstr(D - Db, 8),
                     "k": [mpmath.nstr(k, 12) for k in ks], "J": [mpmath.nstr(v, 25) for v in J],
                     "I_cut_exact": {mpmath.nstr(K, 3): mpmath.nstr(v, 20) for K, v in exact.items()},
                     "I_cut_own": {mpmath.nstr(K, 3): mpmath.nstr(v, 20) for K, v in own.items()}})
        log(f"{name}: N_P = {run['n_p']}, P2 - P2_b = {mpmath.nstr(P2 - P2b, 6)}, D - D_b = {mpmath.nstr(D - Db, 6)}, "
            f"ln k0 (basis) = {run['lnk0'][:14]}")
    lines, splits = [], []
    for (n0, r0, J0, e0, o0, p0, d0), (n1, r1, J1, e1, o1, p1, d1) in zip(keep, keep[1:]):
        dJ = [b - a for a, b in zip(J0, J1)]
        worst = min(range(len(ks)), key=lambda i: dJ[i] / J1[i])
        lines.append(f"{n0} -> {n1}: N_P {r0['n_p']} -> {r1['n_p']}")
        dN = (mpmath.mpf(r1["N"]) - d1 * mpmath.log(2)) - (mpmath.mpf(r0["N"]) - d0 * mpmath.log(2))
        lines.append(f"  change of P2_b {mpmath.nstr(p1 - p0, 6)}, of D_b {mpmath.nstr(d1 - d0, 6)}, of sum w omega ln omega "
                     f"{mpmath.nstr(dN, 6)}, of ln k0 (basis) {mpmath.nstr(mpmath.mpf(r1['lnk0']) - mpmath.mpf(r0['lnk0']), 6)}")
        lines.append(f"  smallest relative change of J on the grid: {mpmath.nstr(dJ[worst] / J1[worst], 4)} at k = "
                     f"{mpmath.nstr(ks[worst], 4)} (must be >= 0)")
        lines.append("  'D below K' is K (dP2_b - K dJ(K)) = sum of d(w omega) K/(omega + K): the change of D_b carried by")
        lines.append("  pseudostates well below K. 'N below K' is the change of int_0^K [D_b/(1 + k) - P2_b + k J_b] dk, which")
        lines.append("  tends to the change of sum w omega ln omega.")
        lines.append("  K        D below K       N below K")
        below = {}
        for K in sorted(e0):
            i = min(range(len(ks)), key=lambda j: abs(ks[j] - K))
            below[K] = (ks[i] * (p1 - p0 - ks[i] * dJ[i]), o1[K] - o0[K])
            lines.append(f"  {mpmath.nstr(K, 3):8s} {mpmath.nstr(below[K][0], 5):15s} {mpmath.nstr(below[K][1], 6)}")
        # Split of the change of ln k0 = N_b/D_b at K: pseudostates far above K enter 'N below K' as
        # d(w omega) ln(1 + K), so the part from below K is N below K - (dD_b - D below K) ln(1 + K).
        ell = mpmath.mpf(r1["lnk0"])
        total = ell - mpmath.mpf(r0["lnk0"])
        lines.append("  split of the change of ln k0 (basis): from pseudostates below K, and from those above K")
        for K in (mpmath.mpf(10) ** 4, mpmath.mpf(10) ** 5, mpmath.mpf(10) ** 6):
            d_low, n_low = below[K]
            d_top = (d1 - d0) - d_low
            low = (n_low - d_top * mpmath.log(1 + K) + (mpmath.log(2) - ell) * d_low) / d1
            lines.append(f"  K = {mpmath.nstr(K, 3):7s}  below: {mpmath.nstr(low, 4):12s} above: {mpmath.nstr(total - low, 4):12s} "
                         f"(D above K changes by {mpmath.nstr(d_top, 4)})")
            splits.append({"from": n0, "to": n1, "K": mpmath.nstr(K, 3), "below": mpmath.nstr(low, 6),
                           "above": mpmath.nstr(total - low, 6), "dD_above": mpmath.nstr(d_top, 6)})
    return rows, "\n".join(lines) + "\n", splits


def p2_table(omegas, out, prec=320):
    """Exact P2 = <(p1 + p2)^2> of this project's 2^3S wave function at each Omega_S (the S basis of
    run_bethe_log.py); P2 is
    computed directly from the gradient kernel. Written to `out`."""
    from fractions import Fraction

    import run_bethe_log as rb
    rows = []
    for omega in omegas:
        basis, x, s, E0 = rb.solve_s_state([(Fraction(5, 2), Fraction(4, 5)), (4, 4)], omega, 2, True,
                                           Fraction(-2175, 1000), prec)
        p2, norm = p2_exact(basis, x, prec=prec)
        rows.append({"omega_s": omega, "n_s": len(basis), "E0": E0.str(25, radius=False),
                     "P2": p2.str(25, radius=False),
                     "norm_check": float(((norm - s) / s).mid())})
        print(rows[-1], flush=True)
    pathlib.Path(out).write_text(json.dumps({
        "label": "helium 2^3S: exact <(p1 + p2)^2> of the variational S state at each Omega_S "
                 "(rational matrix elements; the eigenvector is an estimate)", "rows": rows}, indent=1) + "\n")


# ------------------------------------------------------------------------------------------------
# 4. the same sums with the top of the ladder replaced by the hydrogen-like tail

def hydrogen_reference(Z=2, steps=40, powers=6, prec=640):
    """(tridiagonal in mpmath, P2, D) of the hydrogen-like 1s state in a long ladder alpha = 2^j/2:
    its J(k) is this project's own 'exact' hydrogen-like response for k far below alpha_top^2."""
    import hydrogen_bethe as hb

    r = hb.hydrogen_bethe("1s", Z, (1, 2), (2, 1), steps, powers, prec=prec, solver="lanczos")
    alphas, betas, norm2 = r["tridiagonal"]
    tri = ([mpmath.mpf(a.str(60, radius=False)) for a in alphas],
           [mpmath.mpf(b.str(60, radius=False)) for b in betas], mpmath.mpf(norm2.str(60, radius=False)))
    return tri, mpmath.mpf(Z) ** 2, 2 * mpmath.mpf(Z) ** 4, r["checks"]


def split_sums(tri, K, cut_own):
    """(D below K, N below K) of a basis: D below K = K (P2_b - K J_b(K)) = sum w omega K/(omega + K);
    N below K = int_0^K [D_b/(1 + k) - P2_b + k J_b] dk - (D_b - D below K) ln(1 + K), the part of
    sum w omega ln omega carried by pseudostates below K (those far above K enter the integral as
    w omega ln(1 + K)). The split is smooth, so K must lie in a gap of the changes studied."""
    P2b, Db = tri[2], tri[2] * tri[0][0]
    d_low = K * (P2b - K * resolvent(tri, K))
    return d_low, cut_own - (Db - d_low) * mpmath.log(1 + K)


def top_replaced(tri_dir, names, k_cuts=(4, 5, 6), log=print):
    """For each stored run: the pseudostate ratio with the pseudostates above K replaced by the
    hydrogen-like ones for the same nuclear charge, scaled by rho = D/D_H:
        ln k0(K) = [N_low(K) + rho (N_H - N_H,low(K))] / [D_low(K) + rho (D_H - D_H,low(K))] + ln 2 ,
    and the part of the exact D that neither piece accounts for, D - D_low(K) - rho (D_H - D_H,low(K)).
    Uses J_b(k) for k <= K only, so the weight that a basis puts on its highest pseudostates does not
    enter. Leaves out the difference between helium and the scaled hydrogen-like ion above K (of order
    1/K) and treats the unaccounted D as absent. Estimates; convergence data, NOT a result."""
    mpmath.mp.dps = 50
    tri_dir = pathlib.Path(tri_dir)
    first = json.loads((HERE / "first_order_23S.json").read_text())
    own = HERE / "hydrogen_1s_long.json"
    l_h = mpmath.mpf(json.loads((own if own.exists() else HERE / "hydrogen_1s.json").read_text())["values"]["lnk0_1s"])
    tri_h, p2_h, d_h, checks = hydrogen_reference()
    cuts = [mpmath.mpf(10) ** e for e in k_cuts]
    n_h = d_h * (l_h + mpmath.log(4) - mpmath.log(2))                 # sum w omega ln omega, Z = 2
    own_h = cut_integrals(tri_h, [(d_h, p2_h)], cuts)[0]
    ref = {K: split_sums((tri_h[0], tri_h[1], tri_h[2]), K, own_h[K]) for K in cuts}
    lines = ["Helium 2^3S: ln k0 with the pseudostates above K replaced by the scaled hydrogen-like tail",
             "(estimates; convergence data, NOT a result; see response.top_replaced). 'unaccounted D' is the part",
             "of the exact D = Z Q1 that is neither below K in the basis nor in the hydrogen-like tail.",
             f"hydrogen-like reference: 40 rungs, six powers; D_b/D - 1 = {mpmath.nstr(tri_h[2] * tri_h[0][0] / d_h - 1, 3)}, "
             f"P2_b - P2 = {mpmath.nstr(tri_h[2] - p2_h, 3)}",
             "run                    N_P    K       ln k0(K)          unaccounted D"]
    rows = []
    for name in names:
        run = json.loads((tri_dir / f"{name}.json").read_text())
        D = 2 * [mpmath.mpf(r["Q1"]) for r in first["runs"] if r["omega"] == run["omega_s"]][0]
        rho = D / d_h
        tri = load_tridiagonal(tri_dir / f"tri_{name}.json")
        own_b = cut_integrals(tri, [(tri[2] * tri[0][0], tri[2])], cuts)[0]
        for K in cuts:
            d_low, n_low = split_sums(tri, K, own_b[K])
            dh_low, nh_low = ref[K]
            d_acc = d_low + rho * (d_h - dh_low)
            value = (n_low + rho * (n_h - nh_low)) / d_acc + mpmath.log(2)
            rows.append({"name": name, "n_p": run["n_p"], "K": mpmath.nstr(K, 3), "lnk0_K": mpmath.nstr(value, 14),
                         "unaccounted_D": mpmath.nstr(D - d_acc, 6)})
            lines.append(f"{name:22s} {run['n_p']:5d}  {mpmath.nstr(K, 3):7s} {mpmath.nstr(value, 13):17s} {mpmath.nstr(D - d_acc, 5)}")
        log(name, "done")
    return rows, "\n".join(lines) + "\n"


def add_closure_runs(paths):
    """Store run files of run_bethe_log.py (with --extra-sets or --spectators) in closure_runs.json."""
    out = HERE / "closure_runs.json"
    data = json.loads(out.read_text()) if out.exists() else {
        "label": "helium 2^3S, run 3: product-rung bases with extra sectors or other spectator exponents "
                 "(estimates; convergence data, NOT a result); each row is reproduced by run_bethe_log.py "
                 "--case helium --solver lanczos with its parameters", "rows": []}
    keys = ("steps", "ratio", "omega_bulk", "omega_s", "prec", "product_from", "amax", "bmax", "cmax",
            "common_ladder", "extra_sets", "spectators", "cmax_low", "low_below")
    for path in paths:
        r = json.loads(pathlib.Path(path).read_text())
        if not any(all(x.get(k) == r.get(k) for k in keys) for x in data["rows"]):
            data["rows"].append(r)
    data["rows"].sort(key=lambda r: (r.get("spectators") or "", r["cmax"], r["bmax"], r["n_p"]))
    out.write_text(json.dumps(data, indent=1) + "\n")


def closure_table():
    """Sum-rule deficits of every stored product-rung run (bethe_helium_runs.json, closure_runs.json)
    against the exact P2 (p2_exact_23S.json) and D = Z Q1 (first_order_23S.json) of the same S state;
    the part of the D deficit that the hydrogen-like ladder (ladder_reference.json) does not explain;
    and the tail-corrected ln k0 of ladder_reference.corrected (run 2's formula)."""
    from ladder_reference import corrected

    mpmath.mp.dps = 40
    runs = list(json.loads((HERE / "bethe_helium_runs.json").read_text())["product_runs"])
    more = HERE / "closure_runs.json"                 # run 3's runs with extra sectors
    if more.exists():
        runs += json.loads(more.read_text())["rows"]
    q1 = {r["omega"]: mpmath.mpf(r["Q1"]) for r in json.loads((HERE / "first_order_23S.json").read_text())["runs"]}
    p2 = {r["omega_s"]: mpmath.mpf(r["P2"]) for r in json.loads((HERE / "p2_exact_23S.json").read_text())["rows"]}
    ref = {(r["steps"], r["powers"], r["alpha0"]): r
           for r in json.loads((HERE / "ladder_reference.json").read_text())["rows"]}
    own = HERE / "hydrogen_1s_long.json"
    l_inf = json.loads((own if own.exists() else HERE / "hydrogen_1s.json").read_text())["values"]["lnk0_1s"]
    lines = ["Helium 2^3S, product-rung bases: sum-rule deficits against the exact values of the same S state",
             "(estimates; convergence data, NOT a result). P2 = <(p1 + p2)^2>, D = Z Q1; 'not ladder' is",
             "D - D_b minus the deficit of the hydrogen-like Z = 2 state in the same ladder (eta D).",
             "ladder rungs b<= c<= O_bulk O_S  spectators  extra sets                    N_P   P2 - P2_b    D - D_b      "
             "not ladder   ln k0 (corrected)"]
    rows = []
    for r in runs:
        if r["omega_s"] not in p2 or r["omega_s"] not in q1:
            continue
        D = 2 * q1[r["omega_s"]]
        dp = p2[r["omega_s"]] - mpmath.mpf(r["P2"])
        dd = D - mpmath.mpf(r["D"])
        row = ref.get((r["steps"], r["amax"] + 1, r["common_ladder"]))
        rest = dd - mpmath.mpf(row["eta"]) * D if row is not None else None
        value = corrected(r["lnk0"], row, l_inf)[0] if row is not None else None
        rows.append((r, dp, dd, rest, value))
        extra = r.get("extra_sets") or "-"
        if r.get("cmax_low") is not None:                 # run 4: c <= cmax_low on the rungs below low_below
            extra += f"; c<={r['cmax_low']} below {r['low_below']}"
        lines.append(f"{str(r['common_ladder']):6s} {r['steps']:3d}   {r['bmax']}   {r['cmax']}    {r['omega_bulk']:2d}    {r['omega_s']:2d}   "
                     f"{r.get('spectators') or '4/5,2':10s}  {extra:28s} {r['n_p']:5d}   {mpmath.nstr(dp, 5):11s}  "
                     f"{mpmath.nstr(dd, 6):11s}  {mpmath.nstr(rest, 5) if rest is not None else '-':11s}  "
                     f"{mpmath.nstr(value, 13) if value is not None else '-'}")
    return rows, "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("p2", help="exact P2 of the S state at each Omega_S")
    a.add_argument("--omega-s", type=int, nargs="+", required=True)
    a.add_argument("--out", default=str(HERE / "p2_exact_23S.json"))
    a = sub.add_parser("closure", help="sum-rule deficits of the stored runs")
    a.add_argument("--add", nargs="*", default=[], help="run files to store in closure_runs.json first")
    a.add_argument("--out", default=str(HERE / "closure_output.txt"))
    a = sub.add_parser("compare", help="J_b(k) and cut integrals of nested bases")
    a.add_argument("--tri", required=True, help="directory with the run files NAME.json and tri_NAME.json")
    a.add_argument("--names", nargs="+", required=True, help="run names, smallest basis first (nested bases)")
    a.add_argument("--out", required=True, help="JSON file for the rows; the table goes to the same name with .txt")
    a = sub.add_parser("top", help="ln k0 with the top of the ladder replaced by the hydrogen-like tail")
    a.add_argument("--tri", required=True)
    a.add_argument("--names", nargs="+", required=True)
    a.add_argument("--cuts", type=int, nargs="+", default=[4, 5, 6], help="K = 10^cut")
    a.add_argument("--out", default=str(HERE / "top_replaced_23S.json"))
    args = ap.parse_args()
    if args.cmd == "top":
        rows, text = top_replaced(args.tri, args.names, k_cuts=tuple(args.cuts))
        print(text, end="")
        out = pathlib.Path(args.out)
        out.write_text(json.dumps({"label": "helium 2^3S: ln k0 with the pseudostates above K replaced by the scaled "
                                            "hydrogen-like tail (estimates; convergence data, NOT a result)",
                                   "rows": rows}, indent=1) + "\n")
        out.with_suffix(".txt").write_text(text)
    elif args.cmd == "p2":
        p2_table(args.omega_s, args.out)
    elif args.cmd == "closure":
        if args.add:
            add_closure_runs(args.add)
        _, text = closure_table()
        print(text, end="")
        pathlib.Path(args.out).write_text(text)
    else:
        p2 = {r["omega_s"]: r["P2"] for r in json.loads((HERE / "p2_exact_23S.json").read_text())["rows"]}
        omega_s = json.loads((pathlib.Path(args.tri) / f"{args.names[0]}.json").read_text())["omega_s"]
        rows, text, splits = analyse(args.tri, args.names, p2[omega_s])
        print(text, end="")
        out = pathlib.Path(args.out)
        out.write_text(json.dumps({
            "label": "helium 2^3S: J_b(k) of stored product-rung bases and the cut integrals I_b(K) "
                     "(estimates; convergence data, NOT a result)", "splits": splits, "rows": rows}, indent=1) + "\n")
        out.with_suffix(".txt").write_text(text)


if __name__ == "__main__":
    main()
