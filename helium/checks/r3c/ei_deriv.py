"""R3c (blind checker), run 30: the derivative of E'_A's bordered second-order value under H -> H + lambda K (NOTES.md 8bp, 8bq;
step (2) of 8bo), for E_i of PYP16 (arXiv:1610.04060v1, eq. label `Ei`) with K = P^2/2.

E'_A on a response basis (run_ea_sep.second_order_sep, ea_cond.Bordered) is the stationary value g = b^T c of
    A c + mu u = b,  u^T c = 0,      A = E S - H,  u = S x (x: psi's coefficients, padded with zeros, x^T S x = 1),
that is, g = 2 b^T c - c^T A c - 2 mu u^T c at its stationary point. Under H -> H + lambda K, with E -> E + lambda k (k = x^T K x),
x -> x + lambda x1 (x1 = psi's first-order change, x^T S x1 = 0) and b -> b + lambda b1, the envelope theorem gives
    dg/dlambda = 2 b1^T c + c^T (K - k S) c - 2 mu u1^T c,      u1 = S x1,
three parts: the source's change ("src"), the resolvent's change ("res") and the projector's change ("proj"). In the continuum
mu -> <H_R> and u1^T c -> <phi1|G' H_R phi>, so "proj" is PYP16's -2<H_R G' <H_R> G' P^2/2>; it is new beside D_B and D_D, whose
intermediate states had another symmetry than psi.

`first_order(S, H, K, x, E)` gives x1 and k on psi's own basis (the leading block; (E S - H) x1 = (K - k S) x, x^T S x1 = 0), as
lkm.first_order does for p1.p2. All solves in arb (python-flint) at `prec` bits; inputs are float64 or decimal strings.
Tested against a central difference on made-up matrices (tests/test_r3c_ei_deriv.py). No helium number here.
"""
import flint
import numpy as np


def _arb(v):
    if isinstance(v, (flint.arb, str)):
        return flint.arb(v)
    return flint.arb(np.format_float_positional(float(v), precision=30, unique=False))


def _mat(M):
    M = np.asarray(M, dtype=object)
    if M.ndim == 1:
        return flint.arb_mat([[_arb(v)] for v in M])
    return flint.arb_mat([[_arb(v) for v in row] for row in M])


def _f(a):
    return float(a.mid())


def bordered(A, u, b):
    """c, mu and g = b^T c of A c + mu u = b, u^T c = 0 (arb matrices)."""
    N = A.nrows()
    M = flint.arb_mat(N + 1, N + 1)
    rhs = flint.arb_mat(N + 1, 1)
    for i in range(N):
        for j in range(N):
            M[i, j] = A[i, j]
        M[i, N] = u[i, 0]
        M[N, i] = u[i, 0]
        rhs[i, 0] = b[i, 0]
    sol = M.solve(rhs, nonstop=True)
    c = flint.arb_mat([[sol[i, 0]] for i in range(N)])
    return c, sol[N, 0], (b.transpose() * c)[0, 0]


def first_order(S, H, K, x, E, prec=320):
    """x1 and k = x^T K x for psi = x on its own basis (the matrices' leading block of size len(x)); x^T S x = 1 assumed."""
    flint.ctx.prec = prec
    m = len(x)
    Sa, Ha, Ka = (_mat(np.asarray(M, dtype=object)[:m, :m]) for M in (S, H, K))
    xa = _mat(x)
    k = (xa.transpose() * Ka * xa)[0, 0]
    A = Sa * _arb(E) - Ha
    rhs = (Ka - Sa * k) * xa
    x1, nu, _ = bordered(A, Sa * xa, rhs)
    return x1, k, nu


def derivative(S, H, K, x, E, b, b1, x1=None, k=None, prec=320):
    """dg/dlambda and its parts; x is psi's coefficient vector on the leading block (padded with zeros here)."""
    flint.ctx.prec = prec
    N = len(b)
    if x1 is None or k is None:
        x1, k, _ = first_order(S, H, K, x, E, prec)
    xp = _mat(list(x) + [0] * (N - len(x)))
    x1p = flint.arb_mat([[x1[i, 0]] for i in range(x1.nrows())] + [[flint.arb(0)]] * (N - x1.nrows()))
    Sa, Ha, Ka = _mat(S), _mat(H), _mat(K)
    A = Sa * _arb(E) - Ha
    u, u1 = Sa * xp, Sa * x1p
    ba, b1a = _mat(b), _mat(b1)
    c, mu, g = bordered(A, u, ba)
    src = 2 * (b1a.transpose() * c)[0, 0]
    res = (c.transpose() * (Ka - Sa * k) * c)[0, 0]
    proj = -2 * mu * (u1.transpose() * c)[0, 0]
    return {"g": _f(g), "mu": _f(mu), "k": _f(k), "src": _f(src), "res": _f(res), "proj": _f(proj),
            "d": _f(src + res + proj)}


def value(S, H, K, b, b1, m, lam, prec=320):
    """g(lambda) with psi_lambda the lowest state of H + lambda K on the leading block of size m (for the central difference)."""
    flint.ctx.prec = prec
    Hl = np.asarray(H, dtype=float) + lam * np.asarray(K, dtype=float)
    Sm, Hm = np.asarray(S, dtype=float)[:m, :m], Hl[:m, :m]
    L = np.linalg.cholesky(Sm)
    Li = np.linalg.inv(L)
    w, v = np.linalg.eigh(Li @ Hm @ Li.T)
    x = Li.T @ v[:, 0]
    x = x / np.sqrt(x @ Sm @ x)
    E = w[0]
    N = len(b)
    xp = _mat(list(x) + [0] * (N - m))
    Sa = _mat(S)
    A = Sa * _arb(E) - _mat(Hl)
    bl = np.asarray(b, dtype=float) + lam * np.asarray(b1, dtype=float)
    _, _, g = bordered(A, Sa * xp, _mat(bl))
    return _f(g), x, E
