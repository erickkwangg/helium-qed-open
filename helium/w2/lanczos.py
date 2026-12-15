"""Task R3 (W2): the Bethe-logarithm sums without an eigen-decomposition (estimates).

For K c = omega S c (S positive definite) and a vector b, the sums of bethe_log.py,

    P2 = sum_n w_n,   D = sum_n w_n omega_n,   N = sum_n w_n omega_n ln(2 omega_n),
    w_n = (c_n^T b)^2 / (c_n^T S c_n),

are moments of the spectral measure of A = S^-1 K (self-adjoint in the S inner product) at the
vector v = S^-1 b. The Lanczos recurrence in the S inner product, started at v, gives a symmetric
tridiagonal matrix T (diagonal alphas, off-diagonal betas) with

    sum_n w_n f(omega_n) = |v|_S^2 [f(T)]_11 .

If every omega_n is positive (true for the lowest state of its symmetry),

    ln omega = int_0^inf [1/(1 + k) - 1/(omega + k)] dk ,   so
    sum_n w_n omega_n ln omega_n = int_0^inf [D/(1 + k) - P2 + k J(k)] dk ,
    J(k) = sum_n w_n/(omega_n + k) = |v|_S^2 [(T + k)^-1]_11 ,

and J(k) is a continued fraction in the alphas and betas (cost N per k; every denominator is
positive, so it is stable). With k = e^t the integrand is analytic in the strip |Im t| < pi, so the
trapezoid rule in t converges geometrically (error about exp(-2 pi^2/h)); it is run at step h and
h/2 and the difference is reported.

Cost: N matrix-vector products for the recurrence (with full re-orthogonalization), in place of
the general QR of bethe_log.spectral_weights, which grows as N^3 with a large constant.

Arithmetic: arb at `prec` bits, midpoints only (not certified), as in bethe_log.py. Checks returned:
the traces of A and A^2 against the tridiagonal matrix (they test that the recurrence stayed
orthogonal), the size of the last residual, and the two trapezoid steps.

Limits: the recurrence always runs N steps; there is no guard for an early breakdown (a beta of
zero, when b has no weight on some eigenvectors), which would show up as failed trace checks.
"""
import flint


def lanczos_tridiagonal(K, S, b, prec=512, passes=2):
    """(alphas, betas, norm2, checks) of the S-inner-product Lanczos recurrence for S^-1 K at S^-1 b."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ka, Sa = flint.arb_mat(K), flint.arb_mat(S)
        n = Sa.nrows()
        M = Sa.solve(Ka, algorithm="approx")                    # S^-1 K
        v = Sa.solve(b, algorithm="approx")                     # S^-1 b
        norm2 = (b.transpose() * v)[0, 0].mid()                 # |v|_S^2 = b^T S^-1 b
        q = (v * (1 / norm2.sqrt())).mid()
        sq = (Sa * q).mid()
        Q = flint.arb_mat(n, n)                                 # columns q_j (zero until filled)
        SQt = flint.arb_mat(n, n)                               # rows (S q_j)^T
        alphas, betas = [], []
        q_prev = None
        last = None
        for j in range(n):
            for i in range(n):
                Q[i, j] = q[i, 0]
                SQt[j, i] = sq[i, 0]
            w = M * q
            alpha = (sq.transpose() * w)[0, 0].mid()
            w = w - q * alpha
            if j:
                w = w - q_prev * betas[-1]
            for _ in range(passes):                             # full re-orthogonalization
                w = (w - Q * (SQt * w)).mid()
            sw = (Sa * w).mid()
            beta2 = (w.transpose() * sw)[0, 0].mid()
            alphas.append(alpha)
            if j == n - 1:
                last = beta2
                break
            beta = beta2.sqrt().mid()
            betas.append(beta)
            inv = (1 / beta).mid()
            q_prev = q
            q = (w * inv).mid()
            sq = (sw * inv).mid()
        trace1 = sum((M[i, i] for i in range(n)), flint.arb(0))
        MM = M * M
        trace2 = sum((MM[i, i] for i in range(n)), flint.arb(0))
        t1 = sum(alphas, flint.arb(0))
        t2 = sum((a * a for a in alphas), flint.arb(0)) + 2 * sum((x * x for x in betas), flint.arb(0))
        checks = {"trace_rel": float(((t1 - trace1) / trace1).mid()),
                  "trace2_rel": float(((t2 - trace2) / trace2).mid()),
                  "last_residual_rel": float((last / (norm2 * alphas[0] * alphas[0])).mid()) if last is not None else None}
        return alphas, betas, norm2, checks
    finally:
        flint.ctx.prec = old


def resolvent(alphas, betas, norm2, k):
    """J(k) = |v|^2 [(T + k)^-1]_11 by the continued fraction, evaluated from the bottom."""
    d = alphas[-1] + k
    for a, x in zip(reversed(alphas[:-1]), reversed(betas)):
        d = a + k - x * x / d
    return norm2 / d


def _trapezoid(alphas, betas, norm2, D, P2, h, cut):
    """h sum_j f(j h), f(t) = [D/(1 + k) - P2 + k J(k)] k at k = e^t; each side stops after eight
    terms in a row below `cut` times the running sum."""
    def f(j):
        k = (h * j).exp()
        return ((D / (1 + k) - P2 + k * resolvent(alphas, betas, norm2, k)) * k).mid()

    total = f(0)
    nodes = 1
    for sign in (1, -1):
        j, small = sign, 0
        while small < 8:
            term = f(j)
            total += term
            nodes += 1
            small = small + 1 if abs(term) < cut * abs(total) else 0
            j += sign
            if abs(j) > 10**6:
                raise RuntimeError("the trapezoid sum does not terminate")
    return (total * h).mid(), nodes


def bethe_sums_tridiagonal(alphas, betas, norm2, prec=512, h=flint.fmpq(1, 4)):
    """(N, D, P2, checks) with N = sum w omega ln(2 omega), from the tridiagonal matrix.

    Needs every omega_n > 0. The integrand loses about log2(k/omega) bits to cancellation at large
    k, so the terms are cut at 2^-(prec/3) of the sum and prec should be generous."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        P2 = norm2
        D = (norm2 * alphas[0]).mid()
        cut = flint.arb(2) ** (-(prec // 3))
        h = flint.arb(h)
        coarse, n1 = _trapezoid(alphas, betas, norm2, D, P2, h, cut)
        fine, n2 = _trapezoid(alphas, betas, norm2, D, P2, h / 2, cut)
        N = (D * flint.arb(2).log() + fine).mid()
        checks = {"trapezoid_rel": float(((coarse - fine) / fine).mid()), "nodes": [n1, n2]}
        return N, D, P2, checks
    finally:
        flint.ctx.prec = old
