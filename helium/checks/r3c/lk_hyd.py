"""R3c (blind checker), run 15: the Bethe logarithm by an integral over the photon energy k, validated on a
hydrogen-like 1s state before any helium point (NOTES.md section 6, step 4). An estimate, not a proof.

Definition (PPY17 = arXiv:1704.06902v4, helsum.tex lines 293-297, eq. (19) by my count of the source):

    ln k0 = < p (H - E) ln[2 (H - E)] p > / D,     D = 2 pi Z < sum_a delta(r_a) > = < p (H - E) p >,

p the total momentum, atomic units (so 2 (H - E) is the excitation energy in Rydberg units).

Method. With e_n = E_n - E > 0 and |p_n|^2 = |<n|p|psi>|^2 (summed over the three components),
f(k) = sum_n |p_n|^2 e_n / (e_n + k) = <p^2> - k J(k),  J(k) = <psi| p (H - E + k)^-1 p |psi>, and

    sum_n |p_n|^2 e_n ln e_n = D ln K0 - int_0^K0 f(k) dk + int_K0^inf (D/k - f(k)) dk          (exact).

Below K0, f comes from a finite basis; above K0 from its large-k form
    D/k - f(k) = 2 sqrt(2) Z D k^(-3/2) + (c2 ln k + c2') k^-2 + ...                          (*)
whose first coefficient follows from g(k) = <grad V psi| (H - E + k)^-1 |grad V psi> = k (D/k - f(k)), with
grad V psi -> Z rhat/r^2 psi(0) at a nucleus and the free resolvent: g -> 4 sqrt(2) pi Z^2 <delta> k^-1/2.
This script checks (*) numerically and fits c2, c2' on hydrogen-like 1s states (they are needed for helium).

Basis: the l = 1 functions x r^m exp(-zeta_i r), m = 0 (radial R = r exp(-zeta r)), an even-tempered
ladder zeta_i = z0 g^i; exact matrix elements (radial; the common angular factor 4 pi/3 drops out):
    S_ij = 24/s^5,  T_ij = 12 zeta_i zeta_j/s^5,  V_ij = -6 Z/s^4  (s = zeta_i + zeta_j),
    J(k) = 4 Z^5 v^T (T + V - (E - k) S)^-1 v,   v_i = 6/(zeta_i + Z)^4,   E = -Z^2/2,
so that <p^2>_N = 4 Z^5 v^T S^-1 v -> Z^2 and D = 2 Z^4 for the 1s state.

Two code paths for the same basis: (a) the pseudostates (generalized eigenproblem), with the k integral
to K0 in closed form, sum_n |p_n|^2 e_n ln(1 + K0/e_n); (b) linear solves at the nodes of a Gauss-Legendre
rule in s = ln(1 + k), no eigenvalues. Run:  python helium/checks/r3c/lk_hyd.py
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))


def basis(n, z0, g):
    return [mp.mpf(z0) * mp.mpf(g) ** i for i in range(n)]


def matrices(zetas, Z):
    n = len(zetas)
    S = mp.matrix(n, n)
    H = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            s = zetas[i] + zetas[j]
            S[i, j] = 24 / s ** 5
            H[i, j] = 12 * zetas[i] * zetas[j] / s ** 5 - 6 * Z / s ** 4
    v = mp.matrix([6 / (z + Z) ** 4 for z in zetas])
    return H, S, v


def pseudostates(H, S, v, E, Z):
    """e_n and |p_n|^2 from S = L L^T and the symmetric problem L^-1 H L^-T."""
    L = mp.cholesky(S)
    Li = mp.inverse(L)
    A = Li * H * Li.T
    A = (A + A.T) / 2
    ev, U = mp.eigsy(A)
    w = U.T * (Li * v)
    e = [ev[k] - E for k in range(len(ev))]
    p2 = [4 * Z ** 5 * w[k] ** 2 for k in range(len(ev))]
    return e, p2


def f_solve(H, S, v, E, Z, k, p2N):
    M = H - (E - k) * S
    x = mp.lu_solve(M, v)
    J = 4 * Z ** 5 * (v.T * x)[0]
    return p2N - k * J


def run(Z=1, n=44, z0="0.02", g="1.5", K0=10000, nodes=160, dps=70):
    mp.mp.dps = dps
    Z = mp.mpf(Z)
    E = -Z ** 2 / 2
    zetas = basis(n, z0, g)
    H, S, v = matrices(zetas, Z)
    e, p2 = pseudostates(H, S, v, E, Z)
    p2N = 4 * Z ** 5 * (v.T * mp.lu_solve(S, v))[0]
    D = 2 * Z ** 4
    DN = mp.fsum(a * b for a, b in zip(p2, e))
    full = mp.fsum(a * b * mp.log(b) for a, b in zip(p2, e))          # the usual pseudostate sum
    K0 = mp.mpf(K0)
    low_a = mp.fsum(a * b * mp.log(1 + K0 / b) for a, b in zip(p2, e))  # int_0^K0 f dk, path (a)
    # path (b): Gauss-Legendre in s = ln(1 + k) on [0, ln(1 + K0)], f by linear solves
    smax = mp.log(1 + K0)
    xs, ws = _gl(nodes)
    low_b = mp.mpf(0)
    for x, w in zip(xs, ws):
        s = smax * (x + 1) / 2
        k = mp.expm1(s)
        low_b += w * smax / 2 * (1 + k) * f_solve(H, S, v, E, Z, k, p2N)
    tail1 = 4 * mp.sqrt(2) * Z * D / mp.sqrt(K0)          # int_K0^inf 2 sqrt(2) Z D k^-3/2 dk
    return {"Z": float(Z), "n": n, "z0": z0, "g": g, "K0": float(K0), "nodes": nodes,
            "p2N": p2N, "D": D, "DN": DN, "full": full, "low_a": low_a, "low_b": low_b, "tail1": tail1,
            "e": e, "p2": p2, "H": H, "S": S, "v": v, "E": E}


def _gl(n):
    """Gauss-Legendre nodes and weights on [-1, 1] by Newton on P_n (mpmath precision)."""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def f_of_k(r, k):
    return f_solve(r["H"], r["S"], r["v"], r["E"], mp.mpf(r["Z"]), mp.mpf(k), r["p2N"])


def f_closed(r, k):
    """f(k) from the pseudostates (path a): sum_n |p_n|^2 e_n / (e_n + k)."""
    k = mp.mpf(k)
    return mp.fsum(a * b / (b + k) for a, b in zip(r["p2"], r["e"]))


def low_closed(r, K0):
    """int_0^K0 f dk from the pseudostates: sum_n |p_n|^2 e_n ln(1 + K0/e_n)."""
    K0 = mp.mpf(K0)
    return mp.fsum(a * b * mp.log(1 + K0 / b) for a, b in zip(r["p2"], r["e"]))


# Tail models for h(k) = k^2 (D/k - f(k)) - 2 sqrt(2) Z D sqrt(k) above K0; each a list of basis functions
# of k with the integral of (basis function)/k^2 from K0 to infinity. c2 = -2 Z^2 D is fixed in M2, M3
# (found numerically in run 15 for Z = 1 and 2; model M1 leaves it free as a check).
def _models(Z, D):
    L = mp.log
    fixed = lambda k: -2 * Z ** 2 * D * L(k)                                    # noqa: E731
    fixed_int = lambda K: -2 * Z ** 2 * D * (L(K) + 1) / K                     # noqa: E731
    one = (lambda k: mp.mpf(1), lambda K: 1 / K)
    lnk = (lambda k: L(k), lambda K: (L(K) + 1) / K)
    km12 = (lambda k: k ** mp.mpf(-0.5), lambda K: mp.mpf(2) / 3 * K ** mp.mpf(-1.5))
    lnkm12 = (lambda k: L(k) * k ** mp.mpf(-0.5), lambda K: mp.mpf(2) / 3 * K ** mp.mpf(-1.5) * (L(K) + mp.mpf(2) / 3))
    km1 = (lambda k: 1 / k, lambda K: 1 / (2 * K ** 2))
    zero = (lambda k: 0, lambda K: 0)
    return {
        "M1": ((zero[0], zero[1]), [lnk, one]),
        "M2": ((fixed, fixed_int), [one, km12]),
        "M3": ((fixed, fixed_int), [one, km12, lnkm12]),
        "M4": ((fixed, fixed_int), [one, km12, lnkm12, km1]),
    }


def tail(r, K0, model, window=100, npts=13, fval=None):
    """int_K0^inf (D/k - f) dk with the leading term exact and the model fitted to h on [K0/window, K0]."""
    Z, D = mp.mpf(r["Z"]), r["D"]
    fval = fval or f_closed
    (fx, fx_int), funcs = _models(Z, D)[model]
    ks = [mp.mpf(K0) / window * mp.mpf(window) ** (mp.mpf(i) / (npts - 1)) for i in range(npts)]
    rows, rhs = [], []
    for k in ks:
        h = k ** 2 * (D / k - fval(r, k)) - 2 * mp.sqrt(2) * Z * D * mp.sqrt(k) - fx(k)
        rows.append([g(k) for g, _ in funcs])
        rhs.append(h)
    A = mp.matrix(rows)
    y = mp.matrix(rhs)
    c = mp.lu_solve(A.T * A, A.T * y)
    K0 = mp.mpf(K0)
    t = 4 * mp.sqrt(2) * Z * D / mp.sqrt(K0) + fx_int(K0) + mp.fsum(c[i] * funcs[i][1](K0) for i in range(len(funcs)))
    return t, [c[i] for i in range(len(funcs))]


def lnk0(r, K0, model, **kw):
    D = r["D"]
    t, c = tail(r, K0, model, **kw)
    return mp.log(2) + (D * mp.log(mp.mpf(K0)) - low_closed(r, K0) + t) / D, c


def main():
    ref = mp.mpf("2.98412856")   # JM05 = arXiv:quant-ph/0504002v1, table (tex.full.num), n = 1, l = 0
    out = {"reference_1S": {"value": "2.98412856", "source": "arXiv:quant-ph/0504002v1, table, n = 1, l = 0"}}
    for (Z, n) in ((1, 44), (1, 52), (2, 44)):
        r = run(Z=Z, n=n)
        rec = {"Z": Z, "n": n, "p2N": mp.nstr(r["p2N"], 20), "DN": mp.nstr(r["DN"], 20),
               "lnk0_pseudostate_sum": mp.nstr(mp.log(2) + r["full"] / r["DN"], 20),
               "low_a": mp.nstr(r["low_a"], 25), "low_b": mp.nstr(r["low_b"], 25),
               "f_paths": [], "lnk0": {}}
        for k in (1, 100, 10000):
            rec["f_paths"].append([k, mp.nstr(f_of_k(r, k), 25), mp.nstr(f_closed(r, k), 25)])
        for K0 in (1000, 10000, 100000):
            for model in ("M1", "M2", "M3", "M4"):
                v, c = lnk0(r, K0, model)
                rec["lnk0"][f"{model}_K{K0}"] = {"value": mp.nstr(v, 15), "minus_ref": mp.nstr(v - ref, 6)
                                                 if Z == 1 else None, "coef": [mp.nstr(x, 10) for x in c]}
        out[f"Z{Z}_n{n}"] = rec
        print(json.dumps(rec, indent=0)[:6000])
    with open(os.path.join(HERE, "out", "lk_hyd_run15.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    sys.exit(main())
