"""Finite-matrix check of the first-order formula for S(lambda) = <A phi|R|X phi>/<phi|phi>.

Formula used for task (4):
 dS/dl = <phi1|(A-<A>)|chiX> + <chiA|(X-<X>)|phi1> + <chiA|(V-E1)|chiX>
 with phi1 = R0 V phi0, chiA = R0 A phi0, chiX = R0 X phi0.
For separable H0 = ha x 1 + 1 x hb, A = a x 1, X = 1 x x, phi0 = u0 x v0 the first two
terms equal <V phi0| alpha x beta>, alpha = ra a u0, beta = rb x v0 (1D reduced resolvents).
"""
import numpy as np
rng = np.random.default_rng(1)

def reduced_resolvent(H, k):
    w, U = np.linalg.eigh(H)
    E = w[k]
    R = sum(np.outer(U[:, j], U[:, j]) / (E - w[j]) for j in range(len(w)) if j != k)
    return E, U[:, k], R

def S_of(H0, V, A, X, lam, k):
    E, phi, R = reduced_resolvent(H0 + lam * V, k)
    return (A @ phi) @ R @ (X @ phi) / (phi @ phi)

def sym(n):
    M = rng.normal(size=(n, n)); return (M + M.T) / 2

# general check
n = 9
H0, V, A, X = sym(n), sym(n), sym(n), sym(n)
k = 3
import sys; h = float(sys.argv[1])
fd = (S_of(H0, V, A, X, h, k) - S_of(H0, V, A, X, -h, k)) / (2 * h)
E0, p0, R0 = reduced_resolvent(H0, k)
E1 = p0 @ V @ p0
p1 = R0 @ V @ p0; cA = R0 @ A @ p0; cX = R0 @ X @ p0
an = p1 @ (A - (p0 @ A @ p0) * np.eye(n)) @ cX + cA @ (X - (p0 @ X @ p0) * np.eye(n)) @ p1 + cA @ (V - E1 * np.eye(n)) @ cX
print('general: finite diff', fd, ' formula', an, ' diff', fd - an)

# separable check
na, nb = 5, 6
ha, hb, a, x = sym(na), sym(nb), sym(na), sym(nb)
H0 = np.kron(ha, np.eye(nb)) + np.kron(np.eye(na), hb)
A = np.kron(a, np.eye(nb)); X = np.kron(np.eye(na), x)
V = sym(na * nb)
ka, kb = 1, 2
ea, U, ra = reduced_resolvent(ha, ka); eb, W, rb = reduced_resolvent(hb, kb)
p0 = np.kron(U, W)
# index of product state in the full spectrum
wfull, Uf = np.linalg.eigh(H0)
k = int(np.argmin(abs(wfull - (ea + eb))))
assert abs(abs(Uf[:, k] @ p0) - 1) < 1e-10
fd = (S_of(H0, V, A, X, h, k) - S_of(H0, V, A, X, -h, k)) / (2 * h)
alpha = ra @ a @ U; beta = rb @ x @ W
E1 = p0 @ V @ p0
chiA = np.kron(alpha, W); chiX = np.kron(U, beta)
an2 = (V @ p0) @ np.kron(alpha, beta) + chiA @ (V - E1 * np.eye(na * nb)) @ chiX
print('separable: finite diff', fd, ' interchange formula', an2, ' diff', fd - an2)
