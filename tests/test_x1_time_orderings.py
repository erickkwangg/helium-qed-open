"""Task X1, step 3: check of the seagull diagram's time orderings and prefactor (toy model).

middle_e4.py starts from three time-ordered terms with the seagull factor (e^2/2m) * 2 and a free sum
over the two photons (NOTES.md section 5c). This test checks that counting against exact third-order
Rayleigh-Schrodinger perturbation theory, E3 = <V R V R V> - <V><V R^2 V>, in a toy model: two
"electrons" (random matrices on a 3 x 3 product space, with a random interaction), two photon modes
(frequencies w1, w2, up to 2 photons each), electron 1 coupled linearly, V1 = sum_j g_j (X_j a_j + h.c.),
electron 2 through a seagull, V2 = (c/2) (sum_j h_j (Y_j a_j + h.c.))^2 with commuting Y_j (functions
of position, like e^{ik.r2}). The part of E3 proportional to g1 g2 h1 h2 (one photon of each mode,
each exchanged between the electrons) must equal

  c * sum over (j, l) = (1, 2), (2, 1) of
      < X_j G(w_j) Y_j^+ Y_l G(w_l) X_l^+ >          (seagull in the middle)
    + < X_j G(w_j) X_l G(w_j + w_l) Y_j^+ Y_l^+ >     (seagull first)
    + < Y_j Y_l G(w_j + w_l) X_j^+ G(w_l) X_l^+ >     (seagull last)

with G(w) = 1/(E - H_el - w): the three orderings of middle_e4.py, the factor 2 of A^2 included in c,
no other symmetry factor.
"""

import itertools

import numpy as np


def test_three_time_orderings_with_seagull_factor():
    rng = np.random.default_rng(11)
    n = 3
    ident = np.eye(n)

    def herm(m):
        a = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
        return (a + a.conj().T) / 2

    h_el = np.kron(herm(n), ident) + np.kron(ident, herm(n)) + 0.3 * herm(n * n)
    evals, evecs = np.linalg.eigh(h_el)
    e0, phi = evals[0], evecs[:, 0]
    x = [np.kron(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)), ident) for _ in range(2)]
    y = [np.kron(ident, np.diag(np.exp(1j * rng.uniform(0, 2 * np.pi, n)))) for _ in range(2)]
    w = [1.7, 2.3]
    c = 0.8

    nmax = 3  # photon occupation 0, 1, 2 per mode
    a1 = np.diag(np.sqrt(np.arange(1, nmax)), 1)
    a_ops = [np.kron(a1, np.eye(nmax)), np.kron(np.eye(nmax), a1)]
    num = [a.conj().T @ a for a in a_ops]
    ph_dim = nmax * nmax
    el_dim = n * n
    h0 = np.kron(h_el, np.eye(ph_dim)) + sum(wj * np.kron(np.eye(el_dim), nj) for wj, nj in zip(w, num))
    psi0 = np.kron(phi, np.eye(ph_dim)[:, 0])
    proj = np.eye(len(psi0)) - np.outer(psi0, psi0.conj())
    resolvent = proj @ np.linalg.pinv(proj @ (e0 * np.eye(len(psi0)) - h0) @ proj) @ proj

    def e3(g, h):
        v1 = sum(g[j] * (np.kron(x[j], a_ops[j]) + np.kron(x[j].conj().T, a_ops[j].conj().T))
                 for j in range(2))
        amp = sum(h[j] * (np.kron(y[j], a_ops[j]) + np.kron(y[j].conj().T, a_ops[j].conj().T))
                  for j in range(2))
        v = v1 + (c / 2) * amp @ amp
        first = psi0.conj() @ v @ psi0
        return (psi0.conj() @ v @ resolvent @ v @ resolvent @ v @ psi0
                - first * (psi0.conj() @ v @ resolvent @ resolvent @ v @ psi0))

    # coefficient of g1 g2 h1 h2: average over sign flips weighted by the product of the signs
    coeff = 0
    for s in itertools.product((1, -1), repeat=4):
        coeff += np.prod(s) * e3(s[:2], s[2:])
    coeff /= 16

    def g_el(omega):
        return np.linalg.inv((e0 - omega) * np.eye(el_dim) - h_el)

    def ev(m):
        return phi.conj() @ m @ phi

    pred = 0
    for j, l in ((0, 1), (1, 0)):
        xd = [m.conj().T for m in x]
        yd = [m.conj().T for m in y]
        pred += c * (ev(x[j] @ g_el(w[j]) @ yd[j] @ y[l] @ g_el(w[l]) @ xd[l])
                     + ev(x[j] @ g_el(w[j]) @ x[l] @ g_el(w[j] + w[l]) @ yd[j] @ yd[l])
                     + ev(y[j] @ y[l] @ g_el(w[j] + w[l]) @ xd[j] @ g_el(w[l]) @ xd[l]))
    assert abs(coeff - pred) < 1e-10 * max(1.0, abs(pred)), (coeff, pred)
    # a wrong symmetry factor would be visible: the prediction is far from zero
    assert abs(pred) > 1e-3
