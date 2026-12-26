"""W3c run 73: P_ver(k) of helium 2³P at k >= 0 in the three even channels with the 2³S double pole of the ³S channel
split off by its Laurent coefficients (helium/checks/w3c/he_2p_verk.py; helium/checks/w3c/NOTES.md section 87). Blind
checker code; the checks compare two routes to the same exact quantity."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)


@pytest.fixture(scope="module")
def K():
    import mpmath as mp
    import he_2p_verk as mod
    mp.mp.dps = mod.ea.DPS
    return mod


def _model(K, n=7, prec=400):
    """A synthetic ³S channel: S = 1, H = Q diag(lam) Q with Q an exact Householder reflection, so the lowest state s
    is Q's first column exactly; random symmetric HBE, QBE, Sm (near 1) and random b, q. E puts one level below it
    (k0 = 0.05) and the rest above."""
    import random
    import flint
    rng = random.Random(73)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Fq = flint.fmpq
        v = [Fq(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(n)]
        vv = sum(x * x for x in v)
        Qm = flint.fmpq_mat([[Fq(int(i == j)) - 2 * v[i] * v[j] / vv for j in range(n)] for i in range(n)])
        lam = [Fq(-21, 10)] + [Fq(-2, 1) + Fq(i, 3) for i in range(1, n)]
        D = flint.fmpq_mat([[lam[i] if i == j else Fq(0) for j in range(n)] for i in range(n)])
        H = Qm * D * Qm
        S = flint.fmpq_mat([[Fq(int(i == j)) for j in range(n)] for i in range(n)])

        def sym():
            A = [[Fq(rng.randint(-9, 9), rng.randint(1, 9)) for _ in range(n)] for _ in range(n)]
            return flint.arb_mat([[(A[i][j] + A[j][i]) / 2 for j in range(n)] for i in range(n)])
        Sm = flint.arb_mat(S) + flint.arb("1e-3") * sym()
        d = {"n": n, "H": flint.arb_mat(H), "S": flint.arb_mat(S), "Sm": Sm, "Qm": sym(), "HBE": sym(),
             "b": flint.arb_mat([[Fq(rng.randint(-9, 9), 7)] for _ in range(n)]),
             "q": flint.arb_mat([[Fq(rng.randint(-9, 9), 5)] for _ in range(n)])}
        Ea = flint.arb(lam[0] + Fq(1, 20))
        d["QBE"] = d["Qm"] - (Ea / 2) * Sm
        s = flint.arb_mat([[Qm[i, 0]] for i in range(n)])
        d["s"], d["Es"] = s, flint.arb(lam[0])
        d["c"] = (s.transpose() * d["b"])[0, 0]
        d["Ss"] = d["S"] * s
        d["bperp"] = d["b"] - d["Ss"] * d["c"]
        return d, Ea, Ea - d["Es"]
    finally:
        flint.ctx.prec = old


def test_laurent_split_on_a_model(K):
    """On the synthetic channel: (a) beta/(k - k0)^2 + alpha/(k - k0) + R(k) equals the plain ball solve away from k0;
    (b) beta and alpha off plain solves at k0 -+ 1e-30 equal the split's (error O(delta^2)); R at k0 (the difference
    quotient's limit h'(k0)) equals the mean of R at k0 -+ 1e-25 (continuity); the double pole's factor equals
    <s|H_B(E_s)|s> - <H_B> s^T S s by HB(E) - 2 k0 QB(E) - k0^2/2 = HB(E - k0)."""
    import flint
    import mpmath as mp
    d, Ea, k0 = _model(K)
    old = flint.ctx.prec
    flint.ctx.prec = 400
    try:
        hb = flint.arb("-1.75")
        sp = K.SPole(d, Ea, k0, hb)
        for kstr in ("0", "0.3", "7"):
            k = flint.arb(kstr)
            pl = K.plain_F(d, Ea, k, hb, ball=True)
            assert abs(K._m(sp.full(k) - pl)) < mp.mpf(10) ** -80 * abs(K._m(pl))
        dl = flint.arb("1e-30")
        Fp, Fm = K.plain_F(d, Ea, k0 + dl, hb), K.plain_F(d, Ea, k0 - dl, hb)
        assert abs(K._m(dl * dl * (Fp + Fm) / 2 - sp.beta)) < mp.mpf(10) ** -50 * abs(K._m(sp.beta))
        assert abs(K._m(dl * (Fp - Fm) / 2 - sp.alpha)) < mp.mpf(10) ** -50 * abs(K._m(sp.alpha))
        e = flint.arb("1e-25")
        mid = (sp.smooth(k0 + e) + sp.smooth(k0 - e)) / 2
        assert abs(K._m(sp.smooth(k0, at_pole=True) - mid)) < mp.mpf(10) ** -40
        assert abs(K._m(sp.g0 - (sp.hb_s() - hb * sp.sig))) < mp.mpf(10) ** -90
        assert abs(K._m(sp.beta)) > mp.mpf(10) ** -3 and abs(K._m(sp.alpha)) > mp.mpf(10) ** -3
    finally:
        flint.ctx.prec = old


@pytest.mark.slow
def test_rows_omega2(K):
    """On the shared state at omega 2 (channels 48, 17, 33): the checks (a) and (b) of `rows`, the k = 0 row against
    he_2p_verd.pver_n0's solve (-3.418 784 356 79), <s|H_B(E_s)|s> and the large-k form P_ver,N = c_N + a_N/k + ..."""
    import mpmath as mp
    out = K.rows(2, None, workers=2, hb_av=mp.mpf("-1.969856258337317"))
    assert max(mp.mpf(v) for v in out["(a) |deflated - plain| / |plain|, ³S"].values()) < mp.mpf(10) ** -80
    assert abs(mp.mpf(out["(b) beta: plain - deflated, over beta"])) < mp.mpf(10) ** -50
    assert abs(mp.mpf(out["(b) alpha: plain - deflated, over alpha"])) < mp.mpf(10) ** -50
    assert abs(mp.mpf(out["g0 - (<s|H_B(E_s)|s> - <H_B> s^T S s)"])) < mp.mpf(10) ** -90
    row = {r["k"]: r for r in out["rows"]}
    assert abs(mp.mpf(row["0"]["P_ver,N"]) - mp.mpf("-3.4187843567917")) < 1e-10
    aN = mp.mpf(out["(d) the basis's 1/k constant a_N = 2 sum W (q^T S^-1 b - b^T S^-1 QB S^-1 b)/N"])
    d4, d5 = (mp.mpf(row[k]["k (P_ver,N - c_N)"]) - aN for k in ("10000", "100000"))
    assert abs(d5) < 2e-3 * abs(aN) and 8 < d4 / d5 < 12        # the O(1/k^2) remainder of P_ver,N
