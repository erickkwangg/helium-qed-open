"""W3c (blind checker), run 39: the large-k constants B_2 and C_2 of P_L2(k) for 2³P, and the electron-nucleus cusp of the
shared 2³P states, which decides how far the rows' own B and C differ from YPP18's (NOTES.md section 52). No integral over k,
no QED number, no rule.

YPP18 v3, appendix B (`sec:app2`, source lines 815 to 829, read again in run 39 from a fresh download):

    B_2 = -sqrt(2) Z^2 <4 pi [delta^3(r1) + delta^3(r2)]>,    C_2 = (Z^3 / 2) <4 pi [delta^3(r1) + delta^3(r2)]>.

They come from the forward two- and three-photon exchange with phi^2(0), the state at the nucleus, so they are the same
expectation values for a P state, averaged over its components (delta^3 is a scalar). Only the s wave of an electron at the
nucleus enters them; a p wave at the nucleus is smooth there and enters the large-k expansion of k P_L2 first at k^(-3/2).

For Phi^j = r1^j phi(r1, r2, r) - r2^j phi~(r1, r2, r) (he_2p_dj.state_functions; phi~(r1, r2, r) = phi(r2, r1, r)) and
r1 -> 0 at fixed r2 (r = r2 - r2^.r1 + O(r1^2)):

    Phi^j = -r2^j [g(r2) + r1 h(r2)] + (p waves in r1^: r1^j phi(0, r2, r2) and r2^j (r2^.r1) d_r phi~) + O(r1^2),
    g(r2) = phi~(0, r2, r2),   h(r2) = (d phi~ / d r1)(0, r2, r2)   (partial derivative at fixed r2 and r).

So sum_j |Phi^j(0, r2)|^2 = r2^2 g^2 and, with N = sum_j <Phi^j|Phi^j> / pi^2 (he_2p_pk.Channels: 6 x^T S_pstate x),

    4 pi <delta^3(r1) + delta^3(r2)> = 2 * 4 pi * 4 pi m(g, g) / (pi^2 N) = 32 m(g, g) / N,   m(a, b) = Int_0^oo r2^4 a b dr2,

an exact rational for the rational coefficients used (60-digit decimals of the shared solver's vector, as he_2p_dj.rows).
The s-wave cusp of the state at r1 = 0 (Kato: c = Z for the exact state) and the ratio that rule HE-E2 used for 2³S
(he_d2.own_b_ratio; NOTES.md sections 14, 15 and 23: B(psi) = B_2 (1 + rho), C(psi) = C_2 (1 + rho), a conjecture carried
from one electron and followed by the 2³S rows to about 1e-4), here with the P state's weight r2^4:

    c = -m(g, h) / m(g, g),      rho = m(h, h) / (Z^2 m(g, g)) - 1.

Independent check of the delta value (an estimate, double precision): the identity 4 pi |f(0)|^2 = -Int (r1^ / r1^2) . grad1
|f|^2 d^3r1 (div(r^/r^2) = 4 pi delta^3), so 4 pi <delta^3(r1)> = -2 <sum_j Phi^j (r1^ . grad1 Phi^j) / r1^2> / <|Phi|^2>,
on task H3's quadrature (helium/wavefunctions/quadrature.py: its rule, its evaluator, its frame and its P-state gradients,
reassembled here because its local_quantities does not return grad1 itself). It shares no formula with the exact route: the
exact route evaluates the state at r1 = 0; this one integrates its gradient over all space.

Run:  python helium/checks/w3c/he_2p_b2.py [OMEGA ...]    (default 2 to 8; output he_2p_b2_output.txt)
      python helium/checks/w3c/he_2p_b2.py reading         (the stored rows of he_2p_dj_steep_output.txt against A_2, B, C;
                                                             output he_2p_b2_reading_output.txt)
      python helium/checks/w3c/he_2p_b2.py diff I J        (k P_L2 of trial J minus trial I of he_2p_dj_steep_output.txt;
                                                             appended to he_2p_b2_reading_output.txt)
      python helium/checks/w3c/he_2p_b2.py impact          (B_2 rho and C_2 rho carried into I_2 up to K = 1e4; appended to
                                                             he_2p_b2_output.txt)
"""
import os
import re
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import he_2p_channels as hc  # noqa: E402,F401  (sets the paths to helium/wavefunctions and R3c's code)
import he_pl2 as hp  # noqa: E402

Q = flint.fmpq
Z = 2


def at_nucleus(p_basis, x):
    """g = phi~(0, r2, r2) and h = d1 phi~(0, r2, r2) as {(n, B): fmpq} for r2^n e^(-B r2), from Phi's primitives p_basis
    and coefficients x (fmpq). phi~ = sum_f x_f (primitive f swapped); terms with r1^p, p > 0, vanish at r1 = 0."""
    phit = {}
    for f, xv in zip(p_basis, x):
        phit = hp.fadd(phit, hp.fscale(hp.prim_fn(f.swapped()), xv))

    def at0(f):
        out = {}
        for (fa, fb), m in f.items():
            for (p, q, s), v in m.items():
                if v == 0:
                    continue
                if p < 0:
                    raise ValueError("singular at r1 = 0")
                if p == 0:
                    key = (q + s, fb)
                    out[key] = out.get(key, Q(0)) + v
        return out
    return at0(phit), at0(hp.fd1(phit))


def m4(a, b):
    """Int_0^oo r2^4 a(r2) b(r2) dr2, exactly (fmpq)."""
    tot = Q(0)
    for (n1, b1), c1 in a.items():
        for (n2, b2), c2 in b.items():
            n = n1 + n2 + 4
            tot += c1 * c2 * Q(_fac(n)) / (b1 + b2) ** (n + 1)
    return tot


def _fac(n):
    out = 1
    for i in range(2, n + 1):
        out *= i
    return out


def norm_n(p_basis, x):
    """N = sum_j <Phi^j|Phi^j> / pi^2 = x^T (6 S_pstate) x, exactly."""
    S = flint.fmpq_mat(hc.p_norm_matrix(p_basis))
    xv = flint.fmpq_mat([[v] for v in x])
    return (xv.transpose() * S * xv)[0, 0]


def constants(p_basis, x):
    """Exact rationals: d = 4 pi <delta^3(r1) + delta^3(r2)>, the cusp c (as -m(g,h)/m(g,g)) and rho; B_2, C_2 as mpf."""
    g, h = at_nucleus(p_basis, x)
    N = norm_n(p_basis, x)
    mgg, mgh, mhh = m4(g, g), m4(g, h), m4(h, h)
    d = 32 * mgg / N
    c = -mgh / mgg
    rho = mhh / (Z ** 2 * mgg) - 1
    dm = hp._mpf(d)
    return dict(d=d, c=c, rho=rho, N=N, B2=-mp.sqrt(2) * Z ** 2 * dm, C2=mp.mpf(Z) ** 3 / 2 * dm,
                rho_m=hp._mpf(rho), c_m=hp._mpf(c), d_m=dm)


def delta_quadrature(st, n=16, rmax=90.0, chunk=20000):
    """4 pi <delta^3(r1) + delta^3(r2)> = 2 * (-2) <sum_j Phi^j (r1^ . grad1 Phi^j) / r1^2> / <|Phi|^2> on H3's quadrature
    (double precision; an estimate). Also returns the quadrature norm over H3's exact one, as its own check."""
    import quadrature as qd
    ev = qd.Evaluator(st.float_coefficients())
    r1, r2, r, w, _, _, _ = qd.triangle_rule(n, rmax)
    num = 0.0
    den = 0.0
    for start in range(0, r1.size, chunk):
        sl = slice(start, start + chunk)
        a1, a2, a12, ww = r1[sl], r2[sl], r[sl], w[sl]
        Fd = ev(a1, a2, a12)
        Fs = ev(a2, a1, a12)
        F, F1, F12 = Fd[:, 0], Fd[:, 1], Fd[:, 3]
        G, G1, G12 = Fs[:, 0], Fs[:, 2], Fs[:, 3]         # G(r1, r2, r) = F(r2, r1, r): dG/dr1 = F_2 at the swapped point
        v1, v2, vr = qd.frame(a1, a2, a12)
        u1 = v1 / a1[:, None]
        ur = vr / a12[:, None]
        eye = np.eye(3)[None, :, :]
        gradF1 = F1[:, None] * u1 + F12[:, None] * ur
        gradG1 = G1[:, None] * u1 + G12[:, None] * ur
        psi = v1 * F[:, None] - v2 * G[:, None]                                    # (n, 3 j)
        g1 = eye * F[:, None, None] + v1[:, :, None] * gradF1[:, None, :] - v2[:, :, None] * gradG1[:, None, :]
        radial = np.einsum("nji,ni->nj", g1, u1)                                  # r1^ . grad1 Phi^j
        num += float(np.sum(ww * (psi * radial).sum(axis=1) / a1 ** 2))
        den += float(np.sum(ww * (psi ** 2).sum(axis=1)))
    import math
    return 2 * (-2 * num / den), den / (3 * 2 * math.pi ** 2 * float(st.s.mid()))


def state(omega, prec=384):
    from states import solve_state
    st = solve_state("2^3P", omega, prec=prec)
    x = []
    for v in st.x:
        fr = Fraction(v.str(60, radius=False))
        x.append(Q(fr.numerator, fr.denominator))
    return st, x


def main(omegas=(2, 3, 4, 5, 6, 7, 8)):
    mp.mp.dps = 40
    print("# python helium/checks/w3c/he_2p_b2.py " + " ".join(str(o) for o in omegas) + "   (W3c run 39)")
    print("# d = 4 pi <delta^3(r1) + delta^3(r2)> (exact for the 60-digit rational vector); B2 = -sqrt(2) Z^2 d, C2 = Z^3 d / 2;")
    print("# c = s-wave cusp at r1 = 0 (Kato: 2), rho = m(h,h)/(Z^2 m(g,g)) - 1; d_quad on H3's quadrature (n = 16, an estimate)")
    prev = None
    for om in omegas:
        t0 = time.time()
        st, x = state(om)
        o = constants(st.basis, x)
        t1 = time.time()
        dq, nq = delta_quadrature(st)
        t2 = time.time()
        print(f"omega {om}: N_P {len(st.basis)}, E {mp.nstr(mp.mpf(st.energy.mid().str(30, radius=False)), 15)}; "
              f"d = {mp.nstr(o['d_m'], 15)}; B2 = {mp.nstr(o['B2'], 13)}; C2 = {mp.nstr(o['C2'], 13)}")
        print(f"    cusp c = {mp.nstr(o['c_m'], 12)} (c/Z - 1 = {mp.nstr(o['c_m'] / Z - 1, 4)}); rho = {mp.nstr(o['rho_m'], 6)};"
              f" B2 rho = {mp.nstr(o['B2'] * o['rho_m'], 4)}, C2 rho = {mp.nstr(o['C2'] * o['rho_m'], 4)}")
        print(f"    d_quad = {dq:.13f} (d_quad - d = {dq - float(o['d_m']):.2e}); quadrature norm / exact - 1 = {nq - 1:.2e}"
              f"   ({t1 - t0:.1f} s exact, {t2 - t1:.1f} s quadrature)")
        if prev is not None:
            print(f"    step in d from omega {om - 1}: {mp.nstr(o['d_m'] - prev, 4)}")
        prev = o["d_m"]
        sys.stdout.flush()


# ------------------------------------------------------------------------------------------------------------------
# The reading of the stored steep-ladder rows (run 38's trials and later ones in he_2p_dj_steep_output.txt)

def _arb_mid(s):
    return mp.mpf(s.strip("[]").split("+/-")[0])


def parse_trials(path=os.path.join(HERE, "he_2p_dj_steep_output.txt")):
    """[(header, omega, {k: k P_L2})] from the trial outputs."""
    out = []
    head, om, rows = None, None, None
    for line in open(path, encoding="utf-8"):
        if line.startswith("# python"):
            if head is not None:
                out.append((head, om, rows))
            head, rows = line.strip(), {}
            om = int(line.split(" rows ")[1].split()[0])
            continue
        m = re.match(r"\s*k =\s*(\S+): P_L2 = .*k P_L2 = (\[[^\]]+\])", line)
        if m and rows is not None:
            rows[Fraction(m.group(1))] = _arb_mid(m.group(2))
    if head is not None:
        out.append((head, om, rows))
    return out


def a2_of(omega, path=os.path.join(HERE, "he_2p_dj_a2_output.txt")):
    """A_2 of the shared state at omega, as he_2p_dj.py a2 printed it (run 37)."""
    for line in open(path, encoding="utf-8"):
        m = re.match(r"omega (\d+): A_2 = -<delta_j \. P>/N = ([-\d.]+);", line)
        if m and int(m.group(1)) == omega:
            return mp.mpf(m.group(2))
    raise KeyError(omega)


def reading():
    """For each trial: y(k) = sqrt(k) (k P - A_2) (tends to B as k grows, if the basis follows P_L2) and
    D_eff(k) = k (k P - A_2 - B/sqrt(k)) - C ln k (tends to the state's D), with B, C = B_2 (1 + rho), C_2 (1 + rho)."""
    mp.mp.dps = 30
    cache = {}
    for head, om, rows in parse_trials():
        if om not in cache:
            st, x = state(om)
            cache[om] = (constants(st.basis, x), a2_of(om))
        o, A2 = cache[om]
        B = o["B2"] * (1 + o["rho_m"])
        C = o["C2"] * (1 + o["rho_m"])
        print(head)
        print(f"  omega {om}: A2 = {mp.nstr(A2, 10)}, B = B2 (1 + rho) = {mp.nstr(B, 10)}, C = {mp.nstr(C, 10)}")
        des = []
        for k in sorted(rows):
            if k < 100:
                continue
            kk = mp.mpf(k.numerator) / k.denominator
            kp = rows[k]
            y = mp.sqrt(kk) * (kp - A2)
            deff = kk * (kp - A2 - B / mp.sqrt(kk)) - C * mp.log(kk)
            des.append(deff)
            print(f"    k = {mp.nstr(kk, 7):>9}: k P_L2 = {mp.nstr(kp, 12)}; sqrt(k)(kP - A2) = {mp.nstr(y, 8)} "
                  f"(B: {mp.nstr(B, 8)}); D_eff = {mp.nstr(deff, 8)}")
        steps = [b - a for a, b in zip(des, des[1:])]
        print("    steps of D_eff per decade of k: " + ", ".join(mp.nstr(t, 5) for t in steps)
              + (f"; a k^(-1/2) fall from the first step would make the second {mp.nstr(steps[0] / mp.sqrt(10), 4)}"
                 if len(steps) > 1 else ""))


def impact(omegas=(3, 4, 5, 6, 7, 8), K=10 ** 4):
    """What subtracting B_2, C_2 instead of the state's own B = B_2 (1 + rho), C = C_2 (1 + rho) would leave in
    I_2 = Int dk R(k) from 1 to K: 2 dB (sqrt(K) - 1) and dC (ln K)^2 / 2, with dB = B_2 rho and dC = C_2 rho."""
    mp.mp.dps = 30
    print(f"# python helium/checks/w3c/he_2p_b2.py impact   (W3c run 39; K = {K})")
    for om in omegas:
        st, x = state(om)
        o = constants(st.basis, x)
        dB, dC = o["B2"] * o["rho_m"], o["C2"] * o["rho_m"]
        tB, tC = 2 * dB * (mp.sqrt(K) - 1), dC * mp.log(K) ** 2 / 2
        print(f"omega {om}: dB = {mp.nstr(dB, 4)}, dC = {mp.nstr(dC, 4)}; in I_2 up to K: 2 dB (sqrt K - 1) = {mp.nstr(tB, 4)},"
              f" dC (ln K)^2/2 = {mp.nstr(tC, 4)}, sum {mp.nstr(tB + tC, 4)}")


def diff(i, j):
    """k P_L2 of trial j minus trial i (their order in he_2p_dj_steep_output.txt, from 0) at every k both have, from 10^2."""
    mp.mp.dps = 30
    tr = parse_trials()
    (hi, oi, ri), (hj, oj, rj) = tr[i], tr[j]
    print(f"# python helium/checks/w3c/he_2p_b2.py diff {i} {j}   (W3c run 39)")
    print(f"  from: {hi}\n  to:   {hj}")
    print("  k P_L2 (to) - k P_L2 (from): " + ", ".join(f"k = {mp.nstr(mp.mpf(k.numerator) / k.denominator, 7)}: "
                                                        f"{mp.nstr(rj[k] - ri[k], 5)}"
                                                        for k in sorted(set(ri) & set(rj)) if k >= 100))


if __name__ == "__main__":
    if sys.argv[1:2] == ["diff"]:
        diff(int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1:2] == ["reading"]:
        reading()
    elif sys.argv[1:2] == ["impact"]:
        impact()
    else:
        main(tuple(int(a) for a in sys.argv[1:]) or (2, 3, 4, 5, 6, 7, 8))
