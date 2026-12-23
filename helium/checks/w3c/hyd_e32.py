"""W3c run 10: the k^(-3/2) terms of k P_L2 in the one-electron model, exact 1s and trial functions (blind; no helium
number). NOTES.md section 18.

Run 9 fitted helium's next terms as k^1.5 delta = E + F ln k, with delta = k P - [A + B/sqrt k + (C ln k + D)/k] and
psi's own A, B, C, D, and found F of about -12 at omega_psi = 5. Is a ln k / k^(3/2) term part of the large-k form? Here
the same delta on run 7's one-electron model (hyd_cusp.py: psi = exp(-c r) in V = -Z/r, E = <H> = c^2/2 - Z c, the
96-function l = 1 ladder of hyd_pl2.py, mpmath at 60 digits), with psi's own constants, all exact:
    A = 5 c^4 / 2,  B = -4 sqrt(2) c^5,  C = 2 Z c^5,  D = D(psi) of run 8 (hyd_own_d.d_own_one_exponential),
and a least-squares fit of  k^1.5 delta = E + F ln k + (G + H ln k)/sqrt(k)  on k = 10^(j/4) in three windows.
c = Z is the exact 1s state; c != Z are trial functions that are not eigenstates, with a wrong cusp. The fit with
F = 0 forced, and the fit without the (G + H ln k) terms (run 9's form), are printed too. Last, hep_calibration: He+
(Z = 2) on helium's own k grid and windows, each form's tail beyond K against the true tail of the rows. Estimates on
a finite basis.

Run:  python helium/checks/w3c/hyd_e32.py        (output: hyd_e32_output.txt)
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hyd_cusp  # noqa: E402
import hyd_own_d  # noqa: E402
import hyd_pl2  # noqa: E402

TRIALS = (("1", "1"), ("1.01", "1"), ("0.99", "1"), ("1.1", "1"), ("0.95", "1"))
WINDOWS = ((12, 20), (14, 22), (16, 24))          # j_lo, j_hi: k = 10^(j/4), so 10^3-10^5, 10^3.5-10^5.5, 10^4-10^6


def own_constants(c, Z):
    """A, B, C, D of psi = exp(-c r) in -Z/r (mpmath)."""
    cs, Zs = sp.symbols("c Z", positive=True)
    D = hyd_own_d.d_own_one_exponential().subs({cs: sp.Rational(c), Zs: sp.Rational(Z)})
    c, Z = mp.mpf(c), mp.mpf(Z)
    return 5 * c ** 4 / 2, -4 * mp.sqrt(2) * c ** 5, 2 * Z * c ** 5, mp.mpf(str(sp.N(D, 50)))


def rows(c, Z, ladder=2, js=range(12, 25)):
    """k^1.5 delta at k = 10^(j/4)."""
    with mp.workdps(60):
        A, B, C, D = own_constants(c, Z)
        c_, Z_ = mp.mpf(c), mp.mpf(Z)
        n, z0, g = hyd_pl2.LADDERS[ladder]
        zetas = [zz * max(Z_, c_) for zz in hyd_pl2.ladder(n, z0, g)]
        H, S, v, w = hyd_cusp.build(zetas, Z_, c_)
        out = {}
        for j in js:
            k = mp.mpf(10) ** (mp.mpf(j) / 4)
            out[j] = (hyd_cusp.kp(H, S, v, w, Z_, c_, k) - A - B / mp.sqrt(k) - (C * mp.log(k) + D) / k) * k ** 1.5
        return out, D


def fit(rws, lo, hi, model="EFGH"):
    """Least squares of k^1.5 delta on j = lo..hi: E + F ln k + (G + H ln k)/sqrt k ('EFGH'), F = 0 ('EGH'), or run
    9's E + F ln k ('EF'). Returns (E, F, G, H) with the absent ones 0, and the rms."""
    with mp.workdps(60):
        js = list(range(lo, hi + 1))
        ks = [mp.mpf(10) ** (mp.mpf(j) / 4) for j in js]
        cols = {"EFGH": lambda k: [1, mp.log(k), 1 / mp.sqrt(k), mp.log(k) / mp.sqrt(k)],
                "EGH": lambda k: [1, 1 / mp.sqrt(k), mp.log(k) / mp.sqrt(k)],
                "EF": lambda k: [1, mp.log(k)]}[model]
        M = mp.matrix([cols(k) for k in ks])
        y = mp.matrix([rws[j] for j in js])
        sol = mp.qr_solve(M, y)[0]
        res = M * sol - y
        rms = mp.sqrt(sum(x ** 2 for x in res) / len(js))
        s = list(sol)
        if model == "EGH":
            s = [s[0], mp.mpf(0), s[1], s[2]]
        elif model == "EF":
            s = s + [mp.mpf(0), mp.mpf(0)]
        return s, rms


HE_GRID = (100, 200, 300, 500, 1000, 2000, 3000, 10000, 30000)            # run 7's helium k (he_pl2_ladder.KS)
HE_WINDOWS = ((100, 3000), (300, 10000), (100, 10000), (300, 30000), (1000, 30000), (100, 30000))


def hep_calibration(nodes=8, k_top=mp.mpf(4) * 10 ** 7):
    """He+ (exact 1s, Z = 2) as a calibration of the helium tail fits (he_tail_model.py): the same k grid, windows and
    forms, and each fit's tail Int_K^inf delta dk at K = 1e4 and 3e4 against the true tail, which is the rows themselves
    integrated by Gauss-Legendre in ln k (nodes per half decade) up to k_top (the 96-function ladder follows P_L2 to
    about 10^7 Z^2), plus the EFGH fit's tail beyond k_top. One electron; the k integral here is of the remainder delta
    of He+, not of any helium quantity."""
    import numpy as np
    sys.path.insert(0, HERE)
    import he_tail_model
    with mp.workdps(60):
        Z = c = "2"
        A, B, C, D = own_constants(c, Z)
        n, z0, g = hyd_pl2.LADDERS[2]
        zetas = [zz * mp.mpf(Z) for zz in hyd_pl2.ladder(n, z0, g)]
        H, S, v, w = hyd_cusp.build(zetas, mp.mpf(Z), mp.mpf(c))

        def delta(k):
            k = mp.mpf(k)
            return hyd_cusp.kp(H, S, v, w, mp.mpf(Z), mp.mpf(c), k) - A - B / mp.sqrt(k) - (C * mp.log(k) + D) / k

        hi_js = list(range(16, 29))                      # k = 10^(j/4) Z^2 ... for the fit beyond k_top
        hi_rows = {j: delta(mp.mpf(10) ** (mp.mpf(j) / 4) * 4) * (mp.mpf(10) ** (mp.mpf(j) / 4) * 4) ** 1.5
                   for j in hi_js}
        ks_hi = [mp.mpf(10) ** (mp.mpf(j) / 4) * 4 for j in hi_js]
        M = mp.matrix([[1, mp.log(k), 1 / mp.sqrt(k), mp.log(k) / mp.sqrt(k)] for k in ks_hi])
        ref = list(mp.qr_solve(M, mp.matrix([hi_rows[j] for j in hi_js]))[0]) + [mp.mpf(0)]
        beyond = he_tail_model.tail([float(x) for x in ref], float(k_top))
        import numpy.polynomial.legendre as L
        xs, ws = L.leggauss(nodes)                       # double-precision nodes: the tail is wanted to about 1e-6
        xs, ws = [mp.mpf(float(x)) for x in xs], [mp.mpf(float(x)) for x in ws]
        true = {}
        for K in (10 ** 4, 3 * 10 ** 4):
            u0, u1 = mp.log(K), mp.log(k_top)
            m = int(mp.ceil((u1 - u0) / (mp.log(10) / 2)))
            h = (u1 - u0) / m
            tot = mp.mpf(0)
            for i in range(m):
                a = u0 + i * h
                for x, wt in zip(xs, ws):
                    u = a + h * (x + 1) / 2
                    tot += wt * h / 2 * delta(mp.e ** u) * mp.e ** u
            true[K] = float(tot) + beyond
        grid = np.array(HE_GRID, dtype=float)
        y = np.array([float(delta(k) * mp.mpf(k) ** 1.5) for k in HE_GRID])
    print()
    print("He+ (exact 1s, Z = 2) on helium's k grid, as a calibration of he_tail_model.py's forms (one electron).")
    print(f"  true tail Int_K^inf delta dk: K = 1e4 {true[10 ** 4]:.5f}, K = 3e4 {true[3 * 10 ** 4]:.5f} (rows integrated to "
          f"{mp.nstr(k_top, 3)}, then the EFGH fit on k = 4e4 to 4e7: E {mp.nstr(ref[0], 7)} F {mp.nstr(ref[1], 3)}; "
          f"its part beyond {mp.nstr(k_top, 3)}: {beyond:.5f})")
    print("  k^1.5 delta on the grid: " + ", ".join(f"{k:g} {v:.3f}" for k, v in zip(HE_GRID, y)))
    for lo, hi in HE_WINDOWS:
        msk = (grid >= lo) & (grid <= hi)
        for form in he_tail_model.FORMS:
            if len(he_tail_model.columns(form, grid[msk])) >= msk.sum():
                continue
            p, rms = he_tail_model.fit(form, grid[msk], y[msk])
            t4, t3 = he_tail_model.tail(p, 1e4), he_tail_model.tail(p, 3e4)
            print(f"  k {lo:5d}-{hi:5d} {form:5s} E {p[0]:8.2f} F {p[1]:7.2f}  rms {rms:6.3f}  tail 1e4 {t4:7.4f} "
                  f"(fit - true {t4 - true[10 ** 4]: .4f}, {100 * (t4 / true[10 ** 4] - 1): .1f} %)  tail 3e4 {t3:7.4f} "
                  f"({100 * (t3 / true[3 * 10 ** 4] - 1): .1f} %)")
    return true, y


def main():
    print(__doc__.split("Run:")[0].strip())
    print()
    for c, Z in TRIALS:
        rws, D = rows(c, Z)
        rho = mp.mpf(c) ** 2 / mp.mpf(Z) ** 2 - 1
        print(f"c {c} Z {Z} (rho = c^2/Z^2 - 1 = {mp.nstr(rho, 4)}), D(psi) {mp.nstr(D, 12)}")
        print("  k^1.5 delta at k = 1e3, 1e4, 1e5, 1e6: " + ", ".join(mp.nstr(rws[j], 9) for j in (12, 16, 20, 24)))
        for lo, hi in WINDOWS:
            for model in ("EFGH", "EGH", "EF"):
                (E, F, G, H), rms = fit(rws, lo, hi, model)
                print(f"  k 10^{lo / 4:.2f}-10^{hi / 4:.2f} {model:4s}: E {mp.nstr(E, 8):>11s}  F {mp.nstr(F, 4):>11s}  "
                      f"G {mp.nstr(G, 6):>9s}  H {mp.nstr(H, 6):>8s}  rms {mp.nstr(rms, 2)}")
        sys.stdout.flush()
    r72, _ = rows("1", "1", ladder=1)
    r96, _ = rows("1", "1")
    print()
    print("ladder check, exact 1s: 72- minus 96-function rows of k^1.5 delta at k = 1e3, 1e4, 1e5, 1e6: "
          + ", ".join(mp.nstr(r72[j] - r96[j], 3) for j in (12, 16, 20, 24)))
    (E, F, G, H), _ = fit(r72, 14, 22)
    print(f"72-function EFGH fit, k = 10^3.5-10^5.5: E {mp.nstr(E, 8)}  F {mp.nstr(F, 4)}  G {mp.nstr(G, 6)}  H {mp.nstr(H, 6)}")
    hep_calibration()


if __name__ == "__main__":
    main()
