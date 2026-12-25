"""W3c run 54 trial (blind; diagnostics on one basis, no integral over k, no QED number).

NOTES.md section 67 item 5: on the ³Fᵒ basis with steep functions up to c = 2 (ω 3, std5 ladder 5 to 2 560, 336
functions) the subtracted k = 0 reading (3/10) w σᵀ(H − ES)⁻¹σ / N is 2.0005 while the direct one is 1.4956. With σ
right, σ_Iᵀ(H − ES)_II⁻¹σ_I can never exceed the exact k = 0 value on any subset I of the basis (Cauchy–Schwarz for
the form of H − E), so this script reads it on subsets: the whole basis, the basis without each rung's c = 2 steep
functions, each rung's c = 2 functions alone, and every single function (the one-function bound
(3/10) w σ_n² / ((H − ES)_nn N)). A subset above the direct form's ≈ 1.4956 points at the rows to check.

Run from this folder: python he_2p_sub_subset_trial.py   (about 95 s; output in he_2p_sub_subset_trial_output.txt)
"""
import time
from fractions import Fraction

import flint

import he_2p_odd as odd
import he_2p_sub as sub
import he_2p_t0 as t0
from states import STATE_SETUPS, solve_state

STD5 = ("5", "10", "40", "160", "640", "2560")


def main(omega=3, steep=STD5, prec=384):
    t = time.time()
    st = solve_state("2^3P", omega, prec=prec)
    chan = t0.t_chan(omega, STATE_SETUPS["2^3P"]["sets"], steep=steep, steep_max_c=2)
    basis = chan["Fo"]
    H, S = odd.fast_matrices("Fo", basis, 2)
    Bv = odd.source_matrix("Fo", basis, st.basis, "vel")
    integ = sub.Integrator()
    sig, ns = sub.sigma_matrix("Fo", basis, st.basis, st.energy, 2, 1, integ, prec, Bv)
    print(f"Fo, omega {omega}, steep {', '.join(steep)}, steep c <= 2: {len(basis)} functions, "
          f"built in {time.time() - t:.1f} s", flush=True)
    flint.ctx.prec = prec
    xa = flint.arb_mat([[v] for v in st.x])
    N = 6 * st.s
    w = t0.TWEIGHTS["Fo"]
    Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
    b = flint.arb_mat(Bv) * xa
    s = sig * xa
    M0 = Ha - st.energy * Sa
    n = len(basis)
    y = Sa.solve(b)
    dir0 = 3 * w * (y.transpose() * M0 * y)[0, 0] / (10 * N)

    def sub0(idx):
        m = len(idx)
        Mi, si = flint.arb_mat(m, m), flint.arb_mat(m, 1)
        for p, i in enumerate(idx):
            si[p, 0] = s[i, 0]
            for q, j in enumerate(idx):
                Mi[p, q] = M0[i, j]
        return 3 * w * (si.transpose() * Mi.solve(si))[0, 0] / (10 * N)

    def label(i):
        k, f = basis[i]
        return f"#{i} kind {k} (a, b, c) = ({f.a}, {f.b}, {f.c}) exponents ({f.alpha}, {f.beta})"

    rung = {}
    for i, (k, f) in enumerate(basis):
        if f.c == 2 and Fraction(str(f.alpha)) >= 5:       # the steep exponent is alpha (t_chan's odd_set(L, top, kap, o))
            rung.setdefault(str(f.alpha), []).append(i)
    print("c = 2 steep functions per rung:", {r: len(v) for r, v in rung.items()}, flush=True)
    print(f"  whole basis: sub {sub0(list(range(n))).str(12, radius=False)}, "
          f"dir {dir0.str(12, radius=False)}", flush=True)
    for r, v in rung.items():
        rest = [i for i in range(n) if i not in set(v)]
        print(f"  without rung {r}'s c = 2 functions ({len(rest)}): sub {sub0(rest).str(12, radius=False)}; "
              f"those {len(v)} alone: sub {sub0(v).str(12, radius=False)}", flush=True)
    one = []
    for i in range(n):
        one.append((3 * w * s[i, 0] ** 2 / (10 * N * M0[i, i]), i))
    one.sort(key=lambda p: -float(p[0].mid()))
    print("  largest one-function values (3/10) w s_n^2 / ((H - E S)_nn N):")
    for v, i in one[:8]:
        print(f"    {v.str(8, radius=False)}  {label(i)}")
    print(f"total {time.time() - t:.1f} s")


if __name__ == "__main__":
    main()
