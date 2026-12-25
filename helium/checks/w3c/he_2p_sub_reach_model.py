"""W3c run 56: a one-variable model of the steep ladder's reach (NOTES.md section 69 item 3). No helium number.

Section 69 finds that each new top rung of the ladder (four times the last) adds about a quarter of the step before to
³Fᵒ's A3_N T part, -(3/10) w sigma^T S^-1 sigma / N = -const ||P_N g||^2 with g = (E - H) X. This model asks which
behaviour of g at the nucleus gives which ratio. Target f(r) = r^s exp(-r) with the norm Int_0^oo u v r^2 dr (finite
for s > -3/2); basis r^(2+a) exp(-kappa r), a = 0, 1, 2 (the l1 = 2 part of ³Fᵒ's kind-3 functions carries r1^2 from the
tensor and r1^a, a >= 0, from the prefactor), on the exponents 1 and 2 plus a ladder 5, 10, 40, 160, ... (std5's rungs
and beyond). The missing norm ||f||^2 - ||P f||^2 at each top rung gives the steps; the ratio of successive steps tends
to 4^-(2s + 3) if the part the ladder misses lies within about 1/kappa_top of the origin, where it holds
Int_0^(1/kappa) r^(2s+2) dr ~ kappa^-(2s+3). s = -1 is a 1/r singularity (ratio 1/4), s = -1/2 gives 1/16, s = 0 1/64.

All integrals in closed form, Int_0^oo r^n exp(-c r) dr = Gamma(n + 1)/c^(n + 1), at 80 digits (mpmath).
Run:  python helium/checks/w3c/he_2p_sub_reach_model.py      (output in he_2p_sub_reach_model_output.txt; a second)
"""
import mpmath as mp

LADDER = ("5", "10", "40", "160", "640", "2560", "10240", "40960")
BASE = ("1", "2")


def missing_norms(s, ladder=LADDER, base=BASE, powers=(0, 1, 2), dps=80):
    """[(top rung, ||f||^2 - ||P f||^2)] for f = r^s exp(-r), the basis on base + ladder up to each top."""
    with mp.workdps(dps):
        s = mp.mpf(s)
        norm2 = mp.gamma(2 * s + 3) / mp.mpf(2) ** (2 * s + 3)
        out = []
        for top in range(len(ladder)):
            kaps = [mp.mpf(k) for k in base + ladder[:top + 1]]
            fns = [(k, a) for k in kaps for a in powers]
            n = len(fns)
            G = mp.matrix(n, n)
            c = mp.matrix(n, 1)
            for i, (ki, ai) in enumerate(fns):
                c[i] = mp.gamma(5 + ai + s) / (ki + 1) ** (5 + ai + s)      # Int r^(2+a) r^s r^2 e^-(k+1)r dr
                for j, (kj, aj) in enumerate(fns):
                    G[i, j] = mp.factorial(6 + ai + aj) / (ki + kj) ** (7 + ai + aj)
            proj = (c.T * mp.lu_solve(G, c))[0]
            out.append((ladder[top], norm2 - proj))
        return out


def main():
    print("W3c run 56: the steep ladder's reach in a one-variable model (he_2p_sub_reach_model.py docstring); "
          "f = r^s exp(-r), basis r^(2+a) exp(-kappa r), a = 0, 1, 2, exponents 1, 2 and the ladder up to the top")
    for s, expect in (("-1", "1/4"), ("-0.5", "1/16"), ("0", "1/64")):
        rows = missing_norms(s)
        print(f"s = {s} (expected ratio {expect}):")
        prev_step = None
        for i, (top, miss) in enumerate(rows):
            step = None if i == 0 else rows[i - 1][1] - miss
            ratio = "" if (step is None or prev_step is None) else f", step / step above {mp.nstr(step / prev_step, 4)}"
            st = "" if step is None else f", step {mp.nstr(step, 4)}"
            print(f"  top rung {top:>6}: missing norm {mp.nstr(miss, 6)}{st}{ratio}")
            prev_step = step


if __name__ == "__main__":
    main()
