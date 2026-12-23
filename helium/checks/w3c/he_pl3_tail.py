"""W3c run 18: psi's own A3 and D3 of P_L3 for helium 2³S, fitted to the subtracted rows of he_pl3_reach.py (blind; NOTES.md
section 28). Pointwise rows only: no integral over k and no value of E_L3 is formed here. Every number is an estimate.

The rows k R_N(k)/10 of he_pl3_reach_output.txt (the `densex` ladder, kappa 10 to 20 480; N 552, 496) follow psi's
large-k form

    k R(k)/10 = A3 + B3/sqrt(k) + C3 ln k / k + D3/k + (E ln k + F)/k^(3/2) + ...

up to where the basis stops following it (far above 10^4: the three ladders of different reach agree there to 1e-5 at
k = 4096 and to 1.2e-4 at 2^20). B3 and C3 are fixed: appendix C's B3 = 2 sqrt(2) Z^2 <4 pi [delta(r1) + delta(r2)]> and
C3 = -2 Z^3 <4 pi [delta(r1) + delta(r2)]> (source lines 1078 to 1089, both exact for one electron, section 6), each
times 1 + rho for psi's own cusp (he_d2.own_b_ratio, the conjecture that section 15 confirmed for P_L2's B; rho = 1.8e-4
at omega_psi 5, so it moves A3 by under 1e-3). A3, D3, E and F are then solved on four neighbouring nodes (k in steps of
about sqrt 2), window by window; a window whose A3 and D3 agree with its neighbours is where the rows follow the form.
A second table fixes A3 at psi's own value from he_a3_own.py (run 18, later) and solves D3, E, F on three nodes; a
third frees B3 as well (five nodes, C3 fixed), a direct test of the printed B3 on helium.

Run:  python helium/checks/w3c/he_pl3_tail.py [OUTPUT_FILE]
"""
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

Z = 2
WINDOWS = [[256, 362, 512, 724], [362, 512, 724, 1024], [512, 724, 1024, 1448], [724, 1024, 1448, 2048],
           [1024, 1448, 2048, 2896], [1448, 2048, 2896, 4096], [2048, 2896, 4096, 5793], [4096, 5793, 8192, 11585],
           [8192, 11585, 16384, 23170], [16384, 23170, 32768, 46341], [16384, 65536, 262144, 1048576]]


def blocks(path):
    """{(omega_psi, ladder): {k: k R_N(k)/10}} from he_pl3_reach's output (k = 0 skipped)."""
    out, key = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"omega_psi (\d+)\s+omega_D (\d+)\s+omega_P (\d+)\s+ladder (\w+)", line)
        if m:
            key = (int(m.group(1)), m.group(4))
            out.setdefault(key, {})
            continue
        m = re.match(r"\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$", line)
        if key and m and m.group(1) != "0":
            out[key][int(m.group(1))] = mp.mpf(m.group(3))
    return out


def constants(omega_psi):
    """4 pi <delta(r1) + delta(r2)> (exact, he_pl2.delta_sum / N) and rho = B(psi)/B - 1 (he_d2.own_b_ratio)."""
    import he_d2
    import he_pl2 as hp
    from flint import fmpq
    mp.mp.dps = hp.DPS
    basis, xs, E = hp.solve_psi(omega_psi)
    psi, _, _, _ = hp.psi_functions(basis, xs)
    d4 = 32 * hp.delta_sum(basis, xs) / hp.psi_expect(psi, {(0, 0, 0): fmpq(1)})
    return d4, he_d2.own_b_ratio(omega_psi)


def fit(rows, win, B, C):
    """A3, D3, E, F from the rows on the nodes of win (4 nodes: solved; more: least squares)."""
    funcs = [lambda k: mp.mpf(1), lambda k: 1 / k, lambda k: mp.log(k) / k ** 1.5, lambda k: 1 / k ** 1.5]
    M = mp.matrix([[f(mp.mpf(k)) for f in funcs] for k in win])
    y = mp.matrix([rows[k] - B / mp.sqrt(k) - C * mp.log(k) / k for k in win])
    return mp.lu_solve(M, y) if len(win) == 4 else mp.lu_solve(M.T * M, M.T * y)


def fit_b(rows, win, C):
    """A3, B3, D3, E, F from the rows on five nodes, with only C3 fixed: a direct test of the printed B3."""
    funcs = [lambda k: mp.mpf(1), lambda k: 1 / mp.sqrt(k), lambda k: 1 / k, lambda k: mp.log(k) / k ** 1.5,
             lambda k: 1 / k ** 1.5]
    M = mp.matrix([[f(mp.mpf(k)) for f in funcs] for k in win])
    y = mp.matrix([rows[k] - C * mp.log(k) / k for k in win])
    return mp.lu_solve(M, y)


def own_a3(path=None):
    """{omega_psi: A3(psi)} from he_a3_own_output.txt (the last value printed for each omega_psi, the highest quadrature
    order; the run without the partition is skipped)."""
    path = path or os.path.join(HERE, "he_a3_own_output.txt")
    out, om = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"omega_psi (\d+)\s+E ", line)
        if m:
            om = int(m.group(1))
        m = re.match(r"\s+A3\(psi\) (\S+)\s+\(T part .*\)\s*$", line)
        if m and om is not None and "no partition" not in line:
            out[om] = mp.mpf(m.group(1))
    return out


def fit_d(rows, win, A, B, C):
    """D3, E, F on three nodes with A3, B3 and C3 fixed."""
    funcs = [lambda k: 1 / k, lambda k: mp.log(k) / k ** 1.5, lambda k: 1 / k ** 1.5]
    M = mp.matrix([[f(mp.mpf(k)) for f in funcs] for k in win])
    y = mp.matrix([rows[k] - A - B / mp.sqrt(k) - C * mp.log(k) / k for k in win])
    return mp.lu_solve(M, y)


WINDOWS_D = [[256, 362, 512], [512, 724, 1024], [1024, 1448, 2048], [2048, 2896, 4096], [4096, 5793, 8192],
             [8192, 11585, 16384], [16384, 23170, 32768], [23170, 32768, 46341]]

WINDOWS_B = [[512, 724, 1024, 1448, 2048], [1024, 1448, 2048, 2896, 4096], [2048, 2896, 4096, 5793, 8192],
             [4096, 5793, 8192, 11585, 16384], [8192, 11585, 16384, 23170, 32768]]


def main(path):
    mp.mp.dps = 30
    data = blocks(path)
    for (om, lad), rows in sorted(data.items()):
        wins = [w for w in WINDOWS if all(k in rows for k in w)]
        if lad != "densex" or not wins:
            continue
        d4, rho = constants(om)
        mp.mp.dps = 30
        B0, C0 = 2 * mp.sqrt(2) * Z ** 2 * d4, -2 * Z ** 3 * d4
        print(f"omega_psi {om}  ladder {lad}  4 pi <delta(r1) + delta(r2)> {mp.nstr(d4, 12)}  rho {mp.nstr(rho, 6)}:  "
              f"B3 {mp.nstr(B0, 10)}  C3 {mp.nstr(C0, 10)}  (times 1 + rho: {mp.nstr(B0 * (1 + rho), 10)}, "
              f"{mp.nstr(C0 * (1 + rho), 10)})")
        print("  window                          A3 (B3, C3 of psi)   D3          A3 (printed B3, C3)  D3")
        for w in wins:
            x1 = fit(rows, w, B0 * (1 + rho), C0 * (1 + rho))
            x0 = fit(rows, w, B0, C0)
            print(f"  {str(w):30s}  {mp.nstr(x1[0], 10):>18s}  {mp.nstr(x1[1], 8):>10s}  {mp.nstr(x0[0], 10):>18s}  "
                  f"{mp.nstr(x0[1], 8):>10s}")
        a3own = own_a3().get(om)
        if a3own is not None:
            print(f"  A3 fixed at psi's own {mp.nstr(a3own, 12)} (he_a3_own_output.txt), B3 and C3 of psi: D3, E, F on three nodes:")
            for w in [w for w in WINDOWS_D if all(k in rows for k in w)]:
                x = fit_d(rows, w, a3own, B0 * (1 + rho), C0 * (1 + rho))
                print(f"  {str(w):24s}  D3 {mp.nstr(x[0], 10):>14s}  E {mp.nstr(x[1], 8):>12s}  F {mp.nstr(x[2], 8):>12s}")
        print("  B3 free (C3 of psi fixed; A3, B3, D3, E, F on five nodes):")
        for w in [w for w in WINDOWS_B if all(k in rows for k in w)]:
            x = fit_b(rows, w, C0 * (1 + rho))
            print(f"  {str(w):36s}  A3 {mp.nstr(x[0], 10):>14s}  B3 {mp.nstr(x[1], 10):>13s} "
                  f"(B3 of psi {mp.nstr(B0 * (1 + rho), 10)}: ratio - 1 {mp.nstr(x[1] / (B0 * (1 + rho)) - 1, 3)})"
                  f"  D3 {mp.nstr(x[2], 8)}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "he_pl3_reach_output.txt"))
