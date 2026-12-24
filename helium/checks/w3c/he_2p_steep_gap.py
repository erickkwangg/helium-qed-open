"""W3c (blind checker), run 38: how much of A_2 the steep-ladder trials of P_L2(k) for 2³P reach (NOTES.md section 51).

Reads A_2 of each shared 2³P state from he_2p_dj_a2_output.txt (run 37) and the trial rows from he_2p_dj_steep_output.txt and
he_2p_dj_rows_output.txt (run 37, the state's own exponents only), and prints A_2 - (basis limit of k P_L2),
A_2 - k P_L2(k) at each k, and sqrt(k) times the latter from k = 1000 (a B_2/sqrt(k) term of the large-k form would make it
flat). Trials outside any rule; no integral over k, no QED number.

Run:  python helium/checks/w3c/he_2p_steep_gap.py
"""
import os
import re
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
NUM = r"\[(-?[0-9.]+(?:e-?[0-9]+)?) \+/-"


def a2_values():
    out = {}
    for line in open(os.path.join(HERE, "he_2p_dj_a2_output.txt"), encoding="utf-8"):
        m = re.match(r"omega (\d+): A_2 = -<delta_j \. P>/N = ([0-9.]+);", line)
        if m:
            out[int(m.group(1))] = Decimal(m.group(2))
    return out


def trials(name):
    """[(header, omega, {k: k P_L2}, basis limit)] from a rows output file (blocks start with 'omega N:')."""
    out, cur = [], None
    header = ""
    for line in open(os.path.join(HERE, name), encoding="utf-8"):
        if line.startswith("#"):
            header = line.strip("# \n")
            continue
        m = re.match(r"omega (\d+): N_P", line)
        if m:
            cur = [header, int(m.group(1)), {}, None]
            out.append(cur)
            continue
        m = re.match(r"\s+k = +(\S+): .*k P_L2 = " + NUM, line)
        if m and cur is not None:
            cur[2][m.group(1)] = Decimal(m.group(2))
        m = re.search(r"\(d\) basis limit of k P_L2: .* = " + NUM, line)
        if m and cur is not None:
            cur[3] = Decimal(m.group(1))
    return out


def main():
    a2 = a2_values()
    for name in ("he_2p_dj_rows_output.txt", "he_2p_dj_steep_output.txt"):
        for header, om, kp, lim in trials(name):
            print(f"{name}: {header}")
            print(f"  omega {om}: A_2 = {a2[om]}; A_2 - basis limit = {a2[om] - lim:.6f}")
            big = [(k, v) for k, v in kp.items() if k not in ("1/100", "1/10", "1")]
            print("    A_2 - k P_L2(k): " + ", ".join(f"k = {k}: {a2[om] - v:.4f}" for k, v in big))
            print("    sqrt(k) (A_2 - k P_L2(k)): " + ", ".join(f"k = {k}: {(a2[om] - v) * Decimal(k).sqrt():.1f}"
                                                            for k, v in big if Decimal(k) >= 1000))


if __name__ == "__main__":
    main()
