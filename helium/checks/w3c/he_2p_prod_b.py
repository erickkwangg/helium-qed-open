"""W3c (blind checker), run 40: does the large-k coefficient B of P_L2(k) follow a P state's own s-wave cusp,
B(psi) = B_2 (1 + rho), as it does for one electron (NOTES.md section 14) and for 2³S (sections 15 and 23)? A model check on
product states (NOTES.md section 53). No helium number, no QED number, no rule, no published value.

The states: Phi^j = r1^j e^(-a r1 - b r2) - r2^j e^(-a r2 - b r1), a 2p-like orbital r^j e^(-a r) times a 1s-like e^(-b r),
triplet, no correlation (one primitive of pstate.py, Primitive(0, 0, 0, a, b)). For b != Z the s orbital's cusp is b, not Z:
he_2p_b2.constants gives exactly 4 pi <delta^3(r1) + delta^3(r2)> = 4 b^3, the cusp c = b and rho = b^2/Z^2 - 1
(tests/test_w3c_2p_b2.py), so B_2 = -sqrt 2 Z^2 4 b^3, C_2 = (Z^3/2) 4 b^3, and the conjecture's B = B_2 (1 + rho),
C = C_2 (1 + rho).

The rows: helium's Hamiltonian (Z = 2, 1/r12 included) in the three channels of he_2p_channels.chan_for, the regular part on
the one exponent pair (a, b) and the steep pairs (kappa, a) and (kappa, b) (chan_for's `others`; the steep electron's partner
is the other orbital), the delta_j source from he_2p_dj.d_vector and the velocity source from he_2p_channels.source_matrix,
as he_2p_dj.rows does for the shared state:

    P_L2(k) = -sum_L W_L d_L^T [H_L - (E - k) S_L]^-1 b_L / N,   E = <H> of the product (pstate.build_matrices_p),

plain solves only (the rows are read at k >= 100; any pole of the ³S channel lies far below). E enters k P_L2 first at order
1/k. A_2 = -<delta_j . P>/N from the state's own grad tensor (he_2p_dj.a2_exact's route), and the basis's own limit
-sum_L W_L d^T S^-1 b / N for the gap.

Reading: D_eff(k) = k (k P_L2 - A_2 - B/sqrt k) - C ln k, with (B, C) = (B_2, C_2)(1 + rho) (the conjecture) and with
(B_2, C_2) (no cusp term). Under the right (B, C) D_eff tends to the state's D where the basis follows P_L2; under a wrong B it
moves like Delta B sqrt k. Also B_fit: k P_L2 - A_2 - C ln k / k fitted to B/sqrt k + D/k + F/k^(3/2) on three or more k
(C as the conjecture's), as a direct reading of B.

Run:  python helium/checks/w3c/he_2p_prod_b.py A B OMEGA KAPPA,KAPPA,...|- [K,K,...]
      (A, B as fractions, e.g. 3/5 3/2; OMEGA as in chan_for; KAPPA the steep ladder; K the k values, default below)
      python helium/checks/w3c/he_2p_prod_b.py terms A:B:X,A:B:X OMEGA KAPPA,...|- PARTNER,PARTNER,... [K,...]
      (a sum of products, coefficients X; PARTNER the steep pairs' second exponents)
      python helium/checks/w3c/he_2p_prod_b.py guard     (the identity (J) on run 40's five states, omega 2 and 3)
      python helium/checks/w3c/he_2p_prod_b.py reread [PATH]   (the fits of NOTES.md section 53 from the saved rows: B with C
      held at C_2 (1 + rho), then C with B held at B_2 (1 + rho); output he_2p_prod_b_reading_output.txt)
Run 40's outputs: he_2p_prod_b_output.txt holds `guard` and the trials as run (the reading lines in it are those the trial
printed; the C fits were added afterwards and are only in the reread).
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import he_2p_dj as dj  # noqa: E402
import he_2p_b2 as b2  # noqa: E402
import he_pl2 as hp  # noqa: E402
from solver import Primitive  # noqa: E402
from pstate import build_matrices_p  # noqa: E402

Q = flint.fmpq
KS = ("100", "316", "1000", "3162", "10000", "31623", "100000")


def _q(s):
    f = Fraction(s)
    return Q(f.numerator, f.denominator)


def product_state(a, b):
    """The primitive basis and coefficient vector of Phi^j = r1^j e^(-a r1 - b r2) - (1 <-> 2)."""
    return [Primitive(0, 0, 0, _q(a), _q(b))], [Q(1)]


def terms_state(terms):
    """A sum of products, Phi^j = sum_t x_t [r1^j e^(-a_t r1 - b_t r2) - (1 <-> 2)], terms = [(a, b, x), ...] (strings)."""
    return [Primitive(0, 0, 0, _q(a), _q(b)) for a, b, _ in terms], [_q(x) for _, _, x in terms]


def parse_terms(arg):
    """'A:B:X,A:B:X,...' -> [(A, B, X), ...]."""
    return [tuple(t.split(":")) for t in arg.split(",")]


def energy(pb, x):
    """E = <H>/<Phi|Phi> exactly (pstate.py's H and S of one component; the ratio needs no normalization)."""
    H, S = build_matrices_p(pb, 2)
    xv = flint.fmpq_mat([[v] for v in x])
    return (xv.transpose() * flint.fmpq_mat(H) * xv)[0, 0] / (xv.transpose() * flint.fmpq_mat(S) * xv)[0, 0]


def guard_j(a, b, omega, prec=384, terms=None):
    """he_2p_dj.py's identity (J) on the product state (or terms_state(terms)): sum_L W_L d_L^T S_L^-1 l_L / N against
    ((5/4)<p1^2 + p2^2> + 2<1/r>)/N, exact on chan_for(omega, the terms' pairs), whose spans hold the length functions
    R (x) Phi. Checks the delta_j source of this state in all three channels. Returns (mixed, guard) as mpf."""
    mp.mp.dps = hp.DPS
    if terms is None:
        terms = [(a, b, "1")]
    pb, x = terms_state(terms)
    N = hp._mpf(b2.norm_n(pb, x))
    chan = hc.chan_for(omega, [(Fraction(t[0]), Fraction(t[1])) for t in terms], 0)
    dj.set_state(pb, x)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        mixed = flint.arb(0)
        for L, basis in chan.items():
            _, S = hc.channel_matrices(L, basis)
            ll = flint.arb_mat(hc.source_matrix(L, basis, pb, "len") * flint.fmpq_mat([[v] for v in x]))
            dd = flint.arb_mat([[flint.arb(mp.nstr(v, hp.DPS + 5))] for v in dj.d_vector(L, basis)])
            mixed += hc.WEIGHTS[L] * (dd.transpose() * flint.arb_mat(S).solve(ll))[0, 0]
        mixed = mp.mpf(mixed.mid().str(hp.DPS, radius=False))
    finally:
        flint.ctx.prec = old
    p2, ir = dj.state_scalars()
    return mixed / N, (mp.mpf(5) / 4 * p2 + 2 * ir) / N


def rows(a, b, omega, steep=(), ks=KS, prec=384, terms=None, others=None):
    """Prints the constants, the rows k P_L2(k), and the two readings; returns a dict of the numbers (mpf). With terms
    (run 40's second trial) the state is terms_state(terms) and a, b are ignored; the regular sets are the terms' pairs and
    the steep partners `others` (default: the product's a and b)."""
    mp.mp.dps = hp.DPS
    t0 = time.time()
    if terms is None:
        terms = [(a, b, "1")]
    pb, x = terms_state(terms)
    co = b2.constants(pb, x)
    E = energy(pb, x)
    N = co["N"]
    sets = [(Fraction(t[0]), Fraction(t[1])) for t in terms]
    if others is None:
        others = (str(Fraction(terms[0][0])), str(Fraction(terms[0][1])))
    chan = hc.chan_for(omega, sets, 0, steep=steep, others=others)
    dj.set_state(pb, x)
    T, _, _ = dj.state_functions(pb, x)
    A2 = -dj.d_entry(T) / hp._mpf(N)
    t1 = time.time()
    dv = {L: dj.d_vector(L, basis) for L, basis in chan.items()}
    t2 = time.time()
    old = flint.ctx.prec
    flint.ctx.prec = prec
    rho_c = (co["c_m"] / 2) ** 2 - 1          # (c/Z)^2 - 1: equal to rho for a single product, not for a sum of them
    out = dict(terms=terms, omega=omega, steep=steep, A2=A2, B2=co["B2"], C2=co["C2"], rho=co["rho_m"], rho_c=rho_c, E=E,
               rows={})
    try:
        xa = flint.arb_mat([[flint.arb(v)] for v in x])
        Na = flint.arb(N)
        Ea = flint.arb(E)
        data = {}
        for L, basis in chan.items():
            H, S = hc.channel_matrices(L, basis)
            bb = flint.arb_mat(hc.source_matrix(L, basis, pb, "vel")) * xa
            dd = flint.arb_mat([[flint.arb(mp.nstr(v, hp.DPS + 5))] for v in dv[L]])
            data[L] = dict(H=flint.arb_mat(H), S=flint.arb_mat(S), b=bb, d=dd, n=len(basis))
        t3 = time.time()
        if len(terms) == 1:
            print(f"product a = {terms[0][0]}, b = {terms[0][1]}: E = <H> = {mp.nstr(hp._mpf(E), 15)}, N = "
                  f"{mp.nstr(hp._mpf(N), 15)}; 4 pi <sum delta> = {co['d']} (4 b^3 = {4 * _q(terms[0][1]) ** 3}), cusp c = "
                  f"{co['c']}, rho = {co['rho']}", flush=True)
        else:
            print(f"sum of products {terms}: E = <H> = {mp.nstr(hp._mpf(E), 15)}, N = {mp.nstr(hp._mpf(N), 15)}; "
                  f"4 pi <sum delta> = {mp.nstr(co['d_m'], 15)}, cusp c = {mp.nstr(co['c_m'], 15)}, rho = "
                  f"{mp.nstr(co['rho_m'], 15)}, (c/Z)^2 - 1 = {mp.nstr(rho_c, 15)}; steep partners {others}", flush=True)
        print(f"  B_2 = {mp.nstr(co['B2'], 15)}, C_2 = {mp.nstr(co['C2'], 15)}; B_2 (1 + rho) = "
              f"{mp.nstr(co['B2'] * (1 + co['rho_m']), 15)}, C_2 (1 + rho) = {mp.nstr(co['C2'] * (1 + co['rho_m']), 15)}; "
              f"A_2 = -<delta_j . P>/N = {mp.nstr(A2, 15)}", flush=True)
        print(f"  omega {omega}, steep {','.join(steep) if steep else '-'}: channel sizes "
              + ", ".join(f"{L} {e['n']}" for L, e in data.items())
              + f"; A_2 in {t1 - t0:.1f} s, d vectors in {t2 - t1:.1f} s, matrices in {t3 - t2:.1f} s", flush=True)
        lim = flint.arb(0)
        for L, e in data.items():
            lim += -hc.WEIGHTS[L] * (e["d"].transpose() * e["S"].solve(e["b"]))[0, 0] / Na
        out["limit"] = mp.mpf(lim.mid().str(30, radius=False))
        print(f"  basis limit of k P_L2: {lim.str(12)}; A_2 minus it: {mp.nstr(A2 - out['limit'], 6)}", flush=True)
        for name in ks:
            k = flint.arb(name)
            tot = flint.arb(0)
            for L, e in data.items():
                M = e["H"] - (Ea - k) * e["S"]
                tot += -hc.WEIGHTS[L] * (e["d"].transpose() * M.solve(e["b"]))[0, 0] / Na
            kp = k * tot
            out["rows"][name] = mp.mpf(kp.mid().str(30, radius=False))
            print(f"  k = {name:>7s}: k P_L2 = {kp.str(15)}  ({time.time() - t0:.1f} s)", flush=True)
    finally:
        flint.ctx.prec = old
    reading(out)
    return out


def fit_b(out, names, C):
    """B, D, F from k P - A_2 - C ln k / k = B/sqrt k + D/k + F/k^(3/2) on the k in names (least squares if more than 3)."""
    A = mp.matrix([[1 / mp.sqrt(mp.mpf(n)), 1 / mp.mpf(n), mp.mpf(n) ** mp.mpf(-1.5)] for n in names])
    y = mp.matrix([out["rows"][n] - out["A2"] - C * mp.log(mp.mpf(n)) / mp.mpf(n) for n in names])
    sol = mp.lu_solve(A.T * A, A.T * y)
    return sol[0], sol[1], sol[2]


def fit_c(out, names, B):
    """C, D, F from k P - A_2 - B/sqrt k = (C ln k + D)/k + F/k^(3/2) on the k in names (B held fixed)."""
    A = mp.matrix([[mp.log(mp.mpf(n)) / mp.mpf(n), 1 / mp.mpf(n), mp.mpf(n) ** mp.mpf(-1.5)] for n in names])
    y = mp.matrix([out["rows"][n] - out["A2"] - B / mp.sqrt(mp.mpf(n)) for n in names])
    sol = mp.lu_solve(A.T * A, A.T * y)
    return sol[0], sol[1], sol[2]


def reading(out):
    rho = out["rho"]
    Bc, Cc = out["B2"] * (1 + rho), out["C2"] * (1 + rho)
    names = list(out["rows"])
    print("  D_eff(k) = k (k P - A_2 - B/sqrt k) - C ln k:", flush=True)
    hyps = [("(B_2, C_2)(1 + rho)", Bc, Cc), ("(B_2, C_2)", out["B2"], out["C2"])]
    if len(out["terms"]) > 1:
        hyps.append(("(B_2, C_2)(c/Z)^2", out["B2"] * (1 + out["rho_c"]), out["C2"] * (1 + out["rho_c"])))
    for label, B, C in hyps:
        vals = [k * (out["rows"][n] - out["A2"] - B / mp.sqrt(k)) - C * mp.log(k) for n in names for k in [mp.mpf(n)]]
        print(f"    with {label:>20s}: " + ", ".join(f"{mp.nstr(v, 6)}" for v in vals), flush=True)
    if len(out["terms"]) > 1:
        Ccc = out["C2"] * (1 + out["rho_c"])
        for lo in range(0, max(0, len(names) - 2)):
            sel = names[lo:lo + 3]
            B, D, F = fit_b(out, sel, Ccc)
            print(f"  B_fit on k = {', '.join(sel)} (C = C_2 (c/Z)^2): B = {mp.nstr(B, 8)}, (B - B_2) / (B_2 rho) = "
                  f"{mp.nstr((B - out['B2']) / (out['B2'] * rho), 6)}, (B - B_2) / (B_2 ((c/Z)^2 - 1)) = "
                  f"{mp.nstr((B - out['B2']) / (out['B2'] * out['rho_c']), 6)}; D = {mp.nstr(D, 6)}", flush=True)
    for lo in range(0, max(0, len(names) - 2)):
        sel = names[lo:lo + 3]
        B, D, F = fit_b(out, sel, Cc)
        print(f"  B_fit on k = {', '.join(sel)} (C = C_2 (1 + rho)): B = {mp.nstr(B, 8)}, B / (B_2 (1 + rho)) - 1 = "
              f"{mp.nstr(B / Bc - 1, 4)}, (B - B_2) / (B_2 rho) = "
              f"{mp.nstr((B - out['B2']) / (out['B2'] * rho), 6) if rho != 0 else '-'}"
              + (f", (B - B_2) / (B_2 ((c/Z)^2 - 1)) = {mp.nstr((B - out['B2']) / (out['B2'] * out['rho_c']), 6)}"
                 if len(out["terms"]) > 1 else "") + f"; D = {mp.nstr(D, 6)}", flush=True)


def reread(path=os.path.join(HERE, "he_2p_prod_b_output.txt")):
    """Re-read the rows of the saved trials (one block per '# python' line) and print the summary of NOTES.md section 53:
    for each state and window of three k, the fitted B against B_2 (1 + rho), the ratio (B - B_2)/(B_2 rho) (1 if B follows
    the conjecture, 0 if it is B_2), for one product the power n in B = B_2 (c/Z)^n (c/Z = sqrt(1 + rho); the conjecture
    has n = 2), and for a sum of products the same ratio with (c/Z)^2 - 1 in place of rho."""
    import re
    mp.mp.dps = hp.DPS
    blocks = []
    for line in open(path, encoding="utf-8"):
        if line.startswith("# python") and "guard" not in line:
            blocks.append(dict(cmd=line.split("he_2p_prod_b.py ")[1].split("   (")[0], rows={}, terms=[None]))
            continue
        if not blocks:
            continue
        o = blocks[-1]
        m = re.search(r"rho = ([-\d/.e]+)(, \(c/Z\)\^2 - 1 = ([-\d.e]+))?", line)
        if line.startswith("product") or line.startswith("sum of products"):
            fr = Fraction(m.group(1))                          # an exact fraction (one product) or a decimal (a sum)
            o["rho"] = mp.mpf(fr.numerator) / fr.denominator if "." not in m.group(1) else mp.mpf(m.group(1))
            o["rho_c"] = mp.mpf(m.group(3)) if m.group(3) else None
            if m.group(3):
                o["terms"] = [None, None]
        m = re.search(r"B_2 = ([-\d.e]+), C_2 = ([-\d.e]+);.*A_2 = -<delta_j \. P>/N = ([-\d.e]+)", line)
        if m:
            o["B2"], o["C2"], o["A2"] = (mp.mpf(v) for v in m.groups())
        m = re.match(r"\s+k =\s+(\d+): k P_L2 = \[([-\d.e]+) ", line)
        if m:
            o["rows"][m.group(1)] = mp.mpf(m.group(2))
    for o in blocks:
        rho = o["rho"]
        Bc, Cc = o["B2"] * (1 + rho), o["C2"] * (1 + rho)
        names = list(o["rows"])
        alt = ""
        if o["rho_c"] is None and rho != 0:
            cz = mp.sqrt(1 + rho)
            alt = (f"; (B - B_2)/(B_2 rho) would be 0 for B = B_2 and 1/(1 + c/Z) = {mp.nstr(1 / (1 + cz), 4)} for a law "
                   f"linear in the cusp, B = B_2 c/Z")
        if o["rho_c"] is not None:
            alt = f", B_2 (c/Z)^2 = {mp.nstr(o['B2'] * (1 + o['rho_c']), 10)}"
        print(f"{o['cmd']}: rho = {mp.nstr(rho, 8)}" + (f", (c/Z)^2 - 1 = {mp.nstr(o['rho_c'], 8)}" if o["rho_c"] else "")
              + f"; B_2 = {mp.nstr(o['B2'], 10)}, B_2 (1 + rho) = {mp.nstr(Bc, 10)}" + alt)
        for lo in range(len(names) - 2):
            sel = names[lo:lo + 3]
            B, D, _ = fit_b(o, sel, Cc)
            line = (f"  k = {sel[0]:>6s} to {sel[-1]:>6s}: B = {mp.nstr(B, 9)}, B - B_2 (1 + rho) = "
                    f"{mp.nstr(B - Bc, 4)}")
            if rho != 0:
                line += f", (B - B_2)/(B_2 rho) = {mp.nstr((B - o['B2']) / (o['B2'] * rho), 5)}"
                if o["rho_c"] is None:
                    line += f", n = {mp.nstr(mp.log(B / o['B2']) / mp.log(mp.sqrt(1 + rho)), 5)}"
                else:
                    Bcc, _, _ = fit_b(o, sel, o["C2"] * (1 + o["rho_c"]))
                    line += (f"; with C = C_2 (c/Z)^2: (B - B_2)/(B_2 ((c/Z)^2 - 1)) = "
                             f"{mp.nstr((Bcc - o['B2']) / (o['B2'] * o['rho_c']), 5)}, (B - B_2)/(B_2 rho) = "
                             f"{mp.nstr((Bcc - o['B2']) / (o['B2'] * rho), 5)}")
            else:
                line += f", B/B_2 - 1 = {mp.nstr(B / o['B2'] - 1, 4)}"
            print(line + f"; D = {mp.nstr(D, 6)}")
        # C on its own (run 40, added after the trials): B held at B_2 (1 + rho), C, D, F fitted on three k at a time
        for lo in range(len(names) - 2):
            sel = names[lo:lo + 3]
            C, D, _ = fit_c(o, sel, Bc)
            line = (f"  C fit, B = B_2 (1 + rho), k = {sel[0]:>6s} to {sel[-1]:>6s}: C = {mp.nstr(C, 8)}, C - C_2 (1 + rho) = "
                    f"{mp.nstr(C - Cc, 4)}")
            if rho != 0:
                line += f", (C - C_2)/(C_2 rho) = {mp.nstr((C - o['C2']) / (o['C2'] * rho), 5)}"
            print(line + f"; D = {mp.nstr(D, 6)}")
    # the same state on two bases (run 40: four steep partners against two; omega 5 against omega 4): the step in k P_L2
    def key(cmd):
        t = cmd.split()
        return t[1] if t[0] == "terms" else " ".join(t[:2])
    first = {}
    for o in blocks:
        k0 = key(o["cmd"])
        if k0 not in first:
            first[k0] = o
            continue
        f = first[k0]
        common = [n for n in o["rows"] if n in f["rows"]]
        print(f"step in k P_L2 from [{f['cmd']}] to [{o['cmd']}]: " +
              ", ".join(f"k = {n}: {mp.nstr(o['rows'][n] - f['rows'][n], 3)}" for n in common))


if __name__ == "__main__":
    print(f"# python helium/checks/w3c/he_2p_prod_b.py {' '.join(sys.argv[1:])}   (W3c run 40; a model check, no helium number)",
          flush=True)
    if sys.argv[1] == "reread":
        reread(*sys.argv[2:3])
        sys.exit(0)
    if sys.argv[1] == "guard":
        # the identity (J) on run 40's states, on the regular channel bases of omega 2 and 3
        for om in (2, 3):
            for tm in (["3/5:2:1"], ["3/5:3/2:1"], ["3/5:5/2:1"], ["3/5:3/2:1", "2:5/2:20"], ["3/5:3/2:1", "2:5/2:10"]):
                t0 = time.time()
                mixed, guard = guard_j(None, None, om, terms=parse_terms(",".join(tm)))
                print(f"(J) omega {om}, state {','.join(tm)}: mixed {mp.nstr(mixed, 25)}, (5/4)<p1^2 + p2^2>/N + 2<1/r>/N "
                      f"{mp.nstr(guard, 25)}, difference {mp.nstr(mixed - guard, 3)}  ({time.time() - t0:.1f} s)", flush=True)
    elif sys.argv[1] == "terms":
        # terms A:B:X,A:B:X,... OMEGA KAPPA,...|- PARTNER,PARTNER,... [K,...]
        tm, om = parse_terms(sys.argv[2]), int(sys.argv[3])
        st = tuple(sys.argv[4].split(",")) if sys.argv[4] != "-" else ()
        oth = tuple(sys.argv[5].split(","))
        ks_ = tuple(sys.argv[6].split(",")) if len(sys.argv) > 6 else KS
        rows(None, None, om, st, ks_, terms=tm, others=oth)
    else:
        a_, b_, om = sys.argv[1], sys.argv[2], int(sys.argv[3])
        st = tuple(sys.argv[4].split(",")) if len(sys.argv) > 4 and sys.argv[4] != "-" else ()
        ks_ = tuple(sys.argv[5].split(",")) if len(sys.argv) > 5 else KS
        rows(a_, b_, om, st, ks_)
