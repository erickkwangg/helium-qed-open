"""W3c (blind checker), run 50: the weights of P_L3's T+ part for 2³P tested end to end on run 46's odd-channel sources,
by an exact by-parts identity (NOTES.md section 63). Model bases and the shared 2³P states; no QED number, no rule, no
integral over k.

ypp18_eq30.py (C) gives, for the traceless tensor X^ij Phi^k of eq:PL3c's first term (velocity form, run 46's tplus_half),
sum_ijk X X' = X3.X3' + (2/3) Z.Z' + (3/5) Y.Y', so P_L3^sym = (3k^2/10) sum_L w_L <T_L|G_L|T_L>/N with w = 3/5, 2/3, 1 on
(Y in ³Pᵒ, Z in ³Dᵒ, X3 in ³Fᵒ). ypp18_eq30.py (F) proves pointwise, with Q^ij = sum_a (r_a^i r_a^j)^(2) the length form,

    2 sum_ijk (X^ij Phi^k)(Q^ij Phi^k) + (10/3)(r1^2 + r2^2) Phi.Phi = sum_a d_a^i [Q^ij r_a^j Phi.Phi],

so, by parts, for P-state primitives f, g:

    C + C^T = -(10/3) M,   C = sum_L w_L B_L[vel]^T S_L^-1 B_L[len],   M_fg = sum_j <Phi_f^j|(r1^2 + r2^2)|Phi_g^j>/pi^2,

exact, every entry, when the channel bases contain the length functions Q (x) Phi_g (t_chan). B_L are he_2p_odd's
sources (source_matrix for ³Dᵒ and ³Fᵒ, po_source_vector for ³Pᵒ on R3c's po basis), S_L its matrices, M he_2p_w's
r2sum_matrix (pstate.py). The identity ties the three channels together through the weights, which run 46's (O4) (each
channel alone) does not. On a shared state x it reads x^T C x / N = -(5/3) <r1^2 + r2^2>.

(T0p) po_self_pole: the ³Pᵒ channel holds the 2³P state's own space; <Phi|Y_vel(Phi)> = 0 for every real Phi, and the
channel's lowest level, a little below E on the larger basis, puts a pole at a small k_p = E - E_low with a small residue.

Run:  python helium/checks/w3c/he_2p_t0.py [omega ...]   ((T0) on two model bases, each weight changed by 10 %, then (T0p)
                                                          and the mixed form on the shared 2³P states at these omega)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import he_2p_odd as odd  # noqa: E402
import he_2p_w as hw  # noqa: E402
import po  # noqa: E402
from integrals import to_fmpq  # noqa: E402

Q = flint.fmpq
TWEIGHTS = {"Po": Q(3, 5), "Do": Q(2, 3), "Fo": Q(1)}


def t_chan(p_omega, sets, steep=(), others=("3/5", "2"), steep_max_c=1, steep_both=False):
    """Odd channel bases that contain the length functions of a P state on pstate_set(p_omega) with these pairs: ³Fᵒ and
    ³Dᵒ by he_2p_odd.odd_set at p_omega, ³Pᵒ by po.po_set at p_omega + 2 (r1^2, r2^2 and d), each pair in both orders.

    Run 52: with steep = [kappa, ...] each channel also gets steep pairs (kappa, o), o in others, as he_2p_channels.chan_for
    does for the even channels: total degree <= p_omega - 1, the steep electron's power a <= 1 and c <= 1 (every kind of
    ³Fᵒ and ³Dᵒ, with the tensor's first factor on the steep electron); for ³Pᵒ also the order (o, kappa) with b <= 1,
    c <= 1 (the vector on the other electron, the steep one in an s-like state, as R3c's lk_he labels ending in x).
    Supersets of the bases above, so they still hold the length functions and (T0) stays exact on them.

    Run 54: steep_max_c (default 1, the bases above) raises the bound on c for the steep functions of ³Fᵒ and ³Dᵒ only,
    and steep_both (default False) adds to them the order (o, kappa) with b <= 1, the steep electron the second one
    (trials of NOTES.md section 67)."""
    pairs = []
    for al, be in sets:
        al, be = to_fmpq(al), to_fmpq(be)
        pairs.append((al, be))
        if al != be:
            pairs.append((be, al))
    chan = {"Po": [], "Do": [], "Fo": []}
    for al, be in pairs:
        chan["Fo"] += odd.odd_set("Fo", p_omega, al, be)
        chan["Do"] += odd.odd_set("Do", p_omega, al, be)
        chan["Po"] += po.po_set(p_omega + 2, al, be)
    top = p_omega - 1
    for kap in steep:
        for o in others:
            chan["Fo"] += [(k, f) for k, f in odd.odd_set("Fo", top, kap, o) if f.a <= 1 and f.c <= steep_max_c]
            chan["Do"] += [(k, f) for k, f in odd.odd_set("Do", top, kap, o) if f.a <= 1 and f.c <= steep_max_c]
            if steep_both:
                for L in ("Fo", "Do"):
                    chan[L] += [(k, f) for k, f in odd.odd_set(L, top, o, kap) if f.b <= 1 and f.c <= steep_max_c]
            chan["Po"] += po.po_set(top, kap, o, max_a=1, max_c=1)
            chan["Po"] += [f for f in po.po_set(top, o, kap, max_c=1) if f.b <= 1]
    return chan


def channel_terms(p_basis, chan):
    """{L: (S, B_vel, B_len)} as exact matrices."""
    out = {}
    n = len(p_basis)
    for L, basis in chan.items():
        if L == "Po":
            _, S = po.build_matrices(basis, 2, sign=-1)
            Bv, Bl = flint.fmpq_mat(len(basis), n), flint.fmpq_mat(len(basis), n)
            for j, f in enumerate(p_basis):
                cv, cl = odd.po_source_vector(basis, f, "vel"), odd.po_source_vector(basis, f, "len")
                for i in range(len(basis)):
                    Bv[i, j], Bl[i, j] = cv[i, 0], cl[i, 0]
        else:
            _, S = odd.fast_matrices(L, basis, 2)
            Bv, Bl = odd.source_matrix(L, basis, p_basis, "vel"), odd.source_matrix(L, basis, p_basis, "len")
        out[L] = (S, Bv, Bl)
    return out


def identity_t0(p_basis, chan, weights=None, terms=None):
    """(T0): (max |(C + C^T + (10/3) M)_fg|, max |M_fg|)."""
    w = TWEIGHTS if weights is None else weights
    terms = channel_terms(p_basis, chan) if terms is None else terms
    n = len(p_basis)
    C = flint.fmpq_mat(n, n)
    for L, (S, Bv, Bl) in terms.items():
        C += w[L] * (Bv.transpose() * S.solve(Bl))
    M = hw.r2sum_matrix(p_basis)
    R = C + C.transpose() + Q(10, 3) * M
    return (max(abs(R[i, j]) for i in range(n) for j in range(n)), max(abs(M[i, j]) for i in range(n) for j in range(n)))


def shared_state_t0(omega, prec=384):
    """(T0) on the shared 2³P state at omega: per channel w_L b_vel^T S^-1 l / N (arb), their sum, -(5/3) <r1^2 + r2^2>."""
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=prec)
    chan = t_chan(omega, STATE_SETUPS["2^3P"]["sets"])
    terms = channel_terms(st.basis, chan)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        N = 6 * st.s
        rows, tot = {}, flint.arb(0)
        for L, (S, Bv, Bl) in terms.items():
            b, l_ = flint.arb_mat(Bv) * xa, flint.arb_mat(Bl) * xa
            v = TWEIGHTS[L] * (b.transpose() * flint.arb_mat(S).solve(l_))[0, 0] / N
            rows[L] = (len(chan[L]), v)
            tot += v
        target = -flint.arb(5) / 3 * (xa.transpose() * flint.arb_mat(hw.r2sum_matrix(st.basis)) * xa)[0, 0] / N
    finally:
        flint.ctx.prec = old
    return st, rows, tot, target


def po_self_pole(omega, prec=384, shift=Fraction(-2134, 1000)):
    """The ³Pᵒ channel's own state, on t_chan's po basis for the shared 2³P state at omega: (a) c_self = <Phi|Y_vel(Phi)>/N
    with Phi itself (its primitives are po functions), which vanishes for every real Phi (X^ij is antisymmetric as a real
    operator and symmetric in i, j); (b) the channel's lowest eigenvalue E_low (inverse iteration from shift), the pole's
    position k_p = E - E_low >= 0 and its residue w_Po c^2/N with c = s^T b_vel (s the S-normalized lowest eigenvector)."""
    from solver import lowest_eigenvalue
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=prec)
    basis = t_chan(omega, STATE_SETUPS["2^3P"]["sets"])["Po"]
    index = {(f.a, f.b, f.c, f.alpha, f.beta): i for i, f in enumerate(basis)}
    H, S = po.build_matrices(basis, 2, sign=-1)
    Bv = flint.fmpq_mat(len(basis), len(st.basis))
    for j, f in enumerate(st.basis):
        cv = odd.po_source_vector(basis, f, "vel")
        for i in range(len(basis)):
            Bv[i, j] = cv[i, 0]
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        N = 6 * st.s
        b = flint.arb_mat(Bv) * xa
        emb = flint.arb_mat(len(basis), 1)
        for v, f in zip(st.x, st.basis):
            emb[index[(f.a, f.b, f.c, f.alpha, f.beta)], 0] += v
        c_self = (emb.transpose() * b)[0, 0] / N
        Elow, u = lowest_eigenvalue(H, S, shift, prec=prec)
        Sa = flint.arb_mat(S)
        sv = u * (1 / (u.transpose() * Sa * u)[0, 0].sqrt())
        c = (sv.transpose() * b)[0, 0]
        overlap = (sv.transpose() * Sa * emb)[0, 0] / N.sqrt()
    finally:
        flint.ctx.prec = old
    return dict(n=len(basis), E=st.energy, Elow=Elow, kp=st.energy - Elow, c_self=c_self, c=c,
                residue=TWEIGHTS["Po"] * c * c / N, overlap=overlap)


def main(argv=()):
    for om, sets in ((1, hw.SETS), (2, [(Fraction(1), Fraction(2))])):
        t = time.time()
        pb, ch = hc.p_basis_of(om, sets), t_chan(om, sets)
        worst, m = identity_t0(pb, ch)
        print(f"(T0) omega {om}: {len(pb)} P primitives; channels " + ", ".join(f"{L} {len(b)}" for L, b in ch.items())
              + f"; max |C + C^T + (10/3) M| = {worst} (max |M| = {float(m.p) / float(m.q):.6g})  ({time.time() - t:.1f} s)",
              flush=True)
        if worst != 0:
            raise AssertionError("(T0) fails")
    pb, ch = hc.p_basis_of(1, hw.SETS), t_chan(1, hw.SETS)
    terms = channel_terms(pb, ch)
    for L in ("Po", "Do", "Fo"):
        bad = dict(TWEIGHTS)
        bad[L] = TWEIGHTS[L] * Q(11, 10)
        worst, _ = identity_t0(pb, ch, bad, terms)
        print(f"(T0) sabotage, weight of {L} times 11/10: max residual {float(worst.p) / float(worst.q):.3g} "
              f"({'caught' if worst != 0 else 'NOT CAUGHT'})", flush=True)
        if worst == 0:
            raise AssertionError("sabotage not caught")
    for om in [int(a) for a in argv if a.isdigit()]:
        t = time.time()
        r = po_self_pole(om)
        print(f"(T0p) ³Pᵒ own state, shared 2³P at omega {om} (po basis {r['n']}): <Phi|Y_vel(Phi)>/N = {r['c_self'].str(3)}; "
              f"E_low = {r['Elow'].str(15)} (E = {r['E'].str(15)}), pole at k_p = E - E_low = {r['kp'].str(5)}, "
              f"c = s^T b = {r['c'].str(5)}, residue w_Po c^2/N = {r['residue'].str(5)}, <s|Phi>/sqrt(N) = "
              f"{r['overlap'].str(12)}  ({time.time() - t:.1f} s)", flush=True)
        t = time.time()
        st, rows, tot, target = shared_state_t0(om)
        print(f"(T0) shared 2³P at omega {om} (N_P {len(st.basis)}): " + ", ".join(
            f"{L} (N {n}) {v.str(12)}" for L, (n, v) in rows.items()) + f"; sum {tot.str(15)}; -(5/3)<r1^2 + r2^2> = "
            f"{target.str(15)}; difference {(tot - target).str(3)}  ({time.time() - t:.1f} s)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
