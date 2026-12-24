"""W3c (blind checker), run 36: the three intermediate-state channels of 2³P (³S, ³Pᵉ, ³Dᵉ) and their sources, for the
coming 2³P rules (NOTES.md section 49). No QED number, no rule, no integral over k.

Reference state: the shared 2³P state of task H3 (pstate.py), one Cartesian component j of the vector

    Phi^j = sum_f x_f Phi_f^j,   Phi_f^j = r1^j phi_f(1, 2) - r2^j phi_f(2, 1),   phi = r1^a r2^b r^c e^(-alpha r1 - beta r2).

P = -i grad, grad = grad1 + grad2. The tensor P^i Phi^j splits into L = 0, 1, 2 parts (YPP18 v3, subsection "Angular
decomposition"): Psi_0 = P . Phi (³S), Psi_1 = P x Phi (³Pᵉ), Psi_2^ij = P^i Phi^j + P^j Phi^i - (2/3) delta^ij P . Phi
(³Dᵉ). For any scalar operator G,

    sum_ij <P^i Phi^j|G|P^i Phi^j> = (1/3) <Psi_0|G|Psi_0> + (1/2) sum_k <Psi_1^k|G|Psi_1^k> + (1/4) sum_ij <Psi_2^ij|G|Psi_2^ij>,

the weights W_L = 1/3, 1/2, 1/4 (pure algebra of a rank-2 tensor: trace, antisymmetric part, symmetric traceless part).

Channel bases, all spatially antisymmetric (triplets); matrix elements summed over Cartesian components, divided by pi^2:
  ³S:  chi = phi(1, 2) - phi(2, 1)  (the shared solver.py basis; solver.py drops 2 pi^2, so its S and H are doubled here)
  ³Pᵉ: (r1 x r2)[phi(1, 2) + phi(2, 1)]  (R3c's pe.py with sign +1; written before W3 started)
  ³Dᵉ: P[t1] phi(1, 2) - P[t2] phi(2, 1) (kind 1) and P[t3][phi(1, 2) - phi(2, 1)] (kind 3), t1 = r1 r1, t2 = r2 r2,
       t3 = r1 r2 + r2 r1, P[.] the traceless part  (R3c's de.py; written before W3 started)

Sources, derived here (d = r1 . r2; in grad1 + grad2 acting on a function of r1, r2, r the r-derivatives cancel, so
grad phi = phi_1 r1/r1 + phi_2 r2/r2):
  velocity (the real factor of -i P; its phase drops out of every <Psi|G|Psi>):
    grad . (r1 phi) = 3 phi + r1 phi_1 + d phi_2/r2,        grad . (r2 phi) = 3 phi + r2 phi_2 + d phi_1/r1
    grad x (r1 phi) = (grad phi) x r1 = -(phi_2/r2)(r1 x r2), grad x (r2 phi) = (phi_1/r1)(r1 x r2)
    D : [grad (r1 phi) + its transpose] = D : {2 P[t1] phi_1/r1 + P[t3] phi_2/r2}   (D traceless symmetric)
    D : [grad (r2 phi) + its transpose] = D : {2 P[t2] phi_2/r2 + P[t3] phi_1/r1}
  length (R = r1 + r2 in place of grad):
    R . (r1 phi) = (r1^2 + d) phi,  R . (r2 phi) = (d + r2^2) phi;  R x (r1 phi) = -(r1 x r2) phi,  R x (r2 phi) = (r1 x r2) phi;
    D : {2 P[t1] + P[t3]} phi  and  D : {2 P[t2] + P[t3]} phi.
So for Phi_f: grad . Phi_f = D1(phi_f) - D2(phi~_f); grad x Phi_f = -(r1 x r2)[phi_f,2/r2 + phi~_f,1/r1]; the ³Dᵉ source is
sum_c P[t_c] s_c with s_1 = 2 phi_f,1/r1, s_2 = -2 phi~_f,2/r2, s_3 = phi_f,2/r2 - phi~_f,1/r1 (phi~ = phi(2, 1)). Each source
function is odd under exchange, like the channel functions, so <channel function|source> = 2 <its first half|source>.

Exact identities checked by `main` and tests/test_w3c_2p_channels.py (all in rational arithmetic):
  (I1) ³S: <chi|grad . Phi_f> = -<grad chi|Phi_f>, the latter from R3c's po.b_vector (an independent code path).
  (I2) sum_L W_L b_L^T S_L^-1 l_L = -3 N for any Phi whose length functions R (x) Phi lie in the channel spans
       (b velocity, l length, N = sum_j <Phi^j|Phi^j>): sum_ij <grad^i Phi^j|R^i Phi^j> = -3 N by parts. Tests the weights,
       the normalizations and every source together.
  (I3) For an exact eigenstate Phi0 of a Hamiltonian H0 (here the non-interacting 1s2p state, E0 = -Z^2/2 - Z^2/8):
       grad = -[H0, R] gives b_L = -(H0_L - E0 S_L) S_L^-1 l_L exactly, in each channel. Tests the sources against the
       channel matrices' one-body parts.

Run:  python helium/checks/w3c/he_2p_channels.py [omega ...]     (default: the exact checks, then the shared states 3 4 5)
      python helium/checks/w3c/he_2p_channels.py sabotage      (the identities with a source or a weight broken on purpose)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import de  # noqa: E402
import pe  # noqa: E402
import po  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pe import d1, d2, lin, mono, mul  # noqa: E402
from pstate import build_components_p, pstate_set  # noqa: E402
from solver import Primitive, build_matrices as s_build, hylleraas_set  # noqa: E402

Q = flint.fmpq
WEIGHTS = {"S": Q(1, 3), "Pe": Q(1, 2), "De": Q(1, 4)}
DOT = po.DOT                                   # r1 . r2
R1SQ = po.R1SQ                                 # r1^2
R2SQ = {(0, 2, 0): Q(1)}                       # r2^2


def _m(p):
    return mono(p.a, p.b, p.c)


# ------------------------------------------------------------------------------------------------------------------
# The source functions of one P-state primitive phi_f, as [(monomials, ket primitive)] (each times its ket's exponential)

def s_source(f, form):
    """grad . Phi_f (form 'vel') or R . Phi_f ('len'): [(monos, ket)], Phi_f = r1 phi_f - r2 phi~_f."""
    ft = f.swapped()
    if form == "vel":
        a1 = lin((3, _m(f)), (1, mul(mono(1, 0, 0), d1(_m(f), f.alpha))),
                 (1, mul(DOT, mul(mono(0, -1, 0), d2(_m(f), f.beta)))))
        a2 = lin((3, _m(ft)), (1, mul(mono(0, 1, 0), d2(_m(ft), ft.beta))),
                 (1, mul(DOT, mul(mono(-1, 0, 0), d1(_m(ft), ft.alpha)))))
    else:
        a1 = mul(lin((1, R1SQ), (1, DOT)), _m(f))
        a2 = mul(lin((1, DOT), (1, R2SQ)), _m(ft))
    return [(a1, f), (lin((-1, a2)), ft)]


def pe_source(f, form):
    """The scalar factor of (r1 x r2) in grad x Phi_f ('vel') or R x Phi_f ('len')."""
    ft = f.swapped()
    if form == "vel":
        c1 = mul(d2(_m(f), f.beta), mono(0, -1, 0))        # phi_f,2 / r2
        c2 = mul(d1(_m(ft), ft.alpha), mono(-1, 0, 0))     # phi~_f,1 / r1
    else:
        c1, c2 = _m(f), _m(ft)
    return [(lin((-1, c1)), f), (lin((-1, c2)), ft)]


def de_source(f, form):
    """{c: [(monos, ket)]}: the ³Dᵉ source sum_c P[t_c] s_c of Phi_f (normalized as D : Psi_2 = 2 D : grad Phi)."""
    ft = f.swapped()
    if form == "vel":
        p1 = mul(d1(_m(f), f.alpha), mono(-1, 0, 0))       # phi_f,1/r1
        p2 = mul(d2(_m(f), f.beta), mono(0, -1, 0))        # phi_f,2/r2
        q1 = mul(d1(_m(ft), ft.alpha), mono(-1, 0, 0))     # phi~_f,1/r1
        q2 = mul(d2(_m(ft), ft.beta), mono(0, -1, 0))      # phi~_f,2/r2
        return {1: [(lin((2, p1)), f)], 2: [(lin((-2, q2)), ft)], 3: [(p2, f), (lin((-1, q1)), ft)]}
    return {1: [(lin((2, _m(f))), f)], 2: [(lin((-2, _m(ft))), ft)], 3: [(_m(f), f), (lin((-1, _m(ft))), ft)]}


# ------------------------------------------------------------------------------------------------------------------
# Channel bases and matrices (divided by pi^2, summed over components)

def channel_basis(channel, omega, sets):
    out = []
    for al, be in sets:
        if channel == "S":
            out += hylleraas_set(omega, al, be, triplet=True)
        elif channel == "Pe":
            out += pe.pe_set(omega, al, be, +1)
        else:
            out += de.de_set(omega, al, be)
    return out


def _max_power(basis):
    return max((p.a + p.b + p.c) for p in (b[1] if isinstance(b, tuple) else b for b in basis))


def repulsion_matrix(channel, basis):
    """The matrix of 1/r (electron repulsion), divided by pi^2, in the channel's convention (for H0 = H - W)."""
    n = len(basis)
    W = flint.fmpq_mat(n, n)
    if channel == "S":
        el = po.Elements(_max_power(basis) + 2)
        for i, f in enumerate(basis):
            for j in range(i, n):
                g, gt = basis[j], basis[j].swapped()
                v = 2 * (el.integral(f, mono(g.a, g.b, g.c - 1), g) - el.integral(f, mono(gt.a, gt.b, gt.c - 1), gt))
                W[i, j] = W[j, i] = v
    elif channel == "Pe":
        el = pe.Elements(_max_power(basis) + 2)
        for i, f in enumerate(basis):
            for j in range(i, n):
                g, gt = basis[j], basis[j].swapped()
                v = 2 * (el.integral(f, mono(g.a, g.b, g.c - 1), g) + el.integral(f, mono(gt.a, gt.b, gt.c - 1), gt))
                W[i, j] = W[j, i] = v
    else:
        el = de.Elements(_max_power(basis) + 2)
        for i, (ka, f) in enumerate(basis):
            for j in range(i, n):
                kb, g = basis[j]
                gt = g.swapped()
                v = 2 * (el.integral(f, de.CONTRACTIONS[(ka, kb)], mono(g.a, g.b, g.c - 1), g)
                         - el.integral(f, de.CONTRACTIONS[(ka, de.PARTNER[kb])], mono(gt.a, gt.b, gt.c - 1), gt))
                W[i, j] = W[j, i] = v
    return W


def channel_matrices(channel, basis, Z=2, fast=True):
    """(H, S) as flint.fmpq_mat, divided by pi^2 and summed over components. Run 43: ³Pᵉ and ³Dᵉ by he_2p_fastmat's block
    products, equal to R3c's builds entry by entry (tests/test_w3c_2p_fastmat.py; NOTES.md section 56); fast=False gives
    R3c's builds."""
    if channel == "S":
        H, S = s_build(basis, Z, triplet=True)
        return 2 * H, 2 * S
    if fast:
        import he_2p_fastmat as fm
        return fm.pe_matrices(basis, Z, +1) if channel == "Pe" else fm.de_matrices(basis, Z)
    if channel == "Pe":
        return pe.build_matrices(basis, Z, +1)
    return de.build_matrices(basis, Z)


# ------------------------------------------------------------------------------------------------------------------
# Source matrices B[n, f] = <channel function n | source of Phi_f> / pi^2 (exact rationals)

def source_matrix(channel, basis, p_basis, form):
    mp = max(_max_power(basis), _max_power(p_basis)) + 4
    n, m = len(basis), len(p_basis)
    B = flint.fmpq_mat(n, m)
    if channel == "S":
        el = po.Elements(mp)
        srcs = [s_source(f, form) for f in p_basis]
        for i, g in enumerate(basis):
            for j, src in enumerate(srcs):
                B[i, j] = 2 * sum((el.integral(g, monos, ket) for monos, ket in src), Q(0))
    elif channel == "Pe":
        el = pe.Elements(mp)
        srcs = [pe_source(f, form) for f in p_basis]
        for i, g in enumerate(basis):
            for j, src in enumerate(srcs):
                B[i, j] = 2 * sum((el.integral(g, monos, ket) for monos, ket in src), Q(0))
    else:
        el = de.Elements(mp)
        srcs = [de_source(f, form) for f in p_basis]
        for i, (ka, g) in enumerate(basis):
            for j, src in enumerate(srcs):
                tot = Q(0)
                for c, parts in src.items():
                    for monos, ket in parts:
                        tot += el.integral(g, de.CONTRACTIONS[(ka, c)], monos, ket)
                B[i, j] = 2 * tot
    return B


def p_norm_matrix(p_basis):
    """N_fg = sum_j <Phi_f^j|Phi_g^j> / pi^2 = 6 S_pstate (pstate.py takes one component and drops 2 pi^2)."""
    return 6 * build_components_p(p_basis)[0]


def p_basis_of(omega, sets):
    out = []
    for al, be in sets:
        out += pstate_set(omega, al, be)
    return out


def _col(vals):
    return flint.fmpq_mat([[v] for v in vals])


# ------------------------------------------------------------------------------------------------------------------
# The exact identities

def identity_i1(chan_omega=2, p_omega=1, sets=((Fraction(3, 5), Fraction(2)),)):
    """(I1): max over (chi_m, Phi_f) of |<chi_m|grad . Phi_f> + <grad chi_m|Phi_f>| (exact; po.b_vector for the second)."""
    basis = channel_basis("S", chan_omega, sets)
    pb = p_basis_of(p_omega, sets)
    B = source_matrix("S", basis, pb, "vel")
    worst = Q(0)
    for i, g in enumerate(basis):
        bv = po.b_vector(pb, [g], [Q(1)], s_psi=-1)     # <Phi_f|grad chi_g> / pi^2, summed over components
        for j in range(len(pb)):
            worst = max(worst, abs(B[i, j] + bv[j]))
    return len(basis), len(pb), worst


def identity_i2(x, p_basis, chan):
    """(I2): sum_L W_L b_L^T S_L^-1 l_L + 3 N for the P state x (exact rationals) and channel bases chan[L] (which must
    contain the length functions). Returns (the sum, -3N, per-channel terms)."""
    xc = _col(x)
    N = (xc.transpose() * p_norm_matrix(p_basis) * xc)[0, 0]
    total, parts = Q(0), {}
    for L, basis in chan.items():
        _, S = channel_matrices(L, basis)
        b = source_matrix(L, basis, p_basis, "vel") * xc
        l_ = source_matrix(L, basis, p_basis, "len") * xc
        t = WEIGHTS[L] * (b.transpose() * S.solve(l_))[0, 0]
        parts[L] = t
        total += t
    return total, -3 * N, parts


def identity_i3(chan, Z=2):
    """(I3): the non-interacting 1s2p state Phi0 = r1 e^(-Z r1/2 - Z r2) - r2 e^(-Z r2/2 - Z r1) (one primitive, a = b = c = 0,
    alpha = Z/2, beta = Z), E0 = -Z^2/2 - Z^2/8. Returns {L: max |b_L + (H0_L - E0 S_L) S_L^-1 l_L|} (exact; must be 0)."""
    Z = Q(Z)
    p_basis = [Primitive(0, 0, 0, Z / 2, Z)]
    E0 = -Z * Z / 2 - Z * Z / 8
    xc = _col([Q(1)])
    out = {}
    for L, basis in chan.items():
        H, S = channel_matrices(L, basis, Z)
        H0 = H - repulsion_matrix(L, basis)
        b = source_matrix(L, basis, p_basis, "vel") * xc
        l_ = source_matrix(L, basis, p_basis, "len") * xc
        r = b + (H0 - E0 * S) * S.solve(l_)
        out[L] = max(abs(r[i, 0]) for i in range(r.nrows()))
    return out


def chan_for(p_omega, sets, extra=0, steep=(), others=("3/5", "2")):
    """Channel bases that contain the length functions of a P state on pstate_set(p_omega) with these exponent pairs:
    ³S needs powers up to p_omega + 2 (r1^2 and d), ³Pᵉ and ³Dᵉ up to p_omega. With steep = [kappa, ...] each channel also
    gets steep pairs (kappa, o), o in others, after R3c's lk_he.basis_lk: the steep electron's power <= 1, c <= 1, total
    degree <= p_omega - 1; for ³Dᵉ also kind 1 in the order (o, kappa) (its tensor sits on electron 1; kind 3 of
    (o, kappa) is kind 3 of (kappa, o) with a and b swapped, up to sign, so it is left out)."""
    chan = {"S": channel_basis("S", p_omega + 2 + extra, sets), "Pe": channel_basis("Pe", p_omega + extra, sets),
            "De": channel_basis("De", p_omega + extra, sets)}
    top = p_omega - 1
    for kap in steep:
        for o in others:
            chan["S"] += [f for f in channel_basis("S", top, [(kap, o)]) if f.a <= 1 and f.c <= 1]
            chan["Pe"] += [f for f in channel_basis("Pe", top, [(kap, o)]) if f.a <= 1 and f.c <= 1]
            chan["De"] += [(k, f) for k, f in channel_basis("De", top, [(kap, o)]) if f.a <= 1 and f.c <= 1]
            chan["De"] += [(k, f) for k, f in channel_basis("De", top, [(o, kap)]) if k == 1 and f.b <= 1 and f.c <= 1]
    return chan


# ------------------------------------------------------------------------------------------------------------------
# On the shared 2³P states: the k = 0 guard per channel and the length-velocity check on channel eigenvectors

def shared_state_rows(omega, prec=384, extra=0):
    """For the shared 2³P state at omega (states.solve_state), on channel bases containing its length functions:
    per channel the k = 0 value of W_L <Psi_L|(E - H)^-1|Psi_L> / N from the solve, -W_L b^T (H - E S)^-1 b / N, and the
    mixed form W_L b^T S^-1 l / N (equal for an exact state; their sum is -3 exactly, by (I2)); and for the channel's lowest
    eigenvector u (E_u its energy): (V + (E_u - E) L)/V with V = u^T b, L = u^T l, which tends to 0 with the 2³P state's
    residual only (the length functions lie in the span)."""
    from states import STATE_SETUPS, solve_state
    sets = STATE_SETUPS["2^3P"]["sets"]
    st = solve_state("2^3P", omega, prec=prec)
    pb = st.basis
    chan = chan_for(omega, sets, extra)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    rows = {}
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        N = 6 * st.s
        E = st.energy
        for L, basis in chan.items():
            t0 = time.time()
            H, S = channel_matrices(L, basis)
            Bv = source_matrix(L, basis, pb, "vel")
            Bl = source_matrix(L, basis, pb, "len")
            Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
            b = flint.arb_mat(Bv) * xa
            l_ = flint.arb_mat(Bl) * xa
            M = Ha - E * Sa
            solve0 = -WEIGHTS[L] * (b.transpose() * M.solve(b))[0, 0] / N
            mixed = WEIGHTS[L] * (b.transpose() * Sa.solve(l_))[0, 0] / N
            # lowest eigenvector of the channel by inverse iteration from the shift E_low
            from solver import lowest_eigenvalue
            shift = {"S": Fraction(-2176, 1000), "Pe": Fraction(-711, 1000), "De": Fraction(-2056, 1000)}[L]
            Eu, u = lowest_eigenvalue(H, S, shift, prec=prec)
            V = (u.transpose() * b)[0, 0]
            Lu = (u.transpose() * l_)[0, 0]
            rows[L] = dict(n=len(basis), solve0=solve0, mixed=mixed, Eu=Eu, V=V, L=Lu, rel=(V + (Eu - E) * Lu) / V,
                           sec=time.time() - t0)
    finally:
        flint.ctx.prec = old
    return st, rows


def main(omegas=(3, 4, 5)):
    t = time.time()
    n, m, worst = identity_i1()
    print(f"(I1) ³S velocity source against po.b_vector by parts: {n} x {m} pairs, max |difference| = {worst}"
          f"  ({time.time() - t:.1f} s)", flush=True)
    t = time.time()
    res = identity_i3({"S": channel_basis("S", 2, [(1, 2)]), "Pe": channel_basis("Pe", 1, [(1, 2)]),
                       "De": channel_basis("De", 1, [(1, 2)])})
    print(f"(I3) non-interacting 1s2p (Z = 2, E0 = -5/2): max |b + (H0 - E0 S) S^-1 l| per channel: "
          + ", ".join(f"{L} {v}" for L, v in res.items()) + f"  ({time.time() - t:.1f} s)", flush=True)
    t = time.time()
    sets = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]
    pb = p_basis_of(1, sets)
    x = [Q(k % 5 - 2, k % 3 + 1) for k in range(len(pb))]
    total, target, parts = identity_i2(x, pb, chan_for(1, sets))
    print(f"(I2) sum_L W_L b^T S^-1 l on a P state at omega 1 ({len(pb)} functions, fixed rational x): {total}; "
          f"-3N = {target}; difference {total - target}  ({time.time() - t:.1f} s)", flush=True)
    for L, v in parts.items():
        print(f"     {L}: {float(v.p) / float(v.q):.12f}")
    for om in omegas:
        t = time.time()
        st, rows = shared_state_rows(om)
        print(f"(R) shared 2³P at omega {om} (N_P {len(st.basis)}, E = {st.energy.str(15)}):", flush=True)
        tot_s = sum((r["solve0"] for r in rows.values()), flint.arb(0))
        tot_m = sum((r["mixed"] for r in rows.values()), flint.arb(0))
        for L, r in rows.items():
            print(f"    {L:2s} (N {r['n']}): k = 0 solve {r['solve0'].str(12)}  mixed {r['mixed'].str(12)}  "
                  f"difference {(r['solve0'] - r['mixed']).str(3)};  lowest state E_u = {r['Eu'].str(12)}, "
                  f"(V + (E_u - E) L)/V = {r['rel'].str(3)}  ({r['sec']:.1f} s)", flush=True)
        print(f"    sum: solve {tot_s.str(12)}, mixed {tot_m.str(15)} (exactly -3 by (I2)), solve + 3 = {(tot_s + 3).str(3)}"
              f"  ({time.time() - t:.1f} s)", flush=True)


def sabotage():
    """The exact identities with a source or a weight broken on purpose (each must then fail): (I3) with the ³Dᵉ velocity
    source's s_3 doubled and with the sign of the ³Pᵉ velocity source's exchange half flipped; (I2) with W_Pe = 1/3."""
    global de_source, pe_source
    chan = {"S": channel_basis("S", 2, [(1, 2)]), "Pe": channel_basis("Pe", 1, [(1, 2)]),
            "De": channel_basis("De", 1, [(1, 2)])}
    good_de, good_pe = de_source, pe_source

    def bad_de(f, form):
        d = good_de(f, form)
        if form == "vel":
            d[3] = [(lin((2, m)), k) for m, k in d[3]]
        return d

    def bad_pe(f, form):
        d = good_pe(f, form)
        if form == "vel":
            d = [d[0], (lin((-1, d[1][0])), d[1][1])]
        return d
    try:
        de_source = bad_de
        print(f"(S1) (I3) with the ³Dᵉ source's s_3 doubled: {identity_i3({'De': chan['De']})['De']}")
        de_source = good_de
        pe_source = bad_pe
        print(f"(S2) (I3) with the ³Pᵉ source's exchange half of opposite sign: {identity_i3({'Pe': chan['Pe']})['Pe']}")
    finally:
        de_source, pe_source = good_de, good_pe
    sets = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]
    pb = p_basis_of(1, sets)
    x = [Q(k % 5 - 2, k % 3 + 1) for k in range(len(pb))]
    old = WEIGHTS["Pe"]
    try:
        WEIGHTS["Pe"] = Q(1, 3)
        total, target, _ = identity_i2(x, pb, chan_for(1, sets))
        d = total - target
        print(f"(S3) (I2) with W_Pe = 1/3: difference {float(d.p) / float(d.q):.6f}")
    finally:
        WEIGHTS["Pe"] = old


if __name__ == "__main__":
    if sys.argv[1:] == ["sabotage"]:
        sabotage()
    else:
        args = [int(a) for a in sys.argv[1:]]
        main(tuple(args) if args else (3, 4, 5))
