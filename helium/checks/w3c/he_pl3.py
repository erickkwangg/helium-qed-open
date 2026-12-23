"""W3c run 16: P_L3(k) of helium 2³S (YPP18 `eq:PL3c`), the retardation correction, pointwise and in the direct form.

Blind to the lead (NOTES.md section 0). No integral over k and no value of E_L3 is formed here. Every number printed is an
estimate on a finite basis, except the identity checks, which are exact on the trial function psi up to the working
precision (DPS digits).

Definition (YPP18 = arXiv:1808.00806v3, source lines 306 to 324), atomic units, G = (E - H - k)^-1, L = L1 + L2:

    P_L3(k) = (k^2/10) [ 3 <T G T+> - (5/2k) <L^2> - 2 <W^j G P^j> ],
    T^ij = (p1^i r1^j + p2^i r2^j)^(2),   T+^ij = (r1^j p1^i + r2^j p2^i)^(2)   ((a^i b^j)^(2) symmetric traceless),
    W^j = sum_a p_a^i (2 delta^ij r_a^2 - r_a^i r_a^j),   P = p1 + p2.

On 2³S, psi = psi(r1, r2, r) with r = r12 is rotation invariant, so <L^2> = 0, T+ psi has total L = 2 (³Dᵉ) and W+ psi, P psi
are ³Pᵒ vectors. With u = psi_1/r1, w = psi_2/r2, q = psi_r/r (derivatives in r1, r2, r12), d = r1.r2,
grad1 psi = r1 (u + q) - r2 q and grad2 psi = r2 (w + q) - r1 q, so (derived in tests/test_w3c_he_pl3.py with SymPy on
Cartesian coordinates):

    T+ psi = -i sum_c P[t_c] h_c,   t_1 = r1^i r1^j, t_2 = r2^i r2^j, t_3 = r1^i r2^j + r2^i r1^j,
             h_1 = u + q,  h_2 = w + q,  h_3 = -q;
    W+ psi = -i (r1 A_W + r2 B_W),  A_W = r1^2 (u + q) + d q - 2 r2^2 q,  B_W = r2^2 (w + q) + d q - 2 r1^2 q;
    P psi  = -i (r1 u + r2 w) = -i v   (v as in he_pl2.py).

The factors -i cancel in every pairing. On R3c's exact ³Dᵉ basis (`helium/checks/r3c/de.py`, written before W3 started;
F_k = P[t_1] phi_k - P[t_2] phi~_k and G_k = P[t_3](phi_k - phi~_k)) and ³Pᵒ basis (`po.py`), with tau_k = <F_k| sum_c
P[t_c] h_c> = 2 sum_c Int C_{kind,c} phi_k h_c (C_ab = P[t_a]:P[t_b], de.CONTRACTIONS), omega_m = <F_m| r1 A_W + r2 B_W>
and b_m = <F_m| v> (po.b_vector):

    P_L3,N(k) = -(k^2/10) [ 3 tau^T (H_D - (E - k) S_D)^-1 tau - 2 omega^T (H_P - (E - k) S_P)^-1 b ] / <psi|psi>.

Large k (YPP18 `eq:PL3`): k P_L3 = G3 k^2 + F3 k + A3 + ...  Splitting G = -1/k - (E - H)/k^2 + (E - H) G (E - H)/k^2
exactly gives P_L3 = G3 k + F3 + R(k)/10 with

    G3 = -(3 ||T+ psi||^2 - 2 <W+ psi | P psi>) / (10 <psi|psi>)            (the definition; <L^2> = 0),
    F3 = -(3 <T+ psi|(E - H)|T+ psi> - 2 <W+ psi|(E - H)|P psi>) / (10 <psi|psi>).

YPP18 appendix C (source lines 872 to 885) prints G3 = (1/5) <p1^i (2 delta^ij r^2 - r^i r^j) p2^j> and F3 = <E - V - 1/(5r)>.
The first is checked here as an identity on psi (it needs no Schroedinger equation: the a = b terms of the k^2 coefficient
vanish for any state). On a basis, the same pairings with S^-1 in place of the exact ones (G3_N, F3_N) measure how well the
basis holds T+ psi and W+ psi; the direct form P_L3,N tends to G3_N k + F3_N at large k, not to the exact G3 k + F3.

Run:  python helium/checks/w3c/he_pl3.py OMEGA_D OMEGA_P [OMEGA_PSI [LADDER]]   (the checks and a few rows; writes nothing)
      python helium/checks/w3c/he_pl3.py split OMEGA_PSI LADDER|none OMEGA_D...  (how well the ³Dᵉ basis holds T+ psi's parts)
      python helium/checks/w3c/he_pl3.py split_p OMEGA_PSI LADDER|none OMEGA_P...  (the same for P psi and W+ psi in ³Pᵒ)
"""
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import he_pl2 as hp  # noqa: E402
import de  # noqa: E402
import lk_he  # noqa: E402
import po  # noqa: E402
from pe import mono  # noqa: E402

Q = flint.fmpq
DOT = hp.DOT                                      # d = r1 . r2
R1SQ, R2SQ, RSQ = mono(2, 0, 0), mono(0, 2, 0), mono(0, 0, 2)
R1R = hp.P1                                       # r1 . r_vec = r1^2 - d   (r_vec = r1 - r2)
R2R = hp.P2                                       # r2 . r_vec = d - r2^2


def channels(psi):
    """The channel functions of T+ psi, W+ psi and P psi (function dicts of he_pl2, fmpq coefficients)."""
    u = hp.clean(hp.fmulmono(hp.fd1(psi), mono(-1, 0, 0)))
    w = hp.clean(hp.fmulmono(hp.fd2(psi), mono(0, -1, 0)))
    q = hp.clean(hp.fmulmono(hp.fdr(psi), mono(0, 0, -1)))
    h1, h2, h3 = hp.clean(hp.fadd(u, q)), hp.clean(hp.fadd(w, q)), hp.fscale(q, -1)
    AW = hp.fadd(hp.fadd(hp.fmulmono(h1, R1SQ), hp.fmulmono(q, DOT)), hp.fmulmono(q, R2SQ), -2)
    BW = hp.fadd(hp.fadd(hp.fmulmono(h2, R2SQ), hp.fmulmono(q, DOT)), hp.fmulmono(q, R1SQ), -2)
    return {"u": u, "w": w, "q": q, "h1": h1, "h2": h2, "h3": h3, "AW": hp.clean(AW), "BW": hp.clean(BW)}


def vec_pair(A, B, X, Y):
    """Int (r1 A + r2 B) . (r1 X + r2 Y) / pi^2 for four function dicts."""
    return (hp.pair_integral(A, X, extra=R1SQ) + hp.pair_integral(A, Y, extra=DOT)
            + hp.pair_integral(B, X, extra=DOT) + hp.pair_integral(B, Y, extra=R2SQ))


def norm_T(ch):
    """||T+ psi||^2 / pi^2 = sum_cd Int C_cd h_c h_d."""
    h = {1: ch["h1"], 2: ch["h2"], 3: ch["h3"]}
    return sum(hp.pair_integral(h[c], h[d], extra=de.CONTRACTIONS[(c, d)]) for c in (1, 2, 3) for d in (1, 2, 3))


def pair_W(ch):
    """<W+ psi | P psi> / pi^2."""
    return vec_pair(ch["AW"], ch["BW"], ch["u"], ch["w"])


def g3_ypp(ch):
    """<p1^i (2 delta^ij r^2 - r^i r^j) p2^j> / pi^2 = Int grad1 psi . M . grad2 psi, M = 2 r^2 - r_vec r_vec."""
    a1, a2 = hp.fadd(ch["u"], ch["q"]), hp.fscale(ch["q"], -1)          # grad1 psi = r1 a1 + r2 a2
    b1, b2 = hp.fscale(ch["q"], -1), hp.fadd(ch["w"], ch["q"])          # grad2 psi = r1 b1 + r2 b2

    def M(x, y):        # x . M . y for x, y in {r1, r2}: 2 r^2 (x.y) - (x.r)(y.r)
        xy = {("1", "1"): R1SQ, ("1", "2"): DOT, ("2", "1"): DOT, ("2", "2"): R2SQ}[(x, y)]
        xr = {"1": R1R, "2": R2R}
        return _lin(_mulm(RSQ, xy, 2), _mulm(xr[x], xr[y], -1))
    tot = mp.mpf(0)
    for fa, x in ((a1, "1"), (a2, "2")):
        for fb, y in ((b1, "1"), (b2, "2")):
            tot += hp.pair_integral(fa, fb, extra=M(x, y))
    return tot


def _mulm(f, g, c):
    out = {}
    for k1, v1 in f.items():
        for k2, v2 in g.items():
            key = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            out[key] = out.get(key, Q(0)) + c * v1 * v2
    return out


def _lin(f, g):
    out = dict(f)
    for k, v in g.items():
        out[k] = out.get(k, Q(0)) + v
    return {k: v for k, v in out.items() if v != 0}


def tau_vector(dbasis, ch):
    """tau_k = <F_k | sum_c P[t_c] h_c> / pi^2 on R3c's ³Dᵉ basis [(kind, Primitive)]."""
    for c in (1, 2, 3):
        hp.register(f"h{c}", hp.clean(ch[f"h{c}"]))
    out = []
    for kind, prim in dbasis:
        f = hp.prim_fn(prim)
        out.append(2 * sum(hp.fast_integral(f, f"h{c}", extra=de.CONTRACTIONS[(kind, c)]) for c in (1, 2, 3)))
    return out


def omega_vector(pbasis, ch):
    """omega_m = <F_m | r1 A_W + r2 B_W> / pi^2 on R3c's ³Pᵒ basis (F_m = r1 phi_m - r2 phi~_m)."""
    hp.register("AW", ch["AW"])
    hp.register("BW", ch["BW"])
    out = []
    for prim in pbasis:
        A = hp.prim_fn(prim)
        B = hp.fscale(hp.prim_fn(prim.swapped()), -1)
        out.append(hp.fast_integral(A, "AW", extra=R1SQ) + hp.fast_integral(A, "BW", extra=DOT)
                   + hp.fast_integral(B, "AW", extra=DOT) + hp.fast_integral(B, "BW", extra=R2SQ))
    return out


def _arb(x):
    return flint.arb(mp.nstr(x, hp.DPS + 5)) if not isinstance(x, flint.fmpq) else flint.arb(x)


LADDERS = {"std": lk_he.STEEP, "dense": lk_he.STEEP_DENSE, "half": lk_he.STEEP_HALF}


def d_basis(omega, ladder=None, deg=None, pair=("5/2", "4/5")):
    """R3c's ³Dᵉ set: kind 1 in both orders of psi's pair and kind 3, full to omega; with a ladder, steep kind-1 pairs
    (kappa, 4/5) and (kappa, 5/2) with a <= 1, c <= 1, total degree <= deg (P[t_1] on the steep electron: the nuclear
    cusp of T+ psi, u ~ -2 psi / r1), as R3c's steep ³Pᵒ ladders (lk_he.basis_lk)."""
    fs = de.de_set(omega, pair[0], pair[1], kinds=(1, 3)) + de.de_set(omega, pair[1], pair[0], kinds=(1,))
    for kap in (LADDERS[ladder] if ladder else []):
        for other in ("4/5", "5/2"):
            fs += [(k, p) for (k, p) in de.de_set(deg, kap, other, kinds=(1,)) if p.a <= 1 and p.c <= 1]
    return fs


def p_basis(omega, ladder=None, deg=None, pair=("5/2", "4/5")):
    """R3c's ³Pᵒ set in both orders, full to omega; with a ladder, steep pairs (kappa, 4/5), (kappa, 5/2), a <= 1, c <= 1."""
    fs = po.po_set(omega, pair[0], pair[1]) + po.po_set(omega, pair[1], pair[0])
    for kap in (LADDERS[ladder] if ladder else []):
        for other in ("4/5", "5/2"):
            fs += po.po_set(deg, kap, other, max_a=1, max_c=1)
    return fs


class PL3:
    """P_L3,N(k) of 2³S in the direct form on d_basis(omega_d, ladder, omega_d - 1) and p_basis(omega_p, ladder, ...)."""

    def __init__(self, omega_psi, omega_d, omega_p, ladder=None, prec=320, verbose=False):
        mp.mp.dps = hp.DPS
        t0 = time.time()
        self.basis_psi, self.x, self.E = hp.solve_psi(omega_psi)
        self.psi, _, _, _ = hp.psi_functions(self.basis_psi, self.x)
        self.ch = channels(self.psi)
        self.norm = hp.psi_expect(self.psi, {(0, 0, 0): Q(1)})
        self.dbasis = d_basis(omega_d, ladder, omega_d - 1)
        self.pbasis = p_basis(omega_p, ladder, omega_p - 1)
        HD, SD = de.build_matrices(self.dbasis, 2)
        HP, SP = po.build_matrices(self.pbasis, 2, sign=-1, lam=1, upper_only=True)
        t1 = time.time()
        tau = tau_vector(self.dbasis, self.ch)
        om = omega_vector(self.pbasis, self.ch)
        b = po.b_vector(self.pbasis, self.basis_psi, self.x)
        t2 = time.time()
        flint.ctx.prec = prec
        self.HD, self.SD = flint.arb_mat(HD), flint.arb_mat(SD)
        self.HP, self.SP = flint.arb_mat(HP), flint.arb_mat(SP)
        self.tau = flint.arb_mat([[_arb(t)] for t in tau])
        self.om = flint.arb_mat([[_arb(t)] for t in om])
        self.b = flint.arb_mat([[_arb(t)] for t in b])
        self.Ea = flint.arb(mp.nstr(self.E, hp.DPS + 5))
        self.norma = _arb(self.norm)
        self.nd, self.np = len(self.dbasis), len(self.pbasis)
        self.seconds = (round(t1 - t0, 1), round(t2 - t1, 1))
        if verbose:
            print(f"N_D {self.nd}  N_P {self.np}  psi {len(self.basis_psi)}  E {mp.nstr(self.E, 20)}  seconds {self.seconds}")

    def parts(self, k):
        """(3 <T G T+>, -2 <W G P>) on the basis, each / <psi|psi>, at photon energy k."""
        k = flint.arb(k)
        MD = self.HD - (self.Ea - k) * self.SD
        MP = self.HP - (self.Ea - k) * self.SP
        t = -(self.tau.transpose() * MD.solve(self.tau))[0, 0] / self.norma
        w = -(self.om.transpose() * MP.solve(self.b))[0, 0] / self.norma
        return 3 * t, -2 * w

    def P(self, k):
        t, w = self.parts(k)
        return flint.arb(k) ** 2 / 10 * (t + w)

    def constants_N(self):
        """G3_N and F3_N: the exact pairings of G3 and F3 with S^-1 in place of the identity (basis projections)."""
        xt, xo, xb = self.SD.solve(self.tau), self.SP.solve(self.om), self.SP.solve(self.b)
        nt = (self.tau.transpose() * xt)[0, 0]
        nw = (self.om.transpose() * xb)[0, 0]
        g3 = -(3 * nt - 2 * nw) / (10 * self.norma)
        et = (xt.transpose() * (self.Ea * self.SD - self.HD) * xt)[0, 0]
        ew = (xo.transpose() * (self.Ea * self.SP - self.HP) * xb)[0, 0]
        f3 = -(3 * et - 2 * ew) / (10 * self.norma)
        self.f3_parts = (-3 * et / (10 * self.norma), 2 * ew / (10 * self.norma))     # the T and W parts of F3_N
        return g3, f3, nt / self.norma, nw / self.norma


def k0_identity(psi, norm, ch=None):
    """The two parts of the bracket at k = 0, (3 <T (E-H)^-1 T+>, -2 <W (E-H)^-1 P>) / <psi|psi>, for an exact eigenstate:
    T+ = (i/2) [H, P[t_1] + P[t_2]] and P = i [H, r1 + r2] give (E - H)^-1 T+ psi = -(i/2)(P[t_1] + P[t_2]) psi and
    (E - H)^-1 P psi = -i (r1 + r2) psi (one electron: -15/(2 Z^2) and 15/Z^2, NOTES.md section 6), so
    3 <T G(0) T+> = (3/2) sum_c Int h_c (C_c1 + C_c2) psi and -2 <W G(0) P> = -2 Int psi [A_W (r1^2 + d) + B_W (d + r2^2)].
    On the trial psi these hold up to its residual (H - E) psi; the rows at k = 0 should tend to them (a guard)."""
    ch = ch or channels(psi)
    h = {1: ch["h1"], 2: ch["h2"], 3: ch["h3"]}
    t0 = sum(hp.pair_integral(h[c], psi, extra=_lin(de.CONTRACTIONS[(c, 1)], de.CONTRACTIONS[(c, 2)]))
             for c in (1, 2, 3)) * mp.mpf(3) / 2
    w0 = -2 * (hp.pair_integral(ch["AW"], psi, extra=_lin(R1SQ, DOT)) + hp.pair_integral(ch["BW"], psi, extra=_lin(DOT, R2SQ)))
    return t0 / norm, w0 / norm


def exact_constants(psi, E, norm, ch=None):
    """G3 by the definition and by YPP18's appendix C, and YPP18's F3 = <E - V - 1/(5r)>, on psi (each / <psi|psi>)."""
    ch = ch or channels(psi)
    nt, nw = norm_T(ch), pair_W(ch)
    g3_def = -(3 * nt - 2 * nw) / (10 * norm)
    g3_y = g3_ypp(ch) / (5 * norm)
    inv_r = hp.psi_expect(psi, {(0, 0, -1): Q(1)}) / norm
    inv_r1 = hp.psi_expect(psi, {(-1, 0, 0): Q(1)}) / norm
    V = -2 * 2 * inv_r1 + inv_r
    f3_y = E - V - inv_r / 5
    return {"normT": nt / norm, "pairW": nw / norm, "G3_def": g3_def, "G3_ypp": g3_y, "F3_ypp": f3_y,
            "inv_r": inv_r, "inv_r1": inv_r1}


def split(omega_ds, omega_psi, ladder=None):
    """How well the ³Dᵉ basis holds the two parts of T+ psi: since t_1 + t_2 - t_3 = r_vec r_vec,
    T+ psi / (-i) = X_n + X_e with X_n = P[t_1] u + P[t_2] w (the nuclear part, u ~ -2 psi / r1 near r1 = 0) and
    X_e = P[r_vec r_vec] q (q = psi_r / r ~ 1/r term by term from psi's odd powers of r). Prints the exact norm and the
    basis's relative deficit 1 - ||Pi X||^2 / ||X||^2 of each, and of the sum."""
    mp.mp.dps = hp.DPS
    basis_psi, x, E = hp.solve_psi(omega_psi)
    psi, _, _, _ = hp.psi_functions(basis_psi, x)
    ch = channels(psi)
    pieces = {"X_n": {"h1": ch["u"], "h2": ch["w"], "h3": {}},
              "X_e": {"h1": ch["q"], "h2": ch["q"], "h3": hp.fscale(ch["q"], -1)},
              "sum": ch}
    norms = {name: norm_T(p) for name, p in pieces.items()}
    print(f"omega_psi {omega_psi}: exact ||X||^2/pi^2:", {k: mp.nstr(v, 15) for k, v in norms.items()})
    flint.ctx.prec = 320
    for om in omega_ds:
        dbasis = d_basis(om, ladder, om - 1)
        _, SD = de.build_matrices(dbasis, 2)
        S = flint.arb_mat(SD)
        line = f"  omega_D {om} ladder {ladder} N {len(dbasis)}:"
        for name, p in pieces.items():
            t = flint.arb_mat([[_arb(v)] for v in tau_vector(dbasis, p)])
            proj = (t.transpose() * S.solve(t))[0, 0]
            deficit = 1 - proj / _arb(norms[name])
            line += f"  {name} {deficit.str(4, radius=False)}"
        print(line)


def split_p(omega_ps, omega_psi, ladder=None):
    """How well the ³Pᵒ basis holds the two vectors of the W part: P psi / (-i) = v = r1 u + r2 w (with the nuclear cusp,
    u ~ -2 psi / r1) and W+ psi / (-i) = r1 A_W + r2 B_W. Prints each exact norm and the relative deficit
    1 - ||Pi X||^2 / ||X||^2 of its S-orthogonal projection on p_basis(omega, ladder, omega - 1)."""
    mp.mp.dps = hp.DPS
    basis_psi, x, E = hp.solve_psi(omega_psi)
    psi, _, _, _ = hp.psi_functions(basis_psi, x)
    ch = channels(psi)
    nv = vec_pair(ch["u"], ch["w"], ch["u"], ch["w"])
    ny = vec_pair(ch["AW"], ch["BW"], ch["AW"], ch["BW"])
    print(f"omega_psi {omega_psi}: exact ||v||^2/pi^2 {mp.nstr(nv, 15)}  ||W+psi||^2/pi^2 {mp.nstr(ny, 15)}")
    flint.ctx.prec = 320
    for om in omega_ps:
        pbasis = p_basis(om, ladder, om - 1)
        _, SP = po.build_matrices(pbasis, 2, sign=-1, lam=1, upper_only=True)
        S = flint.arb_mat(SP)
        b = flint.arb_mat([[_arb(t)] for t in po.b_vector(pbasis, basis_psi, x)])
        o = flint.arb_mat([[_arb(t)] for t in omega_vector(pbasis, ch)])
        dv = 1 - (b.transpose() * S.solve(b))[0, 0] / _arb(nv)
        dy = 1 - (o.transpose() * S.solve(o))[0, 0] / _arb(ny)
        print(f"  omega_P {om} ladder {ladder} N {len(pbasis)}:  v {dv.str(4, radius=False)}  W+psi {dy.str(4, radius=False)}")


def main(omega_d, omega_p, omega_psi, ladder=None):
    t0 = time.time()
    s = PL3(omega_psi, omega_d, omega_p, ladder=ladder, verbose=True)
    ex = exact_constants(s.psi, s.E, s.norm, s.ch)
    print(f"omega_psi {omega_psi}  omega_D {omega_d}  omega_P {omega_p}  ladder {ladder}")
    for key in ("normT", "pairW", "G3_def", "G3_ypp", "F3_ypp", "inv_r", "inv_r1"):
        print(f"  {key:7s} {mp.nstr(ex[key], 30)}")
    print("  G3_def - G3_ypp", mp.nstr(ex["G3_def"] - ex["G3_ypp"], 5))
    g3n, f3n, ntn, nwn = s.constants_N()
    print("  basis: ||T+psi||^2_N", ntn.str(20, radius=False), " <W+psi|Ppsi>_N", nwn.str(20, radius=False))
    print("  basis: G3_N", g3n.str(20, radius=False), "  F3_N", f3n.str(20, radius=False),
          "  (T part", s.f3_parts[0].str(12, radius=False) + ", W part", s.f3_parts[1].str(12, radius=False) + ")")
    t0x, w0x = k0_identity(s.psi, s.norm, s.ch)
    t0n, w0n = s.parts(0)
    print("  k = 0, eigenstate identity: 3<TG(0)T+>", mp.nstr(t0x, 16), " -2<WG(0)P>", mp.nstr(w0x, 16))
    print("  k = 0, basis:               3<TG(0)T+>", t0n.str(16, radius=False), " -2<WG(0)P>", w0n.str(16, radius=False))
    print("  k        P_L3,N(k)                3<TGT+>              -2<WGP>")
    for kk in ["0.01", "0.1", "0.5", "1", "4", "16", "64", "256"]:
        t, w = s.parts(kk)
        print(f"  {kk:6s} {s.P(kk).str(18, radius=False):>24s} {t.str(16, radius=False):>22s} {w.str(16, radius=False):>22s}")
    print(f"seconds {round(time.time() - t0, 1)}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "split":           # split OMEGA_PSI LADDER|none OMEGA_D...
        split([int(a) for a in sys.argv[4:]], int(sys.argv[2]), None if sys.argv[3] == "none" else sys.argv[3])
        sys.exit(0)
    if len(sys.argv) > 1 and sys.argv[1] == "split_p":         # split_p OMEGA_PSI LADDER|none OMEGA_P...
        split_p([int(a) for a in sys.argv[4:]], int(sys.argv[2]), None if sys.argv[3] == "none" else sys.argv[3])
        sys.exit(0)
    od = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    opp = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    ops = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    main(od, opp, ops, sys.argv[4] if len(sys.argv) > 4 else None)
