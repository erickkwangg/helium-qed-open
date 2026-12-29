#!/usr/bin/env python3
"""Task W5, run 6: the source vectors and plain second-order sums of the Q_B and Q_C spin rows of PYP21
Table 3 for helium 2^3P (a tool; every number from it is an **estimate**: double-precision quadrature).

    python helium/w5/ps_sources.py trial --omega 4 --omega-d 3 --n 8       # one small row, printed

What is computed. Part 1 of stage D9 (d9_spin_traces.py) and part 2b (d9_row_split.py) give, for the
Q_B and Q_C parts of E_SE^sec of a triplet centroid,

    (1/pi) { (2/3) sum_ji <Q'_B^j Psi^i|G'|Q_B^j Psi^i> + (1/3) sum_ji <Q'_C^j Psi^i|G|Q_C^j Psi^i> },

normalized as sum_i <Psi^i|Psi^i> = 1, and each row of Table 3 is this traced sum restricted to one
multiplet of intermediate states, times the same factor (2/3 or 1/3)/pi (d9_row_split_output.txt:
"derived prefactor" = f_term / ratio, and the row's contraction is ratio x the traced part). So

    row 3P^o(Q_B) = (2/(3 pi)) T_P^B,   row 3D^o(Q_B) = (2/(3 pi)) T_D^B,
    row 1P^o(Q_C) = (1/(3 pi)) T_P^C,   row 1D^o(Q_C) = (1/(3 pi)) T_D^C,

with T_X the traced sum restricted to family X. The operators (so1_spin_rows.operator_vectors: R3's Q_B,
Q_C and our D9 part 2a's Q'_B, Q'_C) act as Q Psi^i = -i F^{.i}, F real, with

    F^{ji} = [ nuclear (r1 x grad1 Psi^i / r1^3 + sign2 r2 x grad2 Psi^i / r2^3)
               + ee (r x (grad1 - sign2 grad2) Psi^i) / r^3 ]^j,          r = r1 - r2,

sign2 = +1 for Q_B (spin triplet intermediate states) and -1 for Q_C (spin singlet), as in R3's
spin_second_order._vector_on_primitive. The two factors -i and +i cancel in <Q'Psi|n><n|QPsi>. Each
operator is a sum of two unit operators (nuclear 1, ee 0: "N"; nuclear 0, ee 1: "E"), so each family
is computed once for each pair of units and the rows follow bilinearly.

The 3 x 3 tensor F^{ji} splits into its trace (zero: an SO(3)-invariant function of two vectors is even
under parity, and this one would be odd; in the quadrature's frame, r1 along z and r2 in the xz plane, every
term of it is zero, so it is recorded but tests nothing: corrected in run 6's record, NOTES 15h), its
antisymmetric part, the vector
a^k = (1/2) eps^{kji} F^{ji} with sum_ji A'^{ji} A^{ji} = 2 a'.a (the L = 1 part: P^o families), and its
symmetric traceless part S^{ji} (L = 2: D^o families). Families and their exact matrices:

    3P^o   the 2^3P basis itself (pstate.py; r1^k phi - r2^k phi~; one component stored); 2^3P excluded
           by R3's rank-one term (sh1_shr.gram)
    1P^o   the same primitives, singlet sign (singlet_p.py; r1^k phi + r2^k phi~; one component stored)
    3D^o   W3's odd_states 'n1' (T_n1 phi + T_n2 phi~; all nine components summed), on the state's pairs
    1D^o   the same, singlet sign (singlet_odd.py, sigma = +1: T_n1 phi - T_n2 phi~)

A source vector is s_N = sum_components <B_N|source>/(2 pi^2) (the solver's convention), summed by
quadrature (ea_prime.log_rule) as el3_p_sym._project does, with the exchange sign of the family. Then,
with s_ref = x^T S x of one component of the state (so sum_i <Psi^i|Psi^i> = 2 pi^2 x 3 s_ref):

    T_P = (2/9) s'^T (E S - H)^-1 s / s_ref    (one-component matrices; for 3P^o the reduced form)
    T_D = (1/3) s'^T (E S - H)^-1 s / s_ref    (nine-component matrices)

Checks built in (no published number is used): the quadrature
gives the state's exact norm; for 3P^o, the source vector by a second route, by Hermiticity
(<B|F[Psi]> = -<F[B]|Psi>, with the operator acting on the basis functions, second_order.basis_fields),
which tests the cross products, the index order and the antisymmetric part.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))
import ea_prime as ep  # noqa: E402
import el3_p_sym as eps  # noqa: E402
import odd_states as od  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import sh1_shr as sh  # noqa: E402
import singlet_odd  # noqa: E402
import singlet_p  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

TWO_PI2 = 2 * math.pi**2
Z = 2.0
EPS = np.zeros((3, 3, 3))
for _i, _j, _k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[_i, _j, _k], EPS[_i, _k, _j] = 1.0, -1.0
# operator family -> (sign2, exchange sign of the intermediate states: -1 triplet, +1 singlet)
FAMILY_SIGN = {"B": (1, -1), "C": (-1, 1)}
UNITS = ("N", "E")
STATE_PAIRS = (("3/5", "2"), ("5/2", "5/2"))          # states.STATE_SETUPS['2^3P'] sets, as strings


def unit_tensors(grad, x1, x2, xr, r1, r2, r12, sign2):
    """F^{ji} (n, 3, 3) of the two unit operators of a family: 'N' = r1 x grad1/r1^3 + sign2 r2 x grad2/r2^3,
    'E' = r x (grad1 - sign2 grad2)/r^3. grad: (n, i, 6) from hessian.cartesian_derivatives."""
    g1, g2 = grad[:, :, :3], grad[:, :, 3:]
    c1 = np.cross(x1[:, None, :], g1)                    # (n, i, j)
    c2 = np.cross(x2[:, None, :], g2)
    ce = np.cross(xr[:, None, :], g1 - sign2 * g2)
    n_op = c1 / r1[:, None, None] ** 3 + sign2 * c2 / r2[:, None, None] ** 3
    e_op = ce / r12[:, None, None] ** 3
    return {"N": n_op.transpose(0, 2, 1), "E": e_op.transpose(0, 2, 1)}   # index order (n, j, i)


def split(F):
    """trace (n,), vector a^k = (1/2) eps^{kji} F^{ji} (n, 3), symmetric traceless part (n, 9)."""
    tr = np.einsum("njj->n", F)
    a = 0.5 * np.einsum("kji,nji->nk", EPS, F)
    S = 0.5 * (F + F.transpose(0, 2, 1)) - tr[:, None, None] * np.eye(3)[None] / 3
    return tr, a, S.reshape(F.shape[0], 9)


def project(basis, x1, x2, phi, phit, src, w, sigma):
    """sum over points of w sum_c B_N^c src^c for every basis function, with B = T_K phi + sigma SIGN[K]
    T_Kbar phi~ (sigma = -1 triplet, as el3_p_sym._project; +1 singlet, as singlet_odd.py)."""
    kinds = sorted({k for k, _ in basis})
    out = np.zeros(len(basis))
    for k in kinds:
        kb, sign = eps.PARTNER[k]
        qa = w * np.einsum("nc,nc->n", eps.tensor_at(k, x1, x2), src)
        qb = sigma * sign * w * np.einsum("nc,nc->n", eps.tensor_at(kb, x1, x2), src)
        cols = [i for i, (kk, _) in enumerate(basis) if kk == k]
        out[cols] = qa @ phi[:, cols] + qb @ phit[:, cols]
    return out


def d_basis(omega_d, pairs=STATE_PAIRS):
    """The D^o basis: odd_states kind 'n1' on the state's exponent pairs, both orders, a + b + c <= omega_d."""
    return eps.family_basis("Do", omega_d, pairs=pairs)


def source_vectors(st, dbasis, n=8, chunk=1500, hermiticity=True, log=print):
    """Source vectors of the unit operators on the four families, the Hermiticity route for 3P^o (if asked;
    it is the costly part), and the checks. All vectors are sums over components divided by 2 pi^2."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    pbasis = [("1", f) for f in st.basis]
    N, M = len(pbasis), len(dbasis)
    vec = {(fam, part, u): np.zeros(N if part == "P" else M) for fam in FAMILY_SIGN for part in ("P", "D")
           for u in UNITS}
    herm = {u: np.zeros(N) for u in UNITS}             # 3P^o by Hermiticity (family B)
    sums = {"norm": 0.0, "trace_max": 0.0, "F_max": 0.0}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / TWO_PI2
        psi, grad, _ = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        sums["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        phi, phit = eps.primitives_at([f for _, f in pbasis], a1, a2, a)
        dphi, dphit = eps.primitives_at([f for _, f in dbasis], a1, a2, a)
        for fam, (sign2, sigma) in FAMILY_SIGN.items():
            F = unit_tensors(grad, x1, x2, xr, a1, a2, a, sign2)
            for u in UNITS:
                tr, av, Sv = split(F[u])
                sums["trace_max"] = max(sums["trace_max"], float(np.max(np.abs(tr))))
                sums["F_max"] = max(sums["F_max"], float(np.max(np.abs(F[u]))))
                vec[(fam, "P", u)] += project(pbasis, x1, x2, phi, phit, av, ww, sigma)
                vec[(fam, "D", u)] += project(dbasis, x1, x2, dphi, dphit, Sv, ww, sigma)
        if not hermiticity:
            continue
        # Hermiticity route for 3P^o (family B): <B^k|a^k> = (1/2) eps^{kji} <B^k|F^j[Psi^i]>
        #   = -(1/2) eps^{kji} <F^j[B^k]|Psi^i>, with F[B] from the basis functions' gradients
        val, g1, g2, _, _ = so.basis_fields(st.basis, "P", a1, a2, a)      # (n, N, k), (n, N, k, 3)
        gb = np.concatenate([g1, g2], axis=3)                               # (n, N, k, 6)
        for u in UNITS:
            Fb = unit_tensors(gb.reshape(-1, 3, 6), np.repeat(x1, N, 0), np.repeat(x2, N, 0),
                              np.repeat(xr, N, 0), np.repeat(a1, N), np.repeat(a2, N), np.repeat(a, N), 1)[u]
            Fb = Fb.reshape(a1.size, N, 3, 3)                                # (n, N, j, k): F^j[B^k]
            herm[u] += -0.5 * np.einsum("kji,n,nNjk,ni->N", EPS, ww, Fb, psi)
    return vec, herm, sums


def _arb(v):
    return flint.arb(float(v))


def plain_form(S, H, energy, cols, prec=512):
    """cols_c^T (E S - H)^-1 cols_d (no state excluded), at prec bits; S, H fmpq_mat."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n, k = S.nrows(), len(cols)
        A = flint.arb_mat(S) * energy - flint.arb_mat(H)
        B = flint.arb_mat([[_arb(cols[j][i]) for j in range(k)] for i in range(n)])
        C = A.solve(B)
        G = B.transpose() * C
        return [[float(G[i, j].mid()) for j in range(k)] for i in range(k)]
    finally:
        flint.ctx.prec = old


def _with_noise(cols, noise_eps, seed):
    """The columns, then one perturbed copy of each: every component times 1 + noise_eps x (standard normal)."""
    rng = np.random.default_rng(seed)
    return list(cols) + [c * (1 + noise_eps * rng.standard_normal(c.size)) for c in cols]


def unit_forms(st, S, H, dbasis, vec, prec=512, noise_eps=1e-13, seed=20261229, log=print):
    """T_X(c, d) for the four families and the unit pairs, in the normalization sum_i <Psi^i|Psi^i> = 1, and
    the same forms with every component of both unit source vectors perturbed by noise_eps (key "T_noise")."""
    s_ref = float(st.s.mid())
    out = {}

    def blocks(G, scale):
        T = [[scale * G[i][j] for j in range(2)] for i in range(2)]
        Tn = [[scale * G[2 + i][2 + j] for j in range(2)] for i in range(2)]
        return T, Tn

    # 3P^o: reduced, by R3's rank-one term; columns per component (the sums over k divided by 3)
    cols = _with_noise([vec[("B", "P", u)] / 3 for u in UNITS], noise_eps, seed)
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols, prec=prec)
    T, Tn = blocks(G, 2.0)
    out["3Po"] = {"T": T, "T_noise": Tn, "first_order": means[:2], "ortho": ortho}
    # 1P^o: the singlet sign on the same primitives (one component stored)
    Ss, Ts, Vs, Ws = singlet_p.build_components_p_sigma(st.basis, 1)
    cols = _with_noise([vec[("C", "P", u)] for u in UNITS], noise_eps, seed + 1)
    Gs = plain_form(Ss, Ts - 2 * Vs + Ws, st.energy, cols, prec=prec)
    T, Tn = blocks(Gs, (2.0 / 9.0) / s_ref)
    out["1Po"] = {"T": T, "T_noise": Tn}
    # D^o families (nine components summed)
    for k, (fam, label) in enumerate((("B", "3Do"), ("C", "1Do"))):
        sigma = FAMILY_SIGN[fam][1]
        Sd, Td, Vd, Wd = singlet_odd.build_components_sigma(dbasis, sigma)
        cols = _with_noise([vec[(fam, "D", u)] for u in UNITS], noise_eps, seed + 2 + k)
        Gd = plain_form(Sd, Td - 2 * Vd + Wd, st.energy, cols, prec=prec)
        T, Tn = blocks(Gd, 1.0 / (3 * s_ref))
        out[label] = {"T": T, "T_noise": Tn}
    return out


def operator_coefficients():
    """(nuclear, ee) of Q_B, Q'_B, Q_C, Q'_C as floats, from so1_spin_rows.operator_vectors (R3's Q, D9's Q')."""
    import so1_spin_rows as so1
    return {name: tuple(float(c) for c in coeffs) for name, (_, coeffs) in so1.operator_vectors().items()}


ROW_FAMILY = (("3Po", "B", 2 / 3), ("3Do", "B", 2 / 3), ("1Po", "C", 1 / 3), ("1Do", "C", 1 / 3))


def rows_from_forms(forms):
    """The four rows (Table 3's labels, with the derived prefactors) and the diagonal forms, from T_X(c, d);
    "row_noise" is the row from the perturbed vectors."""
    q = operator_coefficients()

    def form(T, left, right):
        return sum(q[left][c] * q[right][d] * T[c][d] for c in range(2) for d in range(2))

    out = {}
    for label, fam, f in ROW_FAMILY:
        T, Tn = forms[label]["T"], forms[label]["T_noise"]
        qp, qq = f"Q'_{fam}", f"Q_{fam}"
        out[label] = {"row": f / math.pi * 0.5 * (form(T, qp, qq) + form(T, qq, qp)),
                      "row_noise": f / math.pi * 0.5 * (form(Tn, qp, qq) + form(Tn, qq, qp)),
                      "asymmetry": f / math.pi * (form(T, qp, qq) - form(T, qq, qp)),
                      "QQ": form(T, qq, qq), "QpQp": form(T, qp, qp), "QpQ": form(T, qp, qq)}
    return out


def row(omega, omega_d, n=8, chunk=1500, prec=512, hermiticity=True, noise_eps=1e-13, log=print):
    """One row of the rule: the state at omega, the D^o families at omega_d, quadrature order n."""
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    dbasis = d_basis(omega_d)
    t_m = time.time()
    vec, herm, sums = source_vectors(st, dbasis, n=n, chunk=chunk, hermiticity=hermiticity, log=log)
    t_q = time.time()
    forms = unit_forms(st, S, H, dbasis, vec, prec=prec, noise_eps=noise_eps)
    rows = rows_from_forms(forms)
    s_ref = float(st.s.mid())
    herm_scale = max(float(np.max(np.abs(vec[("B", "P", u)]))) for u in UNITS)
    herm_dev = (max(float(np.max(np.abs(herm[u] - vec[("B", "P", u)]))) for u in UNITS) if hermiticity
                else None)
    out = {
        "state": "2^3P", "omega": omega, "N": len(st.basis), "omega_d": omega_d, "N_d": len(dbasis),
        "E": st.energy.str(22, radius=False), "quadrature_n": n, "chunk": chunk, "rule": "log",
        "norm_ratio": sums["norm"] / (3 * s_ref), "trace_max": sums["trace_max"], "F_max": sums["F_max"],
        "hermiticity": hermiticity, "hermiticity_max_dev": herm_dev, "hermiticity_scale": herm_scale,
        "noise_eps": noise_eps,
        "forms": {k: {kk: vv for kk, vv in v.items()} for k, v in forms.items()},
        "rows": rows,
        "seconds_matrices": round(t_m - t0), "seconds_quadrature": round(t_q - t_m), "seconds": round(time.time() - t0),
    }
    log(f"  2^3P Omega {omega} (N {len(st.basis)}), D^o Omega {omega_d} (N {len(dbasis)}), order {n}: "
        + ", ".join(f"{k} {v['row']:.9f}" for k, v in rows.items())
        + f"; norm {out['norm_ratio'] - 1:.1e}, trace {sums['trace_max']:.1e}/{sums['F_max']:.1e}, "
          f"herm {herm_dev}/{herm_scale:.1e} ({out['seconds']} s)")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("trial")
    t.add_argument("--omega", type=int, default=4)
    t.add_argument("--omega-d", type=int, default=3)
    t.add_argument("--n", type=int, default=8)
    t.add_argument("--chunk", type=int, default=1500)
    t.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "trial":
        out = row(args.omega, args.omega_d, n=args.n, chunk=args.chunk)
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        else:
            print(json.dumps(out["rows"], indent=1))


if __name__ == "__main__":
    main()


# ------------------------------------------------------------------ the Q_D rows (run 6, rule PS2)
#
# Q_D^{ij} = (delta^{ij}/r^3 - 3 r^i r^j/r^5)/2 (r = r1 - r2) is multiplicative and symmetric traceless, so
# X^{ijk} = Q_D^{ij} Psi^k is symmetric and traceless in (i, j), and YPP18's identity `30` (W3's
# el3_p_sym.parts; el3_p_identity.rank3_norms) splits it as
#     sum_ijk X'^{ijk} X^{ijk} = (20/3) T1'.T1 + 6 T2':T2 + T3':T3,
# one term per family of intermediate states: 3P^o (T1; the 2^3P basis, 2^3P excluded), 3D^o (T2; 'n1') and
# 3F^o (T3; odd_states '111', '112'), all spin triplet. Each row of Table 3 with Q_D is labelled Q_D x Q_D
# under the prefactor of Q'_D x Q_D (d9_row_split.py), so with our normalization
#     row X = (1/(3 pi)) T_X,   T_X = factor_X <T_X part|G|T_X part> / sum_i <Psi^i|Psi^i>,
# and it enters E_SE^sec twice (Q'_D = 2 Q_D). Same conventions as above: one-component matrices for 3P^o
# (T_P = (20/3) x the reduced form of the per-component vectors), all components summed for 3D^o and 3F^o
# (T = factor s^T (E S - H)^-1 s / (3 s_ref)).

QD_FACTOR = {"3Po": 20.0 / 3.0, "3Do": 6.0, "3Fo": 1.0}


def qd_tensor(xr, r12):
    """Q_D^{ij} at the points, (n, 3, 3). The direction is xr/|xr|: where r12 is tiny (the log rule goes down
    to r12 ~ 1e-12), the frame's |xr| differs from r12 in its last digits, and xr/r12 would leave Q_D with a
    trace (found in the first trial: the split's rebuild error was 2.4e-3)."""
    rh = xr / np.linalg.norm(xr, axis=1)[:, None]
    return 0.5 * (np.eye(3)[None] - 3 * rh[:, :, None] * rh[:, None, :]) / r12[:, None, None] ** 3


def f_basis(omega_f, pairs=STATE_PAIRS):
    """The 3F^o basis: odd_states kinds '111' and '112' on the state's exponent pairs, both orders."""
    return eps.family_basis("Fo", omega_f, pairs=pairs)


def qd_source_vectors(st, dbasis, fbasis, n=8, chunk=1500):
    """Source vectors of X = Q_D Psi on the three triplet families (sums over components / 2 pi^2), the
    quadrature norm, and the largest error of the split X = rebuild(parts) (a check of the identity)."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    pbasis = [("1", f) for f in st.basis]
    vec = {"3Po": np.zeros(len(pbasis)), "3Do": np.zeros(len(dbasis)), "3Fo": np.zeros(len(fbasis))}
    sums = {"norm": 0.0, "split_error": 0.0}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / TWO_PI2
        psi, _, _ = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        sums["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        X = np.einsum("nij,nk->nijk", qd_tensor(xr, a), psi)
        T1, T2, T3 = eps.parts(X)
        err = np.max(np.abs(eps.rebuild(T1, T2, T3) - X)) / (1 + np.max(np.abs(X)))
        sums["split_error"] = max(sums["split_error"], float(err))
        npt = a1.size
        for label, basis, src in (("3Po", pbasis, T1), ("3Do", dbasis, T2.reshape(npt, 9)),
                                  ("3Fo", fbasis, T3.reshape(npt, 27))):
            phi, phit = eps.primitives_at([f for _, f in basis], a1, a2, a)
            vec[label] += project(basis, x1, x2, phi, phit, src, ww, -1)
    return vec, sums


def qd_forms(st, S, H, dbasis, fbasis, vec, prec=512, noise_eps=1e-13, seed=20261230):
    """T_X of Q_D x Q_D for the three families (normalized), and the same with the vector perturbed."""
    s_ref = float(st.s.mid())
    out = {}
    cols = _with_noise([vec["3Po"] / 3], noise_eps, seed)
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols, prec=prec)
    out["3Po"] = {"T": QD_FACTOR["3Po"] * G[0][0], "T_noise": QD_FACTOR["3Po"] * G[1][1], "first_order": means[0],
                  "ortho": ortho}
    for k, (label, basis) in enumerate((("3Do", dbasis), ("3Fo", fbasis))):
        Sx, Tx, Vx, Wx = singlet_odd.build_components_sigma(basis, -1)
        cols = _with_noise([vec[label]], noise_eps, seed + 1 + k)
        Gx = plain_form(Sx, Tx - 2 * Vx + Wx, st.energy, cols, prec=prec)
        out[label] = {"T": QD_FACTOR[label] * Gx[0][0] / (3 * s_ref),
                      "T_noise": QD_FACTOR[label] * Gx[1][1] / (3 * s_ref)}
    return out


def qd_row(omega, omega_d, omega_f, n=8, chunk=1500, prec=512, noise_eps=1e-13, log=print):
    """One row of the Q_D rows: the state at omega, 3D^o at omega_d, 3F^o at omega_f, quadrature order n."""
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    dbasis, fbasis = d_basis(omega_d), f_basis(omega_f)
    vec, sums = qd_source_vectors(st, dbasis, fbasis, n=n, chunk=chunk)
    t_q = time.time()
    forms = qd_forms(st, S, H, dbasis, fbasis, vec, prec=prec, noise_eps=noise_eps)
    s_ref = float(st.s.mid())
    rows = {x: {"row": forms[x]["T"] / (3 * math.pi), "row_noise": forms[x]["T_noise"] / (3 * math.pi),
                "T": forms[x]["T"]} for x in QD_FACTOR}
    out = {"state": "2^3P", "omega": omega, "N": len(st.basis), "omega_d": omega_d, "N_d": len(dbasis),
           "omega_f": omega_f, "N_f": len(fbasis), "E": st.energy.str(22, radius=False), "quadrature_n": n,
           "chunk": chunk, "rule": "log", "noise_eps": noise_eps, "norm_ratio": sums["norm"] / (3 * s_ref),
           "split_error": sums["split_error"], "first_order_3Po": forms["3Po"]["first_order"],
           "ortho_3Po": forms["3Po"]["ortho"], "rows": rows,
           "seconds_quadrature": round(t_q - t0), "seconds": round(time.time() - t0)}
    log(f"  Q_D rows, 2^3P Omega {omega} (N {len(st.basis)}), 3D^o Omega {omega_d} (N {len(dbasis)}), 3F^o Omega "
        f"{omega_f} (N {len(fbasis)}), order {n}: " + ", ".join(f"{x} {v['row']:.9f}" for x, v in rows.items())
        + f"; norm {out['norm_ratio'] - 1:.1e}, split {sums['split_error']:.1e} ({out['seconds']} s)")
    return out
