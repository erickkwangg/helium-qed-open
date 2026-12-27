"""W3c run 120: the sum of P_pwf's and P_ver's rows into the estimator of rule HE2P-E1 (E_L1 of helium 2³P; NOTES.md
sections 128 to 136), A DRAFT. Blind to the lead (section 0). No value of E_L1 and no QED number: every command here
checks the sum's conventions (on synthetic records with an exact answer, or as an identity between the sum and the
parts' own readers) or reports a record's pieces (the parts' 2³S poles, P_ver's half source gap, the basis offsets).
None subtracts Phi's constants B1, C1, D1 from helium rows, so no I1 of helium rows is formed.

NOT THE RULE, AND NO ROW OF THE RULE. Rule HE2P-E1 is fixed only when a blind run pushes its full text and code
(Phi's omega, the bases, the u terms, the guards) before any row of its bases (section 128). No basis of the rule is
named here; the stored records read by `stored` are small exploratory builds of sections 132 to 134.

The sum (section 128's definition, section 129's row convention). One P_pwf record (he_el1p_pwf_rows.py: at each node
the parts B and A (delta psi in forms (B) and (A)) and Q, each T_u and its smooth row T_u - residue_u/(k0 - k), on its
own three channel bases) and one P_ver record per channel L = S, Pe, De (he_el1p_rows.py or he_el1p_pver.py: at each
node p_L = W_L F_L/N; c_L = W_L b^T S^-1 b/(2N); in 3S also 'S smooth' and the pole's k0, alpha W_S/N and beta W_S/N),
all on the same Phi, give at each node k of G(12)
    F(k) = k [T_d + T_Q + sum_L (p_L - c_L)],     S(k) = k [T_d,sm + T_Q,sm + sum_L (p_L,sm - c_L)],
with d = B for the value and d = A beside it (u_forms, section 83), p_L,sm = p_L in Pe and De. So P_ver enters with
the basis's own <P^2>_N = 2 sum_L c_L (section 87, section 39's choice for 2³S), and its offset from Phi's <P^2>,
c_N = sum_L c_L - <P^2>/2 (minus half the source gap), stays out of the rows. The poles, in section 48's convention
alpha'/(k0 - k) + beta'/(k0 - k)^2 (he_el1p_pwf_rows.lin, he_el1p_pver.pole_of):
    [(residue_d, 0, k0_pwf), (residue_Q, 0, k0_pwf), (-alpha W_S/N, beta W_S/N, k0_ver)],
each at its own record's k0: P_pwf's and P_ver's 3S bases may differ (section 128), and then so do their k0 in the
last digits. he_el1p.estimate(F, S, constants, poles) is then the draft estimator on the sum. Phi's A1 =
A1 direct[d] + A1 direct[Q] (section 84) is in the P_pwf record (`a1`); B1, C1 and D1 (section 128's constants
clause) are not computed here.

Refusals (`assemble` raises ValueError): P_pwf's and P_ver's Phi differ (P_pwf's omega against each P_ver record's
omega_phi; P_pwf's A1 direct['P2'], Phi's <P^2>, against each P_ver record's <P^2>, every printed digit; the three P_ver
records' E and <P^2> equal); a channel missing, repeated or unknown; a node of G(12) missing from a record or given
twice; a part's field missing.

Commands:
  python helium/checks/w3c/he_el1p_sum.py fake
      synthetic records in both formats with pure 2³S poles (P_pwf's B, A and Q; P_ver's 3S double pole), c_L offsets
      and a pole-free part in Pe and De (simple poles below k = 0, off the path), whose I1 is exact (he_el1p.pole_exact):
      the estimator on the sum against it, and the sum against the parts' readers (output he_el1p_sum_output.txt)
  python helium/checks/w3c/he_el1p_sum.py stored
      the stored records with Phi(7) at omega_ch 2 (P_pwf sep_ch2_r2xa; P_ver 3S 'cap+1 cmax2', 3Pe 'base', 3De
      'set:5,3/5@2'): the sum through the estimator with every constant 0 minus the parts' readers summed (an identity,
      printed as the difference only), and the records' pieces (appended to the same output)
  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_sum.py k0 OMEGA_CH OMEGAS_PHI
      (run 120 after the first push) P_pwf's rows at k = 0 only, by the driver's operations, on chan_for's r2xa
      channels at OMEGA_CH with extra 0, for each Phi of the comma list, with P_L1(0) on Phi (he_2p_l1_k0.pl1_closed);
      files he_el1p_sum_k0/k0_ch<OMEGA_CH>_phi<omega>.json (5 to 8 minutes per Phi at omega_ch 2 and 3, one process)
  python helium/checks/w3c/he_el1p_sum.py g1
      g1 = P_L1,N(0) - P_L1(0) on those records with P_ver's stored k = 0 rows at the same omega_ch and Phi, in two
      pairings of P_ver's bases (output he_el1p_sum_g1_output.txt): g1 with Phi decoupled from the channels
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_el1p as e1  # noqa: E402

CHANNELS = ("S", "Pe", "De")
PWF_PARTS = ("B", "A", "Q")
FORMS = ("B", "A")
DPS = 40
OUTPUT = os.path.join(HERE, "he_el1p_sum_output.txt")
# the stored records of `stored` (sections 132 to 134): Phi(7), omega_ch 2
STORED_PWF = os.path.join(HERE, "he_el1p_pwf_sep", "sep_ch2_r2xa_phi7.json")
STORED_PVER = os.path.join(HERE, "he_el1p_pver_rows.json")
STORED_KEYS = {"S": "S 7 2 r2xa cap+1 cmax2", "Pe": "Pe 7 2 r2xa base", "De": "De 7 2 r2x set:5,3/5@2"}


def _by_k(rows, what):
    out = {}
    for e in rows:
        if e["k"] in out:
            raise ValueError(f"{what}: node {e['k']} given twice")
        out[e["k"]] = e
    return out


def check_inputs(pwf, pver):
    """The refusals of the module docstring. pver: {L: record}. Returns P_ver's records by channel."""
    if set(pver) != set(CHANNELS):
        raise ValueError(f"P_ver: channels {sorted(pver)}, not {sorted(CHANNELS)}")
    for L, r in pver.items():
        if r.get("chan") != L:
            raise ValueError(f"P_ver: the record given as {L} is channel {r.get('chan')}")
    om = {str(r["omega_phi"]) for r in pver.values()}
    if om != {str(pwf["omega"])}:
        raise ValueError(f"Phi: P_pwf omega {pwf['omega']}, P_ver omega_phi {sorted(om)}")
    for field in ("E", "<P^2>"):
        vals = {r[field] for r in pver.values()}
        if len(vals) != 1:
            raise ValueError(f"P_ver: the channels' {field} differ: {sorted(vals)}")
    p2_pwf, p2_ver = pwf["A1 direct"]["P2"], pver["S"]["<P^2>"]
    if p2_pwf != p2_ver:
        raise ValueError(f"Phi: <P^2> {p2_pwf} (P_pwf) against {p2_ver} (P_ver)")
    for u in PWF_PARTS:
        for field in ("residue", "limit", "A1 direct"):
            if u not in pwf[field]:
                raise ValueError(f"P_pwf: part {u} missing from {field}")
    for field in ("k0", "alpha W_S/N", "beta W_S/N"):
        if field not in pver["S"]:
            raise ValueError(f"P_ver 3S: {field} missing")
    return pver


def parts(pwf, pver, form="B", nodes=None):
    """Each part's rows {k: (full, smooth)} on the nodes (default G(12)'s 36) and its pole (alpha', beta', k0) or None:
    'pwf d' (d = form), 'pwf Q', 'ver S', 'ver Pe', 'ver De'."""
    if form not in FORMS:
        raise ValueError(f"form {form}: one of {FORMS}")
    check_inputs(pwf, pver)
    mp.mp.dps = DPS
    W = list(e1.grid()) if nodes is None else list(nodes)
    rp = _by_k(pwf["rows"], "P_pwf")
    rv = {L: _by_k(pver[L]["rows"], f"P_ver {L}") for L in CHANNELS}
    for ks in W:
        if ks not in rp:
            raise ValueError(f"P_pwf: node {ks} missing")
        for L in CHANNELS:
            if ks not in rv[L]:
                raise ValueError(f"P_ver {L}: node {ks} missing")
    k0p = mp.mpf(pwf["k0"])
    out = {}
    for u in (form, "Q"):
        rows = {}
        for ks in W:
            k = mp.mpf(ks)
            rows[ks] = (k * mp.mpf(rp[ks][u]), k * mp.mpf(rp[ks][f"{u} smooth"]))
        out["pwf " + u] = (rows, (mp.mpf(pwf["residue"][u]), mp.mpf(0), k0p))
    for L in CHANNELS:
        r = pver[L]
        c = mp.mpf(r["c_L"][L])
        rows = {}
        for ks in W:
            k = mp.mpf(ks)
            full = k * (mp.mpf(rv[L][ks][L]) - c)
            sm = k * (mp.mpf(rv[L][ks]["S smooth"]) - c) if L == "S" else full
            rows[ks] = (full, sm)
        pole = (-mp.mpf(r["alpha W_S/N"]), mp.mpf(r["beta W_S/N"]), mp.mpf(r["k0"])) if L == "S" else None
        out["ver " + L] = (rows, pole)
    return out


def assemble(pwf, pver, form="B", nodes=None):
    """The estimator's input on the sum: (rows {k: (F, S)}, poles [(alpha', beta', k0)])."""
    ps = parts(pwf, pver, form, nodes)
    rows, poles = {}, []
    for name, (r, pole) in ps.items():
        for ks, (f, s) in r.items():
            f0, s0 = rows.get(ks, (mp.mpf(0), mp.mpf(0)))
            rows[ks] = (f0 + f, s0 + s)
        if pole is not None:
            poles.append(pole)
    return rows, poles


def a1(pwf, form="B"):
    """Phi's A1 = A_d + A_Q on Phi and delta psi directly (section 84), from the P_pwf record."""
    return mp.mpf(pwf["A1 direct"][form]) + mp.mpf(pwf["A1 direct"]["Q"])


def zero_constants():
    return {n: mp.mpf(0) for n in ("A1", "B1", "C1", "D1")}


def lin_sum(pwf, pver, form="B"):
    """The estimator on the sum with every constant 0 (linear in the rows; not an I1 value alone)."""
    rows, poles = assemble(pwf, pver, form)
    return e1.estimate(rows, zero_constants(), poles=poles)


def lin_parts(pwf, pver, form="B"):
    """The parts' own readers, summed (he_el1p_pwf_rows.lin for d and Q, he_el1p_pver.lin_rec for each channel)."""
    import he_el1p_pver as P
    import he_el1p_pwf_rows as PR
    tot = PR.lin(pwf, form)[0] + PR.lin(pwf, "Q")[0]
    for L in CHANNELS:
        v = P.lin_rec(pver[L])
        tot += v[0] if L == "S" else v
    return tot


def pieces(pwf, pver):
    """A record set's pieces (estimates on its bases): the two 3S bases' k0 and the parts' pole coefficients; P_ver's
    sum_L c_L = <P^2>_N/2 against Phi's <P^2>/2 (their difference c_N) and sum_L a_L (k P_ver,N's large-k limit on the
    basis, 0 on a complete one, section 87); P_pwf's basis gaps limit_u - A1 direct_u (section 133)."""
    check_inputs(pwf, pver)
    mp.mp.dps = DPS
    cs = {L: mp.mpf(pver[L]["c_L"][L]) for L in CHANNELS}
    al = {L: mp.mpf(pver[L]["a_L"][L]) for L in CHANNELS}
    half = mp.mpf(pver["S"]["<P^2>"]) / 2
    return {"k0 pwf": mp.mpf(pwf["k0"]), "k0 ver": mp.mpf(pver["S"]["k0"]),
            "k0 pwf - k0 ver": mp.mpf(pwf["k0"]) - mp.mpf(pver["S"]["k0"]),
            "alpha' pwf": {u: mp.mpf(pwf["residue"][u]) for u in PWF_PARTS},
            "alpha' ver": -mp.mpf(pver["S"]["alpha W_S/N"]), "beta' ver": mp.mpf(pver["S"]["beta W_S/N"]),
            "c_L": cs, "<P^2>_N/2": sum(cs.values()), "<P^2>/2": half, "c_N": sum(cs.values()) - half,
            "a_L": al, "a_N": sum(al.values()),
            "gap pwf": {u: mp.mpf(pwf["limit"][u]) - mp.mpf(pwf["A1 direct"][u]) for u in PWF_PARTS},
            "sizes": {"pwf": pwf["channels"], "ver": {L: pver[L]["sizes"][L] for L in CHANNELS}}}


# ---------------------------------------------------------------- guards on a record set (section 128's proposals)

DRAFT_G1 = "1e-3"                   # g1: |P_L1,N(0) - P_L1(0)| in form (B) on the largest Phi (section 89; rule HE-E1's)
DRAFT_RMS = 1                       # g2: every window's fit rms in y (rules HE-E1 and HE2P-E3)
DRAFT_G3 = "1e-40"                  # g3: certified minus approximate rows at P2's top node (rule HE-E1's g3)
DRAFT_K0 = ("0.0420", "0.0421")     # the 2³S level's position (rule HE2P-E3's g5), on both parts' 3S bases


def at_zero(pwf, pver, form="B"):
    """The sum's P_L1,N(0) from the records' k = 0 rows (panel X): in the rows' convention (P_ver with <P^2>_N,
    sum_L (p_L(0) - c_L)) and with Phi's <P^2> (section 89's, P_ver,N(0) = sum_L p_L(0) - <P^2>/2); they differ by
    c_N. Each part's value is P, not k P; the 2³S pole parts are in the full rows (finite at k = 0)."""
    check_inputs(pwf, pver)
    mp.mp.dps = DPS
    rp = _by_k(pwf["rows"], "P_pwf")
    rv = {L: _by_k(pver[L]["rows"], f"P_ver {L}") for L in CHANNELS}
    if "0" not in rp or any("0" not in rv[L] for L in CHANNELS):
        raise ValueError("k = 0 rows missing (build with panel X)")
    td, tq = mp.mpf(rp["0"][form]), mp.mpf(rp["0"]["Q"])
    pv = {L: mp.mpf(rv[L]["0"][L]) for L in CHANNELS}
    cs = {L: mp.mpf(pver[L]["c_L"][L]) for L in CHANNELS}
    rows_conv = td + tq + sum(pv[L] - cs[L] for L in CHANNELS)
    exact_p2 = td + tq + sum(pv.values()) - mp.mpf(pver["S"]["<P^2>"]) / 2
    return {"T_d(0)": td, "T_Q(0)": tq, "P_ver,N(0) <P^2>_N": sum(pv[L] - cs[L] for L in CHANNELS),
            "P_ver,N(0) <P^2>": sum(pv.values()) - mp.mpf(pver["S"]["<P^2>"]) / 2,
            "P_L1,N(0) <P^2>_N": rows_conv, "P_L1,N(0) <P^2>": exact_p2}


def _num(v):
    try:
        return abs(mp.mpf(v))
    except (TypeError, ValueError):
        return None


def guards(pwf, pver, form="B", est=None, p_l1_0=None):
    """The draft's guards on one record set, measured (section 128's Guards clause; thresholds above are proposals):
    g1 at k = 0 if p_l1_0 (P_L1(0) on Phi, he_2p_l1_k0.pl1_closed) is given and the records hold k = 0; g2 the fits'
    rms if est (he_el1p.estimate's output) is given; g3 the records' guard (e) (certified minus approximate at P2's
    top node; 'failed' if a ball solve could not certify) and guard (a) (plain solves minus the split); the two 3S
    bases' k0 in DRAFT_K0 and their difference. Returns {name: (measure, passed or None)}."""
    check_inputs(pwf, pver)
    mp.mp.dps = DPS
    out = {}
    if p_l1_0 is not None:
        z = at_zero(pwf, pver, form)
        g = z["P_L1,N(0) <P^2>"] - mp.mpf(p_l1_0)
        out["g1"] = (g, abs(g) < mp.mpf(DRAFT_G1))
        out["g1 rows' convention"] = (z["P_L1,N(0) <P^2>_N"] - mp.mpf(p_l1_0), None)
    if est is not None:
        rms = max(est["rms"], est["rms_a"], est["rms_b"])
        out["g2"] = (rms, rms < DRAFT_RMS)
    e_vals, a_vals, failed = [], [], []
    for name, rows in [("pwf", pwf["rows"])] + [(f"ver {L}", pver[L]["rows"]) for L in CHANNELS]:
        for r in rows:
            for key, acc in (("(e)", e_vals), ("(a)", a_vals)):
                if key not in r:
                    continue
                v = r[key]
                if isinstance(v, str) and v.startswith("failed"):
                    failed.append((name, key, r["k"]))
                    continue
                vals = list(v.values()) if isinstance(v, dict) else [v]
                acc.extend(_num(x) for x in vals)
    out["g3"] = ((max(e_vals) if e_vals else None, len(e_vals), failed),
                 (not failed and bool(e_vals) and max(e_vals) < mp.mpf(DRAFT_G3)) if e_vals or failed else None)
    out["(a)"] = ((max(a_vals) if a_vals else None, len(a_vals)), None)
    lo, hi = (mp.mpf(x) for x in DRAFT_K0)
    k0s = (mp.mpf(pwf["k0"]), mp.mpf(pver["S"]["k0"]))
    out["k0"] = (k0s, all(lo < k < hi for k in k0s))
    out["k0 pwf - k0 ver"] = (k0s[0] - k0s[1], None)
    return out


# ---------------------------------------------------------------- synthetic records with an exact answer

# P_pwf's residues and P_ver's alpha W_S/N, beta W_S/N at helium's sizes (sections 87 and 134), two 3S bases' k0;
# c_L offsets; in Pe and De a pole-free part, a simple pole below k = 0 (off the path)
FAKE = {"k0 pwf": "0.0420651360639", "k0 ver": "0.0420651522615",
        "residue": {"B": "0.0341774", "A": "0.0341780", "Q": "0.00344536"},
        "alpha W_S/N": "-0.0445757", "beta W_S/N": "-0.00223523",
        "c_L": {"S": "0.2218791", "Pe": "0.7013654", "De": "1.2345678"},
        "free": {"Pe": ("0.0125", "-0.05"), "De": ("-0.004", "-0.2")},
        "E": "-2.1331641893939", "<P^2>": "4.137187645645486", "omega": 7}


def fake_records(spec=FAKE, extra=("0",)):
    """(pwf, {L: pver}) in the drivers' formats, on G(12) and the extra nodes (default k = 0, for g1), with rows made
    of the poles above; and the exact I1 of the sum for each form with its constants (A1 = -sum alpha', D1 =
    sum (beta' - alpha' k0), B1 = C1 = 0)."""
    mp.mp.dps = DPS
    W = list(e1.grid()) + list(extra)
    k0p, k0v = mp.mpf(spec["k0 pwf"]), mp.mpf(spec["k0 ver"])
    res = {u: mp.mpf(v) for u, v in spec["residue"].items()}
    aw, bw = mp.mpf(spec["alpha W_S/N"]), mp.mpf(spec["beta W_S/N"])
    cl = {L: mp.mpf(v) for L, v in spec["c_L"].items()}
    free = {L: (mp.mpf(a), mp.mpf(k)) for L, (a, k) in spec["free"].items()}
    s = lambda x: mp.nstr(x, 30)    # noqa: E731
    prow = []
    for i, ks in enumerate(W):
        k = mp.mpf(ks)
        e = {"panel": "P", "i": str(i), "k": ks}
        for u in PWF_PARTS:
            e[u] = s(res[u] / (k0p - k))
            e[f"{u} smooth"] = "0"
        prow.append(e)
    pwf = {"omega": spec["omega"], "k0": spec["k0 pwf"], "residue": dict(spec["residue"]),
           "limit": {u: "0" for u in PWF_PARTS}, "channels": {"S": 0, "Pe": 0, "De": 0},
           "A1 direct": {"P2": spec["<P^2>"], **{u: s(-res[u]) for u in PWF_PARTS}}, "rows": prow}
    pver = {}
    for L in CHANNELS:
        r = {"omega_phi": str(spec["omega"]), "chan": L, "sizes": {L: 0}, "E": spec["E"], "<P^2>": spec["<P^2>"],
             "c_L": {L: spec["c_L"][L]}, "a_L": {L: "0"}}
        rows = []
        for ks in W:
            k = mp.mpf(ks)
            if L == "S":
                t = k - k0v
                rows.append({"k": ks, "S smooth": s(cl[L]), "S": s(cl[L] + bw / (t * t) + aw / t)})
            else:
                a, kk = free[L]
                rows.append({"k": ks, L: s(cl[L] + a / (kk - k))})
        r["rows"] = rows
        if L == "S":
            r.update({"k0": spec["k0 ver"], "alpha W_S/N": spec["alpha W_S/N"], "beta W_S/N": spec["beta W_S/N"]})
        pver[L] = r
    exact = {}
    for form in FORMS:
        terms = [(res[form], 0, k0p), (res["Q"], 0, k0p), (-aw, bw, k0v)] + [(a, 0, kk) for a, kk in free.values()]
        c = {"A1": -sum(t[0] for t in terms), "B1": mp.mpf(0), "C1": mp.mpf(0),
             "D1": sum(t[1] - t[0] * t[2] for t in terms)}
        exact[form] = (sum(e1.pole_exact(*t) for t in terms), c)
    return pwf, pver, exact


def fake_zero(spec=FAKE):
    """The synthetic sum's P_L1,N(0) by hand from FAKE (both conventions of at_zero), for its test."""
    mp.mp.dps = DPS
    k0p, k0v = mp.mpf(spec["k0 pwf"]), mp.mpf(spec["k0 ver"])
    aw, bw = mp.mpf(spec["alpha W_S/N"]), mp.mpf(spec["beta W_S/N"])
    ver = bw / k0v ** 2 - aw / k0v + sum(mp.mpf(a) / mp.mpf(k) for a, k in spec["free"].values())
    c_n = sum(mp.mpf(v) for v in spec["c_L"].values()) - mp.mpf(spec["<P^2>"]) / 2
    out = {}
    for form in FORMS:
        pwf = (mp.mpf(spec["residue"][form]) + mp.mpf(spec["residue"]["Q"])) / k0p
        out[form] = {"P_L1,N(0) <P^2>_N": pwf + ver, "P_L1,N(0) <P^2>": pwf + ver + c_n}
    return out


def fake(show=True):
    """The estimator on the synthetic sum against its exact I1, per form; the sum against the parts' readers."""
    pwf, pver, exact = fake_records()
    out = {}
    for form in FORMS:
        rows, poles = assemble(pwf, pver, form)
        ex, c = exact[form]
        r = e1.estimate(rows, c, poles=poles)
        out[form] = {"I1": r["I1"], "exact": ex, "error": r["I1"] - ex, "error_a": r["I1_a"] - ex,
                     "error_b": r["I1_b"] - ex,
                     "lin sum - parts": lin_sum(pwf, pver, form)["I1"] - lin_parts(pwf, pver, form)}
        z, zh = at_zero(pwf, pver, form), fake_zero()[form]
        out[form]["k = 0 - by hand"] = {key: z[key] - zh[key] for key in zh}
        # g1 against a made-up P_L1(0) 5e-4 below the sum's (so g1 = +5e-4 passes) and 2e-3 below (fails)
        out[form]["guards"] = guards(pwf, pver, form, r, p_l1_0=z["P_L1,N(0) <P^2>"] - mp.mpf("5e-4"))
        out[form]["g1 at 2e-3"] = guards(pwf, pver, form, p_l1_0=z["P_L1,N(0) <P^2>"] - mp.mpf("2e-3"))["g1"]
    if show:
        print("synthetic records (he_el1p_sum.FAKE; pure poles at helium's sizes, c_L offsets, pole-free Pe and De):")
        for form, v in out.items():
            print(f"  form {form}: I1 {mp.nstr(v['I1'], 15)}  exact {mp.nstr(v['exact'], 15)}  difference "
                  f"{mp.nstr(v['error'], 3)}  (windows a, b: {mp.nstr(v['error_a'], 3)}, {mp.nstr(v['error_b'], 3)}); "
                  f"sum minus the parts' readers (constants 0): {mp.nstr(v['lin sum - parts'], 3)}")
            print(f"    k = 0, at_zero minus the hand formula: "
                  f"{', '.join(f'{key} {mp.nstr(d, 3)}' for key, d in v['k = 0 - by hand'].items())}")
            g = v["guards"]
            print(f"    guards: g1 {mp.nstr(g['g1'][0], 3)} ({g['g1'][1]}; at a made-up P_L1(0) 2e-3 off: "
                  f"{mp.nstr(v['g1 at 2e-3'][0], 3)}, {v['g1 at 2e-3'][1]}); g2 rms {mp.nstr(g['g2'][0], 3)} "
                  f"({g['g2'][1]}); k0 in {DRAFT_K0}: {g['k0'][1]}; g3 and (a): no such fields ({g['g3'][1]})")
    return out


# ---------------------------------------------------------------- stored records (an identity and the pieces)

def stored_records(pwf_path=STORED_PWF, pver_path=STORED_PVER, keys=STORED_KEYS):
    pwf = json.load(open(pwf_path, encoding="utf-8"))
    allv = json.load(open(pver_path, encoding="utf-8"))
    return pwf, {L: allv[key] for L, key in keys.items()}


def stored(show=True):
    pwf, pver = stored_records()
    out = {"diff": {form: lin_sum(pwf, pver, form)["I1"] - lin_parts(pwf, pver, form) for form in FORMS},
           "pieces": pieces(pwf, pver), "guards": guards(pwf, pver)}
    if show:
        p = out["pieces"]
        print(f"stored records, Phi(7), omega_ch 2 (P_pwf {os.path.basename(STORED_PWF)}, P_ver "
              f"{', '.join(STORED_KEYS.values())}); sizes {p['sizes']}:")
        for form, d in out["diff"].items():
            print(f"  form {form}: the sum through the estimator (constants 0) minus the parts' readers summed: "
                  f"{mp.nstr(d, 3)}")
        print(f"  k0: P_pwf {mp.nstr(p['k0 pwf'], 20)}, P_ver {mp.nstr(p['k0 ver'], 20)}, difference "
              f"{mp.nstr(p['k0 pwf - k0 ver'], 4)}")
        print(f"  poles: P_pwf alpha' {', '.join(f'{u} {mp.nstr(v, 10)}' for u, v in p['alpha' + chr(39) + ' pwf'].items())}; "
              f"P_ver alpha' {mp.nstr(p['alpha' + chr(39) + ' ver'], 10)}, beta' {mp.nstr(p['beta' + chr(39) + ' ver'], 10)}")
        print(f"  P_ver: sum c_L = <P^2>_N/2 {mp.nstr(p['<P^2>_N/2'], 12)} against <P^2>/2 {mp.nstr(p['<P^2>/2'], 12)}: "
              f"c_N {mp.nstr(p['c_N'], 6)} (c_L {', '.join(f'{L} {mp.nstr(v, 8)}' for L, v in p['c_L'].items())}); "
              f"a_N {mp.nstr(p['a_N'], 6)} (a_L {', '.join(f'{L} {mp.nstr(v, 4)}' for L, v in p['a_L'].items())})")
        print(f"  P_pwf's gaps limit - A1 direct: {', '.join(f'{u} {mp.nstr(v, 6)}' for u, v in p['gap pwf'].items())}")
        g = out["guards"]
        (e_max, e_n, e_failed), e_ok = g["g3"]
        print(f"  guards: g3 (e) largest {mp.nstr(e_max, 3)} over {e_n} values, failed {e_failed} ({e_ok}); (a) largest "
              f"{mp.nstr(g['(a)'][0][0], 3)} over {g['(a)'][0][1]} values; k0 in {DRAFT_K0}: {g['k0'][1]} (P_ver's "
              f"stored records come from he_el1p_pver.build and carry no guard fields; P_pwf's from the driver do)")
    return out


# ---------------------------------------------------------------- run 120 after the first push: g1 with Phi decoupled

K0_DIR = os.path.join(HERE, "he_el1p_sum_k0")
G1_LADDER = "r2xa"          # P_pwf's channels: chan_for's r2xa at extra 0 (section 134's sep channels)
# P_ver's stored records with k = 0 rows (panel X) per omega_ch: {name: {L: variant}}; the first is the main pairing
G1_PVER = {2: {"plain": {"S": "cap+1 cmax2", "Pe": "base", "De": "set:5,3/5@2"},
               "richer": {"S": "extra1 cap+1 cmax2", "Pe": "set:5,3/5@2+set:5,2@2+set:5/4,2@2",
                          "De": "set:5,3/5@2+set:5,2@2+set:5/4,2@2+set:5/2,2@2"}},
           3: {"plain": {"S": "cap+1 cmax2", "Pe": "base", "De": "set:5,3/5@3"},
               "richer": {"S": "extra1 cap+1 cmax2", "Pe": "set:5,3/5@3+set:5,2@3+set:5/4,2@3", "De": "set:5,3/5@3"}}}
G1_LADDERS = {"S": "r2xa", "Pe": "r2xa", "De": "r2x"}


def k0_build(omega_ch, omegas_phi):
    """P_pwf's rows at k = 0 only, by the driver's operations (he_el1p_pwf_rows.header, then _row at the node '0'), on
    chan_for's r2xa channels at omega_ch with extra 0, for each Phi(omega); with P_L1(0) on Phi by
    he_2p_l1_k0.pl1_closed (its own dp.State). One file per (omega_ch, Phi) in he_el1p_sum_k0/."""
    import time
    import he_2p_l1_k0 as L0
    import he_2p_pwf_gap as gap_mod
    import he_el1p_pwf as F
    import he_el1p_pwf_rows as PR
    import he_el1p_rows as R
    gap_mod.install()
    t0 = time.time()
    ch = F.channel(omega_ch, G1_LADDER, 0)
    print(f"  k0 omega_ch {omega_ch}: channels {G1_LADDER} extra 0 "
          f"{ {L: d['n'] for L, d in ch['data'].items()} } in {ch['seconds']} s", flush=True)
    for om in omegas_phi:
        t1 = time.time()
        ph = F.phi(om)
        at = F.attach(ch, ph)
        rec = PR.header(ch, ph, at)
        PR._W.clear()
        PR._W.update(at=at, prec=ch["prec"], chan=list(ch["chan"]))
        rec["rows"] = [PR._row(("X", 0, "0", ""))]
        t2 = time.time()
        rec["P_L1(0) closed"] = mp.nstr(L0.pl1_closed(om), 30)
        rec.update({"made_by": f"he_el1p_sum.py k0 {omega_ch} {om} (W3c run 120)", "seconds channel": ch["seconds"],
                    "seconds phi": ph["seconds"], "seconds attach": at["seconds"],
                    "seconds phi, attach, row": round(t2 - t1, 1), "seconds closed": round(time.time() - t2, 1),
                    "seconds total": round(time.time() - t0, 1)})
        R.write(rec, os.path.join(K0_DIR, f"k0_ch{omega_ch}_phi{om}.json"))
        print(f"  k0 omega_ch {omega_ch} Phi({om}): written in {rec['seconds total']} s", flush=True)


def g1_read(show=True):
    """g1 = P_L1,N(0) - P_L1(0) (Phi's <P^2>) per (omega_ch, Phi) and P_ver pairing, forms (B) and (A), with T_Q's own
    k = 0 gap (its row minus 'T_Q(0) closed') and the rows' convention (<P^2>_N) beside; P_ver's records from
    he_el1p_pver_rows.json at the same omega_ch and Phi."""
    allv = json.load(open(STORED_PVER, encoding="utf-8"))
    out = []
    if not os.path.isdir(K0_DIR):
        return out
    for f in sorted(os.listdir(K0_DIR)):
        if not f.endswith(".json"):
            continue
        pwf = json.load(open(os.path.join(K0_DIR, f), encoding="utf-8"))
        om, oc = pwf["omega"], pwf["omega_ch"]
        mp.mp.dps = DPS
        closed = mp.mpf(pwf["P_L1(0) closed"])
        tq = mp.mpf(pwf["rows"][0]["Q"]) - mp.mpf(pwf["T_Q(0) closed"])
        for name, var in G1_PVER[oc].items():
            keys = {L: f"{L} {om} {oc} {G1_LADDERS[L]} {v}" for L, v in var.items()}
            if any(k not in allv for k in keys.values()):
                continue
            pver = {L: allv[k] for L, k in keys.items()}
            row = {"omega_phi": om, "omega_ch": oc, "pairing": name, "sizes pwf": pwf["channels"],
                   "sizes ver": {L: pver[L]["sizes"][L] for L in CHANNELS}, "T_Q,N(0) - closed": tq,
                   "P_L1(0)": closed, "c_N": pieces(pwf, pver)["c_N"],
                   "T_B(0) - T_A(0)": mp.mpf(pwf["rows"][0]["B"]) - mp.mpf(pwf["rows"][0]["A"])}
            for form in FORMS:
                z = at_zero(pwf, pver, form)
                row[f"g1 {form}"] = z["P_L1,N(0) <P^2>"] - closed
                row[f"g1 {form} rows' convention"] = z["P_L1,N(0) <P^2>_N"] - closed
            out.append(row)
    if show:
        print("g1 = P_L1,N(0) - P_L1(0) with Phi decoupled from the channels (P_pwf: chan_for r2xa extra 0 at omega_ch,"
              " he_el1p_sum_k0/; P_ver: he_el1p_pver_rows.json; P_L1(0) by he_2p_l1_k0.pl1_closed on Phi):")
        for r in out:
            print(f"  Phi({r['omega_phi']}), omega_ch {r['omega_ch']}, P_ver {r['pairing']} (P_pwf {r['sizes pwf']}, "
                  f"P_ver {r['sizes ver']}): g1 (B) {mp.nstr(r['g1 B'], 4)}, (A) {mp.nstr(r['g1 A'], 4)}; rows' "
                  f"convention (B) {mp.nstr(r['g1 B rows' + chr(39) + ' convention'], 4)}; T_Q,N(0) - closed "
                  f"{mp.nstr(r['T_Q,N(0) - closed'], 4)}; P_L1(0) {mp.nstr(r['P_L1(0)'], 14)}")
        print("  g1's Phi steps p -> q on each channel combination (form (B); form (A) in brackets):")
        for (oc, name), st in g1_steps(out).items():
            print(f"    omega_ch {oc}, {name}: " + "; ".join(
                f"{p} -> {q} {mp.nstr(b, 4)} [{mp.nstr(a, 4)}]" for (p, q), (b, a) in st.items()))
    return out


def g1_steps(out):
    """{(omega_ch, pairing): {(p, q): (step in form (B), step in form (A))}} over consecutive Phi on each combination."""
    by = {}
    for r in out:
        by.setdefault((r["omega_ch"], r["pairing"]), {})[r["omega_phi"]] = r
    res = {}
    for key in sorted(by):
        oms = sorted(by[key])
        res[key] = {(p, q): (by[key][q]["g1 B"] - by[key][p]["g1 B"], by[key][q]["g1 A"] - by[key][p]["g1 A"])
                    for p, q in zip(oms[:-1], oms[1:]) if q == p + 1}
    return res


def main(argv):
    what = argv[1] if len(argv) > 1 else "all"
    if what in ("fake", "all"):
        fake()
    if what in ("stored", "all"):
        stored()
    if what == "k0":
        k0_build(int(argv[2]), [int(x) for x in argv[3].split(",")])
    if what == "g1":
        g1_read()
    if what not in ("fake", "stored", "all", "k0", "g1"):
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
