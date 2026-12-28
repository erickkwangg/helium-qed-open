"""W3c run 124: RULE HE2P-E1, E_L1 of helium 2³P (NOTES.md section 140). Blind to the lead (section 0).

Fixed before any row of its sets on its grid exists, and pushed before its rows, as rules HE-E1, HE2P-E2 and HE2P-E3
were. A change after its first application is a deviation, to be recorded with its reason. Everything it produces is
an estimate (PREREGISTRATION.md section 2); u is a numerical uncertainty in I1, its terms added linearly. The rule
settles section 128's open items 1 to 7 by the proposals of sections 129 to 139, as section 140 records; this file is
its code. It forms no value until every record of SETS exists, and only `value` forms one (a blind W3c run, once).

Definition (sections 44, 128, 129, 136; he_el1p.py): E_L1(2³P) = (2/3pi) I1 in units of alpha^7 m, with
    I1 = int_0^inf dk [k P_L1,N - A1 - B1/sqrt k - (C1 ln k + D1)/k theta(k - 1)],
k P_L1,N = k (T_A,N + T_Q,N + P_ver,N) summed by he_el1p_sum.assemble from one P_pwf record (parts B, A, Q) and P_ver's
three channel records (S, Pe, De) for the same Phi, each part's 2³S pole split off at its own record's k0 and added back
on [0, K] in closed form; the estimator he_el1p.estimate, unchanged: G(12) (K = 10^4), the tail beyond K by EFGHI+d
fitted on the 8 P2 nodes with k >= 300, all four constants fixed. Form (B) of delta psi for the value, form (A) for
u_forms; one delta psi (run 69's set plus psteep_set(r4, 3)) for every part and constant.

Constants (he_el1p_const.constants, section 137): on Phi(7) in form (B), model "cusp", t2_tail "rule": A1 from the
set's own P_pwf record (Phi's and delta psi's, A_A + A_Q), B1(Phi) and C1(Phi) by section 42's cusp forms,
D1 = D1,pr(Phi) + section 92's T2 steps on the rule's delta psi (+0.002 639, measured at Phi(7) in run 121) + kappa rho
(section 122's kappa on its omega 5 response basis with the cusp model's C1, its middle). For the Phi step 6 -> 7 both
Phi take t2_tail True (section 92's omega 5 steps), so that the T2 steps cancel in the step.

The omega plan (open item 1; sections 129 to 134): Phi at omega 7 for the value, Phi(6) on the same channel builds for
the Phi step; both parts' channels at omega_ch 5 (main) and 4 (the channel step and the separability term).

Bases (open item 2; sections 112, 115 to 117, 135, 136), one per channel for both parts:
    3S   chan_for_cap with the steep pairs' cap raised by 1 (total degree <= omega_ch), c <= 2, partners 3/5 and 2, and
         one extra power ("extra1 cap+1 cmax2" in he_el1p_pver's words; 842 functions at omega_ch 4, 1 099 at 5);
    3Pe  chan_for's plus the sets (5, 3/5), (5, 2), (5/4, 2) to degree omega_ch (546 at 4, 770 at 5);
    3De  chan_for's plus those three sets and (5/2, 2) (1 550 at 4, 2 174 at 5);
all on the steep ladder r2xa (10, 15, 20, 30, 40, 60, 80, then ratio 2 to 40 960) unless a set says otherwise.

SETS (each record made by he_el1p_rows.build (P_ver, one channel) or he_el1p_pwf_rows.build (P_pwf, all three) with
the set's bases given explicitly, files he_el1p_rule_rows/<SET>_<PART>_phi<omega>.json):
    M5   the main set: omega_ch 5, r2xa, Phi(6) and Phi(7), panels P0, P1, P2 and X (52 nodes: k = 0 for g1, X up to
         10^5 for the direct check of the printed D1, open item 7); both parts, all three channels.
    C4   omega_ch 4, r2xa, Phi(6) and Phi(7), G(12)'s 36 nodes; both parts, all channels.
    Q4   C4's kinds on the ladder r2xq (r2xa plus 12, 18, 25, 35, 50, 70), Phi(7); both parts, all channels.
    QL4  Q4 with 3S on r2xql (r2xq plus 5/4, 5/2, 5), Phi(7); P_pwf, and P_ver's 3S (its 3Pe and 3De are Q4's: those
         rungs are the 3Pe and 3De sets' own exponents, so there the sets already hold the step below 10).
    X4   C4 with one more extra power in every channel (3S extra2, 3Pe and 3De extra1), Phi(7); both parts, all.
    SP4  C4 with the 3S steep pairs' partner 5/2 added, Phi(7); P_pwf, and P_ver's 3S (its 3Pe and 3De are C4's).
    SC4  C4 with the 3S cap raised by 2 (cap+2), Phi(7); P_pwf, and P_ver's 3S.
    SM4  C4 with c <= 4 in the 3S steep pairs (cmax4), Phi(7); P_pwf, and P_ver's 3S.
    X5S  M5 with 3S at extra2, Phi(7); P_ver's 3S only (its 3Pe, 3De and P_pwf are M5's): g6's test.

Value: I1* = I1[M5, Phi(7)], E_L1* = (2/3pi) I1*.

u (in I1; each I1 below on Phi(7) in form (B) unless named; I[X] = I1 on set X):
    u_quad    1e-4 (rule HE2P-E3's: G(12)'s quadrature, the smooth parts' nearest singularities off the path);
    u_tail    max(|I1_a - I1|, |I1_b - I1|) on M5 (sub-windows (700, 1e4), (300, 6 000)) + U_CAL, U_CAL = 0.351
              (section 129 item 2: twice the estimator's error on He⁺'s exact rows, -0.175 123, rounded up);
    u_forms   |I1(form A) - I1(form B)| on M5, each form with its own constants and kappa;
    u_BC      |I1(printed B1, C1 and their kappa) - I1(cusp pair)|, by he_el1p_const.u_bc (the estimator's slopes);
    u_D       |dI1/dD1| x U_D1 (dI1/dD1 = -13.470), U_D1 = max(|lo - delta|, |hi - delta|, h) + |s|, where s is the T2
              steps added, delta = s + kappa rho (the D1 used, from D1,pr), h kappa rho's half range, and [lo, hi] the
              band of the direct check of the printed D1 on M5's own rows (sections 43, 138, 139): on the offset form
              D + a k + (E + F ln k)/sqrt k + G/k and its six windows to 10^5, r_w = D_fit - D1,pr - b_w(He⁺) -
              b_w(2p, z_out 1) (he_el1p_formula.check, the unscaled subtraction), lo = min_w(r_w - |lambda - 1||b_w|),
              hi = max_w(r_w + |lambda - 1||b_w|), lambda = B1,pr(Phi(7))/B1(He⁺) (section 139 item 2);
    u_phi     2 |I[M5, Phi(7)] - I[M5, Phi(6)]| (each Phi with its own constants, t2_tail True for both);
    u_ch      2 |I[M5] - I[C4]| (the channel step 4 -> 5 at Phi(7); its rest beyond omega_ch 5 is at most twice it if
              the steps fall by at least 2/3 per omega_ch, as every step and gap of sections 129 to 135 did);
    u_sep     |(I[M5, 7] - I[M5, 6]) - (I[C4, 7] - I[C4, 6])|, the measured cross term of the Phi and channel steps;
    u_ladder  2 (|I[Q4] - I[C4]| + |I[QL4] - I[Q4]|) (rule HE-E1's factor 2);
    u_extra   2 |I[X4] - I[C4]| (r/(1 - r) with r = 2/3, the largest step ratio seen, sections 105 and 106);
    u_steep   2 (|I[SP4] - I[C4]| + |I[SC4] - I[C4]| + |I[SM4] - I[C4]|);
    u_basis   sum_L K_L |c_L(Phi(7)) - c_L(M5's P_ver record)|, K_S = 2.3e7 (section 117), K_Pe = K_De = 4.0e7 (section
              115's K_below 1.6e6 times the +d form's |A| <= 25, section 119): what the bases' steps may not show.
The basis steps (ladder, extra, steep) are measured at omega_ch 4 and stand for omega_ch 5 (open item 3): an
assumption, stated, that each is no larger at omega_ch 5, tested by g6 on P_ver's 3S extra step.

Guards (if one fails, the value is exploratory until a deviation says why it may be used):
    g1  |P_L1,N(0) - P_L1(0)| < 1e-3 in form (B) on M5's Phi(7) (Phi's <P^2>; he_2p_l1_k0.pl1_closed), form (A)'s
        printed beside it (section 89; section 136 item 2);
    g2  every fit's rms < 1 in y, on every set (he_el1p.estimate's three windows);
    g3  every record's guard (e) below 1e-40 with no failed ball solve; guard (a) printed;
    g4  on every set both parts' k0 in (0.0420, 0.0421), and |k0(P_pwf) - k0(P_ver)| < 1e-10 on each set's own
        records (one 3S basis; g6's two sums mix two 3S bases and are left out of this part);
    g5  A1 (form B) the same on every set's P_pwf record at one Phi, to 1e-20 (A1 is Phi's and delta psi's only);
    g6  |extra step of P_ver's 3S at omega_ch 5| <= |the same at omega_ch 4|, i.e. |I[M5 with X5S's 3S] - I[M5]| <=
        |I[C4 with X4's 3S] - I[C4]| (open item 3).
W3c3's records (open item 5) do not enter the rule.

Run:  python helium/checks/w3c/he_el1p_rule.py sizes [SET ...]     (function counts of the sets' bases; no matrices)
      python helium/checks/w3c/he_el1p_rule.py commands            (the DGX Spark jobs of task W3c4)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rule.py ver SET L WORKERS [PANELS]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rule.py pwf SET WORKERS [PANELS]
      python helium/checks/w3c/he_el1p_rule.py merge SET PART OMEGA_PHI   (PART pwf, verS, verPe or verDe)
      python helium/checks/w3c/he_el1p_rule.py fake                (the whole pipeline on synthetic records)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rule.py smoke   (the job code on C4's first functions, Phi(2))
      python helium/checks/w3c/he_el1p_rule.py value               (THE VALUE: a blind W3c run, once all records exist)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

RULE = "HE2P-E1 (W3c run 124; NOTES.md section 140)"
OUT = os.path.join(HERE, "he_el1p_rule_rows")
CH = ("S", "Pe", "De")
OMEGA_PHI, OMEGA_PHI_STEP = 7, 6
PARTNERS = ("3/5", "2")
ALL_PANELS = ("P0", "P1", "P2", "X")
G12 = ("P0", "P1", "P2")
MAIN_FORM = "D + a k + (E + F ln k)/sqrt(k) + G/k"
CHECK_WINDOWS = (("100", "3000"), ("100", "10000"), ("300", "10000"), ("300", "30000"), ("1000", "100000"),
                 ("100", "100000"))
U_CAL = mp.mpf("0.351")
U_QUAD = mp.mpf("1e-4")
K_GAP = {"S": mp.mpf("2.3e7"), "Pe": mp.mpf("4.0e7"), "De": mp.mpf("4.0e7")}
G1, RMS, G3, K0, DK0, DA1 = mp.mpf("1e-3"), 1, mp.mpf("1e-40"), (mp.mpf("0.0420"), mp.mpf("0.0421")), \
    mp.mpf("1e-10"), mp.mpf("1e-20")
DPS = 40

# name: omega_ch, ladder, 3S (extra, cap raise, amax, cmax, partners), the sets' extra power in 3Pe and 3De, Phis,
# panels, P_ver's channels built (the others from ref), whether P_pwf is built (else ref's), ref
_S = (1, 1, 1, 2, PARTNERS)
SETS = {
    "M5": dict(omega_ch=5, ladder="r2xa", s=_S, pd_extra=0, phis=(6, 7), panels=ALL_PANELS, ver=CH, pwf=True, ref=None),
    "C4": dict(omega_ch=4, ladder="r2xa", s=_S, pd_extra=0, phis=(6, 7), panels=G12, ver=CH, pwf=True, ref=None),
    "Q4": dict(omega_ch=4, ladder="r2xq", s=_S, pd_extra=0, phis=(7,), panels=G12, ver=CH, pwf=True, ref=None),
    # r2xql's rungs 5/4, 5/2 and 5 are the 3Pe and 3De sets' own exponents (the bases would hold a function twice),
    # so the step below 10 changes 3S's ladder only; 3Pe and 3De keep Q4's r2xq
    "QL4": dict(omega_ch=4, ladder="r2xql", ladder_pd="r2xq", s=_S, pd_extra=0, phis=(7,), panels=G12, ver=("S",),
                pwf=True, ref="Q4"),
    "X4": dict(omega_ch=4, ladder="r2xa", s=(2, 1, 1, 2, PARTNERS), pd_extra=1, phis=(7,), panels=G12, ver=CH,
               pwf=True, ref=None),
    "SP4": dict(omega_ch=4, ladder="r2xa", s=(1, 1, 1, 2, PARTNERS + ("5/2",)), pd_extra=0, phis=(7,), panels=G12,
                ver=("S",), pwf=True, ref="C4"),
    "SC4": dict(omega_ch=4, ladder="r2xa", s=(1, 2, 1, 2, PARTNERS), pd_extra=0, phis=(7,), panels=G12, ver=("S",),
                pwf=True, ref="C4"),
    "SM4": dict(omega_ch=4, ladder="r2xa", s=(1, 1, 1, 4, PARTNERS), pd_extra=0, phis=(7,), panels=G12, ver=("S",),
                pwf=True, ref="C4"),
    "X5S": dict(omega_ch=5, ladder="r2xa", s=(2, 1, 1, 2, PARTNERS), pd_extra=0, phis=(7,), panels=G12, ver=("S",),
                pwf=False, ref="M5"),
}
STEEP_SETS = ("SP4", "SC4", "SM4")
MIXED = ("C4 + X4's 3S", "M5 + X5S's 3S")     # g6's sums, whose P_ver 3S record is another set's


# --------------------------------------------------------------------------------------- the sets' bases

def _install():
    import he_2p_pwf_gap as gap_mod
    import he_2p_ver_pe as vpe
    gap_mod.install()       # the dense ladders (r2xa, r2xq, r2xql) of he_2p_pwf_gap.EXTRA, as he_el1p_pwf_rows.build
    vpe.install()


def s_words(spec):
    """The set's 3S basis in he_el1p_pver's variant words, with the partners named when they are not 3/5 and 2."""
    extra, raise_, amax, cmax, partners = spec["s"]
    w = (f"extra{extra} " if extra else "") + f"cap+{raise_}" + (f" amax{amax}" if amax != 1 else "") + \
        (f" cmax{cmax}" if cmax != 1 else "")
    return w + ("" if tuple(partners) == PARTNERS else f" partners {','.join(partners)}")


def pd_words(spec):
    """The set's 3Pe and 3De variants in he_2p_ver_pe_v.parse's syntax (he_el1p_design.set_variants at omega_ch)."""
    import he_el1p_design as des
    pe, de = des.set_variants(spec["omega_ch"])
    x = spec["pd_extra"]
    return {"Pe": (f"extra{x}+" if x else "") + pe, "De": (f"extra{x}+" if x else "") + de}


def bases(name):
    """{L: basis} of the set (the function lists; no matrix), in the order the drivers take them."""
    import he_2p_channels as Cm
    import he_2p_pwf as pw
    import he_2p_pwf_cap as cap
    import he_2p_ver_pe_tail as vpt
    import he_2p_ver_pe_v as vpv
    import he_2p_ver as ver
    _install()
    spec = SETS[name]
    om, steep = spec["omega_ch"], pw.LADDERS[spec["ladder"]]
    steep_pd = pw.LADDERS[spec.get("ladder_pd", spec["ladder"])]
    extra, raise_, amax, cmax, partners = spec["s"]
    original = Cm.chan_for
    with cap.Swapped(raise_, amax, cmax):
        S = list(Cm.chan_for(om, ver.SETS, extra, steep=steep, others=tuple(partners))["S"])
    assert Cm.chan_for is original
    pdw = pd_words(spec)
    ex_pe, add_pe = vpv.parse(pdw["Pe"])
    ex_de, add_de = vpv.parse(pdw["De"])
    return {"S": S, "Pe": list(vpv.pe_basis(om, ver.SETS, ex_pe, steep_pd, add_pe)),
            "De": list(vpt.de_basis(om, ver.SETS, ex_de, steep_pd, add_de))}


def sizes(names=tuple(SETS)):
    return {n: {L: len(b) for L, b in bases(n).items()} for n in names}


# --------------------------------------------------------------------------------------- the jobs

def jobs():
    """[(set, part, L or None)] in the order of task W3c4: the main set first."""
    out = []
    for n, spec in SETS.items():
        for L in spec["ver"]:
            out.append((n, "ver", L))
        if spec["pwf"]:
            out.append((n, "pwf", None))
    return out


def command(n, part, L, workers="WORKERS"):
    base = "OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rule.py"
    return f"{base} ver {n} {L} {workers}" if part == "ver" else f"{base} pwf {n} {workers}"


def commands(show=True):
    lines = [command(*j) for j in jobs()]
    if show:
        print("\n".join(lines))
    return lines


def run_ver(n, L, workers, panels=None):
    import he_el1p_rows as R
    spec = SETS[n]
    if L not in spec["ver"]:
        raise SystemExit(f"set {n} builds P_ver's channels {spec['ver']} only (the others are {spec['ref']}'s)")
    b = bases(n)[L]
    variant = s_words(spec) if L == "S" else pd_words(spec)[L]
    return R.build(f"{n}_ver{L}", L, spec["omega_ch"], spec["ladder"], variant, workers, spec["phis"],
                   tuple(panels or spec["panels"]), out_dir=OUT, basis=b)


def run_pwf(n, workers, panels=None):
    import he_el1p_pwf_rows as PR
    spec = SETS[n]
    if not spec["pwf"]:
        raise SystemExit(f"set {n} takes {spec['ref']}'s P_pwf records")
    return PR.build(f"{n}_pwf", spec["omega_ch"], spec["ladder"], spec["s"][0], workers, spec["phis"],
                    tuple(panels or spec["panels"]), out_dir=OUT, bases=bases(n))


def merge(n, part, omega_phi, out_dir=OUT):
    """Join a job's panel files: P_pwf's by he_el1p_pwf_rows.merge (its own header), P_ver's by he_el1p_rows.merge."""
    if part == "pwf":
        import he_el1p_pwf_rows as PR
        return PR.merge(f"{n}_pwf", omega_phi, out_dir=out_dir)
    import he_el1p_rows as R
    return R.merge(f"{n}_{part}", omega_phi, out_dir=out_dir)


# --------------------------------------------------------------------------------------- records and I1

def load(n, part, omega_phi, out_dir=OUT):
    """One record: the merged file <SET>_<PART>_phi<omega>.json, else the one file of a job run with the set's own
    panels (the drivers add the panels to the name when they are not P0, P1, P2: M5's '_P0P1P2X')."""
    base = os.path.join(out_dir, f"{n}_{part}_phi{omega_phi}")
    for path in (base + ".json", base + "_" + "".join(SETS[n]["panels"]) + ".json"):
        if os.path.exists(path):
            return json.load(open(path, encoding="utf-8"))
    raise FileNotFoundError(base + ".json")


def records_of(n, omega_phi, get=None, ver_from=None):
    """(pwf, {L: pver}) of set n at Phi(omega), unbuilt parts from its ref; ver_from {L: set} overrides P_ver's."""
    get = get or load
    spec = SETS[n]
    pwf = get(n if spec["pwf"] else spec["ref"], "pwf", omega_phi)
    pver = {}
    for L in CH:
        src = (ver_from or {}).get(L) or (n if L in spec["ver"] else spec["ref"])
        pver[L] = get(src, f"ver{L}", omega_phi)
    return pwf, pver


def i1(pwf, pver, c, form="B"):
    import he_el1p as e1
    import he_el1p_sum as su
    rows, poles = su.assemble(pwf, pver, form)
    return e1.estimate(rows, c, poles=poles)


def rule_constants(omega_phi, pwf, form="B", model="cusp", step=False):
    """he_el1p_const.constants as the rule takes them: t2_tail "rule" for the value (Phi(7)), True for the Phi step."""
    import he_el1p_const as cst
    return cst.constants(omega_phi, form, model, pwf, t2_tail=True if step else "rule")


def d1_band(res, bias_he, lam, delta, half, s):
    """U_D1 from the direct check's residuals {window: r_w}, He⁺'s biases {window: b_w}, lambda, the D1 used (delta
    from D1,pr), kappa rho's half range and the T2 steps added: (U_D1, lo, hi)."""
    lo = min(res[w] - abs(lam - 1) * abs(bias_he[w]) for w in res)
    hi = max(res[w] + abs(lam - 1) * abs(bias_he[w]) for w in res)
    return max(abs(lo - delta), abs(hi - delta), half) + abs(s), lo, hi


def d1_check(pwf, pver, c_rule, c_plain, lam):
    """The direct check of the printed D1 on the main set's rows (he_el1p_formula, sections 138 and 139)."""
    import he_el1p_formula as fm
    F, a1 = fm.from_records(pwf, pver, "B")
    got = fm.check(F, {"A1": a1, "B1": c_rule["B1"], "C1": c_rule["C1"]}, c_plain["D1pr"], z_out=1)
    b1 = fm.part_bias(None)
    res = {w: got[(MAIN_FORM, w)][1] for w in CHECK_WINDOWS}
    bias = {w: b1[(MAIN_FORM, w)] for w in CHECK_WINDOWS}
    return res, bias


def lam_phi(omega_phi=OMEGA_PHI):
    """lambda = B1,pr(Phi)/B1(He⁺), B1(He⁺) = sqrt2 Z^5 at Z = 2 (section 139 item 2)."""
    import he_el1p_const as cst
    mp.mp.dps = DPS
    return cst.bc(cst.cusp(omega_phi))["B1pr"] / (mp.sqrt(2) * 32)


def _num(x):
    """mpf of an mpf, a string or an fmpq."""
    if hasattr(x, "p") and hasattr(x, "q"):
        return mp.mpf(int(x.p)) / mp.mpf(int(x.q))
    return mp.mpf(x)


def value(get=None, consts=None, d1=None, gaps=None, p_l1_0=None, show=True, synthetic=False):
    """I1*, E_L1*, u and the guards from the stored records. get(set, part, omega) loads a record; consts(omega, pwf,
    form, model, step) gives the constants; d1(pwf, pver, c) gives (U_D1, lo, hi, slope) and gaps(pver) the source gaps
    {L: gap}; p_l1_0 {form: P_L1(0)} on Phi(7). The defaults are the rule's; `fake` passes synthetic ones."""
    import he_el1p as e1
    import he_el1p_sum as su
    mp.mp.dps = DPS
    consts = consts or (lambda om, pwf, form="B", model="cusp", step=False:
                        rule_constants(om, pwf, form, model, step))
    I, est, recs = {}, {}, {}

    def run(key, n, om, form="B", ver_from=None, step=False):
        pwf, pver = records_of(n, om, get, ver_from)
        c = consts(om, pwf, form, "cusp", step)
        est[key] = i1(pwf, pver, c, form)
        recs[key] = (pwf, pver)
        I[key] = est[key]["I1"]
        return I[key]

    run("main", "M5", OMEGA_PHI)
    run("main A", "M5", OMEGA_PHI, "A")
    for n in ("M5", "C4"):
        run(f"{n} 7 step", n, OMEGA_PHI, step=True)
        run(f"{n} 6 step", n, OMEGA_PHI_STEP, step=True)
    for n in ("C4", "Q4", "QL4", "X4") + STEEP_SETS:
        run(n, n, OMEGA_PHI)
    run(MIXED[0], "C4", OMEGA_PHI, ver_from={"S": "X4"})
    run(MIXED[1], "M5", OMEGA_PHI, ver_from={"S": "X5S"})
    main, pwf, pver = est["main"], *recs["main"]
    c_main = consts(OMEGA_PHI, pwf, "B", "cusp", False)
    u = {"u_quad": U_QUAD,
         "u_tail": max(abs(main["I1_a"] - main["I1"]), abs(main["I1_b"] - main["I1"])) + U_CAL,
         "u_forms": abs(I["main A"] - I["main"])}
    if d1 is None:
        import he_el1p_const as cst
        u["u_BC"] = abs(cst.u_bc(OMEGA_PHI, "B")[0])
        c_plain = cst.constants(OMEGA_PHI, "B", "cusp", pwf, t2_tail=False)     # D1,pr without the T2 steps
        res, bias = d1_check(pwf, pver, c_main, c_plain, lam_phi())
        U, lo, hi = d1_band(res, bias, lam_phi(), c_main["T2 steps added"] + c_main["g"], c_main["u_g"],
                            c_main["T2 steps added"])
        slope = e1.slopes({k: (mp.mpf(0), mp.mpf(0)) for k in e1.grid()},
                          {n: mp.mpf(0) for n in ("A1", "B1", "C1", "D1")})["D1"]
    else:
        U, lo, hi, slope, u["u_BC"] = d1(pwf, pver, c_main)
    u["u_D"] = abs(slope) * U
    u["u_phi"] = 2 * abs(I["M5 7 step"] - I["M5 6 step"])
    u["u_ch"] = 2 * abs(I["main"] - I["C4"])
    u["u_sep"] = abs((I["M5 7 step"] - I["M5 6 step"]) - (I["C4 7 step"] - I["C4 6 step"]))
    u["u_ladder"] = 2 * (abs(I["Q4"] - I["C4"]) + abs(I["QL4"] - I["Q4"]))
    u["u_extra"] = 2 * abs(I["X4"] - I["C4"])
    u["u_steep"] = 2 * sum(abs(I[n] - I["C4"]) for n in STEEP_SETS)
    if gaps is None:
        import he_el1p_pver as P
        gap = {L: _num(P.exact_c([OMEGA_PHI], L)[OMEGA_PHI]) - mp.mpf(pver[L]["c_L"][L]) for L in CH}
    else:
        gap = gaps(pver)
    u["u_basis"] = sum(K_GAP[L] * abs(gap[L]) for L in CH)
    u_total = mp.fsum(u.values())
    # guards
    g = {}
    if p_l1_0 is None:
        import he_2p_l1_k0 as k0m
        p_l1_0 = k0m.pl1_closed(OMEGA_PHI)
    gm = su.guards(pwf, pver, "B", main, p_l1_0=p_l1_0)
    g["g1"] = gm["g1"]
    g["g1 form A"] = (su.guards(pwf, pver, "A", p_l1_0=p_l1_0)["g1"][0], None)
    rms = max(max(e["rms"], e["rms_a"], e["rms_b"]) for e in est.values())
    g["g2"] = (rms, rms < RMS)
    g3, k0ok, dk0, a1s = [], [], [], {}
    for key, (pw_, pv_) in recs.items():
        gg = su.guards(pw_, pv_, "B")
        g3.append(gg["g3"][1])
        k0ok.append(gg["k0"][1])
        if key not in MIXED:            # g6's two sums take P_ver's 3S from another set: two 3S bases, two k0
            dk0.append(abs(gg["k0 pwf - k0 ver"][0]))
        a1s.setdefault(pw_["omega"], []).append(su.a1(pw_, "B"))
    g["g3"] = (g3, all(x is True for x in g3) if any(x is not None for x in g3) else None)
    g["g4"] = ((k0ok, max(dk0)), all(k0ok) and max(dk0) < DK0)
    spread = max(max(v) - min(v) for v in a1s.values())
    g["g5"] = (spread, spread < DA1)
    s5, s4 = I[MIXED[1]] - I["main"], I[MIXED[0]] - I["C4"]
    g["g6"] = ((s5, s4), abs(s5) <= abs(s4))
    out = {"I1": main["I1"], "E_L1": 2 * main["I1"] / (3 * mp.pi), "u": u, "u_I1": u_total,
           "u_E_L1": 2 * u_total / (3 * mp.pi), "guards": g,
           "passed": all(v[1] is True or (v[1] is None and (name == "g1 form A" or (synthetic and name == "g3")))
                         for name, v in g.items()),
           "D1 band": (lo, hi, U), "I": I}
    if show:
        print(("SYNTHETIC RECORDS (he_el1p_sum.FAKE), NOT HELIUM: " if synthetic else "") +
              f"Rule {RULE}: I1* {mp.nstr(out['I1'], 10)} +- {mp.nstr(u_total, 3)}, E_L1* "
              f"{mp.nstr(out['E_L1'], 10)} +- {mp.nstr(out['u_E_L1'], 3)} (alpha^7 m; estimates)")
        for name, v in u.items():
            print(f"  {name} {mp.nstr(v, 4)}")
        for name, (m, ok) in g.items():
            print(f"  {name}: {m if not isinstance(m, mp.mpf) else mp.nstr(m, 4)} -> {ok}")
        print("  all guards passed" if out["passed"] else "  A GUARD FAILED: the value is exploratory")
    return out


# ------------------------------------------------------------------------------- the pipeline on synthetic records

def fake_store(shift=None):
    """Synthetic records for every set and Phi (he_el1p_sum.fake_records), with an optional shift
    {(set, part): d}, part "verPe" (d added to 3Pe's free-pole amplitude) or "verS" (d added to alpha W_S/N), to give
    one set a known step. Returns get(set, part, omega) and the store."""
    import he_el1p_sum as su
    shift = shift or {}
    store = {}
    for n, spec in SETS.items():
        for om in spec["phis"]:
            sp = json.loads(json.dumps(su.FAKE))
            sp["omega"] = om
            sp["k0 ver"] = sp["k0 pwf"]         # one 3S basis for both parts (the rule's), so one k0
            for (sn, part), d in shift.items():
                if sn == n and part == "verPe":
                    a, k = sp["free"]["Pe"]
                    sp["free"]["Pe"] = (mp.nstr(mp.mpf(a) + mp.mpf(d), 30), k)
                elif sn == n and part == "verS":
                    sp["alpha W_S/N"] = mp.nstr(mp.mpf(sp["alpha W_S/N"]) + mp.mpf(d), 30)
            pwf, pver, exact = su.fake_records(sp)
            store[(n, "pwf", om)] = pwf
            for L in CH:
                store[(n, f"ver{L}", om)] = pver[L]
            store[(n, "exact", om)] = exact
    return (lambda n, part, om: store[(n, part, om)]), store


def fake(shift=None, show=True):
    """value() on synthetic records with exact constants (each record set's own), no D1 check (U_D1 = 0) and no gaps."""
    get, store = fake_store(shift)

    def consts(om, pwf, form="B", model="cusp", step=False):
        # the exact constants of the records' own poles (the shift changes the free pole's A1 and D1)
        for (n, part, o), rec in store.items():
            if part == "pwf" and rec is pwf:
                return dict(store[(n, "exact", o)][form][1])
        raise KeyError("record not in the store")

    def d1(pwf, pver, c):
        return mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(-13.47), mp.mpf(0)
    return value(get, consts, d1, gaps=lambda pver: {L: mp.mpf(0) for L in CH}, p_l1_0=_fake_p0(store), show=show,
                 synthetic=True), store


def _fake_p0(store):
    import he_el1p_sum as su
    pwf, pver = store[("M5", "pwf", OMEGA_PHI)], {L: store[("M5", f"ver{L}", OMEGA_PHI)] for L in CH}
    return su.at_zero(pwf, pver, "B")["P_L1,N(0) <P^2>"] - mp.mpf("5e-4")


SMOKE_N = {"S": 20, "Pe": 10, "De": 10}


def smoke(n="C4", omega_phi=2, workers=2, out_dir=None):
    """The rule's job code on a basis that is not the rule's: the first SMOKE_N functions of each of set n's channel
    bases, Phi(2), G(12)'s 36 nodes and k = 0 (panel X), written under /tmp; then the records composed as `value`
    composes them, the sum through the estimator with zero constants, and he_el1p_sum's guards. Never a rule row."""
    import tempfile
    import time
    import he_el1p_pwf_rows as PR
    import he_el1p_rows as R
    import he_el1p_sum as su
    out_dir = out_dir or tempfile.mkdtemp(prefix="he_el1p_rule_smoke_")
    spec = SETS[n]
    b = {L: v[:SMOKE_N[L]] for L, v in bases(n).items()}
    t0 = time.time()
    panels = ("P0", "P1", "P2", "X")
    for L in CH:
        R.build(f"{n}_ver{L}", L, spec["omega_ch"], spec["ladder"], "smoke", workers, (omega_phi,), panels,
                out_dir=out_dir, basis=b[L])
    PR.build(f"{n}_pwf", spec["omega_ch"], spec["ladder"], spec["s"][0], workers, (omega_phi,), panels,
             out_dir=out_dir, bases=b)
    for part in ("pwf",) + tuple(f"ver{L}" for L in CH):     # C4's panels are P0, P1, P2: join the P0P1P2X files
        merge(n, part, omega_phi, out_dir=out_dir)
    get = lambda m, part, om: load(m, part, om, out_dir=out_dir)     # noqa: E731
    pwf, pver = records_of(n, omega_phi, get)
    c = {k: mp.mpf(0) for k in ("A1", "B1", "C1", "D1")}
    est = i1(pwf, pver, c)
    g = su.guards(pwf, pver, "B", est)
    z = su.at_zero(pwf, pver, "B")
    print(f"smoke ({n}'s first {SMOKE_N} functions, Phi({omega_phi}), {workers} workers, {round(time.time() - t0)} s; "
          f"files in {out_dir}): I1 with zero constants {mp.nstr(est['I1'], 8)}, rms {mp.nstr(est['rms'], 3)}; "
          f"k0 pwf {pwf['k0']}, k0 ver {pver['S']['k0']}; g3 {g['g3'][1]} (max (e) {g['g3'][0][0]}); "
          f"P_L1,N(0) {mp.nstr(z['P_L1,N(0) <P^2>'], 8)}")
    return pwf, pver, est, g


def main(argv):
    cmd = argv[0] if argv else "commands"
    if cmd == "sizes":
        for n, s in sizes(tuple(argv[1:]) or tuple(SETS)).items():
            print(f"  {n}: {s} ({sum(s.values())} functions)")
    elif cmd == "commands":
        commands()
    elif cmd == "ver":
        run_ver(argv[1], argv[2], int(argv[3]), argv[4].split(",") if len(argv) > 4 else None)
    elif cmd == "pwf":
        run_pwf(argv[1], int(argv[2]), argv[3].split(",") if len(argv) > 3 else None)
    elif cmd == "merge":
        merge(argv[1], argv[2], int(argv[3]))
    elif cmd == "fake":
        fake()
        out, _ = fake({("X4", "verPe"): "0.01"}, show=False)
        print(f"  with X4's 3Pe free pole amplitude + 0.01: u_extra {mp.nstr(out['u']['u_extra'], 10)} "
              f"(exact 2 x 0.01 x 0.05 ln 20 = {mp.nstr(2 * mp.mpf('0.01') * mp.mpf('0.05') * mp.log(20), 10)})")
    elif cmd == "smoke":
        smoke()
    elif cmd == "value":
        value()
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
