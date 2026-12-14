"""RV1 area E (reviewer's own code): YPP23 eq:4 (E^(7,0)) and E_sec read MECHANICALLY from the LaTeX by the
reviewer's own converter, and compared with the project's transcription (helium/derivation/c1-coefficient/
e70_parts.py, expressions E70 and ESEC, imported read-only: the comparison target, not a tool).

Tests the transcription of eq:4 only. It does not test the inputs or the formula itself.
Usage: python rv1e_eq4_reading.py /tmp/rv1_src/2211.17062v1/x/helike_ma7_4.tex <repository root>
Source: arXiv:2211.17062v1, helike_ma7_4.tex, eq:4 (label eq:4) and E_sec (the align that starts with E_{\\rm sec}).
"""
import re
import sys
import pathlib
import sympy as sp
from sympy import log, pi, zeta

tex_path, root = sys.argv[1], pathlib.Path(sys.argv[2])
lines = open(tex_path, encoding="utf-8").read().splitlines()


def block(start_pred):
    i0 = next(i for i, l in enumerate(lines) if start_pred(l))
    i1 = next(i for i in range(i0, len(lines)) if r"\end{align}" in lines[i])
    return i0, i1, "\n".join(lines[i0:i1 + 1])


def read_group(s, i):
    while s[i].isspace():
        i += 1
    if s[i] == "{":
        depth, j = 1, i + 1
        while depth:
            depth += {"{": 1, "}": -1}.get(s[j], 0)
            j += 1
        return s[i + 1:j - 1], j
    return s[i], i + 1


def fracs(s):
    while True:
        k = s.find(r"\frac")
        if k < 0:
            return s
        a, j = read_group(s, k + 5)
        b, j = read_group(s, j)
        s = s[:k] + f"(({fracs(a)})/({fracs(b)}))" + s[j:]


def convert(tex, lhs):
    s = tex[tex.index("=", tex.index(lhs)) + 1:]
    s = s[:s.index(r"\end{align}")]

    def second_order(m):
        c = m.group(1)
        return " S_FS " if "fs" in c else (" S_HR " if "H_R'" in c else (" S_R3 " if "r^3" in c else " UNKNOWN "))
    s = re.sub(r"\\Big<(.*?)\\Big>", second_order, s, flags=re.S)
    s = s.replace(r"\{", "(").replace(r"\}", ")")
    s = re.sub(r"\\widetilde\{Q\}_\{(\w+)\}", r" Qt\1 ", s)
    s = re.sub(r"Q_\{(\w+)\}", r" Q\1 ", s)
    for a, b in ((r"E_{\rm sec}", " Esec "), ("E_0", " E0 "), ("E_4", " E4 "), (r"\beta_L", " betaL "),
                 ("B_{50}", " B50 "), ("C_{40}", " C40 "), (r"\zeta(3)", " ZETA3 "),
                 (r"\ln^2 2", " LOG2**2 "), (r"\ln 2", " LOG2 "), (r"\pi", " PI ")):
        s = s.replace(a, b)
    for m in (r"\nonumber", r"\\", "&", r"\,", r"\ ", r"\Bigg", r"\Big", r"\bigg", r"\big"):
        s = s.replace(m, " ")
    s = re.sub(r"\\(?=\s)", " ", s)          # a control space split over a line break
    s = s.replace("[", "(").replace("]", ")")
    s = fracs(s)
    s = s.replace("^", "**")
    s = s.strip().rstrip(".,").strip()
    assert "\\" not in s and "{" not in s and "}" not in s and "UNKNOWN" not in s, s
    toks = re.findall(r"\*\*|[A-Za-z_][A-Za-z_0-9]*|\d+|[()+\-/]", s)
    assert "".join(toks) == re.sub(r"\s+", "", s), "tokenizer lost characters"
    out = []
    for t in toks:
        if out:
            lv = out[-1] == ")" or out[-1][0].isalnum()
            rv = t == "(" or t[0].isalnum()
            if lv and rv:
                out.append("*")
        out.append(t)
    return " ".join(out)


def to_sympy(py):
    names = sorted(set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", py)))
    loc = {n: sp.Symbol(n) for n in names}
    loc.update(LOG2=log(2), PI=pi, ZETA3=zeta(3))
    return sp.sympify(py, locals=loc)


a0, a1, tex4 = block(lambda l: r"\label{eq:4}" in l)
b0, b1, texs = block(lambda l: l.strip().startswith(r"E_{\rm sec} = "))
print(f"eq:4 at lines {a0 + 1}-{a1 + 1}; E_sec at lines {b0 + 1}-{b1 + 1}")
mine70 = to_sympy(convert(tex4, "E^{(7,0)}"))
mine_sec = to_sympy(convert(texs, r"E_{\rm sec}"))
print("symbols in the reviewer's reading of eq:4:", ", ".join(sorted(str(x) for x in mine70.free_symbols)))
print("symbols in the reviewer's reading of E_sec:", ", ".join(sorted(str(x) for x in mine_sec.free_symbols)))

sys.dont_write_bytecode = True      # read-only import: leave no cache files in the project's directories
sys.path.insert(0, str(root / "helium" / "derivation" / "c1-coefficient"))
import e70_parts as ep  # noqa: E402  (project's transcription)

theirs70 = sp.sympify(str(ep.E70), locals={str(x): sp.Symbol(str(x)) for x in ep.E70.free_symbols})
theirs_sec = sp.sympify(str(ep.ESEC), locals={str(x): sp.Symbol(str(x)) for x in ep.ESEC.free_symbols})
d70 = sp.simplify(sp.expand(mine70 - theirs70))
dsec = sp.simplify(sp.expand(mine_sec - theirs_sec))
print("eq:4:  reviewer's mechanical reading minus the project's transcription =", d70)
print("E_sec: reviewer's mechanical reading minus the project's transcription =", dsec)
Z, Qt57, Q22, E0, E4 = sp.symbols("Z Qt57 Q22 E0 E4")
e = sp.expand(mine70)
cq = e.coeff(Qt57, 1).coeff(Z, 2)
print("coefficient of Z^2 Qt57 in E^(7,0) (the weight of Qt57_1 in c1^(7,0)):", cq, "=", sp.N(cq, 10))
print("  => the reviewer's Qt57_1 (0.332505678, against the project's 0.332534) moves c1^(7,0) by",
      sp.N(cq * (0.332505678 - 0.332534), 3))
