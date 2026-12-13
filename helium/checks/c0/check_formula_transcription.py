"""Mechanical second reading of the formulas transcribed by hand in formulas.py (check C0).

The hand transcription in formulas.py is the one C0 evaluates. This script reads the same lines
of the arXiv LaTeX sources a second way: it converts the LaTeX to SymPy with fixed text rules
(no judgment per term), and checks that the difference from the hand transcription expands to
exactly zero. A term dropped, doubled or mistyped in either reading shows up as a difference.

The LaTeX sources are not stored in this repository. Download them first:
    mkdir -p /tmp/c0src/pyp21 /tmp/c0src/pyp21r
    curl -sL https://arxiv.org/e-print/2103.01037v2 | gunzip > /tmp/c0src/pyp21/hea7lamb_v2.tex
    curl -sL https://arxiv.org/e-print/2012.00503v2 | gunzip > /tmp/c0src/pyp21r/hela7rad_corrected2.tex
then run from the repository root:
    python helium/checks/c0/check_formula_transcription.py /tmp/c0src/pyp21/hea7lamb_v2.tex /tmp/c0src/pyp21r/hela7rad_corrected2.tex
The script checks the SHA-256 of each file before reading it. Its output is committed as
check_formula_transcription_output.txt.
"""

import hashlib
import pathlib
import re
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import formulas as fm  # noqa: E402

SHA256 = {  # of the decompressed .tex files read on 2026-12-13
    "hea7lamb_v2.tex": "df23ca822e693bfae9ecccf49bd80f2bc1f6a1d2e10a4680ffe38ed1b5ddf49e",
    "hela7rad_corrected2.tex": "818a6e37a35c5917e5b1de6cb6c4c75a13c01611925d6c368b3132b3509b59d4",
}

FUNCS = {"log", "zeta", "polygamma"}
LOCALS = {name: sp.Symbol(name) for name in fm.Q_NAMES + [
    "Z", "E0", "E4", "L", "La", "S_HR", "S_EX", "S_SPIN", "B50", "a4", "beta", "lnZa", "lnLam", "SEC", "n"]}
LOCALS.update({"pi": sp.pi, "log": sp.log, "zeta": sp.zeta, "EulerGamma": sp.EulerGamma, "polygamma": sp.polygamma})


def read_group(s, i):
    """Return the content of the brace group (or the single character) at s[i], and the next index."""
    while s[i] == " ":
        i += 1
    if s[i] != "{":
        return s[i], i + 1
    depth, j = 0, i
    while True:
        if s[j] == "{":
            depth += 1
        elif s[j] == "}":
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
        j += 1


def expand_frac(s):
    out, i = [], 0
    while i < len(s):
        if s.startswith("\\frac", i):
            num, i = read_group(s, i + 5)
            den, i = read_group(s, i)
            out.append(f"(({expand_frac(num)})/({expand_frac(den)}))")
        else:
            out.append(s[i])
            i += 1
    return "".join(out)


RULES = [  # (regex, replacement), applied in order to the joined LaTeX text
    (r"%[^\n]*", ""),
    (r"(\d)\\,(\d)", r"\1\2"),  # digit groups: 84\,071 -> 84071
    (r"\\frac\s*(\d)\s*\\pi", r"((\1)/(pi))"),  # \frac1\pi
    (r"\\label\{[^}]*\}", ""), (r"\\nonumber", ""), (r"\\hspace\*?\{[^}]*\}", ""),
    (r"\\\\", " "), (r"&", " "), (r"\\[,!;]", " "), (r"\\\s", " "),
    (r"\\(bigg|Bigg|big|Big)(l|r)?", ""), (r"\\left|\\right", ""),
    # second-order matrix elements -> the symbols of formulas.py
    (r"\\langle\s*H_R'\s*\\frac\{1\}\{\(E_0-H_0\)'\}\s*H_R\s*\\rangle", " S_HR "),
    (r"\\langle\s*H_\\textrm\{exch\}\^\{\(5\)\}\s*\\frac\{1\}\{\(E_0-H_0\)'\}\s*H_R\s*\\rangle", " S_EX "),
    (r"\\langle\s*H''\^\{\(5\)\}\s*\\frac\{1\}\{\(E_0-H_0\)'\}\s*H''\^\{\(4\)\}\s*\\rangle", " (S_SPIN/2) "),
    (r"E_\\textrm\{(exch|SE|VP)\}\^\{?\\rm\s*\{?sec\}?\}?", " SEC "),
    # logarithms
    (r"\\ln\^2\s*\\frac\{\\alpha\^\{-2\}\}\{2\}", " L**2 "), (r"\\ln\s*\\frac\{\\alpha\^\{-2\}\}\{2\}", " L "),
    (r"\\ln\s*\\alpha\^\{-2\}", " La "),
    (r"\\ln\s*\^\{?4\}?\s*2", " log(2)**4 "), (r"\\ln\s*\^\{?2\}?\s*2", " log(2)**2 "), (r"\\ln\s*2", " log(2) "),
    (r"\\ln\^2\s*\[\s*\\frac\{\\Lambda\}\{\(Z\s*\\alpha\)\^2\}\s*\]", " (lnLam-2*lnZa)**2 "),
    (r"\\ln\s*\[\s*\\frac\{\\Lambda\}\{\(Z\s*\\alpha\)\^2\}\s*\]", " (lnLam-2*lnZa) "),
    (r"\\ln\s*\(Z\s*\\alpha\)", " lnZa "), (r"\\ln\s*\(2\s*\\Lambda\)", " (log(2)+lnLam) "),
    (r"\\ln\^2\s*\\Lambda", " lnLam**2 "), (r"\\ln\s*\\Lambda", " lnLam "),
    (r"\\ln\s*\[\s*\(Z\s*\\alpha\)\^\{-2\}\s*\]", " (-2*lnZa) "),
    (r"\\ln\s*\\frac\{n\}\{2\}", " log(n/2) "),
    # constants and symbols
    (r"\\zeta\((\d)\)", r" zeta(\1) "), (r"\\pi", " pi "), (r"\\beta", " beta "), (r"\\gamma", " EulerGamma "),
    (r"\\Psi\(n\)", " polygamma(0,n) "),
    (r"E\^\{\(4\)\}", " E4 "), (r"E_0", " E0 "), (r"\{a_4\}", " a4 "), (r"a_4", " a4 "), (r"B_\{50\}", " B50 "),
    (r"Q_\{6T\}", " Q6T "), (r"Q_\{(\d+)\}", r" Q\1 "), (r"Q_(\d)", r" Q\1 "),
    (r"\^\{([^{}]*)\}", r"**(\1)"),
    # \over fractions of eq:QED3
    (r"\{\{([^{}]*)\}\s*\\over\s*\{([^{}]*)\}\}", r"((\1)/(\2))"), (r"\{([^{}]*)\\over([^{}]*)\}", r"((\1)/(\2))"),
    (r"\\\{", "("), (r"\\\}", ")"), (r"\[", "("), (r"\]", ")"),
]


def to_python(tex):
    s = tex
    for pat, rep in RULES:
        s = re.sub(pat, rep, s)
    s = expand_frac(s)
    s = re.sub(r"\^\{([^{}]*)\}", r"**(\1)", s)
    s = re.sub(r"\^(\d)", r"**\1", s)
    s = s.replace("{", "(").replace("}", ")")
    if "\\" in s:
        raise ValueError(f"unconverted LaTeX left: {s[s.index(chr(92)):][:60]!r}")
    # explicit products: tokenize and insert * between adjacent operands
    s = s.strip().rstrip(",. ")
    toks = re.findall(r"\d+\.\d+|\d+|[A-Za-z_][A-Za-z_0-9]*|\*\*|[-+*/(),=<>]", s)
    out = []
    for t in toks:
        if out:
            prev = out[-1]
            prev_operand = (re.fullmatch(r"\d+(\.\d+)?|[A-Za-z_]\w*", prev) and prev not in FUNCS) or prev == ")"
            next_operand = re.fullmatch(r"\d+(\.\d+)?|[A-Za-z_]\w*", t) or t == "("
            if prev_operand and next_operand:
                out.append("*")
        out.append(t)
    return "".join(out)


def parse(tex, lhs_regex):
    py = to_python(tex)
    m = re.search(lhs_regex, py)
    if not m:
        raise ValueError(f"left-hand side {lhs_regex!r} not found in {py[:80]!r}")
    rhs = py[m.end():].rstrip(",.")
    return sp.sympify(rhs, locals=LOCALS)


def lines(path, a, b):
    text = path.read_text(encoding="utf-8").splitlines()
    return "\n".join(text[a - 1:b])


CHECKS = [  # (name, file key, first line, last line, regex for the left-hand side, hand transcription)
    ("E_exch first order + sec", "pyp21", 245, 258, r"^E\*\*\(\(7\)\)_\\?textrm\(exch\)=|=", fm.EXCH_FIRST + sp.Symbol("SEC")),
    ("E_exch^sec", "pyp21", 272, 275, r"=", fm.EXCH_SEC),
    ("E_SE first order + sec", "pyp21", 297, 326, r"=", fm.SE_FIRST + sp.Symbol("SEC")),
    ("E_SE^sec", "pyp21", 332, 334, r"=", fm.SE_SEC),
    ("E_VP first order + sec", "pyp21", 389, 396, r"=", fm.VP_FIRST + sp.Symbol("SEC")),
    ("E_VP^sec", "pyp21", 402, 403, r"=", fm.VP_SEC),
    ("E_rad2 (eq:QED2)", "pyp21", 412, 412, r"=", fm.RAD2),
    ("E_rad3 (eq:QED3)", "pyp21", 418, 427, r"=", fm.RAD3),
    ("E_SE(He+, 1S)", "pyp21", 679, 682, r"=", fm.HEP_SE),
    ("E_L(He+, 1S)", "pyp21", 683, 684, r"=", fm.HEP_L),
    ("E_Ue(hydr, nS), n = 1 (PYP21r)", "pyp21r", 2215, 2215, r"=", fm.Z**6 * fm._UE_BRACKET_1S),
    ("E_WK coefficient (PYP21r)", "pyp21r", 2224, 2224, r"=", None),
]


def strip_lhs(tex):
    """Drop the printed left-hand side up to the first '=' (the converter would mangle it)."""
    i = tex.index("=")
    return tex[i + 1:]


def main(pyp21_path, pyp21r_path):
    paths = {"pyp21": pathlib.Path(pyp21_path), "pyp21r": pathlib.Path(pyp21r_path)}
    out = ["Check C0: mechanical second reading of the transcribed formulas", ""]
    for key, p in paths.items():
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        expect = SHA256.get(p.name)
        status = "matches the recorded SHA-256" if expect == digest else (
            "no SHA-256 recorded" if expect is None else "DIFFERS from the recorded SHA-256")
        out.append(f"{p.name}: SHA-256 {digest} ({status})")
    out.append("")
    n_ok = 0
    for name, key, a, b, _lhs, hand in CHECKS:
        tex = strip_lhs(lines(paths[key], a, b))
        if name.startswith("E_WK"):
            # (19/45 - pi^2/27) < Z^3 delta^3(r_1) + Z^3 delta^3(r_2) >: read the coefficient only
            tex = tex.split("\\Big<")[0]
        py = to_python(tex).rstrip(",.")
        read = sp.sympify(py, locals=LOCALS)
        if name.startswith("E_Ue"):
            read = read.subs(sp.Symbol("n"), 1)
        if name.startswith("E_WK"):
            hand = sp.Rational(19, 45) - sp.pi**2 / 27  # formulas.HEP_VP uses this coefficient
        diff = sp.simplify(sp.expand(read - hand))
        ok = diff == 0
        n_ok += ok
        out.append(f"{name:<34} {paths[key].name} lines {a}-{b}: difference {'0 (agree)' if ok else diff}")
    out.append("")
    out.append(f"{n_ok} of {len(CHECKS)} formulas agree exactly.")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    print(main(sys.argv[1], sys.argv[2]), end="")
