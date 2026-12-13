"""Momentum-space operator kernels for two-electron NRQED terms (task X1).

Every operator in the derivation is a product ("word") of elementary operators acting on
two-electron plane-wave states |p1, p2>:

    ("P", a, e)   the momentum of electron a, contracted with the vector e
    ("T",)        kinetic energy (p1^2 + p2^2)/2   (units m = 1)
    ("X", a, v)   exp(i v . r_a): shifts the momentum of electron a by v
    ("VN2",)      nuclear Coulomb potential of electron 2: shifts p2 by s; its kernel
                  V_N(s) = -4 pi Z alpha / s^2 is a common factor and is left out
    ("Vee", q)    electron-electron Coulomb potential: shifts p1 by +q and p2 by -q,
                  kernel 4 pi alpha / q^2; the factor 1/q^2 is kept, 4 pi alpha left out
    ("VeeNoFactor", q)  the same shifts as ("Vee", q) without the factor 1/q^2 (used when
                  1/q^2 depends on the photon momentum and is expanded separately)
    ("BT", e, q)  the transverse-photon (Breit) correction to the current of electron 1,
                  delta j_1 . e = -(4 pi alpha / q^2) e^i (delta^ij - q^i q^j / q^2) p2^j;
                  shifts p1 by +q and p2 by -q; the factor -(1/q^2)(...) is kept, 4 pi alpha
                  left out

A word acts right to left, so the word (A, B) is the operator product A B. The kernel of a word
between an incoming state and the outgoing state is a polynomial in scalar products (times
1/q^2 factors). Vectors are linear combinations of a fixed basis of symbolic vectors; scalar
products are SymPy symbols, so the algebra is valid in any dimension d. The only place where d
enters is the angular average over the photon direction n (function angular_average).

Conventions: momentum-space kernel of an operator O is <p'|O|p>; exp(i k.r) shifts p -> p + k;
the potential V(r) has kernel V~(p' - p). The incoming momenta are written as
p_a = P_a - Delta_a / 2, where Delta_a is the total momentum transferred to electron a and
P_a = (p_a + p_a')/2. For a real bound-state wave function the expectation value of any term
linear in P_1, P_2 (times a function of the transfers only) vanishes (function drop_linear_P).
"""

from itertools import product

import sympy as sp

K = sp.Symbol("K", positive=True)  # |k|, the photon momentum
d = sp.Symbol("d", positive=True)  # number of space dimensions, d = 3 - 2 eps

# "k1" is the first photon's momentum in the two-photon (seagull) terms of step 3 (middle_e4.py);
# adding it leaves every scalar-product symbol of steps 1 and 2 unchanged.
BASIS = ("P1", "P2", "Q", "s", "n", "k1", "e1", "e2")


class Vec:
    """A vector as a linear combination of BASIS vectors with SymPy coefficients."""

    def __init__(self, comps=None):
        self.c = {}
        for b, v in (comps or {}).items():
            v = sp.sympify(v)
            if v != 0:
                self.c[b] = v

    def __add__(self, other):
        out = dict(self.c)
        for b, v in other.c.items():
            out[b] = out.get(b, 0) + v
        return Vec(out)

    def __neg__(self):
        return Vec({b: -v for b, v in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def scale(self, f):
        return Vec({b: f * v for b, v in self.c.items()})

    def __repr__(self):
        return " + ".join(f"({v})*{b}" for b, v in self.c.items()) or "0"


def vec(name):
    return Vec({name: 1})


_DOT = {}


def dot_symbol(a, b):
    """Symbol for the scalar product of two basis vectors; n.n = 1."""
    a, b = sorted((a, b), key=BASIS.index)
    if a == "n" and b == "n":
        return sp.Integer(1)
    key = (a, b)
    if key not in _DOT:
        _DOT[key] = sp.Symbol(f"{a}.{b}")
    return _DOT[key]


def dot(u, v):
    return sp.Add(*[cu * cv * dot_symbol(a, b) for a, cu in u.c.items() for b, cv in v.c.items()])


# ---------------------------------------------------------------- operator algebra (words)

def op(*words):
    """An operator: a list of (coefficient, word) pairs; each word is a tuple of elementary ops."""
    return [(sp.Integer(1), w) for w in words]


def add(*ops):
    out = []
    for o in ops:
        out.extend(o)
    return out


def scale(o, f):
    return [(f * c, w) for c, w in o]


def mul(a, b):
    return [(ca * cb, wa + wb) for (ca, wa), (cb, wb) in product(a, b)]


def comm(a, b):
    return add(mul(a, b), scale(mul(b, a), -1))


def count(word, kind):
    return sum(1 for e in word if e[0] == kind)


# ---------------------------------------------------------------- kernel of a word

def apply_elementary(e, p1, p2):
    """Act with one elementary operator on |p1, p2>; returns (factor, p1_out, p2_out)."""
    kind = e[0]
    f = sp.Integer(1)
    if kind == "P":
        _, a, ev = e
        f = dot(ev, p1 if a == 1 else p2)
    elif kind == "T":
        f = (dot(p1, p1) + dot(p2, p2)) / 2
    elif kind == "X":
        _, a, v = e
        if a == 1:
            p1 = p1 + v
        else:
            p2 = p2 + v
    elif kind == "VN2":
        p2 = p2 + vec("s")
    elif kind == "Vee":
        q = e[1]
        f = 1 / dot(q, q)
        p1, p2 = p1 + q, p2 - q
    elif kind == "VeeNoFactor":
        q = e[1]
        p1, p2 = p1 + q, p2 - q
    elif kind == "BT":
        _, ev, q = e
        qq = dot(q, q)
        f = -(dot(ev, p2) - dot(ev, q) * dot(q, p2) / qq) / qq
        p1, p2 = p1 + q, p2 - q
    else:
        raise ValueError(kind)
    return f, p1, p2


def word_kernel(word, p1, p2):
    """Kernel of a word acting on |p1, p2> (vectors); returns (factor, p1_out, p2_out)."""
    f = sp.Integer(1)
    for e in reversed(word):
        ff, p1, p2 = apply_elementary(e, p1, p2)
        f *= ff
    return f, p1, p2


def kernel(o, delta1, delta2, select=None):
    """Sum of the kernels of the words of operator o (optionally only those with select(word)).

    The incoming momenta are p_a = P_a - delta_a/2; every selected word must transfer exactly
    delta1 to electron 1 and delta2 to electron 2 (checked).
    """
    p1_in = vec("P1") - delta1.scale(sp.Rational(1, 2))
    p2_in = vec("P2") - delta2.scale(sp.Rational(1, 2))
    total = sp.Integer(0)
    for c, w in o:
        if select is not None and not select(w):
            continue
        f, p1, p2 = word_kernel(w, p1_in, p2_in)
        for got, want in ((p1 - p1_in, delta1), (p2 - p2_in, delta2)):
            diff = got - want
            assert all(sp.simplify(v) == 0 for v in diff.c.values()), (w, diff)
        total += c * f
    return total


# ---------------------------------------------------------------- reductions

def symbols_with(name):
    return [s for (a, b), s in _DOT.items() if name in (a, b)]


def polarization_sum(expr):
    """Replace e1^i e2^j by delta_perp^ij(n) = delta^ij - n^i n^j (expr bilinear in e1, e2)."""
    e1s = [s for (a, b), s in _DOT.items() if "e1" in (a, b) and "e2" not in (a, b)]
    e2s = [s for (a, b), s in _DOT.items() if "e2" in (a, b) and "e1" not in (a, b)]
    if ("e1", "e2") in _DOT:
        raise ValueError("e1.e2 should not appear before the polarization sum")
    expr = sp.expand(expr)
    out = sp.Integer(0)
    for s1 in e1s:
        for s2 in e2s:
            c = expr.coeff(s1, 1).coeff(s2, 1)
            if c == 0:
                continue
            x = _other(s1, "e1")
            y = _other(s2, "e2")
            out += c * (dot_symbol(x, y) - dot_symbol("n", x) * dot_symbol("n", y))
    # check bilinearity: nothing left without e1 or e2
    rest = expr.subs({s: 0 for s in e1s})
    assert sp.expand(rest) == 0, "terms without e1"
    return sp.expand(out)


def polarization_sum_two(expr, k1, k2, K1, K2):
    """Two transverse photons joined at a seagull: replace e1^n e2^m by
    [dperp(k1) dperp(k2)]^{nm} = delta^{nm} - k1^n k1^m/K1^2 - k2^n k2^m/K2^2
                                  + k1^n (k1.k2) k2^m/(K1^2 K2^2)
    (sum over the polarizations of photon 1 (e1) and photon 2 (e2), with e1.e2 at the seagull).
    k1, k2 are Vec objects, K1, K2 their magnitudes (symbols). expr must be bilinear in e1, e2."""
    e1s = [s for (a, b), s in _DOT.items() if "e1" in (a, b) and "e2" not in (a, b)]
    e2s = [s for (a, b), s in _DOT.items() if "e2" in (a, b) and "e1" not in (a, b)]
    if ("e1", "e2") in _DOT:
        raise ValueError("e1.e2 should not appear before the polarization sum")
    expr = sp.expand(expr)
    k1k2 = dot(k1, k2)
    out = sp.Integer(0)
    for s1 in e1s:
        for s2 in e2s:
            c = expr.coeff(s1, 1).coeff(s2, 1)
            if c == 0:
                continue
            x = vec(_other(s1, "e1"))
            y = vec(_other(s2, "e2"))
            t = (dot(x, y) - dot(x, k1) * dot(k1, y) / K1**2 - dot(x, k2) * dot(k2, y) / K2**2
                 + dot(x, k1) * k1k2 * dot(k2, y) / (K1**2 * K2**2))
            out += c * t
    rest = expr.subs({s: 0 for s in e1s})
    assert sp.expand(rest) == 0, "terms without e1"
    return sp.expand(out)


def _other(sym, name):
    for (a, b), s in _DOT.items():
        if s == sym:
            return b if a == name else a
    raise KeyError(sym)


def _pairings(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for i in range(len(rest)):
        for p in _pairings(rest[:i] + rest[i + 1:]):
            yield [(first, rest[i])] + p


def angular_average(expr):
    """Average over the direction n of the photon in d dimensions.

    The average of n^{i1} ... n^{i2m} is the sum over pairings of products of deltas divided by
    d (d+2) ... (d+2m-2) (PYP20 Eqs. C1, C2 for m = 1, 2); odd powers average to zero.
    """
    nsyms = {s: _other(s, "n") for (a, b), s in _DOT.items() if "n" in (a, b) and a != b}
    expr = sp.expand(expr)
    if not nsyms:
        return expr
    poly = sp.Poly(expr, *nsyms.keys())
    out = sp.Integer(0)
    for monom, coeff in poly.terms():
        items = []
        for s, power in zip(nsyms.keys(), monom):
            items += [nsyms[s]] * power
        m2 = len(items)
        if m2 % 2:
            continue
        denom = sp.Integer(1)
        for j in range(m2 // 2):
            denom *= d + 2 * j
        tot = sp.Add(*[sp.Mul(*[dot_symbol(a, b) for a, b in p]) for p in _pairings(items)])
        out += coeff * tot / denom
    return sp.expand(out)


def p_degrees():
    """The scalar-product symbols that contain P1 or P2, each listed once, with their degree in
    P1, P2: P1.Q counts 1, P1.P2 and P2.P2 count 2."""
    out = {}
    for (a, b), s in _DOT.items():
        deg = (a in ("P1", "P2")) + (b in ("P1", "P2"))
        if deg:
            out[s] = deg
    return out


def drop_linear_P(expr):
    """Drop terms linear in P1, P2; assert that no higher powers of them remain. The degree of a
    monomial counts the P's inside each symbol (so P2.P2 or P1.P2 is degree 2, not 1)."""
    degs = p_degrees()
    expr = sp.expand(expr)
    if not degs:
        return expr
    psyms = list(degs)
    poly = sp.Poly(expr, *psyms)
    out = sp.Integer(0)
    for monom, coeff in poly.terms():
        deg = sum(degs[s] * m for s, m in zip(psyms, monom))
        if deg == 0:
            out += coeff
        elif deg == 1:
            continue
        else:
            raise AssertionError(f"term of degree {deg} in P: {monom}")
    return sp.expand(out)


def taylor_K(expr, order):
    """Coefficient of K**order in the Taylor expansion of expr at K = 0."""
    ser = sp.series(expr, K, 0, order + 1).removeO()
    return sp.expand(ser).coeff(K, order)
