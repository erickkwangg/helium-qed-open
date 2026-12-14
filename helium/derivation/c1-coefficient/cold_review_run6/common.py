"""Shared loader: closed-form radial functions from dl_functions.pkl (exact SymPy)."""
import pickle
import sympy as sp

r = sp.symbols('r', positive=True)


def load():
    with open('/tmp/cold_review_run6/dl_functions.pkl', 'rb') as f:
        raw = pickle.load(f)
    out = {}
    for k, v in raw.items():
        d = {kk: eval(vv, sp.__dict__.copy()) for kk, vv in v.items() if isinstance(vv, str)}
        # srepr uses Symbol('r', positive=True) -> same symbol as r
        a = d['a']
        R = sp.exp(-a * r) * d['S']
        G = sp.exp(-a * r) * (d['P0'] + d['P1'] * sp.log(r))
        out[k] = dict(R=R, G=G, S=d['S'], P0=d['P0'], P1=d['P1'], a=a, c=d['c'], eps=d['eps'],
                      l=v['l'], n=v['n'])
    return out


def terms_of(expr, a):
    """expr = exp(-a r) * (P0 + P1 ln r), P0, P1 polynomials -> list of (coef, p, k, a)."""
    e = sp.expand(sp.powsimp(sp.expand(expr * sp.exp(a * r)), combine='exp'))
    out = []
    for k in (0, 1):
        Pk = sp.expand(e.coeff(sp.log(r), k)) if k else sp.expand(e - e.coeff(sp.log(r), 1) * sp.log(r))
        if Pk == 0:
            continue
        poly = sp.Poly(Pk, r)
        for (p,), cf in poly.terms():
            out.append((cf, int(p), k, a))
    # reconstruct and verify
    rec = sum(cf * r**p * sp.log(r)**k for cf, p, k, _ in out) * sp.exp(-a * r)
    assert sp.simplify(sp.expand(sp.powsimp(sp.expand((rec - expr) * sp.exp(a * r))))) == 0
    return out
