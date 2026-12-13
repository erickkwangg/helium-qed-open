"""Dimensional-regularization bookkeeping for the low-energy part of task X1.

d = 3 - 2 eps. The photon-momentum integral of the low-energy part runs over |k| > Lambda,
with Lambda = m alpha^2 lambda (PYP20 Eq. "lambda", arXiv:2004.12728v2 line 286). Each loop
integral is divided by the factor (4 pi)^eps Gamma(1 + eps): this normalization is an
assumption about the reference convention, tested by the fact that it turns ln(Lambda) into
the combination ln(2 lambda) of PYP20's ln Lambda_eps (line 343). The factor cancels between
the parts of E_exch, which all have one photon loop, so the total does not depend on it.

ln Lambda_eps = 1/eps + 2 ln[alpha^-2] - 2 ln(2 lambda) = 1/eps - 2 ln(2 Lambda)   (m = 1)
"""

import sympy as sp

eps = sp.Symbol("epsilon")
L = sp.Symbol("lnLambda_eps")  # PYP20's ln Lambda_eps
lnLam = sp.Symbol("lnLambda")  # ln(Lambda / m)


def omega_over_2pi_d(dim):
    """Surface of the unit sphere in dim dimensions divided by (2 pi)^dim."""
    return 2 * sp.pi ** (dim / 2) / (sp.gamma(dim / 2) * (2 * sp.pi) ** dim)


def radial_log_integral():
    """I_k = [int_{|k|>Lambda} d^dk/(2pi)^d 1/(2 k^3)] / [(4 pi)^eps Gamma(1+eps)], exact in eps.

    int_Lambda^oo dk k^(d-1) / (2 k^3) = Lambda^(d-3) / (2 (3-d)) = Lambda^(-2 eps) / (4 eps).
    """
    dim = 3 - 2 * eps
    norm = (4 * sp.pi) ** eps * sp.gamma(1 + eps)
    return omega_over_2pi_d(dim) * sp.exp(-2 * eps * lnLam) / (4 * eps) / norm


def finite_part(expr_in_eps):
    """Laurent-expand expr * 1 in eps to O(eps^0) and rewrite 1/eps - 2 ln 2 - 2 ln Lambda as L.

    Returns (pole coefficient, finite part with L); the finite part is what PYP20 writes with
    ln Lambda_eps, and any leftover ln 2 or ln Lambda is kept (it would signal a different
    convention).
    """
    ser = sp.series(expr_in_eps, eps, 0, 1).removeO()
    ser = sp.expand(ser)
    pole = sp.simplify(ser.coeff(eps, -1))
    fin = sp.expand(ser - pole / eps)
    # write pole/eps + (-2 ln 2 - 2 lnLam) * pole as pole * L
    fin_L = sp.expand(fin + pole * (2 * sp.log(2) + 2 * lnLam))
    return pole, sp.simplify(pole * L + fin_L)


def times_radial(angular_factor_in_d):
    """I_k times an angular factor that depends on d; result to O(eps^0) in terms of L."""
    dim = 3 - 2 * eps
    expr = radial_log_integral() * angular_factor_in_d.subs(sp.Symbol("d", positive=True), dim)
    return finite_part(expr)
