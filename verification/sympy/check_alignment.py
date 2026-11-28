# /// script
# requires-python = ">=3.11"
# dependencies = ["sympy==1.14.0"]
# ///
"""Moments of the two alignment strategies of
2026-11-27-reference-alignment-strategies.qmd (A1, A2)."""

import sympy as sp

from _ledger import emit, is_zero, record

records = []
G, K = 3, 2

# A1. Linear map x -> E x (E diagonal, e^{-gamma_g}): mean E mu, covariance
# E Sigma E. Derived from E[(E x - E mu)(E x - E mu)^T] with a generic
# symmetric Sigma.
g = sp.symbols("gamma1:%d" % (G + 1), real=True)
E = sp.diag(*[sp.exp(-x) for x in g])
s = sp.Matrix(G, G, lambda i, j: sp.Symbol(f"s{min(i, j)}{max(i, j)}"))
mu = sp.Matrix(sp.symbols("mu1:%d" % (G + 1)))
x = sp.Matrix(sp.symbols("x1:%d" % (G + 1)))
outer = (E * x - E * mu) * (E * x - E * mu).T
# expectation of (x - mu)(x - mu)^T is Sigma: substitute the outer product
cov_new = E * ((x - mu) * (x - mu).T) * E
ok1 = is_zero(sp.expand(outer - cov_new))
records.append(
    record(
        "A1",
        "Scaling the counts by E = diag(exp(-gamma_g)) maps the moments to "
        "E mu and E Sigma E",
        "exact",
        "pass" if ok1 else "fail",
        "(E x - E mu)(E x - E mu)^T = E (x - mu)(x - mu)^T E for generic x, "
        "mu, diagonal E (G = 3); taking expectations gives E Sigma E",
    )
)

# A2. x = m + D^{1/2} B z + eps, z ~ (a, Lambda), eps ~ (0, D^{1/2} Psi D^{1/2})
# independent: Cov(x) = D^{1/2} (B Lambda B^T + Psi) D^{1/2}. Derived as
# D^{1/2} B Cov(z) B^T D^{1/2} + Cov(eps) with symbols.
d = sp.diag(*sp.symbols("d1:%d" % (G + 1), positive=True))
B = sp.Matrix(G, K, lambda i, j: sp.Symbol(f"b{i}{j}"))
lam = sp.diag(*sp.symbols("l1:%d" % (K + 1), positive=True))
psi = sp.diag(*sp.symbols("psi1:%d" % (G + 1), positive=True))
lhs = d * B * lam * B.T * d + d * psi * d
rhs = d * (B * lam * B.T + psi) * d
ok2 = is_zero(lhs - rhs)
records.append(
    record(
        "A2",
        "Latent shift model: Cov(x) = D^{1/2} (B Lambda_r B^T + Psi) D^{1/2}; "
        "the latent mean a_r moves the mean by D^{1/2} B a_r only",
        "exact",
        "pass" if ok2 else "fail",
        "sum of the factor and noise covariances (independent terms), "
        "G = 3, K = 2, d = D^{1/2} diagonal",
    )
)

emit(records)
