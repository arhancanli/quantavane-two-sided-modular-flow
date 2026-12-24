"""Small tests of identities in the paper. Not part of the proofs.
(1) eq. (6): the integrals of c c~ and c_t c~_t against S and T, numerically.  (2) eq. (5): the variation of q(f) = (f, g(A^{1/2}) f)
for matrices, against finite differences.  (3) Lemma 11: YX = -(Y a0 + a0 X) and a1^2 - a0^2 - XY + YX = [X - Y, a0], exactly
in rational numbers.  (4) eq. (9), BF = F + (i1 - i0) G2 with G2 = -(1/2) i0 (1 - delta) F, for three pairs of modes and a random
symplectic B.  Each test has a control that must fail."""
import math
import sys
from fractions import Fraction
import numpy as np

rng = np.random.default_rng(3)
bad = []


def check(name, ok, wanted=True):
    if ok != wanted:
        bad.append(name)
    print(('ok      ' if ok == wanted else 'PROBLEM ') + name)


ell = math.pi / 2                                       # beta/4 for kappa = 1
G = {'+': lambda b: b * np.tanh(ell * b), '-': lambda b: b / np.tanh(ell * b)}


def ST(g, b, c):
    S = (g(b) - g(c)) / (b * b - c * c)
    return S, (b * b + c * c) * S - (g(b) + g(c)) / 2


# (1)
t, w = np.polynomial.legendre.leggauss(60)
t, w = ell * (t + 1) / 2, w * ell / 2
err = ctl = 0.0
for sign, g in G.items():
    up, down, end = (np.cosh, np.sinh, np.cosh) if sign == '+' else (np.sinh, np.cosh, np.sinh)
    for b, c in rng.uniform(0.2, 4, (10, 2)):
        v = [up((ell - t) * x) / end(ell * x) for x in (b, c)]
        d = [-x * down((ell - t) * x) / end(ell * x) for x in (b, c)]
        S, T = ST(g, b, c)
        s1, t1 = np.sum(w * v[0] * v[1]), np.sum(w * ((b * b + c * c) / 2 * v[0] * v[1] - d[0] * d[1]))
        err, ctl = max(err, abs(S - s1), abs(T - t1)), max(ctl, abs(T + (g(b) + g(c)) - t1))
print('(1) largest error %.1e' % err)
check('integrals S and T', err < 1e-10)
check('control: T with the wrong sign of g + g\' must fail', ctl < 1e-10, False)


# (2) H = R^4 with weights 1/N_i, A = N a, a symmetric positive; variation of N and a
def spectral(N, a):
    r = np.sqrt(N)
    lam, U = np.linalg.eigh(r[:, None] * a * r[None, :])
    return np.sqrt(lam), U, r


def q(N, a, f, g):
    b, U, r = spectral(N, a)
    return np.sum(g(b) * (U.T @ (f / r)) ** 2)


err = ctl = 0.0
for g in G.values():
    for _ in range(10):
        N, eta, f = rng.uniform(0.5, 2, 4), rng.uniform(-1, 1, 4), rng.uniform(-1, 1, 4)
        x, y = rng.uniform(-1, 1, (2, 4, 4))
        a, da, e = x @ x.T + np.eye(4), y + y.T, 1e-5
        num = (q(N * (1 + e * eta), a + e * da, f, g) - q(N * (1 - e * eta), a - e * da, f, g)) / (2 * e)
        b, U, r = spectral(N, a)
        ea = eta[:, None] * a
        ZY = U.T @ (r[:, None] * (da - (ea + ea.T) / 2) * r[None, :]) @ U
        E, k = U.T @ (eta[:, None] * U), U.T @ (f / r)
        B, C = np.meshgrid(b, b * (1 + 1e-7), indexing='ij')
        S, T = ST(g, B, C)
        err, ctl = max(err, abs(k @ (T * E + S * ZY) @ k - num)), max(ctl, abs(k @ (S * ZY) @ k - num))
print('(2) largest error %.1e' % err)
check('variation formula', err < 1e-5)
check('control: without the term T must fail', ctl < 1e-5, False)

# (3) exact
F = lambda m: [[Fraction(int(v)) for v in row] for row in m]
mul = lambda p, r: [[sum(p[i][k] * r[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
lin = lambda *z: [[sum(c * m[i][j] for c, m in z) for j in range(3)] for i in range(3)]


def inverse(m):
    m = [row[:] + [Fraction(i == j) for j in range(3)] for i, row in enumerate(m)]
    for i in range(3):
        p = next(k for k in range(i, 3) if m[k][i] != 0)
        m[i], m[p] = m[p], m[i]
        m[i] = [v / m[i][i] for v in m[i]]
        for k in range(3):
            if k != i:
                m[k] = [u - m[k][i] * v for u, v in zip(m[k], m[i])]
    return [row[3:] for row in m]


B, x = F([[2, 1, 0], [1, 3, -1], [0, 2, 1]]), F([[1, 2, 0], [2, -1, 3], [0, 3, 4]])
Bi = inverse(B)
a1 = mul(mul(B, x), Bi)
X, Y = lin((1, mul(B, x)), (-1, x)), lin((1, mul(x, Bi)), (-1, x))
left = lin((1, mul(a1, a1)), (-1, mul(x, x)), (-1, mul(X, Y)), (1, mul(Y, X)))
right = lambda c: lin((1, mul(X, x)), (c, mul(Y, x)), (-1, mul(x, X)), (-c, mul(x, Y)))
check('YX = -(Y a0 + a0 X), exact', mul(Y, X) == lin((-1, mul(Y, x)), (-1, mul(x, X))))
check('a1^2 - a0^2 - XY + YX = [X - Y, a0], exact', left == right(-1))
check('control: [X + Y, a0] must fail', left == right(1), False)

# (4) data (F1,F2) of three modes in R, then in L; sigma(F,G) = F1 G2 - F2 G1; vacuum of the doubled system of Section 3
k, beta = 3, 2 * math.pi
b = np.array([0.31, 0.7, 1.3])
Z, one = np.zeros((k, k)), np.eye(k)
s2 = np.block([[Z, one], [-one, Z]])
sig = np.block([[s2, np.zeros((2 * k, 2 * k))], [np.zeros((2 * k, 2 * k)), s2]])
ch, sh = 1 / np.tanh(beta * b / 2), 1 / np.sinh(beta * b / 2)
# mu(F,F) = <Phi(F)^2>, Phi(F) = F1 pi - F2 phi: phi phi = coth/2b, pi pi = b coth/2, phi_R phi_L = 1/(2b sinh), pi_R pi_L = -b/(2 sinh)
d = np.diag
mu = np.block([[d(b * ch / 2), Z, d(-b * sh / 2), Z], [Z, d(ch / b / 2), Z, d(sh / b / 2)],
               [d(-b * sh / 2), Z, d(b * ch / 2), Z], [Z, d(sh / b / 2), Z, d(ch / b / 2)]])
i0 = 2 * np.linalg.inv(sig) @ mu                         # 2 mu(F,G) = sigma(F, i0 G)
check('i0^2 = -1 (the doubled state is pure)', np.allclose(i0 @ i0, -np.eye(4 * k)))
gen = np.block([[np.block([[Z, one], [-d(b ** 2), Z]]), np.zeros((2 * k, 2 * k))], [np.zeros((2 * k, 2 * k)), -np.block([[Z, one], [-d(b ** 2), Z]])]])
K = -i0 @ gen                                            # flow e^{t gen} = e^{i0 t K}: forward in R, backward in L
lam, V = np.linalg.eig(K)
power = lambda c: np.real(V @ np.diag(np.exp(c * np.real(lam))) @ np.linalg.inv(V))
A0, A1, A2 = (lambda m: m + m.T)(rng.uniform(-.3, .3, (k, k))), (lambda m: m + m.T)(rng.uniform(-.3, .3, (k, k))), rng.uniform(-.3, .3, (k, k))
sp = np.block([[A2, A0], [A1, -A2.T]])
Bm = np.linalg.solve(np.eye(2 * k) - sp / 2, np.eye(2 * k) + sp / 2)           # Cayley transform: symplectic
check('B is symplectic', np.allclose(Bm.T @ s2 @ Bm, s2))
v = np.block([[Bm, np.zeros((2 * k, 2 * k))], [np.zeros((2 * k, 2 * k)), np.eye(2 * k)]])
i1 = v @ i0 @ np.linalg.inv(v)
R = np.vstack([np.eye(2 * k), np.zeros((2 * k, 2 * k))])                       # embedding of R
res = []
for c in (beta, -beta):
    delta = power(c)
    G1, G2 = (np.eye(4 * k) + delta) @ R / 2, -i0 @ (np.eye(4 * k) - delta) @ R / 2
    res.append((np.abs(G1[:2 * k]).max() + np.abs(G2[:2 * k]).max(), np.abs(v @ R - R - (i1 - i0) @ G2).max()))
good = min(range(2), key=lambda j: res[j][0])
print('(4) G1, G2 in L up to %.1e, formula for B up to %.1e; other sign of k: %.1e, %.1e' % (res[good] + res[1 - good]))
check('G1 and G2 are data in L, and BF = F + (i1 - i0) G2', max(res[good]) < 1e-8)
check('control: the other sign of k must fail', max(res[1 - good]) < 1e-2, False)

if bad:
    print('RESULT FAILED:', bad)
    sys.exit(1)
print('RESULT ALL CHECKS PASSED')
