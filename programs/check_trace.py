"""Relative heat trace Tr(e^{-tau A_1} - e^{-tau A_0}) for the hemisphere of dS_3 (n=2) and dS_4 (n=3), floating point.
A = N(-div N grad + m^2 N) on L^2(dv/N), N_0 = cos(theta), N_s = N_0 (1 + s mu), mu a bump in the optical radius x, where
sin(theta) = tanh(x), N_0 = 1/cosh(x). Sum over angular momenta l of the traces of tridiagonal matrices (box of length L).
Tests: (1) (D5) of the paper: (4 pi tau)^{n/2} Tr / V -> 1 for tau -> 0, V = int (N_1^{-n} - N_0^{-n}) dv, for s = 0.3 and s = -0.3;
(2) the sign: Tr < 0 for s > 0 and Tr > 0 for s < 0; (3) dS_4, m^2 = 2: dTr/ds at s = 0 against the closed formula
-tau (4 pi tau)^{-3/2} int eta [ (3/tau + 2) N_0^{-4} + N_0^{-2} ] dv, eta = N_0 mu, from the heat kernel of hyperbolic space.
Controls that must fail: wrong powers of N in V; the formula without its term 3/tau. Not part of the proofs."""
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal

h, L = 0.02, 12.0
M = int(round(L / h))
xm, xe = (np.arange(M) + 0.5) * h, np.arange(M + 1) * h
bad = []


def bump(x):
    y = np.clip(1 - ((x - 1.0) / 0.7) ** 2, 1e-12, None)
    return np.where(np.abs(x - 1.0) < 0.7, np.exp(1 - 1 / y), 0.0)


def eigenvalues(n, l, m2, s, cut):
    r = lambda x: 1 + s * bump(x)
    S, N0 = np.tanh, 1 / np.cosh(xm)
    c = r(xe) * S(xe) ** (n - 1) / h ** 2
    w = S(xm) ** (n - 1) / r(xm)
    v = r(xm) * N0 ** 2 * (l * (l + n - 2) / S(xm) ** 2 + m2) * S(xm) ** (n - 1)
    return eigh_tridiagonal((c[:-1] + c[1:] + v) / w, -c[1:-1] / np.sqrt(w[:-1] * w[1:]), eigvals_only=True,
                            select='v', select_range=(-1.0, cut))


def trace(n, m2, s, s0, taus):
    total, taus = np.zeros(len(taus)), np.asarray(taus)
    cut = 40.0 / taus.min()
    for l in range(200):
        mult = (1 if l == 0 else 2) if n == 2 else 2 * l + 1
        a, b = eigenvalues(n, l, m2, s, cut), eigenvalues(n, l, m2, s0, cut)
        term = mult * (np.exp(-np.outer(taus, a)).sum(1) - np.exp(-np.outer(taus, b)).sum(1))
        total += term
        if l > 3 and np.all(np.abs(term) < 1e-7 * np.abs(total)):
            return total, l
    bad.append('sum over l not converged')
    return total, l


def check(name, ok, wanted=True):
    if ok != wanted:
        bad.append(name)
    print(('ok      ' if ok == wanted else 'PROBLEM ') + name)


x = (np.arange(40000) + 0.5) * 3e-4 / 4
dx, S, N0 = x[1] - x[0], np.tanh(x), 1 / np.cosh(x)
omega = {2: 2 * np.pi, 3: 4 * np.pi}

taus = np.array([0.1, 0.2, 1.0, 4.0])
for s in (0.3, -0.3):
    n = 2
    T, l = trace(n, 1.0, s, 0.0, taus)
    dv = omega[n] * S ** (n - 1) * N0 * dx            # dv = sin^{n-1} d theta, d theta = N_0 dx
    print('dS_3, m = 1, s = %.1f, l <= %d, tau = %s: Tr = %s' % (s, l, taus, np.round(T, 5)))
    ratio = {}
    for power in (n - 1, n, n + 1):
        V = np.sum(((N0 * (1 + s * bump(x))) ** (-power) - N0 ** (-power)) * dv)
        q = (4 * np.pi * taus[:2]) ** (n / 2) * T[:2] / V
        ratio[power] = 2 * q[0] - q[1]                # linear extrapolation to tau = 0
    print('   extrapolated ratio with N^-1, N^-2, N^-3: %.4f %.4f %.4f' % (ratio[1], ratio[2], ratio[3]))
    check('volume law with N^-n', abs(ratio[2] - 1) < 0.01)
    check('control: N^-(n-1) must fail', abs(ratio[1] - 1) < 0.05, False)
    check('control: N^-(n+1) must fail', abs(ratio[3] - 1) < 0.05, False)
    check('the trace has one sign, opposite to the sign of s', bool(np.all(T * s < 0)))

n, s, taus = 3, 0.02, np.array([0.25, 1.0])
T, l = trace(n, 2.0, s, -s, taus)
num = T / (2 * s)
dv = omega[n] * S ** (n - 1) * N0 * dx
eta = N0 * bump(x)
for i, t in enumerate(taus):
    f = -t * (4 * np.pi * t) ** -1.5 * np.sum(eta * ((3 / t + 2) * N0 ** -4 + N0 ** -2) * dv)
    g = -t * (4 * np.pi * t) ** -1.5 * np.sum(eta * (2 * N0 ** -4 + N0 ** -2) * dv)
    print('dS_4, m^2 = 2, tau = %.2f, l <= %d: dTr/ds = %.5f, formula %.5f' % (t, l, num[i], f))
    check('closed formula', abs(num[i] / f - 1) < 0.005)
    check('control: formula without 3/tau must fail', abs(num[i] / g - 1) < 0.05, False)

if bad:
    print('RESULT FAILED:', bad)
    sys.exit(1)
print('RESULT ALL CHECKS PASSED')
