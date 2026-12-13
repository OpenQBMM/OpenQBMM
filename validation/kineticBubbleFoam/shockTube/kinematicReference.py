#!/usr/bin/env python3
#------------------------------------------------------------------------------
#     Copyright (C) 2026 Alberto Passalacqua
#------------------------------------------------------------------------------
# License
#     This file is part of OpenQBMM.
#
#     OpenQBMM is free software: you can redistribute it and/or modify it
#     under the terms of the GNU General Public License as published by
#     the Free Software Foundation, either version 3 of the License, or
#     (at your option) any later version.
#
#     OpenQBMM is distributed in the hope that it will be useful, but WITHOUT
#     ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
#     FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
#     for more details.
#
#     You should have received a copy of the GNU General Public License
#     along with OpenQBMM.  If not, see <http://www.gnu.org/licenses/>.
#
# Script
#     kinematicReference.py
#
# Description
#     Computes the kinematic reference of the shock tube, against which the
#     cases of the series are compared. Each of the six size classes of the
#     column, three per half, obeys a conservation law of its volume
#     fraction, rising at the velocity of the liquid plus its own terminal
#     slip s_i. The slip balances the drag of Schiller and Naumann with the
#     buoyancy in the mixture, as in the solver; the velocity of the liquid
#     follows from the continuity of the volume through the closed bottom,
#     U_l = -sum_i alpha_i s_i. This is the polydisperse drift-flux system
#     of Masliyah, Lockett and Bassoon, without virtual mass or dispersion:
#     the kinematics of large bubbles overtaking small ones. It is solved
#     with the first-order Rusanov scheme on 8000 cells.
#
#     The classes of the top half are those of generateMomentsDict, 1, 2
#     and 3 mm at shares 0.33, 0.34 and 0.33 of alpha 0.1; those of the
#     bottom half are the Gauss quadrature of the six moments setFieldsDict
#     gives it, 8, 9 and 10 mm at 0.033 each. The properties are those of
#     the thermophysical dictionaries of the cases.
#
#     Writes validationData/kinematicReference_<t>.dat, columns y [m] and
#     the volume fraction of gas, at t = 0.3, 0.6 and 1 s. Run from this
#     directory; it takes about five minutes.
#
#------------------------------------------------------------------------------

import numpy as np

rhoL, nuL, rhoG, g = 1027.1, 3.645e-4/1027.1, 1.4, 9.81
H, N = 1.0, 8000                                      # column, cells
CFL = 0.4


def cdre(Re):
    """Return Cd Re of Schiller and Naumann, 0.44 Re above Re = 1000"""
    return np.where(Re < 1000, 24*(1 + 0.15*Re**0.687),
                    0.44*np.maximum(Re, 1e-3))


def slip(d, rhoMix):
    """Return the terminal slip of a bubble of diameter d in a mixture of
    density rhoMix, the root of 0.75 CdRe(s d/nu) rhoL nuL s/d^2 =
    (rhoMix - rhoG) g by bisection: the drag grows with s, so the root is
    unique"""
    lo = np.zeros_like(rhoMix); hi = np.full_like(rhoMix, 3.0)
    for _ in range(60):
        s = 0.5*(lo + hi)
        drag = 0.75*cdre(s*d/nuL)*rhoL*nuL*s/d**2
        high = drag > (rhoMix - rhoG)*g
        hi = np.where(high, s, hi); lo = np.where(high, lo, s)
    return 0.5*(lo + hi)


def gauss_from_moments(m):
    """Return the weights and abscissae of the Gauss quadrature of the
    moments m_0..m_{2n-1}, by the Chebyshev algorithm of Wheeler on moments
    scaled by their mean"""
    n = len(m)//2
    x0 = m[1]/m[0]
    mu = np.array([m[k]/(m[0]*x0**k) for k in range(2*n)])
    a = np.zeros(n); b = np.zeros(n)
    sig = np.zeros((n + 1, 2*n))
    sig[1, :] = mu
    a[0] = mu[1]/mu[0]
    for k in range(2, n + 1):
        for l in range(k - 1, 2*n - k + 1):
            sig[k, l] = sig[k-1, l+1] - a[k-2]*sig[k-1, l] - b[k-2]*sig[k-2, l]
        a[k-1] = sig[k, k]/sig[k, k-1] - sig[k-1, k-1]/sig[k-1, k-2]
        b[k-1] = sig[k, k-1]/sig[k-1, k-2]
    J = np.diag(a) + np.diag(np.sqrt(b[1:]), 1) + np.diag(np.sqrt(b[1:]), -1)
    x, V = np.linalg.eigh(J)
    w = m[0]*V[0, :]**2
    return w, x*x0


# The classes: the top half from generateMomentsDict (1, 2, 3 mm at shares
# 0.33, 0.34, 0.33 of alpha 0.1), the bottom half from the moments of the
# bubble mass setFieldsDict gives it
top_d = np.array([1e-3, 2e-3, 3e-3]); top_a = 0.1*np.array([0.33, 0.34, 0.33])
mBottom = np.array([275196, 0.14, 7.66427e-08, 4.49262e-14, 2.79043e-20,
                    1.81382e-26])
wB, xB = gauss_from_moments(mBottom)
bot_d = np.cbrt(6*xB/(np.pi*rhoG)); bot_a = wB*xB/rhoG
print("bottom classes: d [mm]", np.round(1e3*bot_d, 3), "alpha",
      np.round(bot_a, 4), "sum", bot_a.sum())

d = np.concatenate([bot_d, top_d])
K = len(d)
y = (np.arange(N) + 0.5)*H/N; dy = H/N
alpha = np.zeros((K, N))
for i in range(3):
    alpha[i, y < 0.5] = bot_a[i]
    alpha[3 + i, y >= 0.5] = top_a[i]


def velocities(alpha):
    """Return the velocities of the classes and their terminal slips"""
    aG = alpha.sum(0)
    rhoMix = (1 - aG)*rhoL + aG*rhoG
    s = np.array([slip(d[i], rhoMix) for i in range(K)])
    Ul = -(alpha*s).sum(0)
    return s + Ul, s


def step(alpha, dt):
    """Return the volume fractions after an explicit step dt, and the
    largest speed of the classes"""
    u, s = velocities(alpha)
    # Rusanov flux at the faces, with the largest speed of the classes
    F = alpha*u
    aL, aR = alpha[:, :-1], alpha[:, 1:]
    FL, FR = F[:, :-1], F[:, 1:]
    lam = np.maximum(np.abs(u[:, :-1]), np.abs(u[:, 1:])).max(0)
    Ff = 0.5*(FL + FR) - 0.5*lam*(aR - aL)
    flux = np.zeros((K, N + 1))
    flux[:, 1:-1] = Ff
    flux[:, 0] = 0                                    # closed bottom
    flux[:, -1] = np.maximum(F[:, -1], 0)             # outflow at the top
    return alpha - dt/dy*(flux[:, 1:] - flux[:, :-1]), np.abs(u).max()


t, tEnd = 0.0, 1.0
writes = {0.3: None, 0.6: None, 1.0: None}
while t < tEnd - 1e-12:
    u, _ = velocities(alpha)
    # The step ends on the next time written, where it falls inside it
    tNext = min(tw for tw in writes if writes[tw] is None)
    dt = min(CFL*dy/np.abs(u).max(), tNext - t)
    alpha, _ = step(alpha, dt)
    t += dt
    for tw in writes:
        if writes[tw] is None and t >= tw - 1e-12:
            writes[tw] = alpha.copy()

for tw in sorted(writes):
    a = writes[tw].sum(0)
    name = 'validationData/kinematicReference_%g.dat' % tw
    with open(name, 'w') as f:
        f.write('# Kinematic reference of the shock tube at t = %g s: y [m], '
                'volume fraction of gas\n' % tw)
        for yi, ai in zip(y, a):
            f.write('%.6f %.6e\n' % (yi, ai if ai > 1e-12 else 0))
    print('%s: plateau %.4f, gas-free below y = %.3f'
          % (name, a.max(), y[np.argmax(a > 1e-3)]))
