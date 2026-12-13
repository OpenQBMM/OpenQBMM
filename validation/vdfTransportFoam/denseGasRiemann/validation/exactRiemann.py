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
#     exactRiemann.py
#
# Description
#     Computes the reference of the case: the exact solution of the Riemann
#     problem of the Euler equations of a dense gas of elastic hard spheres,
#
#         p = alpha Theta Z(alpha),   Z = 1 + 4 alpha g0(alpha),
#         e = 3 Theta/2,
#
#     with alpha the volume fraction, Theta the granular temperature, p the
#     pressure over the density of the particles, e the internal energy per
#     unit mass and g0 the radial distribution function of the Boltzmann
#     collision kernel, that of Carnahan and Starling up to the freezing
#     point and of Torquato above it,
#
#         g0 = (2 - alpha)/(2 (1 - alpha)^3),                alpha <= 0.49,
#         g0 = g0(0.49) (0.64 - 0.49)/(0.64 - alpha),        alpha > 0.49.
#
#     These are the equations of the mass, the momentum and the energy with
#     the terms of first order in the diameter, the collisional pressure and
#     its work, closed by the Maxwellian, to which the collisions of an
#     elastic gas relax the distribution. With Z = 1 they are those of the
#     ideal gas, the limit of the kernel without the first-order terms.
#
#     A shock satisfies the Rankine-Hugoniot conditions,
#
#         e - e0 = (p + p0)/2 (1/alpha0 - 1/alpha),
#
#     with the mass flux j^2 = (p - p0)/(1/alpha0 - 1/alpha); a rarefaction
#     follows the isentrope, dTheta/dalpha = (2/3) Theta Z/alpha, with the
#     Riemann invariant of its family, du/dalpha = -a/alpha on the left and
#     a/alpha on the right, a the speed of sound,
#
#         a^2 = Theta (d(alpha Z)/dalpha + (2/3) Z^2),
#
#     both integrated together. The pressure of the contact is the root of
#     the difference of the velocities the two waves give it.
#
#     Writes validationData/exactDenseGas.csv and exactIdealGas.csv, columns
#     x [m], alpha, the velocity u [m/s] and Theta [m^2/s^2], on 1001
#     points at t = 0.04 s, for the left state alpha 0.3 and the right one
#     0.1, both at Theta = 1 m^2/s^2 and at rest, the discontinuity at
#     x = 0.5 m. Needs numpy and scipy.
#
#------------------------------------------------------------------------------

import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


class Gas:
    """The equation of state of the dense gas, or of the ideal one"""

    def __init__(self, dense=True):
        self.dense = dense

    def g0(self, a):
        """Radial distribution function of the Boltzmann kernel, of
        Torquato"""
        # The derivative of Z below is a central difference, not valid
        # within its step of the freezing point; the states of the case
        # stay below 0.3
        aF, aC = 0.49, 0.64
        if a <= aF:
            return (2.0 - a)/(2.0*(1.0 - a)**3)
        return (2.0 - aF)/(2.0*(1.0 - aF)**3)*(aC - aF)/(aC - a)

    def Z(self, a):
        """Compressibility factor"""
        return 1.0 + 4.0*a*self.g0(a) if self.dense else 1.0

    def p(self, a, T):
        """Pressure over the density of the particles"""
        return a*T*self.Z(a)

    def daZ(self, a, h=1e-6):
        """d(alpha Z)/dalpha, by central differences"""
        return ((a + h)*self.Z(a + h) - (a - h)*self.Z(a - h))/(2.0*h)

    def c(self, a, T):
        """Speed of sound"""
        return np.sqrt(T*(self.daZ(a) + 2.0/3.0*self.Z(a)**2))

    def isentrope(self, a0, T0, u0, a1, side):
        """Theta and u along the isentrope from (a0, T0, u0) to a1, with the
        invariant of the wave of a side, -1 left and +1 right"""
        def f(a, y):
            return [2.0/3.0*y[0]*self.Z(a)/a, side*self.c(a, y[0])/a]

        s = solve_ivp(
            f, [a0, a1], [T0, u0], rtol=1e-11, atol=1e-13, dense_output=True
        )

        return s.sol


class Wave:
    """The wave of a side, -1 left and +1 right, from the state (a, T, u)
    to the pressure pStar of the contact"""

    def __init__(self, gas, a, T, u, side, pStar):
        self.gas, self.side = gas, side
        self.a0, self.T0, self.u0 = a, T, u
        self.p0 = p0 = gas.p(a, T)

        self.shock = pStar > p0*(1.0 + 1e-13)

        if self.shock:
            def hugoniot(x):
                Tx = pStar/(x*gas.Z(x))
                return 1.5*(Tx - T) - 0.5*(pStar + p0)*(1.0/a - 1.0/x)

            aMax = 0.6399 if gas.dense else 3.9999*a
            self.a = brentq(hugoniot, a*(1.0 + 1e-12), aMax, xtol=1e-14)
            self.T = pStar/(self.a*gas.Z(self.a))
            j = np.sqrt((pStar - p0)/(1.0/a - 1.0/self.a))
            self.u = u + side*(pStar - p0)/j
            self.speed = u + side*j/a
        else:
            aMin = 1e-6*a
            self.sol = gas.isentrope(a, T, u, aMin, side)

            def f(x):
                return gas.p(x, self.sol(x)[0]) - pStar

            self.a = (
                a if abs(f(a)) < 1e-14*p0
                else brentq(f, aMin, a, xtol=1e-15)
            )
            self.T, self.u = self.sol(self.a)
            self.head = u + side*gas.c(a, T)
            self.tail = self.u + side*gas.c(self.a, self.T)

    def sample(self, xi):
        """The state at xi = (x - x0)/t on this side of the contact"""
        s = self.side

        if self.shock:
            if (xi - self.speed)*s > 0:
                return self.a0, self.T0, self.u0
            return self.a, self.T, self.u

        if (xi - self.head)*s > 0:
            return self.a0, self.T0, self.u0

        if (xi - self.tail)*s < 0:
            return self.a, self.T, self.u

        def f(x):
            T, u = self.sol(x)
            return u + s*self.gas.c(x, T) - xi

        x = brentq(f, self.a, self.a0, xtol=1e-15)
        T, u = self.sol(x)

        return x, T, u


def solve(gas, left, right):
    """The velocity of the contact and the two waves; left and right are
    (alpha, Theta, u)"""
    def du(p):
        return Wave(gas, *left, -1, p).u - Wave(gas, *right, 1, p).u

    pL, pR = gas.p(left[0], left[1]), gas.p(right[0], right[1])
    pStar = brentq(
        du, 1e-6*min(pL, pR), 10.0*max(pL, pR), xtol=1e-14, rtol=1e-13
    )
    waveL = Wave(gas, *left, -1, pStar)

    return waveL.u, waveL, Wave(gas, *right, 1, pStar)


def profile(gas, left, right, x, x0, t):
    """alpha, u and Theta at the points x at time t"""
    uStar, waveL, waveR = solve(gas, left, right)

    out = np.zeros((len(x), 3))

    for i, xi in enumerate((x - x0)/t):
        a, T, u = (waveL if xi < uStar else waveR).sample(xi)
        out[i] = (a, u, T)

    return out


left, right = (0.3, 1.0, 0.0), (0.1, 1.0, 0.0)
x0, t = 0.5, 0.04
x = np.linspace(0.0, 1.0, 1001)

here = os.path.dirname(os.path.abspath(__file__))

for name, dense in (('exactDenseGas', True), ('exactIdealGas', False)):
    gas = Gas(dense)
    uStar, waveL, waveR = solve(gas, left, right)
    columns = profile(gas, left, right, x, x0, t)

    path = os.path.join(here, 'validationData', name + '.csv')

    with open(path, 'w') as f:
        f.write(
            '# Exact solution of the Riemann problem of the %s gas at '
            't = %g s, by exactRiemann.py\n'
            % ('dense' if dense else 'ideal', t)
        )
        f.write('# x [m], alpha, u [m/s], Theta [m^2/s^2]\n')

        for xi, (a, u, T) in zip(x, columns):
            f.write('%.4f, %.10g, %.10g, %.10g\n' % (xi, a, u, T))

    print(
        '%s: p* %.8f, u* %.8f, left %s to alpha %.6f, right %s to alpha %.6f'
        % (
            path, gas.p(waveL.a, waveL.T), uStar,
            'shock' if waveL.shock else 'rarefaction', waveL.a,
            'shock' if waveR.shock else 'rarefaction', waveR.a
        )
    )

#------------------------------------------------------------------------------
