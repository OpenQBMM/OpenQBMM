#!/usr/bin/env python3
#------------------------------------------------------------------------------
#     Copyright (C) 2026 Junjie Li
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
#     exactMoments.py
#
# Description
#     Computes the reference of the case: the moments of crystals that grow in
#     a closed cell, from two sizes of pure seeds and from nuclei that hold an
#     impurity, each followed along its characteristic.
#
#     The crystals are classes of a length L and a ratio r of the mass of
#     impurity to their own. In the time dt the length grows by dL = G dt and
#     the layer has the ratio r_d, so that
#
#         r (L + dL)^3 = r_0 L^3 + r_d ((L + dL)^3 - L^3),
#
#     and one class of nuclei is formed. The growth rate G, the deposit ratio
#     r_d and the nucleation rate depend on the solute and the impurity in the
#     solution, which are what the crystals leave of their initial masses. The
#     midpoint rule is used, with 4000 steps.
#
#     Writes validationData/exactMoments.dat, columns t [s], C and C_i
#     [kg/m^3] and the moments of orders p in L and k in r, (0,0) to (7,0) and
#     (0,k) to (3,k) for k = 1 to 3, every 2 s to 100 s, with the constants of
#     constant/populationBalanceProperties.
#
#------------------------------------------------------------------------------

import math
import os

rhoCrystal = 2000.0
kv = math.pi/6
rhoSolution = 1080.0
T = 298.15

# Growth, nucleation and competitive adsorption
Cg = 2.0e-6
kb = 1.0e8
L0 = 5.0e-6
Ki = 0.5
Ks = 0.01
full = 0.01*1200*math.pi/(3*rhoCrystal*kv)
C00 = 140.869565217
Ci00 = 2.0

# Nuclei in equilibrium with the initial solution
r0 = full*Ki*Ci00/(1 + Ki*Ci00 + Ks*C00)

endTime = 100.0
nSteps = 4000
writeEvery = 80

wSat = 1e-3*(-688.302247 + 3.59000071*T - 0.00294146913*T**2)

# Two classes of nuclei formed before the start, too few to matter, and the
# two classes of seeds: number density, length and ratio
crystals = [
    [1.0e5, 5.0e-6, r0],
    [1.0e5, 8.0e-6, r0],
    [1.2e9, 1.2e-4, 0.0],
    [8.0e8, 1.8e-4, 0.0]
]

orders = [(p, 0) for p in range(8)] \
    + [(p, k) for k in range(1, 4) for p in range(4)]


def moment(x, p, k):
    """The moment of orders p in the length and k in the ratio"""
    return math.fsum(n*L**p*r**k for n, L, r in x)


C0 = C00 + rhoCrystal*kv*moment(crystals, 3, 0)
Ci0 = Ci00 + rhoCrystal*kv*moment(crystals, 3, 1)


def solution(x):
    """The solute and the impurity the crystals leave in the solution"""
    return C0 - rhoCrystal*kv*moment(x, 3, 0), \
        Ci0 - rhoCrystal*kv*moment(x, 3, 1)


def rates(x):
    """The growth rate, the deposit ratio and the nucleation rate"""
    C, Ci = solution(x)
    sigma = max(C/(rhoSolution - C)/wSat - 1, 0.0)
    theta = Ki*Ci/(1 + Ki*Ci + Ks*C)

    return Cg*sigma*(1 - theta), full*theta, kb*sigma


def advance(x, G, rd, J, dt):
    """The crystals after the time dt at the rates given"""
    y = []

    for n, L, r in x:
        kept = (L/(L + G*dt))**3
        y.append([n, L + G*dt, kept*r + (1 - kept)*rd])

    # The nuclei, formed half the time ago
    L = L0 + 0.5*G*dt
    kept = (L0/L)**3
    y.append([J*dt, L, kept*r0 + (1 - kept)*rd])

    return y


here = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(here, 'validationData', 'exactMoments.dat')
dt = endTime/nSteps

with open(path, 'w') as f:
    f.write('# Moments of crystals followed along their characteristics, '
            'by exactMoments.py\n')
    f.write('# t [s], C, C_i [kg/m^3], moments (p,k): '
            + ' '.join('(%d,%d)' % o for o in orders) + '\n')

    for step in range(1, nSteps + 1):
        middle = advance(crystals, *rates(crystals), 0.5*dt)
        crystals = advance(crystals, *rates(middle), dt)

        if step % writeEvery == 0:
            values = [step*dt, *solution(crystals)] \
                + [moment(crystals, *o) for o in orders]
            f.write(' '.join('%.10e' % v for v in values) + '\n')

#------------------------------------------------------------------------------
