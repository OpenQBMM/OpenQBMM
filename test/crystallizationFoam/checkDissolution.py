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
#     checkDissolution.py
#
# Description
#     Checks the runs of dissolutionCase, checkDissolution.py <case>[:<size>]
#     ... Crystals of three sizes shrink at one rate G(sigma), sigma the
#     relative supersaturation per mass of water, and each size vanishes in its
#     turn. The lengths L_i(t) = L_i(0) + s(t), with
#
#         ds/dt = G(sigma(C)),  C = M - rho_c k_v sum_i n_i L_i^3,
#
#     the sum over the sizes left, are integrated here with a classical Runge-
#     Kutta scheme. The numbers, the mass, the solute and the impurities the
#     crystals hold, in a ratio of their own for every size, agree with them at
#     every time written, whatever the tolerance of the integration, and at the
#     end the solution holds everything. The smallest size is 4e-5 m, or that
#     given after the name of the case.
#
#------------------------------------------------------------------------------

import re
import sys


def read(case, time, name):
    """The values of a scalar field written in ascii"""
    with open('%s/%s/%s' % (case, time, name)) as f:
        text = f.read()

    match = re.search(
        r'internalField\s+nonuniform List<scalar>\s*\d+\s*\((.*?)\)',
        text, re.S
    )

    if match:
        return [float(x) for x in match.group(1).split()]

    value = re.search(r'internalField\s+uniform\s+(\S+);', text).group(1)

    return [float(value)]


failed = 0


def check(name, passed, value):
    """Report a check"""
    global failed
    print('    %s: %s: %g' % ('passed' if passed else 'FAILED', name, value))
    failed += not passed


rhoKv = 2338*3.141592653589793/6
rho = 1160
n = [6e7, 5e7, 4e7]
r1 = [1e-3, 2e-3, 4e-3]
r2 = [3e-3, 2e-3, 1e-3]

C0 = 200


def held(s, power=3, ratio=(1, 1, 1)):
    """The moment of the crystals left, with a ratio of each size"""
    return sum(N*(l + s)**power*q for N, l, q in zip(n, L, ratio) if l + s > 0)


def rate(s):
    C = M - rhoKv*held(s)
    return 1e-5*(C/(rho - C)/Xsat - 1)


for arg in sys.argv[1:]:
    print(arg)

    case, _, smallest = arg.partition(':')
    L = [float(smallest or 4e-5), 9e-5, 1.5e-4]
    M = C0 + rhoKv*held(0)

    # The solubility per mass of water, from the state of the first time
    # written
    X = read(case, '5', 'C')[0]
    Xsat = X/(rho - X)/(1 + read(case, '5', 'sigma')[0])

    s = 0.
    dt = 0.01
    largest = {}

    for step in range(1, 10001):
        k1 = rate(s)
        k2 = rate(s + 0.5*dt*k1)
        k3 = rate(s + 0.5*dt*k2)
        k4 = rate(s + dt*k3)
        s += dt*(k1 + 2*k2 + 2*k3 + k4)/6

        if step % 500 == 0:
            time = '%d' % (step//100)
            m0 = read(case, time, 'moment.0_0_0.populationBalance')[0]
            m3 = read(case, time, 'moment.3_0_0.populationBalance')[0]
            C = read(case, time, 'C')[0]
            z = [
                read(case, time, 'moment.3_%s.populationBalance' % j)[0]
                for j in ('1_0', '0_1')
            ]

            for name, error in (
                ('number', abs(m0 - held(s, 0))/sum(n)),
                ('mass', abs(m3 - held(s))/held(0)),
                ('solute', abs(C - M + rhoKv*held(s))/(M - C0)),
                ('first impurity', abs(z[0] - held(s, 3, r1))/held(0, 3, r1)),
                ('second impurity', abs(z[1] - held(s, 3, r2))/held(0, 3, r2))
            ):
                largest[name] = max(largest.get(name, 0), error)

    for name, error in largest.items():
        check('largest error, %s' % name, error < 1e-4, error)

    check('number of crystals at the end',
          read(case, '100', 'moment.0_0_0.populationBalance')[0] == 0,
          read(case, '100', 'moment.0_0_0.populationBalance')[0])

    for name, start, end in (
        ('solute', M, read(case, '100', 'C')[0]),
        ('first impurity',
         0.5 + rhoKv*held(0, 3, r1),
         read(case, '100', 'Ci1')[0]),
        ('second impurity',
         0.3 + rhoKv*held(0, 3, r2),
         read(case, '100', 'Ci2')[0])
    ):
        check('change of the mass of the ' + name, abs(end/start - 1) < 1e-12,
              abs(end/start - 1))

sys.exit(failed > 0)

#------------------------------------------------------------------------------
