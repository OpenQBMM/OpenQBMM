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
#     checkAgglomerates.py
#
# Description
#     Checks the runs of agglomerateCase, checkAgglomerates.py <serial>
#     <parallel> <restarted>. In every run the solute, in the solution, in the
#     single crystals and in the agglomerates, is that of the start to a
#     relative 1e-11; agglomerates have formed, and the flow has carried
#     crystals into the half that had none. The fields of the parallel and the
#     restarted run differ from those of the serial one by less than 1e-8 of
#     their largest value.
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

    return [float(value)]*nCells


failed = 0


def check(name, passed, value):
    """Report a check"""
    global failed
    print('    %s: %s: %g' % ('passed' if passed else 'FAILED', name, value))
    failed += not passed


rho = 2662
nCells = 256
endTime = '2'
populations = {'singleCrystal': 0.6, 'agglomerate': 0.4}

for case in sys.argv[1:4]:
    print(case)

    V = read(case, '0', 'V')
    mass = []

    for time in ('0', endTime):
        held = [
            rho*sum(kv*m for kv, m in zip(populations.values(), cell))
            for cell in zip(*(read(case, time, 'moment.3.' + p)
                              for p in populations))
        ]
        C = read(case, time, 'C')
        mass.append(sum(v*(c + h) for v, c, h in zip(V, C, held)))

    error = abs(mass[1]/mass[0] - 1)
    check('change of the mass of the solute', error < 1e-11, error)

    single = read(case, endTime, 'moment.0.singleCrystal')
    agglomerate = read(case, endTime, 'moment.0.agglomerate')
    share = sum(v*a for v, a in zip(V, agglomerate)) \
        / sum(v*s for v, s in zip(V, single))
    check('agglomerates over single crystals', 0.01 < share, share)

    empty = [
        i for i, m in enumerate(read(case, '0', 'moment.0.singleCrystal'))
        if m == 0
    ]
    share = sum(V[i]*single[i] for i in empty) \
        / sum(v*s for v, s in zip(V, single))
    check('single crystals in the half that had none', share > 0.1, share)

for case in sys.argv[2:4]:
    for name in ['C', 'sigma'] \
            + ['moment.%d.%s' % (k, p) for p in populations for k in range(6)]:
        a = read(sys.argv[1], endTime, name)
        b = read(case, endTime, name)
        error = max(abs(x - y) for x, y in zip(a, b))/max(abs(x) for x in a)
        check('serial against %s, %s' % (case, name), error < 1e-8, error)

sys.exit(failed > 0)

#------------------------------------------------------------------------------
