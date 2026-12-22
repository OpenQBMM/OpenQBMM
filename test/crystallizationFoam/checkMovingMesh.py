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
#     checkMovingMesh.py
#
# Description
#     Checks the runs of movingCase, checkMovingMesh.py <case> ... A solution
#     and crystals uniform in a channel whose lower wall moves grow the same in
#     every cell: the change of the volume of the cells leaves them uniform, and
#     the mass per unit volume of the solute and the crystals, and that of the
#     impurity, the same.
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


rhoKv = 2662*0.6
endTime = '0.5'

for case in sys.argv[1:]:
    print(case)

    V = read(case, endTime, 'V')
    V0 = read(case, '0', 'V')
    change = max(abs(a/b - 1) for a, b in zip(V, V0))
    check('largest change of the volume of a cell', change > 0.05, change)

    for name in ['C', 'Ci'] \
            + ['moment.%d_0.populationBalance' % k for k in range(6)] \
            + ['moment.%d_1.populationBalance' % k for k in range(3, 6)]:
        x = read(case, endTime, name)
        spread = max(x)/min(x) - 1
        check('%s, largest over lowest' % name, spread < 1e-11, spread)

    for species, moment in (('C', '3_0'), ('Ci', '3_1')):
        mass = [
            read(case, time, species)[0]
          + rhoKv*read(case, time, 'moment.%s.populationBalance' % moment)[0]
            for time in ('0', endTime)
        ]
        error = abs(mass[1]/mass[0] - 1)
        check('change of the mass of ' + species, error < 1e-11, error)

    grown = read(case, endTime, 'moment.3_0.populationBalance')[0] \
        / read(case, '0', 'moment.3_0.populationBalance')[0] - 1
    check('growth of the crystals', grown > 0.001, grown)

sys.exit(failed > 0)

#------------------------------------------------------------------------------
