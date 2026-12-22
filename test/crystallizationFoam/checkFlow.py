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
#     checkFlow.py
#
# Description
#     Checks two runs of movingCase with crystals that dissolve along the
#     channel, checkFlow.py <case> <case with a loose tolerance>. The smallest
#     crystals vanish before the outlet and the largest do not, in both, and
#     the numbers of crystals of the two differ by less than 1% of the largest.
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

    return [float(value)]*128


failed = 0


def check(name, passed, value):
    """Report a check"""
    global failed
    print('    %s: %s: %g' % ('passed' if passed else 'FAILED', name, value))
    failed += not passed


name = 'moment.0_0.populationBalance'
numbers = [read(case, '0.5', name) for case in sys.argv[1:3]]

for case, m0 in zip(sys.argv[1:3], numbers):
    left = min(m0)/max(m0)
    check('%s, share of the crystals at the outlet' % case,
          0.4 < left < 0.7, left)

error = max(abs(a - b) for a, b in zip(*numbers))/max(numbers[0])
check('difference with the tolerance', error < 0.01, error)

sys.exit(failed > 0)

#------------------------------------------------------------------------------
