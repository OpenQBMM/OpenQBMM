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
#     checkRun.py
#
# Description
#     Checks the runs of the test of crystallizationFoam, checkRun.py <serial>
#     <parallel> <restarted>. In every run
#
#     - the solute and the impurity, in the solution and in the crystals, are
#       those of the start to a relative 1e-11;
#     - the mass of the crystals has grown by more than 0.5%;
#     - the flow has carried crystals and impurity into the half that had
#       none: more than a tenth of all of them are there, and few form in its
#       undersaturated solution;
#     - no concentration is below zero by more than round-off.
#
#     The fields of the parallel and the restarted run differ from those of
#     the serial one by less than 1e-8 of their largest value.
#
#------------------------------------------------------------------------------

import re
import sys

rhoKv = 2662*0.6
endTime = '2'

names = ['C', 'Ci', 'T'] \
    + ['moment.%d_0.populationBalance' % k for k in range(6)] \
    + ['moment.%d_1.populationBalance' % k for k in range(3, 6)]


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

    return [float(value)]*256


failed = 0


def check(name, passed, value):
    """Report a check"""
    global failed
    print('    %s: %s: %g' % ('passed' if passed else 'FAILED', name, value))
    failed += not passed


for case in sys.argv[1:4]:
    print(case)

    V = read(case, '0', 'V')

    for species, moment in (('C', '3_0'), ('Ci', '3_1')):
        total = []

        for time in ('0', endTime):
            c = read(case, time, species)
            m = read(case, time, 'moment.%s.populationBalance' % moment)
            total.append(sum(v*(x + rhoKv*y) for v, x, y in zip(V, c, m)))

        error = abs(total[1]/total[0] - 1)
        check('change of the mass of ' + species, error < 1e-11, error)

        lowest = min(c)/max(c)
        check('lowest ' + species, lowest > -1e-12, lowest)

    start = read(case, '0', 'moment.3_0.populationBalance')
    end = read(case, endTime, 'moment.3_0.populationBalance')
    grown = sum(v*m for v, m in zip(V, end)) \
        / sum(v*m for v, m in zip(V, start)) - 1
    check('growth of the crystals', grown > 0.005, grown)

    # The cells that had no crystals
    empty = [i for i, m in enumerate(start) if m == 0]

    for name in ('moment.0_0.populationBalance', 'Ci'):
        end = read(case, endTime, name)
        share = sum(V[i]*end[i] for i in empty) \
            / sum(v*x for v, x in zip(V, end))
        check('share of %s in the half that had none' % name,
              share > 0.1, share)

for case in sys.argv[2:4]:
    for name in names:
        a = read(sys.argv[1], endTime, name)
        b = read(case, endTime, name)
        error = max(abs(x - y) for x, y in zip(a, b))/max(abs(x) for x in a)
        check('serial against %s, %s' % (case, name), error < 1e-8, error)

sys.exit(failed > 0)

#------------------------------------------------------------------------------
