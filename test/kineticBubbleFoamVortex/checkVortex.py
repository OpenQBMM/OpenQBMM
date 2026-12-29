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
# Description
#     Checks a Taylor-Green vortex of water with bubbles that the drag holds to
#     the liquid, from the fields its run writes. The strength of the vortex is
#     the projection of the velocity of the water on it. The check is that the
#     vortex does not lose its strength, not the rate at which the viscosity
#     slows it.
#
#     fine: 20 % of bubbles of 0.5 mm in a liquid of 10 mPa s:
#     - the strength changes by less than 1 % between 0.05 and 0.2 s;
#     - the gas stays uniform to 2 % of itself.
#
#     dense: 50 % of bubbles of 0.2 mm in a liquid of 100 mPa s, with three
#     correctors of the pressure:
#     - the strength changes by less than 4 % between 0.05 and 0.2 s;
#     - the gas stays uniform to 1 % of itself.
#
#     Prints each criterion with its value and passed or FAILED, and exits
#     with 1 if any fails.
#
#     Usage: checkVortex.py fine|dense <case>
#
#------------------------------------------------------------------------------

import math
import os
import re
import sys

# The fraction of the gas at the start, and the largest change allowed of the
# strength of the vortex and of the gas
ALPHA = {'fine': 0.2, 'dense': 0.5}
STRENGTH = {'fine': 0.01, 'dense': 0.04}
GAS = {'fine': 0.02, 'dense': 0.01}


def internalField(path):
    """Return the values of the internal field of an ascii file, flat"""
    text = open(path).read()
    match = re.search(
        r'internalField\s+(?:uniform\s+([^;]*);'
        r'|nonuniform\s+List<\w+>\s*\d+\s*\((.*?)\)\s*;)',
        text, re.S
    )

    if match is None:
        raise ValueError('%s: no internal field' % path)

    value = match.group(1) or match.group(2)

    return [float(x) for x in value.replace('(', ' ').replace(')', ' ').split()]


def strength(case, time):
    """Return the projection of the velocity of the water on the vortex"""
    U = internalField(os.path.join(case, time, 'U.water'))
    n = int(round(math.sqrt(len(U)/3)))
    h = 2*math.pi/n
    product = square = 0

    for j in range(n):
        for i in range(n):
            u = math.sin((i + 0.5)*h)*math.cos((j + 0.5)*h)
            v = -math.cos((i + 0.5)*h)*math.sin((j + 0.5)*h)
            cell = 3*(j*n + i)
            product += U[cell]*u + U[cell + 1]*v
            square += u*u + v*v

    return product/square/0.2


def main(argv):
    """Check the case; return 1 if a criterion fails"""
    if len(argv) != 3 or argv[1] not in ALPHA:
        sys.exit('checkVortex.py fine|dense <case>')

    kind, case = argv[1:]
    failed = 0

    def check(what, value, limit):
        nonlocal failed
        ok = value < limit
        print('  %-45s %.3e  %s' % (what, value, 'passed' if ok else 'FAILED'))
        failed += 0 if ok else 1

    alpha = internalField(os.path.join(case, '0.2', 'alpha.air'))

    check(
        'the change of the strength of the vortex',
        abs(strength(case, '0.2')/strength(case, '0.05') - 1), STRENGTH[kind]
    )
    check(
        'the gas off that of the start',
        max(abs(a/ALPHA[kind] - 1) for a in alpha), GAS[kind]
    )

    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))

#------------------------------------------------------------------------------
