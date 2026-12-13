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
#     Checks a column of water at rest under a headspace of air at its last
#     time against a time near its start. The fields are read in ascii, on a
#     mesh of one column of cells numbered upwards; the surface cell is the
#     top cell with alpha.water above 0.5. The criteria:
#     - the water in the cells below the surface cell moves under 1e-7 m/s;
#     - the surface stays sharp: the surface cell holds under 3e-6 of gas
#       and the cell above it over 0.999;
#     - the volume fractions of the two phases sum to one within 3e-7 in
#       every cell;
#     - the volume of the water changes by under 1e-8 and its mass by under
#       1e-9 between the two times; the threshold of the mass admits a mist
#       leaving through the open top.
#     The gas in the surface cell is the circulation of the two-fluid model
#     of a sharp surface as the surface moves within the cell: bubbles of
#     the size of the headspace's rise out of it at 0.1 m/s and are replaced,
#     by continuity, through the response of the gas. The thresholds hold for
#     the column started in hydrostatic equilibrium (hydrostaticPressure.py)
#     at steps of 5 ms at most (maxDeltaT).
#
#     Prints each criterion with its value and passed or FAILED, and exits
#     with 1 if any fails.
#
#     Usage: checkAtRest.py <time directory near the start> <last time>
#
#------------------------------------------------------------------------------

import os
import re
import sys


def internalField(path):
    """Return the values of the internal field of an ascii file, flat"""
    text = open(path).read()

    match = re.search(r'internalField\s+(uniform|nonuniform)', text)

    if match is None:
        raise ValueError('%s: no internal field' % path)

    rest = text[match.end():]

    if match.group(1) == 'uniform':
        value = rest.split(';')[0]
    else:
        start = rest.index('(')
        depth = 0

        for i, c in enumerate(rest[start:], start):
            depth += (c == '(') - (c == ')')

            if depth == 0:
                value = rest[start + 1:i]
                break

    return [float(x) for x in value.replace('(', ' ').replace(')', ' ').split()]


def main(argv):
    """Check the column at the two times; return 1 if a criterion fails"""
    if len(argv) != 3:
        sys.exit('checkAtRest.py <time directory near the start> <last time>')

    first, last = argv[1], argv[2]

    alphaWater = internalField(os.path.join(last, 'alpha.water'))
    alphaAir = internalField(os.path.join(last, 'alpha.air'))
    U = internalField(os.path.join(last, 'U.water'))
    nCells = len(alphaWater)

    failed = 0

    def check(what, ok, value):
        nonlocal failed
        print('  %-58s %.3e  %s' % (what, value, 'passed' if ok else 'FAILED'))
        failed += 0 if ok else 1

    # The surface cell: the top cell of the water
    surface = max(i for i in range(nCells) if alphaWater[i] > 0.5)

    # The largest speed of the water below the surface cell; the water of
    # the surface cell itself moves against the gas rising through it
    speed = 0.0

    for celli in range(surface):
        u = U[3*celli:3*celli + 3]
        speed = max(speed, sum(c*c for c in u)**0.5)

    check('the water below the surface at rest [m/s]', speed < 1e-7, speed)

    check(
        'the gas in the cell of the surface',
        alphaAir[surface] < 3e-6, alphaAir[surface]
    )
    check(
        'the gas in the cell above it',
        alphaAir[surface + 1] > 0.999, alphaAir[surface + 1]
    )

    sumError = max(abs(1 - a - b) for a, b in zip(alphaWater, alphaAir))

    check('the volume fractions sum to one but for', sumError < 3e-7, sumError)

    volumeFirst = sum(internalField(os.path.join(first, 'alpha.water')))
    volumeLast = sum(alphaWater)
    change = abs(volumeLast - volumeFirst)/volumeFirst

    check('the change of the volume of the water', change < 1e-8, change)

    # The relative change of the mass of the water, which is transported
    # and conserved by construction but for a mist leaving through the top
    massFirst = sum(internalField(os.path.join(first, 'alphaRho.water')))
    massLast = sum(internalField(os.path.join(last, 'alphaRho.water')))
    massChange = abs(massLast - massFirst)/massFirst

    check('the change of the mass of the water', massChange < 1e-9, massChange)

    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
