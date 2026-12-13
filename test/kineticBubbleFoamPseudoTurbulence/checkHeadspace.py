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
#     Checks the residue of liquid in the headspace of a column of water
#     with bubbles rising to its surface. The fields are read in ascii, on a
#     mesh of one column of cells numbered upwards; the surface cell is the
#     top cell with alpha.water above 0.5. The criterion: the liquid in
#     every cell above the surface cell moves under 0.1 m/s, its drops of
#     50 um falling at 0.07 m/s in air at rest on the drag of the case.
#
#     Prints the criterion with its value and passed or FAILED, and exits
#     with 1 if it fails.
#
#     Usage: checkHeadspace.py <time directory>
#
#------------------------------------------------------------------------------

import os
import re
import sys


def internalField(path):
    """Return the values of the internal field of an ascii file, flat"""
    text = open(path).read()

    match = re.search(r'internalField\s+nonuniform', text)

    if match is None:
        raise ValueError('%s: no nonuniform internal field' % path)

    rest = text[match.end():]
    start = rest.index('(')
    depth = 0

    for i, c in enumerate(rest[start:], start):
        depth += (c == '(') - (c == ')')

        if depth == 0:
            value = rest[start + 1:i]
            break

    return [float(x) for x in value.replace('(', ' ').replace(')', ' ').split()]


def main(argv):
    """Check the headspace at the time given; return 1 if it fails"""
    if len(argv) != 2:
        sys.exit('checkHeadspace.py <time directory>')

    time = argv[1]

    alphaWater = internalField(os.path.join(time, 'alpha.water'))
    U = internalField(os.path.join(time, 'U.water'))
    nCells = len(alphaWater)

    surface = max(i for i in range(nCells) if alphaWater[i] > 0.5)

    speed = 0.0

    for celli in range(surface + 1, nCells):
        u = U[3*celli:3*celli + 3]
        speed = max(speed, sum(c*c for c in u)**0.5)

    ok = speed < 0.1

    print(
        '  %-58s %.3e  %s'
      % (
            'the liquid above the surface moves at most at [m/s]',
            speed,
            'passed' if ok else 'FAILED'
        )
    )

    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv))
