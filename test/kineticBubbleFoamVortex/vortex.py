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
#     Sets a Taylor-Green vortex on a periodic square,
#         u = U0 sin(k x) cos(k y),  v = -U0 cos(k x) sin(k y),
#     U0 = 0.2 m/s and k one wave over the square, as the mean over the cells,
#     in the velocities of the two phases and in the moments of the bubbles,
#     which generateMoments made at a velocity of 1 m/s in x and in y.
#
#     Usage: vortex.py <cells a side>, in the case
#
#------------------------------------------------------------------------------

import glob
import math
import os
import re
import sys

U0 = 0.2


def velocities(n):
    """Return the vortex, the means over the n x n cells, cell by cell"""
    h = 2*math.pi/n
    mean = U0*math.sin(h/2)/(h/2)

    return [
        (
            mean*math.sin((i + 0.5)*h)*math.cos((j + 0.5)*h),
            -mean*math.cos((i + 0.5)*h)*math.sin((j + 0.5)*h)
        )
        for j in range(n) for i in range(n)
    ]


def setField(path, kind, values):
    """Replace the internal field of a file"""
    text = open(path).read()
    text, n = re.subn(
        r'internalField\s+(uniform\s+[^;]*|nonuniform.*?\)\s*);',
        lambda m: 'internalField   nonuniform List<%s> %d\n(\n%s\n);'
        % (kind, len(values), '\n'.join(values)),
        text, count=1, flags=re.S
    )

    if n != 1:
        sys.exit('%s: no internal field' % path)

    open(path, 'w').write(text)


def main(argv):
    """Set the fields of the case of the current directory"""
    if len(argv) != 2:
        sys.exit('vortex.py <cells a side>')

    vortex = velocities(int(argv[1]))

    for phase in ('air', 'water'):
        setField(
            os.path.join('0', 'U.' + phase), 'vector',
            ['(%.15g %.15g 0)' % uv for uv in vortex]
        )

    moments = glob.glob(os.path.join('0', 'moment.*.air'))

    if not moments:
        sys.exit('No moments in 0')

    for path in moments:
        # The orders: of the size, then of the three velocities
        name = os.path.basename(path)
        orders = [int(order) for order in name.split('.')[1].split('_')]

        if sum(orders[1:]) == 0:
            continue

        match = re.search(
            r'internalField\s+uniform\s+([^;]*);', open(path).read()
        )

        if match is None:
            sys.exit('%s: not uniform' % path)

        value = float(match.group(1))

        setField(
            path, 'scalar',
            [
                '%.15g' % (
                    value*u**orders[1]*v**orders[2]*(0 if orders[3] else 1)
                )
                for u, v in vortex
            ]
        )


if __name__ == '__main__':
    main(sys.argv)

#------------------------------------------------------------------------------
