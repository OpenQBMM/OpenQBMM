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
#     Checks the water that enters a column through its bottom, the patch
#     inlet, at the velocity of its condition: zero at the start, rising
#     linearly to 1 mm/s at 0.1 s and constant after. The column has a
#     cross-section of 1 cm by 1 cm and cells 5 mm tall; the step is fixed,
#     and the fields are written in ascii to 17 digits. The criteria:
#     - the flux of the water through the inlet at 0.05 s, on the rise, and
#       at 0.5 s is the flux of the velocity of the condition at that time,
#       U_b(t) & S_f;
#     - the mass of the water gained over the rise, 0.05 s to 0.1 s, and
#       over the constant velocity, 0.15 s to 0.5 s, is the mass the
#       velocity of every step brings in over it, the backward Euler sum
#       of rho_b |S_f| U_b(t^n) dt at the density rho_b of the inlet.
#     A flux of the step taken from the velocity of the step before is short
#     of these by U_b' dt/U_b, a tenth at 0.05 s.
#
#     The tolerances are derived bounds of what the computation rounds and
#     of what the check does not know, eps the machine epsilon:
#     - the flux: the two fluxes are each the product of a velocity and an
#       area, in fewer than sixteen roundings of eps/2 together (the
#       interpolation of the table, the area of the face from its points,
#       the products and the ratio): 8 eps;
#     - the mass: the inlet brings each step's mass at that step's density,
#       which lies between its values at the two times, since the pressure
#       on the inlet rises over each window as the column fills and, on
#       the rise, accelerates uniformly; the window from 0.1 s to 0.15 s,
#       over which the acceleration stops, is not checked. The transport
#       rounds the mass of every cell at every step by at most eps times
#       it, which bounds the other roundings, of the sums and the products,
#       each a few eps of the mass that enters: |rho_2/rho_1 - 1| plus
#       nSteps nCells eps max(M) V/(mass in).
#
#     Prints each criterion with its relative difference, its tolerance and
#     passed or FAILED, and exits with 1 if any fails.
#
#     Usage: checkInflow.py <case directory>
#
#------------------------------------------------------------------------------

import math
import os
import re
import sys

# The inlet face and the volume of a cell [m^2, m^3]
area = 1e-2*1e-2
volume = area*5e-3

eps = sys.float_info.epsilon

# The times of the fluxes, and the windows of the masses [s]
fluxTimes = ('0.05', '0.5')
massWindows = (('0.05', '0.1'), ('0.15', '0.5'))


def velocity(t):
    """Velocity of the water through the inlet at time t [m/s]"""
    return 0.01*t if t < 0.1 else 1e-3


def internalField(path):
    """Return the values of the internal scalar field of an ascii file"""
    text = open(path).read()

    match = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\d+', text)

    if match is None:
        raise ValueError('%s: no nonuniform internal field' % path)

    rest = text[match.end():]

    values = rest[rest.index('(') + 1:rest.index(')')]

    return [float(x) for x in values.split()]


def inletValue(path):
    """Return the uniform value of a scalar field on the patch inlet"""
    text = open(path).read()
    boundary = text[text.index('boundaryField'):]
    patch = boundary[re.search(r'\n\s*inlet\s*\n', boundary).end():]
    patch = patch[:patch.index('}')]

    match = re.search(r'value\s+uniform\s+([^;]+);', patch)

    if match is None:
        raise ValueError('%s: no uniform value on the inlet' % path)

    return float(match.group(1))


def timeEntry(time, name):
    """Return an entry of uniform/time, written to the last digit"""
    text = open(os.path.join(time, 'uniform', 'time')).read()

    return float(re.search(r'\b%s\s+([^;]+);' % name, text).group(1))


def stepTimes(case, last):
    """Return the times of the steps up to the time directory last, the
    time advanced by the fixed step as the solver advances it"""
    deltaT = timeEntry(os.path.join(case, last), 'deltaT')
    tLast = timeEntry(os.path.join(case, last), 'value')

    times = [0.0]

    while times[-1] < tLast - 0.5*deltaT:
        times.append(times[-1] + deltaT)

    if times[-1] != tLast:
        sys.exit('%s: the steps are not of a fixed deltaT = %r'
                 % (os.path.join(case, last), deltaT))

    return times, deltaT


def main(argv):
    """Check the column; return 1 if a criterion fails"""
    if len(argv) != 2:
        sys.exit('checkInflow.py <case directory>')

    case = argv[1]

    failed = 0

    def check(what, value, tolerance):
        nonlocal failed
        ok = abs(value) <= tolerance
        print(
            '  %-52s %10.3e (to %.1e)  %s'
            % (what, value, tolerance, 'passed' if ok else 'FAILED')
        )
        failed += 0 if ok else 1

    # The inlet is the bottom of the column, its outward normal downwards
    for name in fluxTimes:
        time = os.path.join(case, name)
        t = timeEntry(time, 'value')

        phi = inletValue(os.path.join(time, 'phi.water'))

        check(
            'flux of the water through the inlet at %s s' % name,
            phi/(-velocity(t)*area) - 1,
            8*eps
        )

    times, deltaT = stepTimes(case, massWindows[-1][-1])

    for first, last in massWindows:
        t1 = timeEntry(os.path.join(case, first), 'value')
        t2 = timeEntry(os.path.join(case, last), 'value')

        steps = [t for t in times if t1 < t <= t2]

        masses = [
            internalField(os.path.join(case, time, 'alphaRho.water'))
            for time in (first, last)
        ]

        gained = (math.fsum(masses[1]) - math.fsum(masses[0]))*volume

        rho1 = inletValue(os.path.join(case, first, 'alphaRho.water'))
        rho2 = inletValue(os.path.join(case, last, 'alphaRho.water'))

        massIn = rho2*area*math.fsum(velocity(t)*deltaT for t in steps)

        tolerance = (
            abs(rho2/rho1 - 1)
          + len(steps)*len(masses[1])*eps*max(masses[1])*volume/massIn
        )

        check(
            'mass gained from %s s to %s s, of what enters' % (first, last),
            gained/massIn - 1,
            tolerance
        )

    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
