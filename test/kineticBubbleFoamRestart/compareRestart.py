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
#     Compares the fields of the same time of two runs, written in ascii:
#     the moments of the bubbles, which carry the mass and the momentum of
#     every node, the volume fractions, the volume fraction of the liquid
#     times its velocity, and p_rgh. Each field is held to a tolerance on
#     the largest difference of its internal field, as a fraction of its
#     span. A velocity is not compared by itself: where its phase holds next
#     to nothing it is a ratio of numbers next to zero, which round-off
#     moves. The velocity of a node is in its moments.
#
#     Given the logs of the two runs, the first step of the restart is held
#     to the step the straight run takes at the same time, to 1e-12 of it.
#     This checks the state the step is computed from, which the fields of a
#     case without sources after its momentum equations do not show.
#
#     Prints the relative difference of each field, and exits with 1 if a
#     field or the first step fails or no field is found.
#
#     Usage: compareRestart.py <time directory> <time directory> <tolerance>
#         [<log of the straight run> <log of the restart>]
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


def steps(path):
    """Return the step to every time of a log: {time name: deltaT}"""
    out = {}
    deltaT = None

    for line in open(path):
        match = re.match(r'deltaT = (\S+)', line)

        if match:
            deltaT = float(match.group(1))
            continue

        match = re.match(r'Time = (\S+)$', line.strip())

        if match and deltaT is not None:
            out[match.group(1)] = deltaT
            deltaT = None

    return out


def compareFirstStep(straightLog, restartedLog):
    """Return whether the first step of the restart is the straight run's"""
    restarted = steps(restartedLog)
    straight = steps(straightLog)

    if not restarted:
        print('  no step in the log of the restart  FAILED')
        return False

    first = min(restarted, key=float)

    if first not in straight:
        print('  the straight run has no step to %s  FAILED' % first)
        return False

    a, b = straight[first], restarted[first]
    relative = abs(a - b)/abs(a)
    status = 'passed' if relative <= 1e-12 else 'FAILED'

    print(
        '  first step of the restart, to %s: %.17g against the run\'s '
        '%.17g, %.3e of it  %s' % (first, b, a, relative, status)
    )

    return status == 'passed'


def main(argv):
    """Compare the two runs; return 1 if a comparison fails"""
    if len(argv) not in (4, 6):
        sys.exit(
            'usage: compareRestart.py <time directory> <time directory>'
            ' <tolerance> [<log of the straight run> <log of the restart>]'
        )

    a, b, tolerance = argv[1], argv[2], float(argv[3])

    stepFailed = len(argv) == 6 and not compareFirstStep(argv[4], argv[5])

    names = sorted(
        n for n in os.listdir(a)
        if n.startswith('moment.')
        or n in ('alpha.air', 'alpha.water', 'U.water', 'p_rgh')
    )

    worst = 0.0
    failed = []

    def values(directory, name):
        field = internalField(os.path.join(directory, name))

        if name != 'U.water':
            return field

        # The velocity of the liquid times its volume fraction, by
        # component: what the liquid carries
        alpha = internalField(os.path.join(directory, 'alpha.water'))
        n = len(field)//len(alpha)

        return [field[i]*alpha[i//n] for i in range(len(field))]

    for name in names:
        x = values(a, name)
        y = values(b, name)

        if len(x) != len(y):
            failed.append(name)
            print('  %-24s different sizes' % name)
            continue

        span = max(x) - min(x)
        difference = max(abs(p - q) for p, q in zip(x, y))
        relative = difference/span if span > 0 else difference

        worst = max(worst, relative)

        status = 'passed' if relative <= tolerance else 'FAILED'

        if status == 'FAILED':
            failed.append(name)

        label = 'alpha.water*U.water' if name == 'U.water' else name

        print('  %-24s %.3e of its span  %s' % (label, relative, status))

    print(
        'The restart continues the run to %.3e of the span of its fields, '
        'held to %g' % (worst, tolerance)
    )

    return 1 if failed or not names or stepFailed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
