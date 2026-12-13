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
#     Compares the last time of two runs of one case, written in ascii to 17
#     digits, from which every double is read back exactly: every field of
#     the time directory, cell by cell, each component of each value to the
#     bit. The two runs have to end at the same time and write the same
#     fields.
#
#     Prints a line for each field, passed or FAILED, the number of cells
#     that differ and the cell and the two values of the first three, and
#     exits with 1 if a field differs, is written by one run only, or no
#     field is found.
#
#     Usage: compareParallel.py <case> <case>
#
#------------------------------------------------------------------------------

import os
import re
import struct
import sys

# The differences printed for a field
nPrinted = 3


def lastTime(case):
    """Return the name of the last time directory of a case"""
    times = []

    for name in os.listdir(case):
        try:
            times.append((float(name), name))
        except ValueError:
            pass

    if not times:
        raise ValueError('%s: no time directory' % case)

    return max(times)[1]


def cellValue(text):
    """Return the components of a value, scalar or in parentheses"""
    return tuple(float(x) for x in text.replace('(', ' ').replace(')', ' ')
                 .split())


def internalField(path):
    """Return the values of the cells of the internal field of an ascii
    file, a tuple of components each; a uniform field returns one value"""
    text = open(path).read()

    match = re.search(r'\binternalField\s+(uniform|nonuniform)\b', text)

    if match is None:
        raise ValueError('%s: no internal field' % path)

    rest = text[match.end():]

    if match.group(1) == 'uniform':
        return [cellValue(rest[:rest.index(';')])]

    size = re.match(r'\s*List<\w+>\s*(\d+)', rest)

    if size is None:
        raise ValueError('%s: no size of the internal field' % path)

    start = rest.index('(')
    depth = 0

    for i, c in enumerate(rest[start:], start):
        depth += (c == '(') - (c == ')')

        if depth == 0:
            body = rest[start + 1:i]
            break

    if '(' in body:
        values = [cellValue(v) for v in re.findall(r'\([^()]*\)', body)]
    else:
        values = [(float(x),) for x in body.split()]

    if len(values) != int(size.group(1)):
        raise ValueError(
            '%s: %d values for a size of %s'
            % (path, len(values), size.group(1))
        )

    return values


def bits(value):
    """Return the bits of the components of a value"""
    return struct.pack('<%dd' % len(value), *value)


def written(value):
    """Return a value as the file writes it"""
    text = ' '.join('%.17g' % x for x in value)

    return text if len(value) == 1 else '(%s)' % text


def main(argv):
    """Compare the two runs; return 1 if a comparison fails"""
    if len(argv) != 3:
        sys.exit('usage: compareParallel.py <case> <case>')

    a, b = argv[1], argv[2]
    nameA, nameB = os.path.basename(a), os.path.basename(b)

    timeA, timeB = lastTime(a), lastTime(b)

    failed = []

    if timeA != timeB:
        failed.append('time')
        print('  last time %s against %s  FAILED' % (timeA, timeB))

    def fields(case, time):
        directory = os.path.join(case, time)

        return set(
            n for n in os.listdir(directory)
            if os.path.isfile(os.path.join(directory, n))
        )

    fieldsA, fieldsB = fields(a, timeA), fields(b, timeB)
    names = sorted(fieldsA | fieldsB, key=str.lower)
    width = max([24] + [len(n) for n in names])

    for name in names:
        if name not in fieldsA or name not in fieldsB:
            failed.append(name)
            print(
                '  %-*s written by %s only  FAILED'
                % (width, name, nameA if name in fieldsA else nameB)
            )
            continue

        x = internalField(os.path.join(a, timeA, name))
        y = internalField(os.path.join(b, timeB, name))

        # A uniform field is the same value in every cell
        uniform = len(x) == 1 and len(y) == 1
        n = max(len(x), len(y))

        if len(x) == 1:
            x = x*n

        if len(y) == 1:
            y = y*n

        if len(x) != len(y):
            failed.append(name)
            print(
                '  %-*s %d cells against %d  FAILED'
                % (width, name, len(x), len(y))
            )
            continue

        differ = [i for i in range(n) if bits(x[i]) != bits(y[i])]

        if differ:
            failed.append(name)
            print(
                '  %-*s %d of %d cells differ  FAILED'
                % (width, name, len(differ), n)
            )

            for i in differ[:nPrinted]:
                print(
                    '      cell %d: %s against %s'
                    % (i, written(x[i]), written(y[i]))
                )
        elif uniform:
            print('  %-*s uniform, equal  passed' % (width, name))
        else:
            print('  %-*s %d cells equal  passed' % (width, name, n))

    print(
        'The run in %s equals the run in %s to the bit in %d of %d fields '
        'at %s'
        % (
            nameB, nameA,
            len([n for n in names if n not in failed]), len(names), timeA
        )
    )

    return 1 if failed or not names else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
