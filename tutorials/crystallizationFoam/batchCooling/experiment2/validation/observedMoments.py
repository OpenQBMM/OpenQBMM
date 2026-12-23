#!/usr/bin/env python3
#------------------------------------------------------------------------------
#     Copyright (C) 2026 Junjie Li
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
#     observedMoments.py
#
# Description
#     Converts the crystals the case computes into those the camera of the
#     experiment would see.
#
#     THIS IS A CORRECTION FOR THE EXPERIMENT, NOT A RESULT OF THE POPULATION
#     BALANCE. A small crystal covers few pixels of an image, and may not be
#     found in it. The moments measured on the images therefore miss a part of
#     the small crystals, and cannot be compared with the moments the solver
#     computes, which hold them all. The same part is taken here from the
#     computed moments. The measurements are left as they are, and nothing is
#     returned to the solver.
#
#     A crystal of length L is seen with the probability
#
#         P(L) = 1/(1 + exp(-(ln(L) - ln(L50))/s)),
#
#     with L50 = 45 um, the length at which half of the crystals are seen, and
#     s = 0.56, both set from the crystals the segmentation of the images
#     finds at every size: J. Li, S. Qiu, B. Kong, AIChE Journal (2026)
#     e70777, doi:10.1002/aic.70777, Supporting Information. It weighs the
#     nodes of the quadrature, of weights w_i and abscissae L_i, so that
#
#         observed m_k = sum_i P(L_i) w_i L_i^k,  k = 0 to 5,
#         observed d32 = (observed m_3)/(observed m_2).
#
#     Both hold for this camera and this segmentation, and have to be set
#     again for others. The number m_0 changes the most, while there are many
#     small crystals; d32, held by the large ones, changes by a few um.
#
#     Reads the nodes from postProcessing/probes, those of a run that goes on
#     from another after the ones of the first. Writes
#     postProcessing/observedMoments/observedMoments.dat, with the columns
#
#         1       t [s]
#         2       observed d32 [um]
#         3       d32 of all the crystals [um]
#         4       observed m_0 over its largest value from tStart on
#         5       m_0 of all the crystals over its largest value from tStart on
#         6-11    observed m_0 to m_5 [m^(k - 3)]
#
#     Run by Allrun after the solver; needs Python alone.
#
#------------------------------------------------------------------------------

import math
import os
import sys

# Length of the crystals of which half are seen [m], and width of the
# probability in ln(L)
L50 = 45e-6
sDet = 0.56

# Time of the first image with 50 crystals [s], from which they are counted
tStart = 2422.907

nNodes = 3
nMoments = 6

case = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
probes = os.path.join(case, 'postProcessing', 'probes')
output = os.path.join(case, 'postProcessing', 'observedMoments')


def probability(L):
    """Probability that the camera sees a crystal of length L"""
    return 1.0/(1.0 + (L50/L)**(1.0/sDet)) if L > 0 else 0.0


def read(start, field):
    """Times and values of a field at the probe, in the run from start"""
    with open(os.path.join(probes, start, field)) as f:
        return [
            [float(x) for x in line.split()] for line in f
            if line.strip() and not line.startswith('#')
        ]


def nodes(start):
    """Time and nodes (w, L) of every step of the run from start"""
    columns = []

    for i in range(nNodes):
        name = '.node%d.populationBalance' % i
        columns.append(read(start, 'weight' + name))
        columns.append(read(start, 'abscissa0' + name))

    return [
        (row[0][0], [(row[2*i][1], row[2*i + 1][1]) for i in range(nNodes)])
        for row in zip(*columns)
    ]


def moments(quadrature, seen):
    """Moments of the crystals, or of those the camera sees"""
    return [
        sum((probability(L) if seen else 1.0)*w*L**k for w, L in quadrature)
        for k in range(nMoments)
    ]


def d32(m):
    """Mean diameter m_3/m_2 [um]"""
    return 1e6*m[3]/m[2] if m[2] > 0 else 0.0


def main():
    if not os.path.isdir(probes):
        sys.exit('observedMoments: no postProcessing/probes, run the case')

    steps = []

    for start in sorted(os.listdir(probes), key=float):
        steps = [s for s in steps if s[0] <= float(start)] + nodes(start)

    rows = [(t, moments(q, True), moments(q, False)) for t, q in steps]
    counted = [r for r in rows if r[0] >= tStart]

    if not counted:
        sys.exit('observedMoments: the case ends before %g s' % tStart)

    seenMax = max(r[1][0] for r in counted)
    allMax = max(r[2][0] for r in counted)

    os.makedirs(output, exist_ok=True)

    with open(os.path.join(output, 'observedMoments.dat'), 'w') as f:
        f.write(
            '# Moments of the crystals the camera would see, by '
            'validation/observedMoments.py: a correction\n'
            '# for the small crystals that cover too few pixels to be found, '
            'not a result of the solver\n'
            '# t [s], observed d32 [um], d32 [um], observed m0/max, m0/max, '
            'observed m0 to m5 [m^(k-3)]\n'
        )

        for t, seen, every in rows:
            f.write(' '.join('%.10g' % x for x in [
                t, d32(seen), d32(every), seen[0]/seenMax, every[0]/allMax
            ] + seen) + '\n')


if __name__ == '__main__':
    main()

#------------------------------------------------------------------------------
