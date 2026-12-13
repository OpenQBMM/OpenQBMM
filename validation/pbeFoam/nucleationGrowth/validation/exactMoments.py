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
#     exactMoments.py
#
# Description
#     Computes the reference of the case: the moments of the exact solution
#     of the population balance with nucleation and growth at constant
#     rates,
#
#         dn/dt + G dn/dx = J delta(x - x_0),    n(x, 0) = 0,
#
#     with n the number density of the particles of size x, G the growth
#     rate, J the nucleation rate and x_0 the size of a nucleus. A particle
#     formed at the time s has the size x_0 + G (t - s) at the time t, so
#     that the distribution is uniform between the nuclei and the particles
#     formed first,
#
#         n(x, t) = J/G,    x_0 <= x <= x_0 + G t,
#
#     and its moment of order k is
#
#         m_k(t) = J/(G (k + 1)) ((x_0 + G t)^(k + 1) - x_0^(k + 1)),
#
#     the solution of the moment equations dm_k/dt = J x_0^k + k G m_(k-1).
#
#     Writes validationData/exactMoments.dat, columns t [s] and m_0 to m_5
#     [m^(k-3)], every second from 1 s to 100 s, for J = 1e8 1/(m^3 s),
#     x_0 = 1 um and G = 0.1 um/s, the values of
#     constant/populationBalanceProperties.
#
#------------------------------------------------------------------------------

import os

J = 1.0e8
x0 = 1.0e-6
G = 1.0e-7

nMoments = 6
endTime = 100


def moment(k, t):
    """The moment of order k at the time t"""
    return J/(G*(k + 1))*((x0 + G*t)**(k + 1) - x0**(k + 1))


here = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(here, 'validationData', 'exactMoments.dat')

with open(path, 'w') as f:
    f.write(
        '# Moments of the exact solution of nucleation and growth at '
        'constant rates, by exactMoments.py\n'
    )
    f.write('# t [s], m_0 to m_5 [m^(k-3)]\n')

    for t in range(1, endTime + 1):
        f.write(
            ' '.join(
                ['%d' % t]
              + ['%.12e' % moment(k, t) for k in range(nMoments)]
            )
          + '\n'
        )

#------------------------------------------------------------------------------
