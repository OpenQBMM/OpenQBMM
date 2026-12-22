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
#     setSmallest.py
#
# Description
#     Sets the moments of dissolutionCase for a smallest size other than 4e-5 m,
#     setSmallest.py <case> <size>.
#
#------------------------------------------------------------------------------

import glob
import os
import re
import sys

L = [float(sys.argv[2]), 9e-5, 1.5e-4]
n = [6e7, 5e7, 4e7]
r1 = [1e-3, 2e-3, 4e-3]
r2 = [3e-3, 2e-3, 1e-3]

for name in glob.glob(sys.argv[1] + '/0/moment.*'):
    orders = os.path.basename(name).split('.')[1].split('_')
    k, i, j = [int(order) for order in orders]
    value = sum(N*l**k*a**i*b**j for N, l, a, b in zip(n, L, r1, r2))

    with open(name) as f:
        text = f.read()

    with open(name, 'w') as f:
        f.write(re.sub(r'uniform [^;]*;', 'uniform %.16g;' % value, text))

#------------------------------------------------------------------------------
