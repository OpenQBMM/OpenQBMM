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
#------------------------------------------------------------------------------
"""Write 0/p of a 1D column in hydrostatic equilibrium with the densities
the solver computes, so that the run starts at rest: a column read at a
uniform pressure contracts in its first steps.

The column is a single stack of cells along y, gravity (0 -g 0). The
pressure at the top face is the value of the field read; the cells are
marched down from it with p_c = p_f + rho_c g dy/2 on each side of the
centre, where rho_c = alpha_w (rho0 + p_c/(R T_w)) + alpha_a rho_a is the
mixture density of the cell at its own pressure (water a perfectFluid, air
of constant density). This is the discrete condition that the solver's
p_rgh = p - rho (g & x) holds at rest.

    hydrostaticPressure.py <case>  [rho0 R T_w rho_a]
"""
import re, sys
case = sys.argv[1]
rho0, R, Tw, rhoA = (float(v) for v in (sys.argv[2:6] or (1027, 3000, 350, 1.4)))
g = 9.81

def readList(path, n=None):
    s = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\((.*?)\n\)', s, re.S)
    if m:
        return s, [float(v) for v in m.group(2).split()]
    m = re.search(r'internalField\s+uniform\s+([-\d.e+]+);', s)
    return s, [float(m.group(1))]*n

sAlpha, alphaA = readList(case + '/0/alpha.air')
n = len(alphaA)
sP, p = readList(case + '/0/p', n)
pTop = p[-1]

# The cell height: the y extent of the vertices of blockMeshDict over the
# number of cells
bm = open(case + '/system/blockMeshDict').read()
vertices = re.search(r'vertices\s*\((.*?)\);', bm, re.S).group(1)
ys = [float(t.split()[1]) for t in re.findall(r'\(([-\d.e+]+\s+[-\d.e+]+\s+[-\d.e+]+)\)', vertices)]
dy = (max(ys) - min(ys))/n

pf = pTop
pc = [0.0]*n
for c in range(n - 1, -1, -1):
    pcc = pf
    for _ in range(50):
        rho = (1 - alphaA[c])*(rho0 + pcc/(R*Tw)) + alphaA[c]*rhoA
        pcc = pf + rho*g*dy/2
    pc[c] = pcc
    pf = pcc + rho*g*dy/2

body = 'internalField   nonuniform List<scalar>\n%d\n(\n%s\n)' % (n, '\n'.join(repr(v) for v in pc))
m = re.search(r'internalField\s+uniform\s+[-\d.e+]+', sP)
sP = sP[:m.start()] + body + sP[m.end():]
# The values of the calculated patches: the outlet at the top face, the
# inlet at the bottom face
sP = re.sub(r'(outlet\s*\{[^}]*?value\s+)uniform [-\d.e+]+', r'\g<1>uniform %r' % pTop, sP, flags=re.S)
sP = re.sub(r'(inlet\s*\{[^}]*?value\s+)uniform [-\d.e+]+', r'\g<1>uniform %r' % pf, sP, flags=re.S)
sP = sP.replace('$internalField', 'uniform %r' % pTop)
open(case + '/0/p', 'w').write(sP)
print('hydrostatic p written: top %g Pa, bottom face %g Pa, %d cells of %g m' % (pTop, pf, n, dy))
