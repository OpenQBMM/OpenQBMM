#!/usr/bin/env python3
"""
Checks the decay of a shear wave under the viscous step of explicitRhoFoam
against the effective viscosity, laminar and turbulent.

    checkViscousDecay.py <directory of the runs> <run> [<run> ...]

The wave U_y = A sin(2 pi x/L), at rest otherwise, at uniform pressure and
temperature, is a mode of the discrete Laplacian of a uniform periodic mesh
of N cells of width dx = L/N; its amplitude decays as exp(-lambda t), with

    lambda = nu_eff (4/dx^2) sin^2(pi dx/L),    nu_eff = mu/rho + nu_t

The inviscid stages carry no tangential momentum across a face where the
normal velocity is zero, so that the decay is that of the viscous step
alone. The amplitude is the projection of U_y on the sine at the cell
centres, at time 0 and at the last time written; rho and nu_t are the means
of the fields written at the last time, mu that of the thermophysical
model. The rate measured has to be that of nu_eff to 1 %, which holds the
change of nu_t over the run (below 1e-3) and the error of the backward
Euler step (below 1e-4).
"""

import math
import os
import re
import sys

TOLERANCE = 1.0e-2


def internalField(path):
    """The values of the internal field of a field file, a list of floats
    for a scalar field and of tuples for a vector field"""
    with open(path) as f:
        text = f.read()

    m = re.search(r'internalField\s+uniform\s+([^;]+);', text)
    if m:
        return None, m.group(1).strip()

    m = re.search(
        r'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\((.*?)\)\s*;',
        text,
        re.S,
    )
    kind, n, body = m.group(1), int(m.group(2)), m.group(3)

    if kind == 'scalar':
        values = [float(x) for x in body.split()]
    else:
        values = [
            tuple(float(x) for x in v.split())
            for v in re.findall(r'\(([^()]*)\)', body)
        ]

    assert len(values) == n, path
    return values, None


def mean(path):
    values, uniform = internalField(path)
    if values is None:
        return float(uniform)
    return sum(values)/len(values)


def amplitude(U):
    n = len(U)
    return 2.0/n*sum(
        u[1]*math.sin(2*math.pi*(i + 0.5)/n) for i, u in enumerate(U)
    )


def latestTime(case):
    times = []
    for name in os.listdir(case):
        try:
            t = float(name)
        except ValueError:
            continue
        if t > 0 and os.path.isdir(os.path.join(case, name)):
            times.append((t, name))
    return max(times)


def viscosity(case):
    path = os.path.join(case, 'constant', 'thermophysicalProperties')
    with open(path) as f:
        m = re.search(r'^\s*mu\s+([^;]+);', f.read(), re.M)
    return float(m.group(1))


def checkRun(case):
    L = 0.01

    t, name = latestTime(case)
    U0, _ = internalField(os.path.join(case, '0', 'U'))
    U1, _ = internalField(os.path.join(case, name, 'U'))
    n = len(U0)
    dx = L/n

    rho = mean(os.path.join(case, name, 'rho'))
    nut = mean(os.path.join(case, name, 'nut'))
    mu = viscosity(case)

    nuEff = mu/rho + nut
    eigenvalue = 4.0/dx**2*math.sin(math.pi*dx/L)**2
    measured = -math.log(amplitude(U1)/amplitude(U0))/t/eigenvalue

    error = abs(measured/nuEff - 1)
    passed = error <= TOLERANCE

    print(
        f"{os.path.basename(case)}: t = {t}, mu/rho = {mu/rho:.6g}, "
        f"nut = {nut:.6g}, nuEff = {nuEff:.6g}, decay as nu = "
        f"{measured:.6g}, relative error = {error:.3g}: "
        f"{'passed' if passed else 'FAILED'}"
    )
    return passed


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2

    ok = all([checkRun(os.path.join(sys.argv[1], r)) for r in sys.argv[2:]])
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
