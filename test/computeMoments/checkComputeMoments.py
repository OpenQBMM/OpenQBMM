#!/usr/bin/env python3
"""
Checks the moments computeMoments writes against those of the distributions
the cases are made of, which their nodes reproduce exactly.

    checkComputeMoments.py <directory of the cases after the runs>

Every moment the computeMomentsDict of a case lists is read from the time 0
of the case, in the cell and on the wall, and compared with its exact value
relative to the sum of the magnitudes of the terms it is made of, to 1e-12:
the round-off of the inversion and of the sums. Its dimensions are those of
the weight times those of the abscissae raised to the orders.
"""

import os
import re
import sys

TOLERANCE = 1.0e-12


def univariate(orders):
    # Two sizes of number densities 3e11 and 1e11 1/m^3
    k, = orders
    return [w*x**k for w, x in ((3e11, 2e-5), (1e11, 5e-5))]


def velocity(orders):
    # 1e6 particles per m^3, u and v independent, each of two values
    i, j = orders
    return [
        1e6*p*q*u**i*v**j
        for u, p in ((1.0, 0.25), (3.0, 0.75))
        for v, q in ((-2.0, 0.5), (1.0, 0.5))
    ]


def sizeVelocity(orders):
    # Two sizes, each with its own velocity
    k, l = orders
    return [
        w*x**k*u**l
        for w, x, u in ((2e6, 1e-3, 0.1), (1e6, 3e-3, 0.3))
    ]


# The name of the quadrature, the distribution and the dimensions [L, T]
# of the weight and of each coordinate
CASES = {
    "univariate": ("populationBalance", univariate, (-3, 0), [(1, 0)]),
    "velocity": ("particles", velocity, (-3, 0), [(1, -1), (1, -1)]),
    "sizeVelocity": ("bubbles", sizeVelocity, (-3, 0), [(1, 0), (1, -1)]),
}


def requestedOrders(case):
    """The orders the computeMomentsDict of the case lists"""
    with open(os.path.join(case, "system", "computeMomentsDict")) as f:
        text = f.read()

    block = re.search(r"moments\s*\((.*?)\)\s*;", text, re.S).group(1)

    return [
        tuple(int(o) for o in m.split())
        for m in re.findall(r"\(([^()]*)\)", block)
    ]


def readMoment(path):
    """The dimensions, the value in the cell and on the wall of a moment"""
    with open(path) as f:
        text = f.read()

    dims = [
        int(d)
        for d in re.search(r"dimensions\s*\[([^\]]*)\]", text).group(1).split()
    ]

    internal = float(
        re.search(r"internalField\s+uniform\s+(\S+);", text).group(1)
    )

    wall = float(
        re.search(
            r"walls\s*\{[^}]*value\s+uniform\s+(\S+);", text, re.S
        ).group(1)
    )

    return dims, internal, wall


def main(root):
    nFailed = 0
    nChecks = 0

    for case, (name, distribution, weightDims, cmptDims) in CASES.items():
        caseDir = os.path.join(root, case)

        for orders in requestedOrders(caseDir):
            word = "_".join(str(o) for o in orders)
            field = "moment.%s.%s" % (word, name)
            path = os.path.join(caseDir, "0", field)

            nChecks += 1

            if not os.path.isfile(path):
                print("  FAILED: %s/%s was not written" % (case, field))
                nFailed += 1
                continue

            terms = distribution(orders)
            exact = sum(terms)
            scale = sum(abs(t) for t in terms)

            L = weightDims[0] + sum(o*d[0] for o, d in zip(orders, cmptDims))
            T = weightDims[1] + sum(o*d[1] for o, d in zip(orders, cmptDims))

            dims, internal, wall = readMoment(path)

            errors = [abs(v - exact)/scale for v in (internal, wall)]

            if dims == [0, L, T, 0, 0, 0, 0] and max(errors) <= TOLERANCE:
                print(
                    "  OK: %s/%s = %.17g (relative error %.3g)"
                    % (case, field, internal, max(errors))
                )
            else:
                print(
                    "  FAILED: %s/%s: cell %.17g, wall %.17g, exact %.17g, "
                    "dimensions %s, expected [0 %d %d 0 0 0 0]"
                    % (case, field, internal, wall, exact, dims, L, T)
                )
                nFailed += 1

    if nFailed:
        print("%d of %d checks failed" % (nFailed, nChecks))
        return 1

    print("%d checks passed" % nChecks)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)

    sys.exit(main(sys.argv[1]))
