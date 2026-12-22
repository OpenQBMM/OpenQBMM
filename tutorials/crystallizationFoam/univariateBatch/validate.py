#!/usr/bin/env python3
"""Short conservation checks in disposable copies of the batch case."""

import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def edit(path, pattern, replacement):
    text, count = re.subn(pattern, replacement, path.read_text(), count=1)
    if not count:
        raise ValueError(f"{path}: missing {pattern}")
    path.write_text(text)


def values(path, count):
    data = path.read_text().split("internalField", 1)[1].split(";", 1)[0].strip()
    if data.startswith("uniform"):
        return [float(data.split()[1])] * count
    return list(map(float, data.split("(")[1].split(")")[0].split()))


def check(actual, expected):
    if not math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-14):
        raise ValueError(f"expected {expected}, got {actual}")


def run(case, mode):
    for name in ("0", "constant", "system"):
        shutil.copytree(Path(__file__).parent / name, case / name,
                        ignore=shutil.ignore_patterns("polyMesh"))

    transport = mode in ("transport", "coupledTransport")
    coupled_transport = mode == "coupledTransport"
    breakup = mode == "breakup"
    control = case / "system/controlDict"
    props = case / "constant/populationBalanceProperties"
    edit(control, r"endTime\s+20;", "endTime 0.2;")
    edit(control, r"writeControl\s+runTime;", "writeControl timeStep;")
    edit(control, r"writeInterval\s+100;", "writeInterval 1;\nwritePrecision 15;")
    edit(props, r"aggregation on;", "aggregation off;")
    edit(props, r"nucleation on;", "nucleation off;")
    edit(case / "0/C", r"internalField.*;", "internalField uniform 200;")
    if mode == "limited":
        edit(props, "speciesCoupled", "speciesConsumptionLimit 1e-5;\n    speciesCoupled")
    if mode == "disabled":
        edit(props, "ATol", "solveSources false;\n        ATol")
    if breakup or mode == "transport":
        edit(props, r"speciesCoupled\s+on;", "speciesCoupled off;")
        edit(props, "growth on;", "growth off;")
    if breakup:
        edit(props, "breakup off;", "breakup on;")
        edit(props, "breakupKernel powerLaw;", """breakupKernel powerLaw;
        abscissaExponent 0;
        daughterDistribution { daughterDistribution symmetricFragmentation; }""")
    if transport:
        # Four equal cells with a closed circulation and one outgoing face
        # each. Initial Co = 0.8, whereas zeta permits at most 0.5.
        edit(case / "system/blockMeshDict", r"\(1 1 1\) simpleGrading",
             "(2 2 1) simpleGrading")
        edit(case / "0/U", r"internalField.*;", """internalField nonuniform
        List<vector> 4 ((0.002 -0.002 0) (0.002 0.002 0)
                        (-0.002 -0.002 0) (-0.002 0.002 0));""")
        edit(case / "constant/quadratureProperties.populationBalance",
             "firstOrderKinetic", "zeta")
        edit(case / "system/fvSchemes", r"interpolationSchemes\s*\{",
             "interpolationSchemes\n{\n    reconstruct(m0) Minmod;")
        edit(control, r"adjustTimeStep\s+off;", "adjustTimeStep on;\nmaxCo 1;")

    weights = [1e10, 2e10, 3e10, 4e10] if transport else [1e10]
    for order in range(6):
        initial = [w * 1e-4**order for w in weights]
        field = ("nonuniform List<scalar> 4 (" + " ".join(map(str, initial)) + ")"
                 if transport else f"uniform {initial[0]}")
        edit(case / f"0/moment.{order}.populationBalance",
             r"internalField.*;", f"internalField {field};")

    for command in ("blockMesh", "crystallizationFoam"):
        result = subprocess.run(
            [command],
            cwd=case,
            env=dict(os.environ, PWD=str(case)),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if result.returncode:
            raise RuntimeError(result.stdout[-3000:])

    times = sorted((p for p in case.iterdir() if p.name[0].isdigit()
                    and p.name != "0"), key=lambda p: float(p.name))
    if transport:
        if len(times) < 2:
            raise ValueError("Expected multiple Courant-limited steps")
        previous = 0
        for time in times:
            check(float(time.name) - previous, 0.125)
            previous = float(time.name)

    end = times[-1]
    m0 = values(end / "moment.0.populationBalance", len(weights))
    m3 = values(end / "moment.3.populationBalance", len(weights))
    solute = values(end / "C", len(weights))
    density = 2666 * 0.523598775598
    check(sum(solute) + density * sum(m3),
          200 * len(weights) + density * sum(weights) * 1e-12)
    if mode not in ("growth", "limited", "coupledTransport"):
        check(sum(m3), sum(weights) * 1e-12)
    if breakup and m0[0] <= weights[0]:
        raise ValueError("Breakup did not increase particle count")
    if mode == "limited":
        check(solute[0], 200 * (1 - 1e-5))
    if mode == "growth" and solute[0] >= 200:
        raise ValueError("Expected growth to consume solute")
    if coupled_transport:
        if sum(solute) >= 200 * len(weights) or sum(m3) <= sum(weights) * 1e-12:
            raise ValueError("Expected coupled transport growth to consume solute and grow M3")
    if transport:
        check(sum(m0), sum(weights))
        if math.isclose(m0[0], weights[0]):
            raise ValueError("No transport between cells")
    print(f"PASS {mode}")


if __name__ == "__main__":
    for scenario in (
        "disabled",
        "growth",
        "limited",
        "breakup",
        "transport",
        "coupledTransport",
    ):
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp), scenario)
