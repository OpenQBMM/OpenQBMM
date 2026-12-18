#!/usr/bin/env python3
"""Dependency-free check of the species-coupled one-cell (L,x) tutorial.

Four crystal sizes grow in a closed cell with the CAM model. The solute and
the impurity taken up by the crystals leave the liquid, so

    C  + rhop kv mu_30        = constant,
    Ci + rhop kv rMax mu_31   = constant.

The moments are also compared with a direct integration of the node equations

    dL/dt = (1 - theta) Cg sigma,   dx/dt = (3/L) dL/dt (theta - x),

coupled to the two liquid balances.
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

CASE = Path(__file__).resolve().parent
FLOAT = r"[+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[eE][+-]?\d+)?"


class ValidationError(RuntimeError):
    pass


def internal_scalar(path: Path) -> float:
    if not path.is_file():
        raise ValidationError(f"missing field: {path}")

    contents = path.read_text(encoding="utf-8")
    uniform = re.search(rf"\binternalField\s+uniform\s+({FLOAT})\s*;", contents)
    if uniform:
        return float(uniform.group(1))

    nonuniform = re.search(
        r"\binternalField\s+nonuniform\s+List<scalar>\s+1\s*\((.*?)\)\s*;",
        contents,
        flags=re.DOTALL,
    )
    if not nonuniform:
        raise ValidationError(f"cannot parse scalar internalField: {path}")
    return float(re.findall(FLOAT, nonuniform.group(1))[0])


def close(label: str, actual: float, expected: float, rtol: float) -> None:
    error = abs(actual - expected)
    if error > rtol * abs(expected):
        raise ValidationError(
            f"{label}: actual={actual:.12g}, expected={expected:.12g}, "
            f"relative error={error / abs(expected):.3g}, tolerance={rtol:.3g}"
        )


def validate(case: Path = CASE) -> None:
    # These constants mirror populationBalanceProperties and the initial fields.
    temperature, solute0, impurity0 = 298.15, 150.0, 2.0
    ki, ks, growth_coefficient = 0.5, 0.01, 1.0e-6
    rho, kv = 2000.0, 0.523598775598
    r_max = 0.01 * 1200.0 * 3.14159265359 / (3.0 * rho * kv)
    weights = (1.0e9, 8.0e8, 5.0e8, 2.0e8)
    lengths0 = (0.8e-4, 1.2e-4, 1.6e-4, 2.0e-4)
    x0 = (0.05, 0.10, 0.20, 0.40)
    end_time = 100.0
    csat = -688.302247 + 3.59000071 * temperature - 0.00294146913 * temperature**2

    def rhs(state: list[float]) -> list[float]:
        lengths, xs, solute, impurity = state[0:4], state[4:8], state[8], state[9]
        sigma = (solute - csat) / csat
        theta = ki * impurity / (1.0 + ki * impurity + ks * solute)
        growth = (1.0 - theta) * growth_coefficient * max(sigma, 0.0)
        host = rho * kv * sum(w * 3.0 * l**2 * growth for w, l in zip(weights, lengths))
        return (
            [growth] * 4
            + [3.0 * growth / l * (theta - x) for l, x in zip(lengths, xs)]
            + [-host, -r_max * theta * host]
        )

    # Classical fourth-order Runge-Kutta reference
    state = list(lengths0) + list(x0) + [solute0, impurity0]
    steps = 20000
    h = end_time / steps
    for _ in range(steps):
        k1 = rhs(state)
        k2 = rhs([s + 0.5 * h * k for s, k in zip(state, k1)])
        k3 = rhs([s + 0.5 * h * k for s, k in zip(state, k2)])
        k4 = rhs([s + h * k for s, k in zip(state, k3)])
        state = [
            s + h / 6.0 * (a + 2.0 * b + 2.0 * c + d)
            for s, a, b, c, d in zip(state, k1, k2, k3, k4)
        ]

    lengths, xs = state[0:4], state[4:8]
    time_dir = case / "100"
    start_dir = case / "0"

    def field(directory: Path, p: int, k: int) -> float:
        return internal_scalar(directory / f"moment.{p}_{k}.populationBalance")

    # The source step is split from the species equations (deltaT = 1 s),
    # which limits the agreement with the fully coupled reference.
    worst = 0.0
    for p in range(8):
        expected = sum(w * l**p for w, l in zip(weights, lengths))
        close(f"moment ({p} 0)", field(time_dir, p, 0), expected, rtol=1.0e-3)
        worst = max(worst, abs(field(time_dir, p, 0) / expected - 1.0))
    for p in range(4):
        expected = sum(w * l**p * x for w, l, x in zip(weights, lengths, xs))
        close(f"moment ({p} 1)", field(time_dir, p, 1), expected, rtol=1.0e-3)
        worst = max(worst, abs(field(time_dir, p, 1) / expected - 1.0))

    solute = internal_scalar(time_dir / "C")
    impurity = internal_scalar(time_dir / "Ci")
    close("C", solute, state[8], rtol=1.0e-4)
    close("Ci", impurity, state[9], rtol=1.0e-4)

    if not (solute < solute0 - 1.0 and impurity < impurity0 - 1.0e-3):
        raise ValidationError("the crystals did not take up solute and impurity")

    host0 = solute0 + rho * kv * field(start_dir, 3, 0)
    host = solute + rho * kv * field(time_dir, 3, 0)
    total0 = impurity0 + rho * kv * r_max * field(start_dir, 3, 1)
    total = impurity + rho * kv * r_max * field(time_dir, 3, 1)
    close("host conservation", host, host0, rtol=1.0e-9)
    close("impurity conservation", total, total0, rtol=1.0e-9)

    fraction = internal_scalar(time_dir / "solidImpurityFraction.crysImpurityX")
    expected_fraction = r_max * field(time_dir, 3, 1) / (
        field(time_dir, 3, 0) + r_max * field(time_dir, 3, 1)
    )
    close("solid impurity fraction", fraction, expected_fraction, rtol=1.0e-10)

    print(
        "PASS (coupled): host and impurity are conserved to "
        f"{abs(host / host0 - 1.0):.1e} and {abs(total / total0 - 1.0):.1e}; "
        f"12 moments match the coupled reference within {worst:.1e}; "
        f"C {solute0:g} -> {solute:.4f}, Ci {impurity0:g} -> {impurity:.6f}, "
        f"solid impurity fraction {fraction:.6f}"
    )


def check_euler() -> None:
    """Repeat with a smaller fixed step for first-order source integration."""
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp)
        for name in ("0", "constant", "system"):
            shutil.copytree(CASE / name, case / name)
        # Edit only the target entries so the constants retain full precision.
        for path, entry, value in (
            ("constant/populationBalanceProperties", "solveOde", "false"),
            ("system/controlDict", "deltaT", "0.1"),
            ("system/controlDict", "writeInterval", "1000"),
        ):
            target = case / path
            modified, count = re.subn(
                rf"(?m)^\s*{entry}\s+[^;]+;", f"{entry} {value};", target.read_text()
            )
            if count != 1:
                raise ValidationError(f"expected one {entry} in {path}")
            target.write_text(modified)
        subprocess.run(["crystallizationFoam"], cwd=case, check=True,
                       env=dict(os.environ, PWD=str(case)), stdout=subprocess.DEVNULL)
        validate(case)


if __name__ == "__main__":
    try:
        validate()
        if "--check-euler" in sys.argv:
            check_euler()
    except (OSError, ValueError, ValidationError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        sys.exit(1)
