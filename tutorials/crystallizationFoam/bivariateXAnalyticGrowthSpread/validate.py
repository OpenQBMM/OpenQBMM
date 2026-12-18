#!/usr/bin/env python3
"""Strict, dependency-free check of the one-cell (L,x) tutorial against the
analytic solution

    L(t) = L0 + f G0 t,
    x(t) = s x0 + (1 - s) thetaE,   s = (L0/L(t))^3,

for constant growth factor f, pure growth rate G0 and deposit composition
thetaE = r_inc/rMax (CAM: f = 1 - theta, thetaE = theta).
"""

from __future__ import annotations

import math
import re
import sys
from pathlib import Path

CASE = Path(__file__).resolve().parent
FLOAT = r"[+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[eE][+-]?\d+)?"

# "point": one composition per size; "spread": Beta-distributed composition;
# "degenerate": point compositions with the moment set and inversion of "spread"
KIND = "spread"


class ValidationError(RuntimeError):
    pass


def internal_scalar(path: Path) -> float:
    if not path.is_file():
        raise ValidationError(f"missing field: {path}")

    contents = path.read_text(encoding="utf-8")
    uniform = re.search(rf"\binternalField\s+uniform\s+({FLOAT})\s*;", contents)
    if uniform:
        value = float(uniform.group(1))
    else:
        nonuniform = re.search(
            r"\binternalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)\s*;",
            contents,
            flags=re.DOTALL,
        )
        if not nonuniform:
            raise ValidationError(f"cannot parse scalar internalField: {path}")
        values = [float(token) for token in re.findall(FLOAT, nonuniform.group(2))]
        if int(nonuniform.group(1)) != 1 or len(values) != 1:
            raise ValidationError(f"expected one cell in {path}")
        value = values[0]

    if not math.isfinite(value):
        raise ValidationError(f"non-finite internal value in {path}: {value}")
    return value


def latest_time() -> tuple[float, Path]:
    times = [
        (float(entry.name), entry)
        for entry in CASE.iterdir()
        if entry.is_dir() and re.fullmatch(FLOAT, entry.name) and float(entry.name) > 0.0
    ]
    if not times:
        raise ValidationError("no written time directory greater than zero")
    return max(times, key=lambda item: item[0])


def close(label: str, actual: float, expected: float, rtol: float, atol: float) -> None:
    error = abs(actual - expected)
    tolerance = atol + rtol * abs(expected)
    if error > tolerance:
        raise ValidationError(
            f"{label}: actual={actual:.12g}, expected={expected:.12g}, "
            f"error={error:.3g}, tolerance={tolerance:.3g}"
        )


def beta_moment(a: float, b: float, k: int) -> float:
    out = 1.0
    for i in range(k):
        out *= (a + i) / (a + b + i)
    return out


def validate_source_contracts() -> None:
    """Invariants of the aggregation and breakup maps in the x coordinate."""
    l1, l2, x1, x2 = 1.2, 2.4, 0.2, 0.7
    l_new = (l1**3 + l2**3) ** (1.0 / 3.0)
    x_new = (l1**3 * x1 + l2**3 * x2) / (l1**3 + l2**3)

    for p, k in ((3, 0), (3, 1)):
        bracket = l_new**p * x_new**k - l1**p * x1**k - l2**p * x2**k
        close(f"aggregation conservation for moment ({p} {k})", bracket, 0.0, 0.0, 2.0e-12)

    if not min(x1, x2) <= x_new <= max(x1, x2):
        raise ValidationError("aggregated composition left the range of its parents")

    # Binary breakup into equal fragments keeps x and the host volume.
    parent = 1.7
    daughter = 2.0 * (parent / 2.0 ** (1.0 / 3.0)) ** 3
    close("breakup conservation of host volume", daughter - parent**3, 0.0, 0.0, 2.0e-12)


def validate() -> None:
    validate_source_contracts()
    time_value, time_dir = latest_time()
    close("final time", time_value, 100.0, rtol=0.0, atol=1.0e-10)

    # These constants mirror populationBalanceProperties and the initial fields.
    temperature0, solute0, impurity0 = 298.15, 150.0, 2.0
    ki, ks = 0.5, 0.01
    growth_coefficient = 1.0e-6
    sizes = ((1.0e9, 1.0e-4), (5.0e8, 2.0e-4))

    if KIND in ("point", "degenerate"):
        x0_moment = (lambda k: 0.10**k, lambda k: 0.50**k)
        max_x_order = 1 if KIND == "point" else 3
    else:
        x0_moment = (lambda k: beta_moment(2.0, 5.0, k), lambda k: beta_moment(5.0, 3.0, k))
        max_x_order = 3

    csat = -688.302247 + 3.59000071 * temperature0 - 0.00294146913 * temperature0**2
    sigma = (solute0 - csat) / csat
    theta = ki * impurity0 / (1.0 + ki * impurity0 + ks * solute0)
    growth_factor = 1.0 - theta
    theta_e = theta
    growth = growth_factor * growth_coefficient * sigma

    def expected_moment(p: int, k: int, t: float) -> float:
        total = 0.0
        for (weight, length0), moments0 in zip(sizes, x0_moment):
            length = length0 + growth * t
            s = (length0 / length) ** 3
            shift = (1.0 - s) * theta_e
            x_moment = sum(
                math.comb(k, j) * s**j * moments0(j) * shift ** (k - j)
                for j in range(k + 1)
            )
            total += weight * length**p * x_moment
        return total

    orders = [(p, 0) for p in range(4)] + [
        (p, k) for k in range(1, max_x_order + 1) for p in range(2)
    ]
    actual: dict[tuple[int, int], float] = {}

    for p, k in orders:
        field_name = f"moment.{p}_{k}.populationBalance"
        actual[(p, k)] = internal_scalar(time_dir / field_name)
        close(field_name, actual[(p, k)], expected_moment(p, k, time_value), rtol=5.0e-6, atol=1.0e-12)

    close("number conservation", actual[(0, 0)], expected_moment(0, 0, 0.0), 1.0e-10, 1.0e-6)

    relative_growth = expected_moment(1, 0, time_value) / expected_moment(1, 0, 0.0) - 1.0
    if relative_growth < 0.05:
        raise ValidationError(f"the case does not grow enough to test the model: {relative_growth:.3g}")

    # The number-mean composition must have moved towards thetaE.
    mean_x0 = expected_moment(0, 1, 0.0) / expected_moment(0, 0, 0.0)
    mean_x = actual[(0, 1)] / actual[(0, 0)]
    if abs(mean_x - mean_x0) < 1.0e-4:
        raise ValidationError("the mean composition did not change")
    close("meanX field", internal_scalar(time_dir / "meanX.crysImpurityX"), mean_x, 1.0e-10, 1.0e-12)

    for (p, k), value in actual.items():
        if k > 0 and not 0.0 <= value <= actual[(p, 0)] * (1.0 + 1.0e-12):
            raise ValidationError(f"moment ({p} {k}) violates 0 <= x <= 1: {value}")

    solute = internal_scalar(time_dir / "C")
    impurity = internal_scalar(time_dir / "Ci")
    close("T conservation", internal_scalar(time_dir / "T"), temperature0, 1.0e-11, 1.0e-10)
    close("C conservation", solute, solute0, 1.0e-11, 1.0e-10)
    close("Ci conservation", impurity, impurity0, 1.0e-11, 1.0e-12)

    coverage = internal_scalar(time_dir / "impurityCoverage.impurityCoeffs")
    factor = internal_scalar(time_dir / "impurityGrowthFactor.impurityCoeffs")
    close("CAM coverage", coverage, theta, 1.0e-10, 1.0e-12)
    close("CAM growth factor", factor, growth_factor, 1.0e-10, 1.0e-12)

    print(
        f"PASS ({KIND}): source contracts hold and {len(orders)} (L,x) moments match "
        f"the analytic solution; theta={coverage:.9g}, relative growth of mean size "
        f"{relative_growth:.3f}, mean x {mean_x0:.4f} -> {mean_x:.4f} at t={time_value:g}"
    )


if __name__ == "__main__":
    try:
        validate()
    except (OSError, ValueError, ValidationError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        sys.exit(1)
