#!/usr/bin/env python3
"""Dependency-free check of the seeded nucleation + growth (L,x) tutorial.

Pure seed crystals (x0 = 0) of sizes 120 um and 180 um grow in a closed cell
while simultaneous nucleation (deltaNucleation at L_nuc = 5 um) generates new
crystals in equilibrium with the impure mother liquor (x_nuc = theta0).
Because the seeds retain a pure core whereas nucleated crystals are formed
almost entirely from the impure solution, the final population exhibits a
bimodal size distribution and a strongly bimodal / size-inhomogeneous impurity
distribution (fine nucleated mode at high x ~ thetaE vs. coarse seed-grown mode
at low, size-decreasing x).

All 20 transported moments (size orders 0..7 and mixed orders p=0..3, k=1..3)
are compared against a direct Lagrangian Method-of-Characteristics (MOC)
integration coupled with the liquid solute and impurity balances.
"""

from __future__ import annotations

import math
import re
import sys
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
    if error > rtol * max(abs(expected), 1.0e-30):
        raise ValidationError(
            f"{label}: actual={actual:.12g}, expected={expected:.12g}, "
            f"relative error={error / max(abs(expected), 1.0e-30):.3g}, tolerance={rtol:.3g}"
        )


def solve_4x4(A: list[list[float]], b: list[float]) -> list[float]:
    M = [row[:] + [ rhs ] for row, rhs in zip(A, b)]
    n = 4
    for i in range(n):
        pivot = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[pivot] = M[pivot], M[i]
        div = M[i][i]
        for j in range(i, n + 1):
            M[i][j] /= div
        for r in range(n):
            if r != i:
                fac = M[r][i]
                for j in range(i, n + 1):
                    M[r][j] -= fac * M[i][j]
    return [M[i][n] for i in range(n)]


def wheeler_4nodes(moments: list[float]) -> tuple[list[float], list[float]]:
    """4-node Gauss quadrature from 8 raw moments m_0..m_7 via Chebyshev-Wheeler."""
    n = 4
    s = moments[1] / moments[0]
    m = [moments[p] / (s**p) for p in range(2 * n)]
    sigma = [[0.0] * (2 * n) for _ in range(n + 1)]
    for l in range(2 * n):
        sigma[1][l] = m[l]
    a = [m[1] / m[0]]
    b = [0.0]
    for k in range(1, n):
        for l in range(k, 2 * n - k):
            sigma[k + 1][l] = (
                sigma[k][l + 1]
                - a[k - 1] * sigma[k][l]
                - b[k - 1] * sigma[k - 1][l]
            )
        a.append(sigma[k + 1][k + 1] / sigma[k + 1][k] - sigma[k][k] / sigma[k][k - 1])
        b.append(sigma[k + 1][k] / sigma[k][k - 1])

    # Characteristic polynomial of the 4x4 Jacobi matrix
    def poly_val(x: float) -> float:
        p0, p1 = 1.0, x - a[0]
        for k in range(1, n):
            p0, p1 = p1, (x - a[k]) * p1 - b[k] * p0
        return p1

    # Bracket and bisect the 4 positive roots on [0, 3.5]
    grid = [3.5 * i / 2000.0 for i in range(2001)]
    roots: list[float] = []
    for i in range(len(grid) - 1):
        f1, f2 = poly_val(grid[i]), poly_val(grid[i + 1])
        if f1 == 0.0:
            roots.append(grid[i])
        elif f1 * f2 < 0.0:
            lo, hi = grid[i], grid[i + 1]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if poly_val(lo) * poly_val(mid) <= 0.0:
                    hi = mid
                else:
                    lo = mid
            roots.append(0.5 * (lo + hi))
    V = [[roots[j] ** p for j in range(n)] for p in range(n)]
    w = [wi * moments[0] for wi in solve_4x4(V, [m[p] / m[0] for p in range(n)])]
    L = [xi * s for xi in roots]
    return L, w


def validate() -> None:
    temperature, solute0, impurity0 = 298.15, 150.0, 2.0
    ki, ks, growth_coefficient = 0.5, 0.01, 2.0e-6
    rho, kv = 2000.0, 0.523598775598
    r_max = 0.01 * 1200.0 * 3.14159265359 / (3.0 * rho * kv)
    kb, l_nuc = 1.0e8, 5.0e-6
    theta0 = 2.0 / 7.0
    x_nuc = theta0
    end_time = 100.0
    csat = -688.302247 + 3.59000071 * temperature - 0.00294146913 * temperature**2

    # Initial cohorts: two embryonic trace nodes + two pure seed classes (x0 = 0)
    w_c = [1.0e5, 1.0e5, 1.2e9, 8.0e8]
    l_c = [5.0e-6, 8.0e-6, 1.2e-4, 1.8e-4]
    x_c = [theta0, theta0, 0.0, 0.0]

    time_dir = CASE / "100"
    start_dir = CASE / "0"

    def field(directory: Path, p: int, k: int) -> float:
        return internal_scalar(directory / f"moment.{p}_{k}.populationBalance")

    m30_0 = field(start_dir, 3, 0)
    m31_0 = field(start_dir, 3, 1)

    # Lagrangian Method-of-Characteristics (MOC) reference with 2000 steps
    steps = 2000
    dt = end_time / steps
    solute_ref, impurity_ref = solute0, impurity0

    for _ in range(steps):
        sigma = max((solute_ref - csat) / csat, 0.0)
        theta = ki * impurity_ref / (1.0 + ki * impurity_ref + ks * solute_ref)
        growth = (1.0 - theta) * growth_coefficient * sigma
        j_nuc = kb * sigma

        for i in range(len(w_c)):
            l_old = l_c[i]
            l_new = l_old + growth * dt
            s_ratio = (l_old / l_new) ** 3
            l_c[i] = l_new
            x_c[i] = s_ratio * x_c[i] + (1.0 - s_ratio) * theta

        w_new = j_nuc * dt
        l_new = l_nuc + 0.5 * growth * dt
        s_new = (l_nuc / l_new) ** 3
        x_new = s_new * x_nuc + (1.0 - s_new) * theta
        w_c.append(w_new)
        l_c.append(l_new)
        x_c.append(x_new)

        m30_now = sum(w * (l**3) for w, l in zip(w_c, l_c))
        m31_now = sum(w * (l**3) * x for w, l, x in zip(w_c, l_c, x_c))
        solute_ref = solute0 - rho * kv * (m30_now - m30_0)
        impurity_ref = impurity0 - rho * kv * r_max * (m31_now - m31_0)

    worst = 0.0
    for p in range(8):
        expected = sum(w * (l**p) for w, l in zip(w_c, l_c))
        actual = field(time_dir, p, 0)
        close(f"moment ({p} 0)", actual, expected, rtol=2.0e-3)
        worst = max(worst, abs(actual / expected - 1.0))

    for k in range(1, 4):
        for p in range(4):
            expected = sum(w * (l**p) * (x**k) for w, l, x in zip(w_c, l_c, x_c))
            actual = field(time_dir, p, k)
            close(f"moment ({p} {k})", actual, expected, rtol=3.0e-3)
            worst = max(worst, abs(actual / expected - 1.0))

    solute = internal_scalar(time_dir / "C")
    impurity = internal_scalar(time_dir / "Ci")
    close("C", solute, solute_ref, rtol=1.0e-4)
    close("Ci", impurity, impurity_ref, rtol=1.0e-4)

    host0 = solute0 + rho * kv * m30_0
    host = solute + rho * kv * field(time_dir, 3, 0)
    total0 = impurity0 + rho * kv * r_max * m31_0
    total = impurity + rho * kv * r_max * field(time_dir, 3, 1)
    close("host conservation", host, host0, rtol=1.0e-9)
    close("impurity conservation", total, total0, rtol=1.0e-9)

    # Verify bimodal / size-inhomogeneous impurity distribution:
    # 1. Number-average impurity x_N = mu_01/mu_00 exceeds volume-average x_V = mu_31/mu_30
    x_number = field(time_dir, 0, 1) / field(time_dir, 0, 0)
    x_volume = field(time_dir, 3, 1) / field(time_dir, 3, 0)
    if not x_number > 1.5 * x_volume:
        raise ValidationError(
            f"expected strong size-inhomogeneous impurity contrast (x_N > 1.5 x_V), "
            f"got x_N={x_number:.4f}, x_V={x_volume:.4f}"
        )

    # 2. Reconstructed 4 size nodes show high-x fine nucleated mode and low-x coarse seed mode
    L_nodes, w_nodes = wheeler_4nodes([field(time_dir, p, 0) for p in range(8)])
    s_scale = field(time_dir, 1, 0) / field(time_dir, 0, 0)
    V = [[(L_nodes[j] / s_scale) ** p for j in range(4)] for p in range(4)]
    wM1 = solve_4x4(V, [field(time_dir, p, 1) / (s_scale**p) for p in range(4)])
    x_cond = [wm / wn for wm, wn in zip(wM1, w_nodes)]

    if not (L_nodes[1] < 40.0e-6 and L_nodes[2] > 140.0e-6):
        raise ValidationError(f"expected bimodal size separation, got L_nodes={L_nodes}")
    if not (x_cond[0] > 0.25 and x_cond[1] > 0.25 and x_cond[2] < 0.16 and x_cond[3] < x_cond[2]):
        raise ValidationError(f"expected bimodal impurity contrast across size nodes, got x_cond={x_cond}")

    print(
        f"PASS (seededNucleationGrowth): host and impurity conserved to "
        f"{abs(host / host0 - 1.0):.1e} and {abs(total / total0 - 1.0):.1e}; "
        f"20 moments match MOC within {worst:.2e}; "
        f"bimodal nodes L=[{L_nodes[0]*1e6:.1f}, {L_nodes[1]*1e6:.1f}, {L_nodes[2]*1e6:.1f}, {L_nodes[3]*1e6:.1f}] um "
        f"with E[x|L]=[{x_cond[0]:.4f}, {x_cond[1]:.4f}, {x_cond[2]:.4f}, {x_cond[3]:.4f}] "
        f"(x_N={x_number:.4f} vs x_V={x_volume:.4f})"
    )


if __name__ == "__main__":
    try:
        validate()
    except (OSError, ValueError, ValidationError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        sys.exit(1)
