#!/usr/bin/env python3
"""Mass-conservation regression check for the dual-impurity (L, z1, z2) tutorial."""

import math
import pathlib
import re

case = pathlib.Path(__file__).resolve().parent
end = case / "5"

def value(path: pathlib.Path) -> float:
    text = path.read_text(encoding="utf-8")
    m = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if not m:
        raise RuntimeError(f"Cannot read uniform internalField from {path}")
    val = float(m.group(1))
    if not math.isfinite(val):
        raise RuntimeError(f"Non-finite value in {path}: {val}")
    return val

rhop = 2338.0
kv = math.pi / 6.0
size_ref = 1.0e-4
m_ref = rhop * kv * (size_ref ** 3)

c0 = value(case / "0" / "C")
ci1_0 = value(case / "0" / "Ci1")
ci2_0 = value(case / "0" / "Ci2")
m300_0 = value(case / "0" / "moment.3_0_0.populationBalance")
m010_0 = value(case / "0" / "moment.0_1_0.populationBalance")
m001_0 = value(case / "0" / "moment.0_0_1.populationBalance")

c1 = value(end / "C")
ci1_1 = value(end / "Ci1")
ci2_1 = value(end / "Ci2")
m300_1 = value(end / "moment.3_0_0.populationBalance")
m010_1 = value(end / "moment.0_1_0.populationBalance")
m001_1 = value(end / "moment.0_0_1.populationBalance")

tot_c0 = c0 + rhop * kv * m300_0
tot_c1 = c1 + rhop * kv * m300_1
err_c = abs(tot_c1 - tot_c0) / abs(tot_c0)

tot_i1_0 = ci1_0 + m_ref * m010_0
tot_i1_1 = ci1_1 + m_ref * m010_1
err_i1 = abs(tot_i1_1 - tot_i1_0) / abs(tot_i1_0)

tot_i2_0 = ci2_0 + m_ref * m001_0
tot_i2_1 = ci2_1 + m_ref * m001_1
err_i2 = abs(tot_i2_1 - tot_i2_0) / abs(tot_i2_0)

assert c1 < c0, f"Solute did not crystallize: C0={c0}, C1={c1}"
assert ci1_1 < ci1_0 and ci2_1 < ci2_0, "Impurities were not incorporated"
assert err_c <= 1e-6, f"Solute conservation error {err_c}"
assert err_i1 <= 1e-6, f"Impurity 1 conservation error {err_i1}"
assert err_i2 <= 1e-6, f"Impurity 2 conservation error {err_i2}"

print(
    f"PASS dualImpurityBatch err_C={err_c:.3e} "
    f"err_Ci1={err_i1:.3e} err_Ci2={err_i2:.3e}"
)
