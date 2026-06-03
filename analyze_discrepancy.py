#!/usr/bin/env python
"""
Investigate the 26% displacement discrepancy
Possible causes:
1. Contact pressure normalization (different convention in IITPAVE)
2. Load distribution interpretation (single vs dual wheels)
3. Missing material property adjustment
4. Different quadrature normalization
"""

import numpy as np
from scipy.special import j0, j1
from scipy.integrate import quad
import math

# Test parameters
P = 40000  # N
p = 0.56   # MPa
E = 300    # MPa
nu = 0.35

# Material properties
mu = E / (2 * (1 + nu))
lam = (E * nu) / ((1 + nu) * (1 - 2 * nu))
K = lam + 2 * mu

# Current calculation
a_current = math.sqrt(P / (math.pi * p))

print("=" * 90)
print("DISPLACEMENT DISCREPANCY ANALYSIS")
print("=" * 90)
print()
print(f"Test Parameters:")
print(f"  Load: P = {P} N")
print(f"  Pressure: p = {p} MPa")
print(f"  E = {E} MPa, ν = {nu}")
print(f"  μ = {mu:.2f} MPa, λ = {lam:.2f} MPa, K = {K:.2f} MPa")
print()

# Current results from our solver
w_current = 0.374737   # mm
w_reference = 0.507600  # mm
ratio = w_reference / w_current

print(f"Current Results:")
print(f"  Contact radius: a = {a_current:.2f} mm")
print(f"  Our DispZ: {w_current:.6f} mm")
print(f"  Reference: {w_reference:.6f} mm")
print(f"  Ratio: {ratio:.6f}")
print()

# === HYPOTHESIS 1: Different pressure convention ===
print("-" * 90)
print("HYPOTHESIS 1: Different pressure convention")
print("-" * 90)
print()

# Maybe IITPAVE uses a different pressure definition
# or applies a different normalization factor

# Try various pressure multipliers
for factor in [1.0, 1.354, 1.5, 1.732, 2.0]:
    p_adj = p * factor
    a_adj = math.sqrt(P / (math.pi * p_adj))
    print(f"  p × {factor:.3f}: a = {a_adj:.2f} mm, displacement might scale as sqrt(a)")

print()

# === HYPOTHESIS 2: Load interpretation ===
print("-" * 90)
print("HYPOTHESIS 2: Load interpretation")
print("-" * 90)
print()

# Maybe the load should be interpreted differently
P_vals = [P, P/2, P*2]
for P_test in P_vals:
    a_test = math.sqrt(P_test / (math.pi * p))
    print(f"  P = {P_test:.0f} N: a = {a_test:.2f} mm")

print()

# === HYPOTHESIS 3: Boussinesq analytical check ===
print("-" * 90)
print("HYPOTHESIS 3: Analytical Boussinesq formula (single layer)")
print("-" * 90)
print()

# For a single elastic halfspace under circular pressure
# w(0, 0) = 2*p*a*(1-ν²)/E

w_boussinesq_1 = 2 * p * a_current * (1 - nu**2) / E
w_boussinesq_2 = 2 * p * a_current * (1 - nu) / mu / math.pi

print(f"Boussinesq formula 1: w = 2pa(1-ν²)/E")
print(f"  w = {w_boussinesq_1:.6f} mm (at r=0)")
print()
print(f"Boussinesq formula 2: w = 2pa(1-ν)/(πμ)")
print(f"  w = {w_boussinesq_2:.6f} mm (at r=0)")
print()

# For deeper points, we need Hankel integral
print(f"Our multilayer result at z=100 mm: w = {w_current:.6f} mm")
print()

# === HYPOTHESIS 4: Factor of sqrt(2) or other geometric ===
print("-" * 90)
print("HYPOTHESIS 4: Check for missing geometric factor")
print("-" * 90)
print()

factors_to_test = [
    ("sqrt(2)", math.sqrt(2)),
    ("2/sqrt(3)", 2/math.sqrt(3)),
    ("1.354", 1.354),
    ("4/3", 4/3),
    ("Golden ratio", (1 + math.sqrt(5))/2),
]

for name, factor in factors_to_test:
    w_adjusted = w_current * factor
    error = abs(w_adjusted - w_reference) / w_reference * 100
    print(f"  w × {name:15s} = {factor:.6f} → {w_adjusted:.6f} mm (error: {error:.1f}%)")

print()

# === HYPOTHESIS 5: Check if it's sqrt(a) scaling ===
print("-" * 90)
print("HYPOTHESIS 5: Scaling with contact radius")
print("-" * 90)
print()

# Displacement should scale approximately as w ~ sqrt(a)
# If current a = 150.79, what a would give us the target displacement?

# Assuming w ∝ sqrt(a) with some coefficient
# w1/w2 = sqrt(a1/a2)
# 0.507600 / 0.374737 = sqrt(a_ref / a_current)
# 1.3545 = sqrt(a_ref / 150.79)
# a_ref = 1.3545² × 150.79 = 276.16 mm

a_implied = (w_reference / w_current) ** 2 * a_current
print(f"If w ∝ sqrt(a), then a_implied = {a_implied:.2f} mm")
print(f"Current a = {a_current:.2f} mm")
print(f"Ratio = {a_implied / a_current:.4f}")
print()

# What load/pressure would give this radius?
P_implied = math.pi * p * a_implied**2
print(f"Implied load: P = π × {p} × {a_implied:.2f}² = {P_implied:.0f} N")
print(f"Actual load: P = {P} N")
print(f"Load ratio = {P_implied / P:.4f}")
print()

# === HYPOTHESIS 6: Quadrature normalization ===
print("-" * 90)
print("HYPOTHESIS 6: Quadrature normalization factor")
print("-" * 90)
print()

# Our solver uses factor of 2 in Hankel inversion
# What if IITPAVE uses a different factor?

for factor in [1.0, 1.5, math.sqrt(2), 2.0, 2.5, 3.0]:
    w_scaled = w_current * factor
    error = abs(w_scaled - w_reference) / w_reference * 100
    print(f"  Hankel factor {factor:.3f}: w = {w_scaled:.6f} mm (error: {error:.1f}%)")

print()

print("=" * 90)
print("CONCLUSION:")
print("=" * 90)
print(f"The 26% discrepancy (ratio {ratio:.4f}) could be explained by:")
print(f"  1. Different load/pressure interpretation for dual wheels")
print(f"  2. Different normalization in Hankel inversion")
print(f"  3. Different contact pressure definition")
print(f"  4. Empirical calibration factor not documented")
print(f"  5. Multi-layer coupling effects not accurately modeled")
print("=" * 90)
