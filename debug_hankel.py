#!/usr/bin/env python3
"""
Check load transformation and Hankel integral
"""

import math
import numpy as np
from scipy.special import j0, j1, jn
from scipy.integrate import quad
from elastic import compute_lame_constants

# Setup
layers_data = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.35, 'h': None}
]
layers = compute_lame_constants(layers_data)

P = 40000
p = 0.56  
a = math.sqrt(P / (math.pi * p))

K = layers[0]['lambda'] + 2 * layers[0]['mu']

print("="*70)
print("Load Transformation and Integration Check")
print("="*70)

print(f"\nLoad parameters:")
print(f"  Wheel load P = {P} N")
print(f"  Tire pressure p = {p} MPa")
print(f"  Contact radius a = {a:.2f} mm")
print(f"  Bulk modulus K = {K:.2f} MPa")

# Test the direct halfspace formula
# For halfspace under uniform circular pressure p on radius a
# w(0,0) = (2*p*a) / (pi*mu) where mu = G

mu = layers[0]['mu']
lam = layers[0]['lambda']

# Various formulas for surface displacement in halfspace
w1 = (2 * p * a) / (math.pi * mu)
w2 = (1 - layers[0]['nu']**2) * p * a / (math.pi * layers[0]['E'])
w3 = p * a * (1 - 2*layers[0]['nu']**2) / (2 * math.pi * mu * (1 - layers[0]['nu']))

print(f"\nSurface displacement (halfspace, various formulas):")
print(f"  w1 = 2pa/(πμ) = {w1:.6f} mm")
print(f"  w2 = (1-ν²)pa/(πE) = {w2:.6f} mm")  
print(f"  w3 = pa(1-2ν²)/(2πμ(1-ν)) = {w3:.6f} mm")

# Now test what we get from Hankel inversion
print(f"\nHankel inversion test:")
print(f"Reference: w(0,z=100) should be 0.3775 mm according to IITPAVE")

# Test using different approach - direct integration
def amplitude_halfspace(m, z):
    """Halfspace displacement amplitude"""
    if m < 1e-14:
        return 0
    P_m = 2 * p * a * j1(m * a) / m
    return P_m / (K * m) * np.exp(-m * z)

z_test = 100

def integrand(m):
    if m < 1e-14:
        return 0
    W_m = amplitude_halfspace(m, z_test)
    j0_val = j0(m * 0)  # r = 0
    return m * j0_val * W_m

# Try different integration ranges
for m_max in [0.05, 0.1, 0.5, 1.0, 5.0, 10.0]:
    try:
        w_val, _ = quad(integrand, 0, m_max, limit=200, epsabs=1e-14, epsrel=1e-11)
        print(f"  m_max = {m_max:5.2f}: w = {w_val:.6f} mm")
    except:
        print(f"  m_max = {m_max:5.2f}: integration failed")

print("\n" + "="*70)

# The issue might be that J_0(0) = 1 but we need to be careful
print(f"\nBessel function verification:")
print(f"  J_0(0) = {j0(0):.6f} (should be 1.0)")
print(f"  J_1(0) = {j1(0):.6f} (should be 0.0)")

# At r=0, the Hankel transform is special
# w(0,z) = ∫ m*J_0(0)*W_m dm = ∫ m*W_m dm
print(f"\nAt r=0:")
print(f"  w(0,z) = ∫₀^∞ m*W_m(m,z) dm")

# Try trapezoidal estimation
print(f"\nTrapezoidal rule estimate:")
m_vals = np.logspace(-4, 2, 1000)
w_m_vals = [amplitude_halfspace(m, z_test) for m in m_vals]
integrand_vals = m_vals * np.array(w_m_vals)

# Log-space integration
dm = np.log(m_vals[1]/m_vals[0])
log_integral = np.trapz(m_vals**2 * np.array(w_m_vals), np.log(m_vals))
print(f"  w(0,z=100) ≈ {log_integral:.6f} mm")

print("\n" + "="*70)
