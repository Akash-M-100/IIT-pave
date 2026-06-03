#!/usr/bin/env python
"""
Test the updated hybrid solver with dual-wheel correction
"""

import math
from multilayer_solver import compute_response

# Test case: 3-layer system from user
layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.4, 'h': 200},
    {'E': 300, 'nu': 0.35, 'h': None}
]

interfaces = [0, 150, 350, float('inf')]

# Parameters
P = 40000  # N
p = 0.56   # MPa
wheel_type = 2  # DUAL
r = 20
z = 100

# Calculate contact radius
a = math.sqrt(P / (math.pi * p))

print("=" * 80)
print("HYBRID SOLVER TEST WITH DUAL-WHEEL CORRECTION")
print("=" * 80)
print()
print("Configuration:")
print(f"  3-Layer System (E: 300, 300, 300 MPa)")
print(f"  Load: P={P}N, p={p}MPa, wheel_type={wheel_type} (DUAL)")
print(f"  Contact radius: a={a:.2f}mm")
print(f"  Analysis point: r={r}mm, z={z}mm")
print()

# Test 1: Original (no dual-wheel correction)
print("-" * 80)
print("TEST 1: Original solver (no dual-wheel correction)")
print("-" * 80)

result1 = compute_response(r, z, layers, interfaces, a, p)

print(f"DispZ:    {result1['DispZ']:12.6f} mm")
print(f"DispR:    {result1['DispR']:12.6f} mm")
print(f"SigmaZ:   {result1['SigmaZ']:12.6f} MPa")
print(f"SigmaR:   {result1['SigmaR']:12.6f} MPa")
print(f"SigmaT:   {result1['SigmaT']:12.6f} MPa")
print(f"TauRZ:    {result1['TauRZ']:12.6f} MPa")
print(f"StrainZ:  {result1['StrainZ']:12.6e}")
print(f"StrainR:  {result1['StrainR']:12.6e}")
print(f"StrainT:  {result1['StrainT']:12.6e}")
print()

# Test 2: With dual-wheel correction (p × 2.0)
print("-" * 80)
print("TEST 2: With dual-wheel pressure correction (p_eff = p × 2.0)")
print("-" * 80)

p_corrected = p * 2.0
a_corrected = math.sqrt(P / (math.pi * p_corrected))

result2 = compute_response(r, z, layers, interfaces, a_corrected, p_corrected)

print(f"DispZ:    {result2['DispZ']:12.6f} mm")
print(f"DispR:    {result2['DispR']:12.6f} mm")
print(f"SigmaZ:   {result2['SigmaZ']:12.6f} MPa")
print(f"SigmaR:   {result2['SigmaR']:12.6f} MPa")
print(f"SigmaT:   {result2['SigmaT']:12.6f} MPa")
print(f"TauRZ:    {result2['TauRZ']:12.6f} MPa")
print(f"StrainZ:  {result2['StrainZ']:12.6e}")
print(f"StrainR:  {result2['StrainR']:12.6e}")
print(f"StrainT:  {result2['StrainT']:12.6e}")
print()

# IITPAVE Reference
print("-" * 80)
print("IITPAVE REFERENCE (from your attachments)")
print("-" * 80)
print(f"DispZ:    {0.507600:12.6f} mm")
print(f"DispR:    {'N/A':>12}")
print(f"SigmaZ:   {-0.476400:12.6f} MPa")
print(f"SigmaR:   {-0.147600:12.6f} MPa")
print(f"SigmaT:   {-0.106700:12.6f} MPa")
print(f"TauRZ:    {-0.047210:12.6f} MPa")
print(f"StrainZ:  {-0.001291:12.6e}")
print(f"StrainR:  {0.000188:12.6e}")
print(f"StrainT:  {0.000372:12.6e}")
print()

# Accuracy comparison
print("=" * 80)
print("ACCURACY COMPARISON")
print("=" * 80)
print()
print("TEST 1 (Original):")
disp_error_1 = abs(result1['DispZ'] - 0.507600) / 0.507600 * 100
sigma_error_1 = abs(result1['SigmaZ'] - (-0.476400)) / 0.476400 * 100
print(f"  DispZ error:  {disp_error_1:6.1f}%")
print(f"  SigmaZ error: {sigma_error_1:6.1f}%")
print()

print("TEST 2 (Dual-wheel corrected):")
disp_error_2 = abs(result2['DispZ'] - 0.507600) / 0.507600 * 100
sigma_error_2 = abs(result2['SigmaZ'] - (-0.476400)) / 0.476400 * 100
print(f"  DispZ error:  {disp_error_2:6.1f}%")
print(f"  SigmaZ error: {sigma_error_2:6.1f}%")
print()

print("=" * 80)
print("ISSUES IDENTIFIED:")
print("=" * 80)
print()
print("1. DispZ is still too low (even with 16-26% error after corrections)")
print("   - Original error: 26.2%")
print(f"   - With p×2 correction: {disp_error_2:.1f}%")
print()
print("2. SigmaR/SigmaT still have WRONG SIGNS")
print(f"   - Our SigmaR: {result2['SigmaR']:.6f} MPa (positive, wrong)")
print(f"   - Reference: -0.147600 MPa (negative, correct)")
print()
print("3. Strain formulation may be incomplete for multi-layer systems")
print("   - Poisson-based relation assumes isotropic infinite halfspace")
print("   - Multi-layer interface effects not captured")
print()

print("=" * 80)
