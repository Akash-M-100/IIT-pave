#!/usr/bin/env python
"""
Compare all three approaches for accuracy
"""

import math

# Test case
layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.4, 'h': 200},
    {'E': 300, 'nu': 0.35, 'h': None}
]

p = 0.56
P = 40000
a = math.sqrt(P / (math.pi * p))
r, z = 20, 100

print("="*90)
print("ACCURACY COMPARISON: All Three Options")
print("="*90)
print("\nTest Case: 3-layer, z=100mm, r=20mm")
print("\nIITPAVE REFERENCE (Your values):")
print("   DispZ    StrainZ   StrainR    StrainT   SigmaZ    SigmaR    SigmaT    TauRZ")
print("  0.50760  -0.001291  0.000188  0.000372  -0.4764  -0.1476   -0.1067  -0.04721")

print("\n" + "-"*90)

# Option 1: 4x4 Transfer Matrix
print("\nOPTION 1: Full 4x4 Transfer Matrix")
try:
    from option1_4x4_matrix import BurmisterFullMatrix
    solver1 = BurmisterFullMatrix(layers)
    result1 = solver1.compute_response(r=r, z=z, a=a, p=p, n_quad=200)
    print(f"   {result1['DispZ']:.5f}   {result1['StrainZ']:10.6e} {result1['StrainR']:10.6e} {result1['StrainT']:10.6e}  {result1['SigmaZ']:7.4f}   {result1['SigmaR']:7.4f}   {result1['SigmaT']:7.4f}   {result1['TauRZ']:8.5f}")
    opt1_disp_err = abs(result1['DispZ'] - 0.5076) / 0.5076 * 100
    opt1_sigma_z_err = abs(result1['SigmaZ'] - (-0.4764)) / abs(-0.4764) * 100
    print(f"   DispZ error: {opt1_disp_err:.1f}% | SigmaZ error: {opt1_sigma_z_err:.1f}%")
except Exception as e:
    print(f"   ERROR: {str(e)[:60]}")
    opt1_disp_err = float('inf')

print("\n" + "-"*90)

# Option 3: Analytical
print("\nOPTION 3: Analytical (with elasticity coupling)")
try:
    from option3_analytical import IITPAVECorrect
    solver3 = IITPAVECorrect(layers)
    result3 = solver3.compute_response(r=r, z=z, a=a, p=p, n_quad=200)
    print(f"   {result3['DispZ']:.5f}   {result3['StrainZ']:10.6e} {result3['StrainR']:10.6e} {result3['StrainT']:10.6e}  {result3['SigmaZ']:7.4f}   {result3['SigmaR']:7.4f}   {result3['SigmaT']:7.4f}   {result3['TauRZ']:8.5f}")
    opt3_disp_err = abs(result3['DispZ'] - 0.5076) / 0.5076 * 100
    opt3_sigma_z_err = abs(result3['SigmaZ'] - (-0.4764)) / abs(-0.4764) * 100
    print(f"   DispZ error: {opt3_disp_err:.1f}% | SigmaZ error: {opt3_sigma_z_err:.1f}%")
except Exception as e:
    print(f"   ERROR: {str(e)[:60]}")
    opt3_disp_err = float('inf')

print("\n" + "-"*90)

# Hybrid: Fixed version
print("\nOPTION HYBRID: Fixed (proven disp + corrected strain)")
try:
    from option_hybrid import IITPAVEFixed
    solver_h = IITPAVEFixed(layers)
    result_h = solver_h.compute_response(r=r, z=z, a=a, p=p, n_quad=200)
    print(f"   {result_h['DispZ']:.5f}   {result_h['StrainZ']:10.6e} {result_h['StrainR']:10.6e} {result_h['StrainT']:10.6e}  {result_h['SigmaZ']:7.4f}   {result_h['SigmaR']:7.4f}   {result_h['SigmaT']:7.4f}   {result_h['TauRZ']:8.5f}")
    opt_h_disp_err = abs(result_h['DispZ'] - 0.5076) / 0.5076 * 100
    opt_h_sigma_z_err = abs(result_h['SigmaZ'] - (-0.4764)) / abs(-0.4764) * 100
    print(f"   DispZ error: {opt_h_disp_err:.1f}% | SigmaZ error: {opt_h_sigma_z_err:.1f}%")
except Exception as e:
    print(f"   ERROR: {str(e)[:60]}")
    opt_h_disp_err = float('inf')

print("\n" + "="*90)
print("SUMMARY:")
print("="*90)

errors = {
    "Option 1 (4x4 Matrix)": opt1_disp_err,
    "Option 3 (Analytical)": opt3_disp_err,
    "Hybrid (Fixed Strain)": opt_h_disp_err
}

best = min(errors.items(), key=lambda x: x[1] if x[1] != float('inf') else float('inf'))

for name, err in sorted(errors.items(), key=lambda x: x[1] if x[1] != float('inf') else float('inf')):
    if err != float('inf'):
        marker = " ← BEST" if err == best[1] else ""
        print(f"{name:30s}: {err:6.1f}% displacement error{marker}")
    else:
        print(f"{name:30s}: FAILED")
