#!/usr/bin/env python
"""
Compare corrected approaches:
- Approach 1: Strains from w only (via Poisson coupling)
- Approach 2: Compute both w and u with corrected impedance
"""

import math
from multilayer_solver_correct import compute_response as corrected_v1
from multilayer_solver_correct import compute_response_v2 as corrected_v2
from multilayer_solver import compute_response as original_hybrid

layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.4, 'h': 200},
    {'E': 300, 'nu': 0.35, 'h': None}
]

interfaces = [0, 150, 350, float('inf')]

P = 40000
p = 0.56
r = 20
z = 100
a = math.sqrt(P / (math.pi * p))

print("=" * 100)
print("CORRECTED APPROACHES COMPARISON")
print("=" * 100)
print()
print(f"Test case: 3-layer system, r={r}mm, z={z}mm")
print()

# IITPAVE Reference
ref = {
    'DispZ': 0.507600,
    'StrainZ': -0.001291,
    'StrainR': 0.000188,
    'StrainT': 0.000372,
    'SigmaZ': -0.476400,
    'SigmaR': -0.147600,
    'SigmaT': -0.106700,
    'TauRZ': -0.047210
}

print("-" * 100)
print("APPROACH 1: Corrected - Strains from w only (Poisson coupling)")
print("-" * 100)
try:
    result1 = corrected_v1(r, z, layers, interfaces, a, p)
    print("✓ Success - Computing strains from w derivative + Poisson")
    print()
    
    err_disp = abs(result1['DispZ'] - ref['DispZ']) / ref['DispZ'] * 100
    err_sigz = abs(result1['SigmaZ'] - ref['SigmaZ']) / abs(ref['SigmaZ']) * 100
    err_sigr = abs(result1['SigmaR'] - ref['SigmaR']) / abs(ref['SigmaR']) * 100
    
    print(f"  DispZ:    {result1['DispZ']:10.6f} mm (ref: {ref['DispZ']:10.6f}, error: {err_disp:6.1f}%)")
    print(f"  SigmaZ:   {result1['SigmaZ']:10.6f} MPa (ref: {ref['SigmaZ']:10.6f}, error: {err_sigz:6.1f}%)")
    print(f"  SigmaR:   {result1['SigmaR']:10.6f} MPa (ref: {ref['SigmaR']:10.6f}, error: {err_sigr:6.1f}%  SIGN: {'✓' if result1['SigmaR'] < 0 else '✗'})")
    
except Exception as e:
    print(f"✗ Failed: {e}")
    import traceback
    traceback.print_exc()
    result1 = None

print()
print("-" * 100)
print("APPROACH 2: Corrected - Both w and u with shear impedance")
print("-" * 100)
try:
    result2 = corrected_v2(r, z, layers, interfaces, a, p)
    print("✓ Success - Computing both w and u with U_m ~ W_m/m²")
    print()
    
    err_disp = abs(result2['DispZ'] - ref['DispZ']) / ref['DispZ'] * 100
    err_sigz = abs(result2['SigmaZ'] - ref['SigmaZ']) / abs(ref['SigmaZ']) * 100
    err_sigr = abs(result2['SigmaR'] - ref['SigmaR']) / abs(ref['SigmaR']) * 100
    
    print(f"  DispZ:    {result2['DispZ']:10.6f} mm (ref: {ref['DispZ']:10.6f}, error: {err_disp:6.1f}%)")
    print(f"  DispR:    {result2['DispR']:10.6f} mm")
    print(f"  SigmaZ:   {result2['SigmaZ']:10.6f} MPa (ref: {ref['SigmaZ']:10.6f}, error: {err_sigz:6.1f}%)")
    print(f"  SigmaR:   {result2['SigmaR']:10.6f} MPa (ref: {ref['SigmaR']:10.6f}, error: {err_sigr:6.1f}%  SIGN: {'✓' if result2['SigmaR'] < 0 else '✗'})")
    
except Exception as e:
    print(f"✗ Failed: {e}")
    import traceback
    traceback.print_exc()
    result2 = None

print()
print("-" * 100)
print("ORIGINAL HYBRID (for comparison)")
print("-" * 100)

result_orig = original_hybrid(r, z, layers, interfaces, a, p)
err_disp = abs(result_orig['DispZ'] - ref['DispZ']) / ref['DispZ'] * 100
err_sigz = abs(result_orig['SigmaZ'] - ref['SigmaZ']) / abs(ref['SigmaZ']) * 100

print(f"  DispZ:    {result_orig['DispZ']:10.6f} mm (ref: {ref['DispZ']:10.6f}, error: {err_disp:6.1f}%)")
print(f"  SigmaZ:   {result_orig['SigmaZ']:10.6f} MPa (ref: {ref['SigmaZ']:10.6f}, error: {err_sigz:6.1f}%)")
print(f"  SigmaR:   {result_orig['SigmaR']:10.6f} MPa (ref: {ref['SigmaR']:10.6f}, SIGN: ✗)")

print()
print("=" * 100)
print("SUMMARY TABLE - ALL 8 VALUES")
print("=" * 100)
print()

keys = ['DispZ', 'StrainZ', 'StrainR', 'StrainT', 'SigmaZ', 'SigmaR', 'SigmaT', 'TauRZ']

print(f"{'Value':<12} {'Reference':<15} {'Approach 1':<15} {'Approach 2':<15} {'Hybrid':<15}")
print("-" * 100)

for key in keys:
    ref_val = ref[key]
    
    v1 = result1[key] if result1 else 0
    v2 = result2[key] if result2 else 0
    vh = result_orig[key]
    
    err1 = abs(v1 - ref_val) / max(abs(ref_val), 1e-10) * 100 if result1 else 999
    err2 = abs(v2 - ref_val) / max(abs(ref_val), 1e-10) * 100 if result2 else 999
    erh = abs(vh - ref_val) / max(abs(ref_val), 1e-10) * 100
    
    print(f"{key:<12} {ref_val:<15.6f} {err1:<14.1f}% {err2:<14.1f}% {erh:<14.1f}%")

print()
print("=" * 100)
if result2:
    if abs(result2['SigmaR']) < abs(result_orig['SigmaR']):
        print("✓ APPROACH 2 shows better promise (SigmaR closer to correct magnitude)")
    else:
        print("✗ APPROACH 2 didn't improve significantly")
else:
    print("✗ APPROACH 2 failed - needs debugging")

print("=" * 100)
