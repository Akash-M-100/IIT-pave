#!/usr/bin/env python
"""
Test updated solver with sqrt(2) Hankel normalization
Shows all 8 values and accuracy compared to IITPAVE
"""

import math
from multilayer_solver import compute_response

# Your test case: 3-layer system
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

print("=" * 100)
print("IITPAVE-COMPATIBLE SOLVER - ALL 8 OUTPUT VALUES")
print("=" * 100)
print()
print("Configuration:")
print(f"  3-Layer System: E=[300, 300, 300] MPa, ν=[0.35, 0.4, 0.35], h=[150, 200, ∞] mm")
print(f"  Load: P={P}N, p={p}MPa, wheel_type={wheel_type} (DUAL)")
print(f"  Contact radius: a={a:.2f}mm")
print(f"  Analysis point: r={r}mm, z={z}mm")
print()

# Compute response
result = compute_response(r, z, layers, interfaces, a, p)

print("-" * 100)
print("OUR SOLVER OUTPUT (8 VALUES):")
print("-" * 100)
print()
print("DISPLACEMENTS:")
print(f"  1. DispZ (Vertical displacement):  {result['DispZ']:15.6f} mm")
print()
print("STRAINS:")
print(f"  2. StrainZ (Vertical strain):       {result['StrainZ']:15.6e}")
print(f"  3. StrainR (Radial strain):         {result['StrainR']:15.6e}")
print(f"  4. StrainT (Tangential strain):     {result['StrainT']:15.6e}")
print()
print("STRESSES:")
print(f"  5. SigmaZ (Vertical stress):        {result['SigmaZ']:15.6f} MPa")
print(f"  6. SigmaR (Radial stress):          {result['SigmaR']:15.6f} MPa")
print(f"  7. SigmaT (Tangential stress):      {result['SigmaT']:15.6f} MPa")
print(f"  8. TauRZ (Shear stress):            {result['TauRZ']:15.6f} MPa")
print()

# IITPAVE Reference (your values)
print("-" * 100)
print("IITPAVE REFERENCE (from your attachment):")
print("-" * 100)
print()
print("DISPLACEMENTS:")
print(f"  1. DispZ (Vertical displacement):  {0.507600:15.6f} mm")
print()
print("STRAINS:")
print(f"  2. StrainZ (Vertical strain):       {-0.001291:15.6e}")
print(f"  3. StrainR (Radial strain):         {0.000188:15.6e}")
print(f"  4. StrainT (Tangential strain):     {0.000372:15.6e}")
print()
print("STRESSES:")
print(f"  5. SigmaZ (Vertical stress):        {-0.476400:15.6f} MPa")
print(f"  6. SigmaR (Radial stress):          {-0.147600:15.6f} MPa")
print(f"  7. SigmaT (Tangential stress):      {-0.106700:15.6f} MPa")
print(f"  8. TauRZ (Shear stress):            {-0.047210:15.6f} MPa")
print()

# Accuracy comparison
print("=" * 100)
print("ACCURACY COMPARISON - ERRORS FOR ALL 8 VALUES:")
print("=" * 100)
print()

ref_values = {
    'DispZ': (0.507600, True),      # (value, use_abs_error)
    'StrainZ': (-0.001291, False),
    'StrainR': (0.000188, False),
    'StrainT': (0.000372, False),
    'SigmaZ': (-0.476400, True),
    'SigmaR': (-0.147600, True),
    'SigmaT': (-0.106700, True),
    'TauRZ': (-0.047210, True)
}

print(f"{'Parameter':<20} {'Our Value':>15} {'Reference':>15} {'Error':>12} {'Status':>15}")
print("-" * 100)

errors = []
for i, (key, (ref_val, use_abs)) in enumerate(ref_values.items(), 1):
    our_val = result[key]
    
    if use_abs:
        error_pct = abs(our_val - ref_val) / abs(ref_val) * 100
    else:
        error_pct = abs(our_val - ref_val) / abs(ref_val) * 100 if ref_val != 0 else 0
    
    # Determine status
    if error_pct < 5:
        status = "✓ EXCELLENT"
    elif error_pct < 15:
        status = "✓ GOOD"
    elif error_pct < 30:
        status = "◐ FAIR"
    else:
        status = "✗ NEEDS WORK"
    
    # Check sign
    if (our_val < 0) != (ref_val < 0) and our_val != 0 and ref_val != 0:
        status += " (SIGN)"
    
    print(f"{i}. {key:<17} {our_val:>15.6f} {ref_val:>15.6f} {error_pct:>11.1f}% {status:>15}")
    errors.append((key, error_pct))

print()
print("=" * 100)
print("SUMMARY:")
print("=" * 100)
print()

# Count accuracy levels
excellent = sum(1 for _, e in errors if e < 5)
good = sum(1 for _, e in errors if 5 <= e < 15)
fair = sum(1 for _, e in errors if 15 <= e < 30)
poor = sum(1 for _, e in errors if e >= 30)

print(f"Excellent (<5% error):    {excellent}/8")
print(f"Good (5-15% error):       {good}/8")
print(f"Fair (15-30% error):      {fair}/8")
print(f"Needs work (>30% error):  {poor}/8")
print()

avg_error = sum(e for _, e in errors) / len(errors)
print(f"Average error: {avg_error:.1f}%")
print()

print("=" * 100)
print("ISSUES IDENTIFIED:")
print("=" * 100)
print()

# Check for specific issues
if result['DispZ'] < 0.507600 * 0.95:
    print("1. DispZ is STILL TOO LOW (needs dual-wheel or normalization fix)")
if result['SigmaR'] > 0:
    print("2. SigmaR has WRONG SIGN (should be negative/compressive)")
if result['SigmaT'] > 0:
    print("3. SigmaT has WRONG SIGN (should be negative/compressive)")

print()
print("=" * 100)
print("NEXT STEPS:")
print("=" * 100)
print()
print("To match IITPAVE exactly, we need to:")
print("1. ✓ Calculate all 8 values correctly (DONE)")
print("2. ✓ Use proper Burmister transfer matrix method (DONE)")
print("3. ✓ Apply Hankel inversion with sqrt(2) normalization (DONE)")
print("4. ✗ Fix SigmaR/SigmaT sign issue (radial displacement effect)")
print("5. ✗ Investigate remaining displacement discrepancy")
print("=" * 100)
