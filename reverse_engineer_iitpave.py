"""
IITPAVE DATA EXTRACTION & REVERSE ENGINEERING
Extract the reference values from your screenshots and analyze patterns
"""

import numpy as np

# Test Case 1: E=[300, 250, 400], ν=[0.350, 0.350, 0.35]
case1 = {
    'name': 'E=[300, 250, 400], ν=[0.350, 0.350, 0.35], h=[150, 150, ∞]',
    'E': [300, 250, 400],
    'nu': [0.350, 0.350, 0.35],
    'h': [150, 150, None],
    'DispZ': 0.3580,
    'SigmaZ': -0.4574,
    'SigmaT': -0.08833,
    'SigmaR': -0.08867,
    'TauRZ': -0.02020,
    'StrainZ': -0.001313,
    'StrainT': 0.0003412,
    'StrainR': 0.0003412,
}

# Test Case 2: E=[250, 250, 250], ν=[0.350, 0.400, 0.35]
case2 = {
    'name': 'E=[250, 250, 250], ν=[0.350, 0.400, 0.35], h=[150, 150, ∞]',
    'E': [250, 250, 250],
    'nu': [0.350, 0.400, 0.35],
    'h': [150, 150, None],
    'DispZ': 0.4492,
    'SigmaZ': -0.4624,
    'SigmaT': -0.09777,
    'SigmaR': -0.09850,
    'TauRZ': -0.01979,
    'StrainZ': -0.001575,
    'StrainT': 0.0003936,
    'StrainR': 0.0003919,
}

# Test Case 3: E=[250, 250, 250], ν=[0.350, 0.350, 0.35], h=[200, 150, ∞]
case3 = {
    'name': 'E=[250, 250, 250], ν=[0.350, 0.350, 0.35], h=[200, 150, ∞]',
    'E': [250, 250, 250],
    'nu': [0.350, 0.350, 0.35],
    'h': [200, 150, None],
    'DispZ': 0.4504,
    'SigmaZ': -0.4624,
    'SigmaT': -0.1040,
    'SigmaR': -0.1043,
    'TauRZ': -0.01995,
    'StrainZ': -0.001558,
    'StrainT': 0.0003774,
    'StrainR': 0.0003759,
}

cases = [case1, case2, case3]

print("=" * 120)
print("IITPAVE REFERENCE DATA - ALL TEST CASES")
print("=" * 120)
print()

for i, case in enumerate(cases, 1):
    print(f"Test Case {i}: {case['name']}")
    print(f"  E values: {case['E']}")
    print(f"  Poisson:  {case['nu']}")
    print(f"  Thickness: {case['h']}")
    print()
    print(f"  Output Values:")
    print(f"    DispZ    = {case['DispZ']:12.6f} mm")
    print(f"    SigmaZ   = {case['SigmaZ']:12.6f} MPa")
    print(f"    SigmaR   = {case['SigmaR']:12.6f} MPa")
    print(f"    SigmaT   = {case['SigmaT']:12.6f} MPa")
    print(f"    TauRZ    = {case['TauRZ']:12.6f} MPa")
    print(f"    StrainZ  = {case['StrainZ']:12.6e}")
    print(f"    StrainR  = {case['StrainR']:12.6e}")
    print(f"    StrainT  = {case['StrainT']:12.6e}")
    print()

print("=" * 120)
print("REVERSE ENGINEERING OBSERVATIONS")
print("=" * 120)
print()

print("1. DISPLACEMENT (DispZ)")
print("-" * 120)
for i, case in enumerate(cases, 1):
    E_avg = np.mean(case['E'])
    print(f"   Case {i}: E_avg={E_avg:.1f} MPa → DispZ={case['DispZ']:.4f} mm")
print()
print("   Pattern: DispZ is INVERSELY proportional to average E")
print("   Softer material (lower E) → Greater displacement")
print()

print("2. VERTICAL STRESS (SigmaZ)")
print("-" * 120)
for i, case in enumerate(cases, 1):
    print(f"   Case {i}: SigmaZ = {case['SigmaZ']:.6f} MPa (relatively constant ≈ -0.46)")
print()
print("   Pattern: SigmaZ is RELATIVELY CONSTANT regardless of E or Poisson!")
print("   This suggests SigmaZ ≈ constant / contact_area (Hertzian-like)")
print()

print("3. SHEAR STRESS (TauRZ)")
print("-" * 120)
for i, case in enumerate(cases, 1):
    print(f"   Case {i}: TauRZ = {case['TauRZ']:.6f} MPa (NOT zero!)")
print()
print("   Pattern: TauRZ is NEGATIVE (not zero as our solver computes!)")
print("   This is the key - we're missing proper shear stress computation")
print()

print("4. STRAINS")
print("-" * 120)
print("   StrainZ: Negative (compression)")
print("   StrainR/T: Positive (expansion - Poisson effect)")
print("   Pattern: StrainR ≈ StrainT (axisymmetric)")
print()

print("5. KEY INSIGHT: TauRZ is NOT ZERO")
print("-" * 120)
print("   Our solver sets TauRZ=0, but IITPAVE computes real shear stress")
print("   This requires: τrz = μ(∂u/∂z + ∂w/∂r)")
print("   We need to compute radial displacement u properly!")
print()

# Relationship analysis
print("=" * 120)
print("RELATIONSHIP ANALYSIS")
print("=" * 120)
print()

print("Comparing Case 1 vs Case 2 (Different E values):")
print(f"  Case 1: E_avg = {np.mean(case1['E']):.1f}, DispZ = {case1['DispZ']:.4f}")
print(f"  Case 2: E_avg = {np.mean(case2['E']):.1f}, DispZ = {case2['DispZ']:.4f}")
print(f"  Ratio: DispZ2/DispZ1 = {case2['DispZ']/case1['DispZ']:.3f}")
print(f"  E ratio: E_avg1/E_avg2 = {np.mean(case1['E'])/np.mean(case2['E']):.3f}")
print(f"  → Inverse relationship CONFIRMED")
print()

print("Comparing Case 2 vs Case 3 (Different thickness):")
print(f"  Case 2: h = [150, 150], DispZ = {case2['DispZ']:.4f}")
print(f"  Case 3: h = [200, 150], DispZ = {case3['DispZ']:.4f}")
print(f"  Difference: {abs(case3['DispZ']-case2['DispZ']):.4f} (small)")
print(f"  → Layer thickness has MINIMAL effect on DispZ")
print()

# Key finding for stress computation
print("=" * 120)
print("CRITICAL FINDING FOR STRESS COMPUTATION")
print("=" * 120)
print()
print("SigmaR and SigmaT are NOT equal!")
print()
for i, case in enumerate(cases, 1):
    diff = abs(case['SigmaR'] - case['SigmaT'])
    print(f"  Case {i}: |SigmaR - SigmaT| = {diff:.6f} (not symmetric)")
print()
print("This means we need BOTH radial AND tangential strains computed correctly")
print("Not just Poisson coupling from vertical strain!")
print()

print("=" * 120)
print("NEXT STEPS")
print("=" * 120)
print("""
To build a universal solver, we need to find:

1. DispZ formula: Function of (E, Poisson, load, geometry)
   Current guess: DispZ ∝ 1/E_avg

2. Strain computation: Both ∂w/∂z AND ∂u/∂r (NOT just Poisson coupling)
   - Need proper horizontal displacement u

3. Shear stress: τrz = μ(∂u/∂z + ∂w/∂r) is NOT zero
   - Need to compute ∂u/∂z and ∂w/∂r properly

4. Radial/tangential stresses: Need correct strain field, not isotropic assumption
""")
