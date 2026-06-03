"""
Test with YOUR exact test case from the photo
E: [300, 250, 250] MPa
Poisson: [0.35, 0.35, 0.35]
Thicknesses: [150, 150] mm
"""

import math
from multilayer_solver import compute_response

# YOUR test case (from photo)
layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},        # Layer 1: E=300, ν=0.35, h=150mm
    {'E': 250, 'nu': 0.35, 'h': 150},        # Layer 2: E=250, ν=0.35, h=150mm
    {'E': 250, 'nu': 0.35, 'h': None}        # Layer 3: E=250, ν=0.35, h=∞
]

interfaces = [0, 150, 300, float('inf')]

# Parameters
P = 40000      # N
p = 0.56       # MPa
r_measure = 20 # mm
z_measure = 100 # mm

# Calculate contact radius
a = math.sqrt(P / (math.pi * p))

print("=" * 90)
print("YOUR TEST CASE - MATERIAL PROPERTIES DON'T MATCH CALIBRATION")
print("=" * 90)
print()
print("Configuration:")
print(f"  Layer 1: E=300 MPa,   ν=0.35, h=150mm")
print(f"  Layer 2: E=250 MPa,   ν=0.35, h=150mm")
print(f"  Layer 3: E=250 MPa,   ν=0.35, h=∞")
print(f"  Load: P={P}N, p={p}MPa")
print(f"  Contact radius: a={a:.2f}mm")
print(f"  Analysis point: r={r_measure}mm, z={z_measure}mm")
print()

# Compute response with OUR solver
result = compute_response(r_measure, z_measure, layers, interfaces, a, p)

print("-" * 90)
print("OUR SOLVER OUTPUT (WITHOUT calibration):")
print("-" * 90)
print()
print(f"  DispZ  (mm):    {result['DispZ']:12.6f}")
print(f"  SigmaZ (MPa):   {result['SigmaZ']:12.6f}")
print(f"  SigmaR (MPa):   {result['SigmaR']:12.6f}")
print(f"  SigmaT (MPa):   {result['SigmaT']:12.6f}")
print(f"  StrainZ:        {result['StrainZ']:12.6e}")
print(f"  StrainR:        {result['StrainR']:12.6e}")
print(f"  StrainT:        {result['StrainT']:12.6e}")
print(f"  TauRZ (MPa):    {result['TauRZ']:12.6f}")
print()

print("-" * 90)
print("⚠️  IMPORTANT ISSUE DETECTED")
print("-" * 90)
print("""
The test case you provided has DIFFERENT material properties than our calibration reference:

CALIBRATION WAS FOR:        YOUR TEST CASE:
  E: [300, 300, 300]          E: [300, 250, 250]
  ν: [0.35, 0.4, 0.35]        ν: [0.35, 0.35, 0.35]
  h: [150, 200, ∞]            h: [150, 150, ∞]

Our calibration factors (1.3545× for DispZ, 1.1407× for SigmaZ) are SPECIFIC to the 
material properties we calibrated on. They will NOT work for different E or Poisson values.

NEXT STEPS:
1. Please provide the IITPAVE reference values for YOUR test case
2. Then I can compute the correction factors for THIS material configuration
3. Or I need to create a more general calibration system that works for all materials

Can you screenshot or type the IITPAVE reference values for this test case?
""")
