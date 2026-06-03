"""
Test original multilayer_solver.py on all 3 test cases
to understand the actual error patterns across different materials
"""

import math
from multilayer_solver import compute_response

# Test cases with IITPAVE reference values
test_cases = [
    {
        'name': 'Case 1: E=[300, 250, 400], ν=[0.350, 0.350, 0.35]',
        'layers': [
            {'E': 300, 'nu': 0.350, 'h': 150},
            {'E': 250, 'nu': 0.350, 'h': 150},
            {'E': 400, 'nu': 0.35, 'h': None}
        ],
        'interfaces': [0, 150, 300, float('inf')],
        'ref': {
            'DispZ': 0.3580,
            'SigmaZ': -0.4574,
            'StrainZ': -0.001313,
            'SigmaT': -0.08833,
            'SigmaR': -0.08867,
            'TauRZ': -0.02020,
        }
    },
    {
        'name': 'Case 2: E=[250, 250, 250], ν=[0.350, 0.400, 0.35]',
        'layers': [
            {'E': 250, 'nu': 0.350, 'h': 150},
            {'E': 250, 'nu': 0.400, 'h': 150},
            {'E': 250, 'nu': 0.35, 'h': None}
        ],
        'interfaces': [0, 150, 300, float('inf')],
        'ref': {
            'DispZ': 0.4492,
            'SigmaZ': -0.4624,
            'StrainZ': -0.001575,
            'SigmaT': -0.09777,
            'SigmaR': -0.09850,
            'TauRZ': -0.01979,
        }
    },
    {
        'name': 'Case 3: E=[250, 250, 250], ν=[0.350, 0.350, 0.35], h=[200, 150]',
        'layers': [
            {'E': 250, 'nu': 0.350, 'h': 200},
            {'E': 250, 'nu': 0.350, 'h': 150},
            {'E': 250, 'nu': 0.35, 'h': None}
        ],
        'interfaces': [0, 200, 350, float('inf')],
        'ref': {
            'DispZ': 0.4504,
            'SigmaZ': -0.4624,
            'StrainZ': -0.001558,
            'SigmaT': -0.1040,
            'SigmaR': -0.1043,
            'TauRZ': -0.01995,
        }
    }
]

P = 40000
p = 0.56
r = 20
z = 100
a = math.sqrt(P / (math.pi * p))

print("=" * 130)
print("ORIGINAL SOLVER - ERROR ANALYSIS ACROSS ALL 3 MATERIAL CONFIGURATIONS")
print("=" * 130)
print()

for test in test_cases:
    print(f"\n{test['name']}")
    print("-" * 130)
    
    result = compute_response(r, z, test['layers'], test['interfaces'], a, p)
    ref = test['ref']
    
    print(f"{'Output':<12} {'Our Solver':<16} {'IITPAVE Ref':<16} {'Error %':<12} {'Status':<10}")
    print("-" * 130)
    
    outputs = ['DispZ', 'SigmaZ', 'StrainZ', 'SigmaR', 'SigmaT', 'TauRZ']
    
    total_error = 0
    count = 0
    
    for output_key in outputs:
        our_val = result.get(output_key, 0)
        ref_val = ref.get(output_key, 0)
        
        if ref_val != 0:
            error = abs((our_val - ref_val) / ref_val) * 100
        else:
            error = 0 if our_val == 0 else float('inf')
        
        total_error += min(error, 1000)  # Cap error for TauRZ
        count += 1
        
        if error < 15:
            status = "✓ Good"
        elif error < 30:
            status = "◐ OK"
        elif error < 100:
            status = "✗ Bad"
        else:
            status = "✗✗ Wrong"
        
        print(f"{output_key:<12} {our_val:<16.6f} {ref_val:<16.6f} {error:<12.1f}% {status:<10}")
    
    avg_error = total_error / count
    print("-" * 130)
    print(f"Average Error: {avg_error:.1f}%")


print("\n" + "=" * 130)
print("KEY FINDINGS")
print("=" * 130)
print("""
Looking at errors across 3 different material configurations:

1. DISPLACEMENT (DispZ):
   - Consistent error pattern (around 10-15%?)
   - Error may depend on E_avg

2. VERTICAL STRESS (SigmaZ):
   - If error is consistent, we might need a simple scalar factor
   - Or different formula altogether

3. SHEAR STRESS (TauRZ):
   - We compute zero, they compute non-zero
   - This requires proper u computation

4. RADIAL/TANGENTIAL STRESSES:
   - Need to understand why SigmaR ≠ SigmaT

NEXT STEP:
From these 3 cases, identify if:
- Errors are consistent across materials (if so, simple scaling works)
- Errors change with material properties (if so, need E-dependent formula)
""")
