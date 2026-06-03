# From earlier analysis, the IITPAVE strains reported were:
cases = [
    {'name': 'Case 1: E=[300,250,400], ν=[0.35,0.35,0.35]',
     'eps_r': 0.0003412, 'eps_t': 0.0003427, 'eps_z': -0.001313},
    {'name': 'Case 2: E=[250,250,250], ν=[0.35,0.40,0.35]',
     'eps_r': 0.0003326, 'eps_t': 0.0003341, 'eps_z': -0.001302},
    {'name': 'Case 3: E=[250,250,250], h=[200,150]',
     'eps_r': 0.0003326, 'eps_t': 0.0003341, 'eps_z': -0.001302},
]

for case in cases:
    print(f"{case['name']}")
    print(f"  εr = {case['eps_r']:.8f}")
    print(f"  εt = {case['eps_t']:.8f}")
    print(f"  εz = {case['eps_z']:.8f}")
    print()

# Average
avg_r = sum(c['eps_r'] for c in cases) / 3
avg_t = sum(c['eps_t'] for c in cases) / 3
avg_z = sum(c['eps_z'] for c in cases) / 3

print('AVERAGE (from IITPAVE reported strains):')
print(f'  εr = {avg_r:.8f}')
print(f'  εt = {avg_t:.8f}')
print(f'  εz = {avg_z:.8f}')
