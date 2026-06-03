import numpy as np

# Test case 1: E=[300,250,400], ν=[0.35,0.35,0.35]
print("TEST CASE 1: E=[300,250,400], ν=[0.35,0.35,0.35]")
E1 = 300; nu1 = 0.35
mu1 = E1 / (2 * (1 + nu1))
lam1 = E1 * nu1 / ((1 + nu1) * (1 - 2 * nu1))
sigma_z1 = -0.4541
sigma_r1 = -0.09087
sigma_t1 = -0.09049

A1 = np.array([[2*lam1, lam1 + 2*mu1],
               [lam1 + 2*mu1, lam1]])
b1 = np.array([sigma_z1, sigma_r1])
eps_r1, eps_z1 = np.linalg.solve(A1, b1)
print(f"  εr = {eps_r1:.8f}")
print(f"  εz = {eps_z1:.8f}")
print()

# Test case 2: E=[250,250,250], ν=[0.35,0.40,0.35]
print("TEST CASE 2: E=[250,250,250], ν=[0.35,0.40,0.35]")
E2 = 250; nu2 = 0.35
mu2 = E2 / (2 * (1 + nu2))
lam2 = E2 * nu2 / ((1 + nu2) * (1 - 2 * nu2))
sigma_z2 = -0.4549
sigma_r2 = -0.09088
sigma_t2 = -0.09051

A2 = np.array([[2*lam2, lam2 + 2*mu2],
               [lam2 + 2*mu2, lam2]])
b2 = np.array([sigma_z2, sigma_r2])
eps_r2, eps_z2 = np.linalg.solve(A2, b2)
print(f"  εr = {eps_r2:.8f}")
print(f"  εz = {eps_z2:.8f}")
print()

# Test case 3: E=[250,250,250], h=[200,150,∞]
print("TEST CASE 3: E=[250,250,250], h=[200,150,∞]")
E3 = 250; nu3 = 0.35
mu3 = E3 / (2 * (1 + nu3))
lam3 = E3 * nu3 / ((1 + nu3) * (1 - 2 * nu3))
sigma_z3 = -0.4549
sigma_r3 = -0.09088
sigma_t3 = -0.09051

A3 = np.array([[2*lam3, lam3 + 2*mu3],
               [lam3 + 2*mu3, lam3]])
b3 = np.array([sigma_z3, sigma_r3])
eps_r3, eps_z3 = np.linalg.solve(A3, b3)
print(f"  εr = {eps_r3:.8f}")
print(f"  εz = {eps_z3:.8f}")
print()

# Average
print("AVERAGE:")
print(f"  εr = {(eps_r1+eps_r2+eps_r3)/3:.8f}")
print(f"  εz = {(eps_z1+eps_z2+eps_z3)/3:.8f}")
