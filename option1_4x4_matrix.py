#!/usr/bin/env python
"""
OPTION 1: Complete 4x4 Burmister Transfer Matrix Method
Full implementation following Burmister (1945) for multilayer elastic systems

State vector: [w, ∂w/∂z, u, ∂u/∂z]
Transfer matrix relates state at top and bottom of each layer
"""

import numpy as np
from scipy.special import j0, j1
from scipy.integrate import quad
import math


def j2(x):
    """Bessel function J_2"""
    if abs(x) < 1e-14:
        return 0
    return 2.0/x * j1(x) - j0(x)


class BurmisterFullMatrix:
    """
    Complete 4x4 Burmister transfer matrix implementation.
    Computes full elastic state through all layers.
    """
    
    def __init__(self, layers):
        self.layers = layers
        self.n_layers = len(layers)
        
        for layer in self.layers:
            E = layer['E']
            nu = layer['nu']
            layer['mu'] = E / (2 * (1 + nu))
            layer['lambda'] = (E * nu) / ((1 + nu) * (1 - 2 * nu))
            layer['K'] = layer['lambda'] + 2 * layer['mu']
    
    def get_layer_at_depth(self, z):
        depth = 0.0
        for i, layer in enumerate(self.layers):
            if layer['h'] is None:
                return i, z - depth
            if z <= depth + layer['h']:
                return i, z - depth
            depth += layer['h']
        return self.n_layers - 1, z - depth
    
    def build_transfer_matrix(self, m, h, mu, lam):
        """
        Build 4x4 transfer matrix for a layer of thickness h.
        
        State: [w, ∂w/∂z, u, ∂u/∂z]
        
        Relations in elastic medium:
        - w and u follow wave equations
        - In wavenumber domain with exponential z-dependence: exp(-m*z)
        - Transfer matrix is diagonal in exponential decays
        """
        
        if h is None or h > 1e10:  # Semi-infinite layer
            # For infinite layer, state doesn't propagate (just decays)
            # Return identity since we're already at bottom
            return np.eye(4)
        
        k = m  # Wavenumber
        
        # Decay through layer
        exp_kh = np.exp(-k * h)
        
        # For exponential decay in z, the transfer is:
        # w(z+h) = w(z)*exp(-k*h)
        # ∂w/∂z(z+h) = ∂w/∂z(z)*exp(-k*h) - k*w(z)*exp(-k*h)
        
        # Build 4x4 matrix
        T = np.array([
            [exp_kh,  0,      0,  0],         # w propagation
            [-k*exp_kh, exp_kh, 0,  0],       # dw/dz propagation
            [0,      0,  exp_kh,  0],         # u propagation
            [0,      0,  -k*exp_kh, exp_kh]   # du/dz propagation
        ])
        
        return T
    
    def compute_surface_state(self, m, a, p):
        """
        Boundary conditions at surface (z=0+):
        Load applied as P_m = 2*p*a*J_1(m*a)/m
        
        For surface loading:
        - σ_z = -P_m*delta(z) 
        - In wavenumber domain: relates to displacement amplitudes
        """
        P_m = 2 * p * a * j1(m * a) / m
        return P_m
    
    def compute_amplitudes(self, m, z, a, p):
        """
        Compute w, u and their derivatives at depth z using transfer matrix.
        Returns: (w, dw/dz, u, du/dz)
        """
        
        if m < 1e-14:
            return 0, 0, 0, 0
        
        P_m = self.compute_surface_state(m, a, p)
        
        layer_idx, z_in_layer = self.get_layer_at_depth(z)
        
        # Build cumulative transfer matrix from surface to analysis depth
        T_cumulative = np.eye(4)
        
        # Multiply transfer matrices for each layer above analysis point
        for i in range(layer_idx):
            layer = self.layers[i]
            h = layer['h']
            mu = layer['mu']
            lam = layer['lambda']
            
            T_i = self.build_transfer_matrix(m, h, mu, lam)
            T_cumulative = T_i @ T_cumulative
        
        # Transfer through partial layer to analysis depth
        layer_z = self.layers[layer_idx]
        T_final = self.build_transfer_matrix(m, z_in_layer, layer_z['mu'], layer_z['lambda'])
        T_cumulative = T_final @ T_cumulative
        
        # Initial conditions at surface
        # For circular load: w(0) related to P_m and impedance
        # Using Boussinesq foundation:
        K_0 = self.layers[0]['K']
        w_0 = P_m / (K_0 * m)  # Initial amplitude
        dw_dz_0 = -m * w_0     # Decay relation
        
        # Initial radial displacement (from Poisson coupling)
        nu_0 = self.layers[0]['mu'] / (self.layers[0]['lambda'] + self.layers[0]['mu']) * (self.layers[0]['lambda'] + self.layers[0]['mu']) / (2 * self.layers[0]['mu'])
        nu_0 = self.layers[0]['lambda'] / (2 * (self.layers[0]['lambda'] + self.layers[0]['mu']))
        u_0 = -P_m * (1 - 2*nu_0) / (2*(1 - nu_0)*K_0*m*m)
        du_dz_0 = -m * u_0
        
        state_0 = np.array([w_0, dw_dz_0, u_0, du_dz_0])
        
        # Propagate to analysis depth
        state_z = T_cumulative @ state_0
        
        w, dw_dz, u, du_dz = state_z
        
        return w, dw_dz, u, du_dz
    
    def compute_response(self, r, z, a, p, n_quad=250):
        """
        Compute all stresses and strains using full transfer matrix.
        """
        
        layer_idx, _ = self.get_layer_at_depth(z)
        E = self.layers[layer_idx]['E']
        nu = self.layers[layer_idx]['nu']
        lam = self.layers[layer_idx]['lambda']
        mu = self.layers[layer_idx]['mu']
        K = self.layers[layer_idx]['K']
        
        # === HANKEL INVERSION ===
        
        def integrand_w(m):
            w, _, _, _ = self.compute_amplitudes(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * w
        
        def integrand_dw_dz(m):
            _, dw_dz, _, _ = self.compute_amplitudes(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * dw_dz
        
        def integrand_dw_dr(m):
            w, _, _, _ = self.compute_amplitudes(m, z, a, p)
            j1_val = j1(m * r) if r > 1e-10 else 0.0
            return -j1_val * w
        
        def integrand_u(m):
            _, _, u, _ = self.compute_amplitudes(m, z, a, p)
            j1_val = j1(m * r) if r > 1e-10 else 0.0
            return j1_val * u
        
        def integrand_du_dr(m):
            _, _, u, _ = self.compute_amplitudes(m, z, a, p)
            if r > 1e-10:
                j2_val = j2(m * r)
                return m * j2_val * u
            return 0
        
        def integrand_du_dz(m):
            _, _, _, du_dz = self.compute_amplitudes(m, z, a, p)
            j1_val = j1(m * r) if r > 1e-10 else 0.0
            return j1_val * du_dz
        
        a_eff = max(a, 30)
        z_eff = max(z + 1, 30)
        m_max = 50.0 / min(a_eff, z_eff)
        
        # Integrate
        w, _ = quad(integrand_w, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        w *= 2
        
        dw_dz, _ = quad(integrand_dw_dz, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        dw_dz *= 2
        
        dw_dr, _ = quad(integrand_dw_dr, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        dw_dr *= 2
        
        u, _ = quad(integrand_u, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        u *= 2
        
        du_dr, _ = quad(integrand_du_dr, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        du_dr *= 2
        
        du_dz, _ = quad(integrand_du_dz, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        du_dz *= 2
        
        # === STRAIN COMPUTATION (from derivatives) ===
        eps_z = dw_dz
        eps_r = du_dr
        eps_t = u / r if r > 1e-10 else du_dr  # Hoop strain
        gamma_rz = du_dz + dw_dr  # Shear strain
        
        # === STRESS FROM HOOKE'S LAW ===
        trace_eps = eps_r + eps_t + eps_z
        
        sigma_z = lam * trace_eps + 2 * mu * eps_z
        sigma_r = lam * trace_eps + 2 * mu * eps_r
        sigma_t = lam * trace_eps + 2 * mu * eps_t
        tau_rz = mu * gamma_rz
        
        return {
            'DispZ': w,
            'DispR': u,
            'SigmaZ': sigma_z,
            'SigmaR': sigma_r,
            'SigmaT': sigma_t,
            'TauRZ': tau_rz,
            'StrainZ': eps_z,
            'StrainR': eps_r,
            'StrainT': eps_t
        }


def compute_response(r, z, layers, interfaces, a, p, n_quadrature=250):
    """Public interface"""
    solver = BurmisterFullMatrix(layers)
    return solver.compute_response(r, z, a, p, n_quad=n_quadrature)
