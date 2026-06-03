"""
UNIVERSAL SOLVER DIAGNOSTIC
Test different Hankel normalizations and load conventions
to find which methodology works for ANY material configuration
"""

import numpy as np
from scipy.special import j0, j1
from scipy.integrate import quad
import math

class DiagnosticSolver:
    """Test different methodologies to find universal approach"""
    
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
    
    def compute_w_amplitude(self, m, z, a, p):
        if m < 1e-14:
            return 0
        
        P_m = 2 * p * a * j1(m * a) / m
        
        layer_idx, z_in_layer = self.get_layer_at_depth(z)
        layer_z = self.layers[layer_idx]
        K_z = layer_z['K']
        
        H = 1.0
        for i in range(layer_idx):
            layer_curr = self.layers[i]
            layer_next = self.layers[i + 1]
            
            h = layer_curr['h']
            K_curr = layer_curr['K']
            K_next = layer_next['K']
            
            Z_curr = K_curr * m
            Z_next = K_next * m
            R = (Z_next - Z_curr) / (Z_next + Z_curr)
            
            exp_mh = np.exp(-m * h)
            exp_2mh = exp_mh * exp_mh
            
            denom = 1.0 - R * exp_2mh
            if abs(denom) < 1e-14:
                denom = 1e-14
            
            H *= (1.0 + R * exp_2mh) / denom
        
        W_m = H * P_m / (K_z * m) * np.exp(-m * z_in_layer)
        return W_m
    
    def compute_response_method(self, r, z, a, p, method='current', n_quad=250):
        """
        Test different methods:
        - 'current': Our current 2× Hankel normalization
        - 'no_factor': No 2× factor (try 1× normalization)  
        - 'scaled_pressure': Different P_m definition
        """
        
        layer_idx, _ = self.get_layer_at_depth(z)
        E = self.layers[layer_idx]['E']
        nu = self.layers[layer_idx]['nu']
        mu = self.layers[layer_idx]['mu']
        lam = self.layers[layer_idx]['lambda']
        
        def integrand_w(m):
            W_m = self.compute_w_amplitude(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * W_m
        
        def integrand_eps_z(m):
            W_m = self.compute_w_amplitude(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return -m * m * j0_val * W_m
        
        a_eff = max(a, 30)
        z_eff = max(z + 1, 30)
        m_max = 50.0 / min(a_eff, z_eff)
        
        w, _ = quad(integrand_w, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        eps_z, _ = quad(integrand_eps_z, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        
        # Apply Hankel normalization based on method
        if method == 'current':
            w *= 2
            eps_z *= 2
        elif method == 'no_factor':
            w *= 1
            eps_z *= 1
        elif method == 'pi_factor':
            w *= np.pi
            eps_z *= np.pi
        elif method == 'half_factor':
            w *= 0.5
            eps_z *= 0.5
        
        # Compute strains
        eps_r = -nu / (1 - nu) * eps_z
        eps_t = eps_r
        
        # Compute stresses
        trace_eps = eps_r + eps_t + eps_z
        sigma_z = lam * trace_eps + 2 * mu * eps_z
        sigma_r = lam * trace_eps + 2 * mu * eps_r
        sigma_t = lam * trace_eps + 2 * mu * eps_t
        
        return {
            'DispZ': w,
            'SigmaZ': sigma_z,
            'StrainZ': eps_z,
            'StrainR': eps_r,
            'StrainT': eps_t,
            'SigmaR': sigma_r,
            'SigmaT': sigma_t,
        }


def test_methodology():
    """Test different methods on user's test case"""
    
    # User's test case
    layers = [
        {'E': 300, 'nu': 0.35, 'h': 150},
        {'E': 250, 'nu': 0.35, 'h': 150},
        {'E': 250, 'nu': 0.35, 'h': None}
    ]
    
    P = 40000
    p = 0.56
    r_measure = 20
    z_measure = 100
    a = math.sqrt(P / (math.pi * p))
    
    # User's expected values (from photo)
    user_ref = {
        'DispZ': 0.4305,  # Approximate
        'SigmaZ': -0.4522,
    }
    
    solver = DiagnosticSolver(layers)
    
    print("=" * 100)
    print("UNIVERSAL METHODOLOGY TEST")
    print("=" * 100)
    print()
    print("Test Case:")
    print(f"  E: [300, 250, 250] MPa")
    print(f"  ν: [0.35, 0.35, 0.35]")
    print(f"  h: [150, 150, ∞] mm")
    print(f"  z={z_measure}mm, r={r_measure}mm")
    print()
    print(f"Your Expected Values: DispZ={user_ref['DispZ']:.4f} mm, SigmaZ={user_ref['SigmaZ']:.4f} MPa")
    print()
    
    methods = ['current', 'no_factor', 'pi_factor', 'half_factor']
    
    print("-" * 100)
    print(f"{'Method':<20} {'DispZ (mm)':<15} {'Error %':<12} {'SigmaZ (MPa)':<15} {'Error %':<12}")
    print("-" * 100)
    
    best_method = None
    best_error = float('inf')
    
    for method in methods:
        result = solver.compute_response_method(r_measure, z_measure, a, p, method=method)
        
        disp_z = result['DispZ']
        sigma_z = result['SigmaZ']
        
        if user_ref['DispZ'] != 0:
            disp_error = abs((disp_z - user_ref['DispZ']) / user_ref['DispZ']) * 100
        else:
            disp_error = 0
            
        if user_ref['SigmaZ'] != 0:
            sigma_error = abs((sigma_z - user_ref['SigmaZ']) / user_ref['SigmaZ']) * 100
        else:
            sigma_error = 0
        
        total_error = disp_error + sigma_error
        marker = " ◄ BEST" if total_error < best_error else ""
        
        if total_error < best_error:
            best_error = total_error
            best_method = method
        
        print(f"{method:<20} {disp_z:<15.6f} {disp_error:<12.1f}% {sigma_z:<15.6f} {sigma_error:<12.1f}%{marker}")
    
    print("-" * 100)
    print()
    print(f"BEST METHOD: {best_method} (Combined error: {best_error:.1f}%)")
    print()


if __name__ == '__main__':
    test_methodology()
