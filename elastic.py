# elastic.py
# =========================================================
# Elastic constants for n-layer MLET pavement solver
# =========================================================

def compute_lame_constants(layers):
    """
    Adds Lamé constants (lambda, mu) to each layer dictionary.
    Units:
        E  : MPa
        mu, lambda : MPa
    """
    for layer in layers:
        E = layer["E"]
        nu = layer["nu"]

        layer["mu"] = E / (2.0 * (1.0 + nu))
        layer["lambda"] = (E * nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))

    return layers
