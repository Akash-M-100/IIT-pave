# geometry.py
# =========================================================
# Geometry handling for n-layer MLET pavement solver
# =========================================================

def compute_interfaces(elastic_layers):
    """
    Computes interface depths for n-layer system.

    Parameters
    ----------
    elastic_layers : list of dict
        Output from compute_lame_constants()

    Returns
    -------
    interfaces : list of float
        Depths (mm) of interfaces from surface
    """

    interfaces = []
    depth = 0.0

    for layer in elastic_layers[:-1]:  # exclude last infinite layer
        depth += layer["h"]
        interfaces.append(depth)

    return interfaces


def find_layer_index(z, interfaces):
    """
    Determines which layer a depth z belongs to.

    Parameters
    ----------
    z : float
        Depth from surface (mm)
    interfaces : list of float
        Interface depths (mm)

    Returns
    -------
    layer_index : int
        Layer number (0-based)
    """

    for i, zi in enumerate(interfaces):
        if z < zi:
            return i

    return len(interfaces)  # bottom layer
