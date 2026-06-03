# inputs.py
# =========================================================
# Input handler for n-layer pavement analysis (IITPAVE style)
# Units:
#   E  -> MPa
#   p  -> MPa ( = N/mm^2 )
#   h  -> mm
#   z,r-> mm
#   P  -> N
# =========================================================

def read_inputs():
    """
    Reads and validates all inputs required for n-layer MLET solver.
    Returns a dictionary used by the solver.
    """

    inputs = {}

    print("\n===== INPUT DATA =====\n")

    # -----------------------------------------------------
    # Number of layers
    # -----------------------------------------------------
    n = int(input("Enter number of layers: "))
    if n < 1:
        raise ValueError("Number of layers must be at least 1")

    inputs["n_layers"] = n

    # -----------------------------------------------------
    # Layer properties
    # -----------------------------------------------------
    layers = []

    for i in range(n):
        print(f"\n--- Layer {i+1} ---")

        E = float(input("Elastic Modulus E (MPa): "))
        nu = float(input("Poisson's Ratio ν: "))

        if E <= 0:
            raise ValueError("Elastic modulus must be positive")
        if not (0 < nu < 0.5):
            raise ValueError("Poisson's ratio must be between 0 and 0.5")

        # Thickness only for non-last layers
        if i < n - 1:
            h = float(input("Thickness h (mm): "))
            if h <= 0:
                raise ValueError("Layer thickness must be positive")
        else:
            h = None  # semi-infinite layer

        layers.append({
            "E": E,
            "nu": nu,
            "h": h
        })

    inputs["layers"] = layers

    # -----------------------------------------------------
    # Load details
    # -----------------------------------------------------
    print("\n--- Load Details ---")

    wheel_load = float(input("Wheel Load P (N): "))
    tyre_pressure = float(input("Tyre Pressure p (MPa = N/mm²): "))

    if wheel_load <= 0:
        raise ValueError("Wheel load must be positive")
    if tyre_pressure <= 0:
        raise ValueError("Tyre pressure must be positive")

    wheel_type = int(input("Wheel Type (1 = Single, 2 = Dual): "))
    if wheel_type not in (1, 2):
        raise ValueError("Wheel type must be 1 or 2")

    inputs["load"] = {
        "wheel_load": wheel_load,
        "tyre_pressure": tyre_pressure,
        "wheel_type": wheel_type
    }

    # -----------------------------------------------------
    # Analysis points
    # -----------------------------------------------------
    print("\n--- Analysis Points ---")

    n_points = int(input("Number of analysis points: "))
    if n_points < 1:
        raise ValueError("At least one analysis point is required")

    points = []

    for i in range(n_points):
        print(f"\nPoint {i+1}")

        z = float(input("Depth z (mm): "))
        r = float(input("Radial distance r (mm): "))

        if z < 0 or r < 0:
            raise ValueError("Depth and radial distance must be non-negative")

        points.append({
            "z": z,
            "r": r
        })

    inputs["points"] = points

    print("\nInput data successfully read.\n")

    return inputs
