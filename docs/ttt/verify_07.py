"""TTT 07: reference calculations, not an independent TTT prediction.
Run with Python 3.9+ (standard library). Sources and assumptions in 07-Reading-F.md.
"""
from math import cos, sin, radians, sqrt, hypot, isclose

# NIST atomic masses in u, rounded neutron mass and u*c^2 in MeV.
# Each tuple is (mass, baryon number, total proton number).
atoms = {
    "H": (1.00782503223, 1, 1), "D": (2.01410177812, 2, 1),
    "T": (3.01604928199, 3, 1), "He3": (3.0160293201, 3, 2),
    "He4": (4.00260325413, 4, 2), "n": (1.008664916, 1, 0),
    "gamma": (0, 0, 0)
}


def totals(names):
    return tuple(sum(atoms[name][i] for name in names) for i in range(3))


def q_value(initial, final):
    m, a, z = totals(initial)
    mf, af, zf = totals(final)
    if (a, z) != (af, zf):
        raise ValueError("Unbalanced reaction")
    return (m - mf) * 931.494


def water(angle=104.5, r=95.8):
    """Bare nuclear Coulomb forces only, in nN. Coordinates in pm."""
    t = radians(angle / 2)
    x, y = r * sin(t), r * cos(t)
    k = 230707.755  # k_e * e^2 in nN pm^2
    fx = 8*k*x/r**3 + k/(2*x)**2
    fy = 8*k*y/r**3
    forces = [(0, -2*fy), (-fx, fy), (fx, fy)]
    return forces, y - x*fy/fx


def main():
    reactions = [
        (("D", "D"), ("He3", "n"), 3.27),
        (("D", "D"), ("T", "H"), 4.03),
        (("D", "D"), ("He4", "gamma"), 23.85),
        (("D", "T"), ("He4", "n"), 17.59)
    ]
    qs = []
    for initial, final, ref in reactions:
        q = q_value(initial, final)
        assert abs(q-ref) < 0.01
        qs.append(q)
        print("+".join(initial), "->", "+".join(final), f"{q:.5f} MeV")
    print(f"DD difference: {qs[1]-qs[0]:.5f} MeV")
    assert 0.76 < qs[1]-qs[0] < 0.77
    for w in (0, 1, 10):
        release = qs[2] + w  # Constructed examples only.
        assert isclose(release-w, qs[2])
        print(f"assumed W={w}, required R={release:.5f} MeV")
    forces, center = water()
    for name, (x, y) in zip(("O", "H1", "H2"), forces):
        print(f"{name}: ({x:.3f}, {y:.3f}) nN, magnitude {hypot(x,y):.3f}")
    assert all(abs(sum(axis)) < 1e-9 for axis in zip(*forces))
    assert 3.48 < center < 3.50
    print(f"intersection y={center:.4f} pm")
    for angle in (95, 110, 120):
        other, _ = water(angle)
        assert all(abs(sum(axis)) < 1e-9 for axis in zip(*other))
    # In a planar pair model symmetric about the bisector, a zero sum
    # at several angles cannot single out the observed angle.
    print("Checks passed")


if __name__ == "__main__":
    main()
