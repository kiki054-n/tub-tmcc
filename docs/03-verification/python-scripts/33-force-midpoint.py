# Force midpoint: proton centre to one vertex of the electron tetra (2026-12-13 00:01)
# Pre-declared: d = a0 (proton-electron centre distance); electron tetra size from its amount
# = classical electron radius r_e (radius at which electric energy equals m_e c^2 = 0.511 MeV).
import math
alpha = 7.2973525693e-3
a0 = 1.0                      # unit: Bohr radius
re = alpha**2 * a0            # classical electron radius
target = (1836.15267343/3 - 612)/612
R_c = math.sqrt(6)/4          # circumradius / edge of a regular tetrahedron
print(f"target (relative to 612)          = {target:.6e}")
for name, Rv in [("circumradius = r_e", re), ("edge = r_e (circumradius = 0.612 r_e)", R_c*re)]:
    # midpoint of centre-centre: d/2 ; midpoint proton-centre to nearest vertex: (d - Rv)/2
    shift = Rv/2                      # how far the force midpoint moves toward the proton
    frac_half = shift/(a0/2)          # relative to half distance
    print(f"{name:40s} shift/(d/2) = {frac_half:.6e}  target/this = {target/frac_half:.5f}")
