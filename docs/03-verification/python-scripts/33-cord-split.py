# Remainder of the per-quality ratio and the a0 / re route (2026-12-12 23:49)
import math
mu = 1836.15267343          # m_p/m_e (CODATA 2018)
a0 = 0.529177210903         # Bohr radius [Å]
re = 0.74144                # H2 equilibrium internuclear distance [Å]
alpha = 7.2973525693e-3
rem = mu/3 - 612
d = rem/612
print(f"612 remainder            = {rem:.6f}")
print(f"relative to 612 (target) = {d:.4e}")
print(f"re/a0                    = {re/a0:.6f}   sqrt2 = {math.sqrt(2):.6f}  diff = {(re/a0-math.sqrt(2))/math.sqrt(2):+.4%}")
# Pre-declared models: O = ring size, pi O on the proton side, O on the electron side
print("\nModel A1: O = a0, pi O = re/2 (proton to H2 midpoint); imbalance (piO - O)/(piO + O)")
po, o = re/2, a0
print(f"  {(po-o)/(po+o):+.4e}")
print("Model A2: O = re/2, pi O = a0 ; imbalance (piO - O)/(piO + O)")
po, o = a0, re/2
print(f"  {(po-o)/(po+o):+.4e}")
print("Model A3: pi = re - sqrt2*a0 (departure from the sqrt2 tetra geometry), O = a0; pi/(2O+pi)")
p = re - math.sqrt(2)*a0
print(f"  {p/(2*a0+p):+.4e}")
print("\nWhat pi/O would have to be:")
print(f"  if imbalance = pi/(2O+pi): pi/O = {2*d/(1-d):.4e}")
print(f"  if imbalance = pi/O      : pi/O = {d:.4e}")
print("\nSmall numbers available in the electron orbit (not derived from m_p/m_e):")
print(f"  alpha   = {alpha:.4e}\n  alpha^2 = {alpha**2:.4e}  (target/alpha^2 = {d/alpha**2:.4f})")
