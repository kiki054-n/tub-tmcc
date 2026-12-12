# He and Ne: per-quality ratio to the electron, integer part and remainder in units of alpha^2/2
# Pre-declared: same procedure as the proton (bare nucleus; quality p1500 n2000 e500;
# integer = floor; remainder relative to the integer, divided by alpha^2/2).
import math
alpha=7.2973525693e-3; u=931.49410242; me=0.51099895000
# Electron total binding energies (eV): He 79.0052, Ne 3511 (NIST-level totals, approx.)
data = {
 "proton p":   (1, 0, 938.27208816, None),
 "alpha He-4": (2, 2, None, (4.00260325413, 2, 79.0052e-6)),
 "Ne-20":      (10,10, None, (19.9924401762, 10, 3511e-6)),
}
for name,(Z,N,mnuc,atom) in data.items():
    if mnuc is None:
        A_u, ne, Bel = atom
        mnuc = A_u*u - ne*me + Bel
    q = 1500*Z + 2000*N
    ratio = (mnuc/me) / (q/500)
    k = math.floor(ratio)
    rem = (ratio-k)/k
    print(f"{name:11s} quality {q:6d}  m/m_e {mnuc/me:12.5f}  per-quality {ratio:10.5f}  int {k}  remainder {rem:.4e}  in alpha^2/2 units {rem/(alpha**2/2):9.4f}")
print("\nElectron binding per electron in Rydberg (13.6057 eV): H 1.000, He", round(79.0052/2/13.6057,4), " Ne", round(3511/10/13.6057,3))
