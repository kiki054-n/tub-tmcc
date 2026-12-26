"""Python 3, standard library. Run without -O. Sources and assumptions in chapter 43."""
from math import isclose

# Rest energies in MeV, CODATA 2022. Ionization energies converted from eV.
e, p, n, alpha = 0.51099895069, 938.27208943, 939.56542194, 3727.3794118
h_bind, he_bind = 13.5984e-6, (24.587387 + 54.417760)*1e-6
eps = e/500
for name, B, charge, count, lines, energy in [
    ("e",0,-1,500,0,e), ("p",1,1,1500,750,p),
    ("n",1,0,2000,1000,n), ("alpha",4,2,7000,3500,alpha)]:
    assert count == 2000*B - 500*charge
    base = count*eps
    residual = energy-base
    print(name, "base, residual, D, residual/line", base, residual,
          energy/base, residual/lines if lines else None)
    if lines:
        assert 2*lines == count
assert 4*(1500+500) == 7000+2*500 == 8000
beta = n-p-e
binding = 2*(p+n)-alpha
fusion = 4*(p+e-h_bind)-(alpha+2*e-he_bind)
assert isclose(fusion,binding-2*beta+he_bind-4*h_bind,abs_tol=1e-9,rel_tol=0)
print("beta, binding, atomic Q (MeV)",beta,binding,fusion)
for x in (0,eps,2*eps):
    rp,rn,re,ra = p-1500*x,n-2000*x,e-500*x,alpha-7000*x
    assert abs(rn-rp-re-beta)<1e-9 and abs(2*(rp+rn)-ra-binding)<1e-9
pred = 2000*eps+1000*(p-1500*eps)/750
print("universal line model: neutron prediction, error (MeV)",pred,pred-n)
assert abs(pred-4*p/3)<1e-9
for lines in (3500,1500,2000):
    print(lines,"mean change (keV)",1000*binding/lines)
for energy in (p,n):
    print("15/16 deficit (MeV), relative %",energy-937.5,100*(energy-937.5)/energy)
print("Arithmetic checks passed. Physical hypotheses remain subject to testing.")
