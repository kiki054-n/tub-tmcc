# -*- coding: utf-8 -*-
"""Chapter 41: arithmetic/conditional model, not a physical proof."""
from fractions import Fraction as Q
from math import log, isclose, pi, sqrt
from decimal import Decimal as D, getcontext
getcontext().prec = 35

assert Q(1,4) / Q(3,4) == Q(1,3)
assert Q(1,5)**3 == Q(1,125)
assert Q(1,5)**2 == Q(1,25)
assert 6*5**2 == 150 and 6*1**2 == 6
assert 5**3-1 == 124 and 750*Q(4,5) == 600
assert pi/6 < 1

print("n, active, new boundary, total, cumulative boundary, active energy, boundary energy")
for n in range(7):
    active = 2*3**n
    boundary = 2*3**(n-1) if n else 0
    cum = 3**n - 1
    E_active = Q(active, 2*4**n)
    E_boundary = sum((Q(2*3**(j-1), 2*4**j) for j in range(1,n+1)), Q(0))
    assert E_active == Q(3,4)**n and E_active + E_boundary == 1
    assert cum == sum(2*3**(j-1) for j in range(1,n+1))
    print(n, active, boundary, active+boundary, cum, E_active, E_boundary)

assert 2*3**4 + 2*3**3 == 216
assert 2*3**6 + 2*3**5 == 1944

EP = D("1.220890e22")       # MeV (CODATA 2022)
Ee = D("0.51099895069")     # MeV
R_obs = D("1836.152673426")
def branch(n): return EP/(2*D(4)**n)
def R(n): return 3 + 600*branch(n)/Ee
assert R(35) > R_obs > R(36) > R(37)
n_fit = log(float(300*EP/Ee/(R_obs-3)), 4)
assert 35 < n_fit < 36
for n in [0,4,6,35,36,37]:
    print("n, energy/branch (MeV), R:", n, branch(n), R(n))
print("continuous fitted n:", n_fit)
print("36 error [%]:", 100*(R(36)-R_obs)/R_obs)
print("edge work at 36 MeV:", D("0.8")*branch(36))
print("fitted edge MeV:", (R_obs-3)*Ee/750)
print("fitted residual factor:", (R_obs-3)/(R(36)-3))

eps0 = Ee/500
He_base = 8000*eps0
assert 8000 == 1000+7000
assert 1000*7 == 7000
print("epsilon0 keV:", eps0*1000, "He base MeV:", He_base)

print("All arithmetic checks passed. Fixed integer-return model does NOT reproduce the measured ratio.")
