# -*- coding: utf-8 -*-
"""第40章の算術・条件付きモデルを検算する。物理仮説の証明ではない。"""
from fractions import Fraction
from math import isclose
from decimal import Decimal as D, getcontext

getcontext().prec = 32

# 幾何学的な仮定と数え方
cells = 5**3
quality_count = 4 * cells
edge_incidence = 6 * cells
volume_ratio = Fraction(1, cells)
length_ratio = Fraction(1, 5)
assert length_ratio**3 == volume_ratio
work_coeff = edge_incidence * (1 - length_ratio)
assert quality_count == 500 and edge_incidence == 750
assert work_coeff == 600
assert 17*4 == 64+4 == 60+8 == 68
assert 486+1458 == 500+1444 == 1944
assert 1944+14*4 == 2000

# CODATA 2022: ここでは質量比を校正入力として使用
R = D("1836.152673426")
E_e = D("0.51099895069")  # MeV
eps0 = E_e / D(500)
eps_f_over_e = (R - 3) / D(750)
eps_f = eps_f_over_e * E_e
eta = (R - 3) / D(600)
remaining = (R-3)*E_e
assert isclose(float(eps_f_over_e), float(D(4)/D(5)*eta), rel_tol=1e-15)
assert isclose(float((1500*eps0 + D(750)*eps_f)/E_e), float(R), rel_tol=1e-15)
assert isclose(float(3+D(600)*eta), float(R), rel_tol=1e-15)

# 同じ入力を戻しているだけなので独立予測ではない。
print("500, 750, 600:", quality_count, edge_incidence, work_coeff)
print("epsilon_0 [keV]:", eps0*1000)
print("epsilon_F [MeV]:", eps_f)
print("epsilon_F/E_e:", eps_f_over_e)
print("epsilon_F/epsilon_0:", eps_f/eps0)
print("R (calibration input):", R)
print("allocated energy [MeV]:", remaining)
print("allocated share [%]:", (R-3)/R*100)
print("eta=F*l0/E_e (fitted):", eta)
print("All arithmetic checks passed; no independent mass prediction.")
