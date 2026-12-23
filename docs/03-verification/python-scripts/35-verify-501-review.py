# -*- coding: utf-8 -*-
"""docs/35 の数値の検算（2026-12-23）。標準ライブラリのみ。"""
from math import pi, sqrt, exp, cosh, sinh
from itertools import product

h, hb, c, e = 6.62607015e-34, 1.054571817e-34, 299792458.0, 1.602176634e-19
me, mP, lP = 9.1093837e-31, 2.176434e-8, 1.616255e-35
ainv, a0 = 137.035999, 5.29177211e-11
hbc = 197.3269804  # MeV fm

print("[1] 501 は 500 に最も近い 3 の倍数")
for n in (498, 500, 501, 1499, 1500, 2000):
    print(f"  {n}: /3 = {n/3:.3f} ({'割れる' if n%3==0 else '割れない'}), /4 = {n/4:.3f} ({'割れる' if n%4==0 else '割れない'})")

print("[2] 7章：何個で割っても半径は同じ")
lam = h/sqrt(2*me*13.6*e)*1e10
for n in (8, 10, 12):
    print(f"  n={n}: 1個 {lam/n:.4f} A, 半径 {n*(lam/n)/2/pi:.4f} A")

print("[3] 3倍増殖：親1つから 粒子2・境界1（臍1）")
new, ci, cb = 2, 2, 0
print(f"  段1: 新規 2 = 粒子 2 + 境界 0 / 累計 粒子 {ci} 境界 {cb}")
for k in range(2, 9):
    ni, nb = 2*new, new
    new = ni+nb; ci += ni; cb += nb
    print(f"  段{k}: 新規 {new} = 粒子 {ni} + 境界 {nb} / 累計 粒子 {ci} 境界 {cb}")
print(f"  6段目の 486 から 500 まで: {500-486}")

print("[4] 5^3 が 8 つで 10^3。境界の面")
print(f"  3^3+4^3+5^3 = {27+64+125} = 6^3 = {6**3}, 5^3*8 = {125*8} = 10^3")
print(f"  箱8つの面 {8*150} = 外側 {6*100} + 内側 {8*150-6*100}")

print("[5] XYZπ=1 となる符号の組")
s = [t for t in product((1, -1), repeat=4) if t[0]*t[1]*t[2]*t[3] == 1]
print(f"  {len(s)} 通り（π=+1: {sum(t[3]==1 for t in s)}, π=-1: {sum(t[3]==-1 for t in s)}）")

print("[6] 長さ L = hbar c / E")
Lc = hb/(me*c)
print(f"  電子 511 keV の輪: {Lc:.4e} m")
print(f"  /プランク長 = {Lc/lP:.4e}  (m_P/m_e = {mP/me:.4e})")
print(f"  ボーア半径/輪 = {a0/Lc:.3f}")
F = 938.27209/4
print(f"  陽子の F 1つ {F:.3f} MeV -> {hbc/F:.4f} fm (陽子の電荷半径 CODATA 2022: 0.84075(64) fm)")
r = a0*1e10
print(f"  緒10個=半径 と置くときの C-H: {2*r + r/100:.4f} A")

print("[7] 見える 1/α の距離変化（電子対のみ・最低次）")
def I(x, N=20000, T=12.0):
    d, t = T/N, 0.0
    for i in range(1, N):
        u = cosh(i*d)
        if 2*x*u > 700: break
        t += exp(-2*x*u)*(1+1/(2*u*u))*(sinh(i*d)/u)**2
    return t*d
inv = lambda x: ainv/(1+2/(3*pi*ainv)*I(x))
for x in (1, 0.1, 0.01): print(f"  r = {x} 輪: {inv(x):.3f}")
lo, hi = 0.1, 3.0
for _ in range(40):
    m = (lo+hi)/2
    lo, hi = (m, hi) if inv(m) < 137 else (lo, m)
print(f"  137.000 になる距離: {lo:.3f} 輪")

print("[8] 正三角形を1点に n 枚：不足角と、閉じる点の数 720/不足角")
for n in range(2, 9):
    d = 360-60*n
    print(f"  {n}枚: 不足 {d}°, 点 {720//d if d>0 else '閉じない'}")
