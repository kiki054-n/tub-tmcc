# -*- coding: utf-8 -*-
"""docs/37 の数値の検算（2026-12-25）。標準ライブラリのみ。"""
from itertools import combinations
from math import exp, sqrt

U = 931.49410242                      # MeV / u
M_D, M_HE = 2.01410177784, 4.00260325413  # 原子質量 u
M_H = 1.00782503190
KE2 = 14.3996454                      # k e^2 (eV A) = 1.44 MeV fm
EV_A = 1.602176634e-9                 # 1 eV/A = 1.602e-9 N
G, MP, C = 6.67430e-11, 1.67262192e-27, 299792458.0

print("[1] 重水素2個とヘリウム")
q = (2 * M_D - M_HE) * U
print(f"  {2*M_D:.4f} u -> {M_HE:.4f} u, 差 {q:.2f} MeV, 割合 {q/(2*M_D*U)*100:.2f} %")
b_d, b_he = 2.224566, 28.29566
print(f"  ばらすエネルギー: 重水素2個 {2*b_d:.2f}, ヘリウム {b_he:.2f}, 差 {b_he-2*b_d:.2f} MeV")
print(f"  線1本あたり: 重水素 {b_d:.2f}, ヘリウム {b_he/6:.2f} MeV, 比 {b_he/6/b_d:.2f}")

print("[2] ウラン235 + n -> バリウム141 + クリプトン92 + 3n")
mn = 1.00866491595
q_f = (235.0439281 + mn - 140.914403 - 91.926173 - 3 * mn) * U
print(f"  核子 236 -> {141+92+3}, 陽子 92 -> {56+36}, 出るエネルギー {q_f:.0f} MeV")

print("[3] 水素分子の陽子1個にかかる F（0.7414 A）")
r = 0.7414
f_e = KE2 / r**2 * EV_A
f_g = G * MP**2 / (r * 1e-10)**2
print(f"  陽子が押す {f_e:.2e} N, 押し合いのエネルギー {KE2/r:.1f} eV")
print(f"  重力が引く {f_g:.1e} N, 比 {f_g/f_e:.1e}")
print(f"  水素原子の電子と陽子（0.5292 A） {KE2/0.529177**2*EV_A:.1e} N")

print("[4] 電子が球のまま重なった場合、相手の電子が引く割合")
x = 2 * r / 0.529177
inside = 1 - exp(-x) * (1 + x + x * x / 2)
print(f"  押し合いを 1 として {inside:.2f}、足りない分 {1-inside:.2f}")

print("[5] 水素原子2個が落ち込むときの、一番速いときの速さ")
v = sqrt(2 * (4.7475 / 2) * 1.602176634e-19 / (M_H * 1.66053907e-27))
print(f"  それぞれ {v/1000:.0f} km/s（井戸の深さ 4.75 eV を2個で分ける）")
print(f"  0.7414 A を光が進む時間 {r*1e-10/C:.1e} s")

print("[6] 正四面体の中点")
P = {"陽子1": (1, 1, 1), "陽子2": (1, -1, -1), "中性子1": (-1, 1, -1), "中性子2": (-1, -1, 1)}
mids = []
for a, b in combinations(P, 2):
    m = tuple((s + t) / 2 for s, t in zip(P[a], P[b]))
    mids.append(m)
    print(f"  {a}-{b}: {m}")
assert sorted(mids) == sorted([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)])
print("  中点の中心:", tuple(sum(m[k] for m in mids) / 6 for k in range(3)))
pp = [s - t for s, t in zip(P["陽子1"], P["陽子2"])]
nn = [s - t for s, t in zip(P["中性子1"], P["中性子2"])]
assert sum(s * t for s, t in zip(pp, nn)) == 0
print("  陽子の組の線と中性子の組の線は直交する")

print("[7] 直交する同じ大きさの3本の和")
print(f"  {sqrt(3):.3f}（0 にならない）")

print("[8] 三重水素とヘリウム3")
print(f"  {8.481798} - {7.718043} = {8.481798-7.718043:.2f} MeV")
print("すべての確認を通過")
