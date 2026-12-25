# -*- coding: utf-8 -*-
"""docs/36 の数値の検算（2026-12-25）。標準ライブラリのみ。"""
from itertools import combinations
from math import cos, pi, sin, sqrt

U = 931.49410242          # MeV / u
M_H = 1.00782503190 * U   # 水素原子 1H
M_D = 2.01410177784 * U   # 重水素原子
M_HE = 4.00260325413 * U  # ヘリウム4原子
M_C = 12.0 * U            # 炭素12原子
M_P, M_N, M_E = 938.27208816, 939.56542052, 0.51099895
C = 299792458.0

print("[1] 重さ W = m g は場所で変わる（m = 1 kg）")
for name, g in (("赤道", 9.780), ("極", 9.832), ("月面", 1.62)):
    print(f"  {name}: {g:.3f} N")

print("[2] 要素の数と空間の数")
cells = {"水素原子": (2000, 125, 1), "中性子": (2000, 125, 1),
         "水素分子": (4000, 250, 2), "ヘリウム": (8000, 500, 1)}
count = {k: n + 3 * (s - core) for k, (n, s, core) in cells.items()}
for k, v in count.items():
    print(f"  {k}: {v}")
assert count["水素原子"] == count["中性子"] == 2372
assert count["水素分子"] == 2 * 2372
assert count["ヘリウム"] == 9497 == 4 * 2372 + 9

print("[3] 測定した質量の差")
d_he = 4 * M_H - M_HE
d_n = M_N - M_H
print(f"  水素原子4個 - ヘリウム = {d_he:.3f} MeV")
print(f"  中性子 - 水素原子     = {d_n:.4f} MeV")
print(f"  1要素を一律とした電子500 = {500 * M_H / 2372:.1f} MeV（測定 {M_E:.3f} MeV）")

print("[4] M から見ても U から見ても差は同じ（同じ 500 マス分 S を引く）")
for S in (0.0, 100.0, 1.0e6):
    print(f"  S = {S:>9.0f}: 差 = {(4 * M_H - S) - (M_HE - S):.3f} MeV")

print("[5] 境界（または圧力）が1マスごとに一定の場合。ヘリウムに合わせて b を決める")
b = d_he / 3
print(f"  b = {b:.3f} MeV")
for name, a, m in (("重水素", 2, M_D), ("炭素12", 12, M_C)):
    print(f"  {name}: 計算 {(a - 1) * b:.1f} MeV / 測定 {a * M_H - m:.1f} MeV")

print("[6] 足して0、かけて1")
print(f"  実数: U = +1, M = -1 -> 和 {1 + -1}, 大きさの積 {abs(1) * abs(-1)}, 符号込みの積 {1 * -1}")
print(f"  虚数: U = i, M = -i -> 和 {1j + -1j}, 積 {(1j * -1j).real:.0f}")

print("[7] 引き合う F が結びついて減る質量")
for name, ev in (("陽子と電子", 13.598), ("水素原子どうし", 4.478), ("ヘリウム", d_he * 1e6)):
    print(f"  {name}: {ev:.4g} eV")
print(f"  0.782 MeV / 13.6 eV = {d_n * 1e6 / 13.598:.0f}")

print("[8] 陽子と中性子の磁石どうし（点の磁石、一直線、1 fm）")
muN = 5.0507837461e-27
e_dip = 1e-7 * 2 * 2.79284735 * 1.91304273 * muN**2 / 1e-45 / 1.602176634e-13
print(f"  最大 {e_dip:.3f} MeV")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit(a):
    n = sqrt(dot(a, a))
    return tuple(x / n for x in a)


def energy(pos, mom):
    """点の磁石の相互作用エネルギー（mu^2 / 辺^3 単位）。辺 = 最短の頂点間距離。"""
    edge = min(sqrt(sum((x - y)**2 for x, y in zip(p, q))) for p, q in combinations(pos, 2))
    total = 0.0
    for i, j in combinations(range(len(pos)), 2):
        d = tuple((y - x) / edge for x, y in zip(pos[i], pos[j]))
        r = sqrt(dot(d, d))
        n = unit(d)
        total += (dot(mom[i], mom[j]) - 3 * dot(mom[i], n) * dot(mom[j], n)) / r**3
    return total


TETRA = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
print("[9] 正四面体の頂点に置いた4つの磁石")
result = {}
for label, signs in (("4外向き", (1, 1, 1, 1)), ("3外1内", (1, 1, 1, -1)), ("2外2内", (1, 1, -1, -1))):
    mom = [tuple(s * x for x in unit(p)) for s, p in zip(signs, TETRA)]
    tot = [sum(m[k] for m in mom) for k in range(3)]
    result[label] = energy(TETRA, mom)
    print(f"  {label}: エネルギー {result[label]:+.3f}, 外から見える磁石 {sqrt(dot(tot, tot)):.3f}")
assert abs(result["4外向き"] - 10) < 1e-9
assert abs(result["3外1内"]) < 1e-9
assert abs(result["2外2内"] + 10 / 3) < 1e-9


def ring(n):
    return [(cos(2 * pi * k / n), sin(2 * pi * k / n), 0.0) for k in range(n)]


print("[10] 外向きの単位ベクトルの和と、方向ごとの二乗和（z = 軸）")
shapes = {
    "正四面体": TETRA,
    "正八面体": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
    "立方体": [(x, y, z) for x in (1, -1) for y in (1, -1) for z in (1, -1)],
    "三角双錘": ring(3) + [(0, 0, 1), (0, 0, -1)],
    "五角双錘": ring(5) + [(0, 0, 1), (0, 0, -1)],
}
for name, pts in shapes.items():
    us = [unit(p) for p in pts]
    s = sqrt(sum(sum(u[k] for u in us)**2 for k in range(3)))
    xx, yy, zz = (sum(u[k]**2 for u in us) for k in range(3))
    print(f"  {name}: 頂点 {len(pts)}, 和 {s:.3f}, 軸 {zz:.3f}, 横 {xx:.3f} / {yy:.3f}")

print("[11] ダイヤモンドと立方晶 BN")
r_c, r_bn = 3.567 * sqrt(3) / 4, 3.6165 * sqrt(3) / 4
print(f"  距離 {r_c:.4f} / {r_bn:.4f} A（{(r_bn / r_c - 1) * 100:+.2f} %）")
print(f"  結合1本 {7.39 / 2:.2f} / {6.60 / 2:.2f} eV（{(6.60 / 7.39 - 1) * 100:+.1f} %）")
print(f"  体積弾性率 443 / 369〜400 GPa（{(369 / 443 - 1) * 100:+.0f} 〜 {(400 / 443 - 1) * 100:+.0f} %）")

print("[12] グラフェンの電子（速さ 1.0e6 m/s）")
v = 1.0e6
print(f"  光速の 1/{C / v:.0f}、速さで増える分 {0.5 * (v / C)**2 * 100:.5f} %")
print(f"  0.1 eV での見かけの重さ E/v^2 = {0.1 * (C / v)**2 / (M_E * 1e6):.4f} m_e")
print("すべての確認を通過")
