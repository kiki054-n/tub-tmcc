"""第47章の検算。Python 3 標準ライブラリのみ。
入力: CODATA 2022 の静止エネルギー (MeV)、陽子の電荷半径 0.84075 fm、プランク長、プランクエネルギー。
膜の強さと圧力は陽子からの逆算で、予測ではない。"""
from itertools import combinations
from math import atan, isclose, log, pi

e, p = 0.51099895069, 938.27208943
r, lP, EP, PA = 0.84075, 1.616255e-20, 1.220890e22, 1.602176634e32   # fm, fm, MeV, Pa/(MeV/fm^3)
line = (p - 3*e)/750
V = 4/3*pi*r**3

print("== 1. 6F: テトラの6本の辺と、立方体の6つの面 ==")
tetra = [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
faces = [next((i, a[i]) for i in range(3) if a[i] == b[i]) for a, b in combinations(tetra, 2)]
print("辺が乗る面:", sorted(faces))
assert len(set(faces)) == 6

print("== 2. 4F と 2F ==")
print(f"125マス: 粒子 {4*125}, 境界 {2*125}, 合計 {6*125}")
assert 4*125 + 2*125 == 750

print("== 3. 釣り合い: 粒子 A/r と、膜（面積）または圧力（体積） ==")
def ratio(k):
    """E = 1/r + b r^k の極小での 粒子:境界。b を変えても比は k だけで決まる。"""
    out = []
    for b in (0.1, 1.0, 7.0):
        x = (1/(k*b))**(1/(k+1))
        out.append((1/x)/(b*x**k))
    assert max(out) - min(out) < 1e-9
    return out[0]
print(f"膜 {ratio(2):.3f} : 1; 体積への圧力 {ratio(3):.3f} : 1; 4F:2F = {4/2:.0f} : 1")
assert isclose(ratio(2), 2) and isclose(ratio(3), 3)
Ep, Eb = 500*line, 250*line
sigma = Eb/(4*pi*r**2)
P = 2*sigma/r
print(f"粒子 {Ep:.1f} MeV, 境界 {Eb:.1f} MeV, 膜の強さ {sigma:.2f} MeV/fm^2, 中の圧力 {P:.1f} MeV/fm^3 = {P*PA:.2e} Pa")
assert isclose(P, Ep/(3*V))

print("== 4. 一定の圧力で縮めた場合 ==")
need, const = 750*line/(3*V), 750*line/(124*V)
print(f"止まる所の圧力は、釣り合いに必要な値の 1/{need/const:.1f}")

print("== 5. プランク長との比 ==")
side = V**(1/3)/5
print(f"陽子の半径/プランク長 {r/lP:.3e}; プランクエネルギー/陽子 {EP/p:.3e}; 2つの比 {(r/lP)/(EP/p):.3f}")
print("同じ倍率のくり返しで必要な回数:", {k: round(log(side/lP)/log(k), 2) for k in (2, 3, 5, 6)})

print("== 6. 無限平面と球 ==")
# 平面の点 t (0..無限大) は、半径1の球で極からの角 2*atan(t) に移る
for t in (0, 1, 1e3, 1e9):
    print(f"t={t:g}: 極からの長さ {2*atan(t):.6f}")
assert isclose(2*atan(1e12), pi) and isclose(2*atan(3) + 2*atan(1/3), pi)
print(f"極から極まで {pi:.6f}（半径1）; r と 1/r は球の上で上下対称、入れ替えて動かないのは r=1")
print("== 7. 125個目のテトラと、段7 ==")
for q in (164, 486, 496, 500):
    print(f"粒子 {q}: テトラ {q/4:g}")
stage = {k: 2*3**(k-1) for k in range(1, 8)}
new = stage[7] - stage[6]
fill = 500 - stage[6]
out = new - fill
print(f"段6 {stage[6]}, 段7 {stage[7]}, 増える数 {new}; 不足 {fill}, 外へ {out}, 境界250を引いて {out-250}")
print(f"5x5x5 の外側で 7x7x7 までのマス {7**3-5**3}; 境界250との差 {250-(7**3-5**3)}")
print(f"124テトラ {124*16} 要素 + 125個目 {16} = {125*16}; ヘリウム {4*125*16}")
assert (fill, out, out-250, 125*16) == (14, 958, 708, 2000)
print("検算終了。物理仮説は未検証。")
