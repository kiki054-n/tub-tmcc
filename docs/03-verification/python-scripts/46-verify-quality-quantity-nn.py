"""第46章の検算。Python 3 標準ライブラリのみ。
入力: CODATA 2022 の静止エネルギー (MeV)、陽子の電荷半径 0.84075 fm、中性子の平均二乗電荷半径 -0.1155 fm^2 (PDG)。
質量の内訳は測定値を分けたもの（恒等式）で、予測ではない。"""
from math import cos, isclose, pi, sqrt

e, p, n, mu = 0.51099895069, 938.27208943, 939.56542194, 105.6583755
h, hbar, c, q = 6.62607015e-34, 1.054571817e-34, 299792458.0, 1.602176634e-19
hbarc = hbar*c/q*1e9            # MeV fm
r_p, r2_n = 0.84075, -0.1155

print("== 1. 750本の出どころ ==")
for k in range(1, 6):
    parts, cells = 2*3**(k-1), k**3
    print(f"段{k}: 粒子 {parts}, マス {cells}, {'はみ出す' if parts > cells else '収まる'}")
assert [k for k in range(1, 6) if 2*3**(k-1) > k**3] == [1, 5]
assert 125*6 == 750

print("== 2. 中性子 2000 の数え方 ==")
outer, core, film = 124*4*4, 1*4*3, 4
O = 124*4*3 + 4*2 + 3
PI = 124*4*1 + 4*1 + 1
print(f"外側 {outer} + 中心 {core} + 膜 {film} = {outer+core+film}; O {O}, pi {PI}")
assert outer + core + film == 2000 == O + PI
assert 125*4*3 == 1500 and 124*4 + film == 500
print(f"膜2枚に1つずつなら {outer+core+2*film}（2000と合わない）")

print("== 3. 質量の内訳（MeV） ==")
eps = e/500
line = (p - 1500*eps)/750
beta = n - p - e
print(f"質1要素 {eps*1e3:.6f} keV; 格子線1本 {line:.6f}; 750本 {750*line:.3f}")
print(f"中性子 = {750*line:.3f} + {2000*eps:.3f} + {beta:.3f} = {750*line+2000*eps+beta:.3f}")
assert isclose(750*line + 2000*eps + beta, n, abs_tol=1e-9)   # 恒等式
print(f"Oだけが量をためる場合の格子線1本 {(p-1000*eps)/750:.6f}（電子500をすべてOとした近似）")

print("== 4. 水素: 運動エネルギー x ひとめぐりの時間 ==")
a0, v = 5.29177210544e-11, 7.2973525643e-3*c
m = e*1e6*q/c**2
K, T = m*v**2/2, 2*pi*a0/v
print(f"{K/q:.3f} eV x {T:.3e} s = {K*T:.3e} J s; h との比 {K*T/h:.6f}")
assert isclose(K*T/h, 0.5, rel_tol=1e-6)
red = lambda m1: m1*p/(m1+p)
print(f"ミュー粒子に替えたときの広がり 1/{red(mu)/red(e):.1f}")

print("== 5. 電子: エネルギー x 1周の時間 = h ==")
t = h/(e*1e6*q)
print(f"時間 {t:.3e} s, 長さ {c*t*1e15:.1f} fm, 円の半径 {hbarc/e:.1f} fm")
print(f"半径 {5*0.84:.1f} fm なら {hbarc/(5*0.84):.1f} MeV; 半径 0.84 fm なら {hbarc/0.84:.0f} MeV")

print("== 6. 中性子の中の - の広がり ==")
r_minus = sqrt(r_p**2 - r2_n)
print(f"+の広がりを単独の陽子と同じとすると {r_minus:.3f} fm; 差 {r_minus-r_p:.3f} fm")

print("== 7. O1個が -1/500 の電気を持つ場合 ==")
print(f"496個で {-496/500:.3f}; 中性子に残る電気 {1-496/500:+.3f}")

print("== 8. 2本のFの関係と CHSH ==")
def chsh(E):
    a, a2, b, b2 = 0, pi/2, pi/4, -pi/4
    return abs(E(a-b) + E(a-b2) + E(a2-b) - E(a2-b2))
S_cos, S_lin = chsh(lambda x: -cos(x)), chsh(lambda x: -1 + 2*abs(x)/pi)
print(f"余弦で決まる {S_cos:.4f}; 角度に比例 {S_lin:.4f}")
assert isclose(S_cos, 2*sqrt(2)) and isclose(S_lin, 2)
print("検算終了。物理仮説は未検証。")
