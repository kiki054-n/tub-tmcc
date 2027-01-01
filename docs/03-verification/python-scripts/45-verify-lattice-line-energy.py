"""第45章の検算。Python 3 標準ライブラリのみ。
入力: 第43章と同じ CODATA 2022 の静止エネルギー (MeV)。重水素核は 1875.612945 MeV、陽子の電荷半径は 0.8409 fm。
ここで出る格子線1本の値は陽子の質量からの逆算（校正）であり、予測ではない。"""
from math import isclose, pi, sqrt

e, p, n, alpha, d = 0.51099895069, 938.27208943, 939.56542194, 3727.3794118, 1875.612945
eps0 = e / 500
R_p, R_n, R_a = p - 1500*eps0, n - 2000*eps0, alpha - 7000*eps0

print("== 1. 格子線1本の値（数え方ごと） ==")
u = R_p / 750
for name, v in (("陽子: (質量 - 電子3個分)/750", u), ("中性子: (質量 - 電子4個分)/750", R_n/750),
                ("陽子: 質量そのまま/750", p/750), ("中性子: 1000本とする", R_n/1000)):
    print(f"{name}: {v:.6f} MeV = {v/e:.6f} m_e")
assert isclose(u, 1.248985, abs_tol=1e-6)

print("== 2. 1本を陽子の値に固定したときの中性子 ==")
beta = n - p - e
for L in (1000, 751, 750):
    pred = 2000*eps0 + L*u
    print(f"{L}本: {pred:.3f} MeV, 実測との差 {pred-n:+.3f} MeV")
# 750本のとき、差は定義からβ崩壊のエネルギーに等しい（恒等式）
assert isclose(n - (2000*eps0 + 750*u), beta, abs_tol=1e-9)
extra = beta / 750
print(f"上乗せ: {extra*1e3:.4f} keV/本, 質1要素 {eps0*1e3:.4f} keV, 比 {extra/eps0:.4f}")

print("== 3. 核の結合（中性子も750本） ==")
B_d, B_a = p + n - d, 2*p + 2*n - alpha
print(f"重水素 {B_d:.4f} MeV, {B_d/1500*1e3:.3f} keV/本; ヘリウム4 {B_a:.4f} MeV, {B_a/3000*1e3:.3f} keV/本; 比 {(B_a/3000)/(B_d/1500):.2f}")

print("== 4. 750 x sqrt(6) の候補 ==")
for name, v in (("750*sqrt6", 750*sqrt(6)), ("3+750*sqrt6", 3+750*sqrt(6)), ("500*sqrt6", 500*sqrt(6))):
    print(f"{name} = {v:.3f} m_e, 陽子との差 {100*(v/(p/e)-1):+.3f}%")

print("== 5. 圧力 ==")
V, PA = 4/3*pi*0.8409**3, 1.602176634e32
print(f"体積 {V:.3f} fm^3; 750本のエネルギー/体積 = {R_p/V*PA:.3e} Pa")
P = R_p / (124*V)
print(f"一定の外圧で 125V -> V と縮める仕事が750本分: {P:.3f} MeV/fm^3 = {P*PA:.3e} Pa")
print("検算終了。物理仮説は未検証。")
