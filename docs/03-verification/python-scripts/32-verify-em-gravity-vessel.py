"""docs/32 電磁力と重力の比：元の文書の検算と、器の効果を粒子ごとに掛け合わせる組み直しの検証。
定数は CODATA 2018 推奨値。"""
import math

hbar = 1.054571817e-34   # J s
c = 2.99792458e8         # m/s
G = 6.67430e-11          # m^3 kg^-1 s^-2
k = 8.9875517923e9       # N m^2 C^-2
e = 1.602176634e-19      # C
me = 9.1093837015e-31    # kg
mp = 1.67262192369e-27   # kg
alpha = 1 / 137.035999084

def check(name, ok):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")
    return ok

print("== 観測値（クーロン力 / 万有引力、距離によらない）==")
obs = {
    "e-p": k * e**2 / (G * me * mp),
    "p-p": k * e**2 / (G * mp * mp),
    "e-e": k * e**2 / (G * me * me),
}
for n, v in obs.items():
    print(f"  {n}: {v:.4e}")
print(f"  (e-p)/(p-p) = {obs['e-p']/obs['p-p']:.6f}   m_p/m_e = {mp/me:.6f}")

print("\n== 元の文書のモデル ==")
pe = math.pi / math.e
old_ep = 3500**11 * pe
old_pp = 3500**8 * 500**3 * pe
print(f"  3500^11 x pi/e         = {old_ep:.4e}  (文書の記載 1.4e39)")
print(f"  3500^8 x 500^3 x pi/e  = {old_pp:.4e}  (文書の記載 4.9e36)")
print(f"  観測比 e-p: {old_ep/obs['e-p']:.3f}   p-p: {old_pp/obs['p-p']:.3f}")
print(f"  (e-p)/(p-p) = {old_ep/old_pp:.1f}  (= 7^3 = 343)")
print(f"  参考：指数を10にすると 3500^10 x pi/e = {3500**10*pe:.4e}")
check("元モデルの (e-p)/(p-p) が m_p/m_e に一致する", abs(old_ep/old_pp - mp/me) / (mp/me) < 1e-3)

print("\n== 組み直し：電磁力/重力 = alpha x A(a) x A(b)、A(x) = m_P/m_x = lambda_bar_x / l_P ==")
mP = math.sqrt(hbar * c / G)
lP = math.sqrt(hbar * G / c**3)
A = {"e": mP / me, "p": mP / mp}
lam = {"e": hbar / (me * c), "p": hbar / (mp * c)}
for x in "ep":
    print(f"  A({x}) = m_P/m_{x} = {A[x]:.6e}   lambda_bar_{x}/l_P = {lam[x]/lP:.6e}")
new = {"e-p": alpha*A['e']*A['p'], "p-p": alpha*A['p']**2, "e-e": alpha*A['e']**2}
ok = True
for n in new:
    print(f"  {n}: {new[n]:.4e}  観測 {obs[n]:.4e}")
    ok &= check(f"組み直しの {n} が観測値に一致（相対誤差 1e-9 以内）", abs(new[n]-obs[n])/obs[n] < 1e-9)
ok &= check("A(e)/A(p) = m_p/m_e", abs(A['e']/A['p'] - mp/me)/(mp/me) < 1e-12)
ok &= check("m_P/m = lambda_bar/l_P（同じ値）", all(abs(A[x] - lam[x]/lP)/A[x] < 1e-12 for x in "ep"))
print(f"\n  要素数の比 陽子1500/電子500 = {1500/500:.1f}  （A(e)/A(p) = 1836.15 には届かない）")
print("\n注意：組み直しは標準物理学の恒等式の書き換えであり、TTT からの導出ではない。")
print("残る目標：alpha（1/137.036）、m_p/m_e（1836.15…）、A(e) = 2.389e22 の3つ。")

print("\n== 追記（2026-12-01 22:17〜22:36）：A(e) = (501/3)^10 x sqrt2 ==")
import numpy as np
V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)  # 立方体に内接する正四面体
O = V.mean(0)
M1, M2 = (V[0] + V[1]) / 2, (V[0] + V[2]) / 2  # 頂点を1つ共有する2辺の中点
leg1, leg2 = np.linalg.norm(M1 - O), np.linalg.norm(M2 - O)
ang = math.degrees(math.acos((M1 - O) @ (M2 - O) / (leg1 * leg2)))
hyp = np.linalg.norm(M1 - M2)
print(f"  中心 O = {O}, 辺の中点 M1 = {M1}, M2 = {M2}")
print(f"  OM1 = {leg1:.6f}, OM2 = {leg2:.6f}, 角 M1-O-M2 = {ang:.6f} 度, 斜辺 M1M2 = {hyp:.6f}")
check("中心点と2辺の中点で直角二等辺三角形（斜辺/等辺 = sqrt2）", abs(ang - 90) < 1e-9 and abs(leg1 - leg2) < 1e-12 and abs(hyp / leg1 - math.sqrt(2)) < 1e-12)
mids = {tuple((V[i] + V[j]) / 2) for i in range(4) for j in range(i + 1, 4)}
check("6本の辺の中点が ±X・±Y・±Z（正八面体の頂点）", mids == {(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)})
side = 501 / 3
for n in (9, 10, 11):
    print(f"  (501/3)^{n} = {side**n:.4e}   A(e)/それ = {A['e']/side**n:.4f}")
val = side**10 * math.sqrt(2)
rel = (val - A['e']) / A['e']
print(f"  (501/3)^10 x sqrt2 = {val:.6e}   A(e) = {A['e']:.6e}   差 = {rel*100:+.3f} %")
need = (A['e'] / math.sqrt(2)) ** 0.1
print(f"  差なしに必要な1次元あたりの数 = {need:.5f}（要素数にして {3*need:.4f}）")
print(f"  参考：G の相対不確かさ {0.00015/6.6743:.2e} → A(e) の相対不確かさ 約 {0.5*0.00015/6.6743:.1e}")
check("(501/3)^10 x sqrt2 が A(e) に 1% 以内で一致", abs(rel) < 0.01)
check("(501/3)^10 x sqrt2 が A(e) に G の不確かさ以内で一致", abs(rel) < 0.5 * 0.00015 / 6.6743)

print("\n== 追記（2026-12-02 02:36）：電子の残り 0.133% と、分けた OπO の O が持ち込む量 ==")
rel_unc = 0.5 * 0.00015 / 6.6743
N_need = 3 * (A['e'] / math.sqrt(2)) ** 0.1
dN = N_need * rel_unc / 10
print(f"  必要な要素数 N = {N_need:.5f} ± {dN:.5f}（G の不確かさから）")
print(f"  501 からの超過 = {N_need-501:.5f} ± {dN:.5f}（O 1つが 1 + この量を持ち込む）")
for name, x in (("1/14", 1/14), ("1/15", 1/15), ("1/16", 1/16)):
    v = ((501 + x) / 3) ** 10 * math.sqrt(2)
    r = (v - A['e']) / A['e']
    print(f"  O = 1 + {name}: ((501+{name})/3)^10 x sqrt2 = {v:.6e}  差 {r:+.2e}")
check("O = 1 + 1/15 で A(e) に G の不確かさ以内で一致（ただし 1/15 は値を見てから選んだ候補）",
      abs(((501 + 1/15) / 3) ** 10 * math.sqrt(2) - A['e']) / A['e'] < rel_unc)

print("\n== 追記（2026-12-04）：同じ形 (N/3)^10 x sqrt2 を他の粒子へ ==")
print(f"  N を 501 -> 502 にしたときの変化倍率 = {(502/501)**10:.4f}（どの目標も最寄り整数で約1%以内に入る）")
m_e_kg = 9.1093837015e-31
m_P_kg = 2.176434e-8
ratios = (("電子", 1.0), ("ミュー粒子", 206.7682830), ("タウ粒子", 3477.23),
          ("陽子", 1836.15267343), ("中性子", 1838.68366173))
for name, r in ratios:
    Ax = m_P_kg / (m_e_kg * r)
    Nx = 3 * (Ax / math.sqrt(2)) ** 0.1
    print(f"  {name}: A = {Ax:.4e}  必要な N = {Nx:.4f} ± {Nx*rel_unc/10:.4f}")
Nmu = 3 * (m_P_kg / (m_e_kg * 206.7682830) / math.sqrt(2)) ** 0.1
check("ミュー粒子の必要な N が 294 に G の不確かさ（2σ）以内で一致（形は電子を見て決めたもの）",
      abs(Nmu - 294) < 2 * Nmu * rel_unc / 10)
print(f"  294 = 6 x 7^2 = {6*7**2}")
