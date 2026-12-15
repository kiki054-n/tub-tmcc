"""docs/34 FF→BI のエネルギー配分の検証

1. 逆向きに回る2リング B, P の和が、軸上の単振動（F）だけになること
2. 結合した2つの振動（F の直線と BI の回転）で、量が位相 π で FF から BI へ移り切ること
3. 位相 π/2 で FF:B:P = 2:1:1 になること
"""
import numpy as np

# --- 1. B + P = 軸上の単振動 -------------------------------------------
r, w = 0.5, 1.0
t = np.linspace(0, 4 * np.pi, 2001)
B = np.stack([r * np.cos(w * t), r * np.sin(w * t)])
P = np.stack([r * np.cos(w * t), -r * np.sin(w * t)])
S = B + P
print("1. B+P")
print(f"   直交成分の最大値     = {np.abs(S[1]).max():.2e}  (0 なら回転は打ち消し合う)")
print(f"   軸成分の範囲         = {S[0].min():+.3f} .. {S[0].max():+.3f}  (r=1/2 で -1..+1)")
print(f"   角運動量 L_B + L_P   = {r*r*w + (-r*r*w):+.3f}")
print(f"   リング1本の一周       = {2*np.pi*r:.6f}  (π = {np.pi:.6f})")

# --- 2. 結合振動（共鳴）-------------------------------------------------
m = J = 1.0
k = d = 1.0          # k/m = d/J = ω² = 1
eps = 0.04           # FF と BI をつなぐ強さ
A = np.array([[k / m, eps / (2 * m)], [eps / (2 * J), d / J]])
vals, vecs = np.linalg.eig(A)
vals, vecs = vals.real, vecs.real
wp, wm = np.sqrt(vals.max()), np.sqrt(vals.min())
Omega = wp - wm


def state(tt):
    # 初期条件: z=1, θ=0, 速度0（量はすべて FF）
    c = np.linalg.solve(vecs, np.array([1.0, 0.0]))
    om = np.sqrt(vals)
    q = vecs @ (c * np.cos(om * tt))
    qd = vecs @ (-c * om * np.sin(om * tt))
    return q, qd


def energies(tt):
    (z, th), (zd, thd) = state(tt)
    eF = 0.5 * m * zd**2 + 0.5 * k * z**2
    eBI = 0.5 * J * thd**2 + 0.5 * d * th**2
    return eF, eBI


E0 = sum(energies(0.0))
print("\n2. 結合振動（共鳴 k/m = d/J）")
print(f"   Ω = ω+ − ω− = {Omega:.6f}")
for phase, label in [(0, "0"), (np.pi / 2, "π/2"), (np.pi, "π"), (2 * np.pi, "2π")]:
    tt = phase / Omega
    # 速い振動の1周期で平均をとる
    ts = tt + np.linspace(-np.pi, np.pi, 401) / ((wp + wm) / 2)
    eF = np.mean([energies(x)[0] for x in ts]) / E0
    eBI = np.mean([energies(x)[1] for x in ts]) / E0
    print(f"   Ωt = {label:>3}:  FF = {eF:.3f}  BI = {eBI:.3f}  "
          f"(B = P = {eBI/2:.3f})  式 cos²(Ωt/2) = {np.cos(phase/2)**2:.3f}")
