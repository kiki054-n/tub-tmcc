"""docs/32 全探索：ヒッグス÷核子 と 電子の器 を、docs/14 §5.1 の固定語彙で書ける式がいくつあるか。
docs/14 §5.2 と同じく、式の形を先に固定し、語彙から独立に選ぶ全組合せを調べる。"""
import math
from fractions import Fraction
from itertools import product

V = [2, 4, 5, 6, 7, 8, 9, 12, 20, 108, 125, 128, 137]  # docs/14 §5.1 の固定語彙（13語）
mH, dH = 125.20, 0.11                                  # PDG 2024 (GeV)
mp, mn = 0.93827208943, 0.93956542194                  # CODATA 2022 (GeV)
targets = {"陽子": mp, "中性子": mn, "核子の平均": (mp + mn) / 2}

print("== 検証A：ヒッグス÷核子 = a^3 × (1 + b/(c·d))、a,b,c,d ∈ 語彙13語（13^4 = 28561 通り）==")
vals = {}
for a, b, c, d in product(V, repeat=4):
    vals[(a, b, c, d)] = Fraction(a**3) * (1 + Fraction(b, c * d))
for name, m in targets.items():
    t = mH / m; s = t * dH / mH
    for k in (1, 2):
        hits = [(key, v) for key, v in vals.items() if abs(float(v) - t) <= k * s]
        distinct = sorted({v for _, v in hits})
        print(f"  {name}: 目標 {t:.3f} ± {s:.3f}  {k}σ 以内 {len(hits)} 件（異なる値 {len(distinct)} 個）")
        if k == 1:
            for v in distinct:
                ex = [key for key, w in hits if w == v]
                print(f"     {float(v):.4f} = {v}  例 a,b,c,d = {ex[:3]}{' …' if len(ex) > 3 else ''}（{len(ex)} 通り）")
# a = 5（125 = 5^3）に固定した場合
print("  a = 5 に固定した場合（13^3 = 2197 通り）:")
for name, m in targets.items():
    t = mH / m; s = t * dH / mH
    hits = {v for (a, b, c, d), v in vals.items() if a == 5 and abs(float(v) - t) <= s}
    print(f"    {name}: 1σ 以内の異なる値 {len(hits)} 個 → {[str(v) for v in sorted(hits)]}")

print("\n== 検証B：電子の器 A(e) = ((501 + b/(c·d))/3)^10 × √2、b,c,d ∈ 語彙13語（2197 通り）==")
hbar, c0, G = 1.054571817e-34, 299792458, 6.67430e-11
me = 9.1093837139e-31
Ae = math.sqrt(hbar * c0 / G) / me
rel = 0.5 * 0.00015 / 6.6743
for k in (1, 2, 5):
    hits = {}
    for b, c, d in product(V, repeat=3):
        x = Fraction(b, c * d)
        v = ((501 + float(x)) / 3) ** 10 * math.sqrt(2)
        if abs(v - Ae) / Ae <= k * rel:
            hits.setdefault(x, []).append((b, c, d))
    print(f"  {k}σ（G の不確かさ）以内：異なる値 {len(hits)} 個")
    for x, ex in sorted(hits.items()):
        print(f"     501 + {x} （= {float(x):.5f}）例 b,c,d = {ex[:4]}{' …' if len(ex) > 4 else ''}（{len(ex)} 通り）")
