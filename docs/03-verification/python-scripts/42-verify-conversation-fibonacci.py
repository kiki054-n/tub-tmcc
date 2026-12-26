"""docs/42 の検算。標準ライブラリだけで動く。"""
from itertools import product
from math import sqrt, log, isclose, pi, cos, sin

print("[1] 第40章の換算と、F線の数え方")
R = 1836.152673426
for lines, note in ((750, "第40章の割当"), (2250, "質500に750本と同じ数え方")):
    ratio = (R - 3) * 500 / lines
    print(f"  陽子のF線 {lines} 本（{note}）: eps_F/eps_0 = {ratio:.3f}")
share = 1 - 3 / R
print(f"  F線の寄与 = {share*100:.2f} %（どちらの本数でも同じ。Rから決まる）")

print("[2] UM=1：境界での符号")
for U in (2, 1, 0.5):
    M = 1 / U
    assert isclose(U * M, 1) and isclose(log(U), -log(M), abs_tol=1e-15)
    print(f"  U={U:<4} M={M:<4} log U={log(U):+.4f} log M={-log(U)+0:+.4f} 相乗平均={sqrt(U*M):.0f}")

print("[3] 3x3x3：中心からのベクトル")
# 軸: (どこで U/境界/M, いつ 過去/現在/未来, 判定 真/わからない/偽) = (-1, 0, +1)
cells = list(product((-1, 0, 1), repeat=3))
vsum = lambda cs: tuple(sum(c[i] for c in cs) for i in range(3))
norm = lambda c: sqrt(sum(x * x for x in c))
for k, name in ((1, "面"), (2, "辺"), (3, "角")):
    g = [c for c in cells if sum(map(abs, c)) == k]
    print(f"  {name}の方向 {len(g):>2} 本  総和 {vsum(g)}")
self_paired = [c for c in cells if tuple(-x for x in c) == c]
print(f"  全体 {len(cells)} マス  総和 {vsum(cells)}  反対と自分が同じマス {self_paired}")
print(f"  長さの合計 = {sum(map(norm, cells)):.3f}")
assert vsum(cells) == (0, 0, 0) and self_paired == [(0, 0, 0)]
a = [c for c in cells if not (c[1] == 1 and c[2] != 0)]
b = [c for c in a if not (c[1] == -1 and c[2] == 0)]
print(f"  未来の真・偽を抜く   {len(a)} マス  総和 {vsum(a)}")
print(f"  過去の不明も抜く     {len(b)} マス  総和 {vsum(b)}")
assert vsum(a) == (0, -6, 0) and vsum(b) == (0, -3, 0)

print("[4] 傾き3を一周回す")
def turn(perp, along, n=360):
    s = [0.0, 0.0, 0.0]
    for k in range(n):
        t = 2 * pi * k / n
        s[0] += perp * cos(t) / n; s[1] += perp * sin(t) / n; s[2] += along / n
    return tuple(round(x, 9) + 0.0 for x in s)
print("  軸が直角:", turn(3, 0), " 軸が直角でない（45度）:", turn(3 / sqrt(2), 3 / sqrt(2)))

print("[5] 問いの増え方（開いた=わからない N、閉じた=わかった M）")
def grow(rule, n=10):
    M, N, out = 0, 1, []
    for _ in range(n):
        out.append(M + N)
        M, N = M + N, (M if rule == "all" else 1)
    return out
fib = grow("all"); lin = grow("last")
print("  すべての答えが次の問いを生む :", fib, f" 比 -> {fib[-1]/fib[-2]:.4f}")
print("  最後の答えだけが問いを生む   :", lin)
assert all(fib[i] == fib[i-1] + fib[i-2] for i in range(2, len(fib)))
print("すべての検算が通った")
