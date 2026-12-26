"""38. 質の数 Q = 2000 x A の検算と、周期律表のデータ作成

使い方:  pip install periodictable
         python3 38-quality-number-table.py           検算だけ
         python3 38-quality-number-table.py --write   表(HTML)のデータも書き直す
データ:  periodictable 2.1.0(核種の質量 AME2020、天然の割合 CIAAW)
"""
import json, re, sys
from pathlib import Path
import periodictable as pt

U = 931.49410242                      # MeV / u
H1 = pt.H[1].mass                     # 水素原子(質 2000)の質量
N1 = pt.n.mass
URANIUM = {234: 0.0054, 235: 0.7204, 238: 99.2742}   # ライブラリに割合が無いため補う
# 天然の割合が決まっていない元素の代表の質量数(元の周期律表の値)
REP = {43: 98, 61: 145, 84: 209, 85: 210, 86: 222, 87: 223, 88: 226, 89: 227,
       93: 237, 94: 244, 95: 243, 96: 247, 97: 247, 98: 251, 99: 252, 100: 257,
       101: 258, 102: 259, 103: 262, 104: 267, 105: 268, 106: 269, 107: 270,
       108: 269, 109: 278, 110: 281, 111: 281, 112: 285, 113: 286, 114: 289,
       115: 289, 116: 293, 117: 294, 118: 294}
ELEMS = [e for e in pt.elements if e.number > 0]


def natural(e):
    if e.number == 92:
        return dict(URANIUM)
    if e.number in REP:
        return {}
    return {A: e[A].abundance for A in e.isotopes if e[A].abundance > 0}


def released(Z, A):
    """同じ質の数の水素原子 A 個と比べ、外へ出た量 (MeV)"""
    return (A * H1 - pt.elements[Z][A].mass) * U


def quality(Z, A, e=500, p=1500, n=2000):
    return Z * (e + p) + (A - Z) * n


def build():
    out = {}
    for e in ELEMS:
        Z, nat = e.number, natural(e)
        A = max(nat, key=nat.get) if nat else REP[Z]
        shown = dict(nat)
        if Z == 1:
            shown[3] = 0              # 三重水素(天然の割合は微量)
        iso = [[a, round(x, 4), round(released(Z, a) / a, 3)] for a, x in sorted(shown.items())]
        if not iso:
            r = round(released(Z, A) / A, 3) if Z < 104 else None
            iso = [[A, None, r]]
        s = sum(nat.values())
        mean = round(sum(a * x for a, x in nat.items()) / s, 3) if nat else None
        out[Z] = dict(A=A, mean=mean, w=round(e.mass, 3) if nat else None, iso=iso)
    return out


def main():
    data = build()
    print("1. Q = 2000A は陽子の数によらないか")
    ok = all(quality(Z, d["A"]) == quality(Z, d["A"], 501, 1499) == 2000 * d["A"] for Z, d in data.items())
    print("   118 元素、500/1500 と 501/1499 の両方で一致:", ok)

    print("2. 水素の仲間(陽子はどれも 1)")
    for a in (1, 2, 3):
        print(f"   A={a} Q={2000*a}  放出量 {released(1, a):.3f} MeV")

    m = lambda s, a: getattr(pt, s)[a].mass
    print("3. 同じ質 8000、違うエネルギー")
    print(f"   水素 4 個 -> He4      {(4*H1-m('He',4))*U:.2f} MeV")
    print(f"   水素 4 個 -> 重水素 2 {(4*H1-2*m('H',2))*U:.2f} MeV")
    print(f"   重水素 2 個 -> He4    {(2*m('H',2)-m('He',4))*U:.2f} MeV")
    print(f"   (質 10000) D+T -> He4+n {(m('H',2)+m('H',3)-m('He',4)-N1)*U:.2f} MeV")

    print("4. 質 2000 あたりの放出量の順位(質量の測定・推定がある全核種)")
    rank = sorted(((released(e.number, a) / a, e.symbol, a) for e in ELEMS for a in e.isotopes
                   if e[a].mass > 0), reverse=True)[:4]
    for r, s, a in rank:
        print(f"   {s}-{a}  {r:.4f} MeV")

    print("5. 1 マスを同じ大きさの 2 マスに分けたときの質量(正 = 2 マスの方が軽い)")
    for Z, a in ((2, 4), (26, 56), (40, 90), (42, 98), (44, 102), (46, 102), (82, 208)):
        h = pt.elements[Z // 2]
        q = (pt.elements[Z][a].mass - 2 * h[a // 2].mass) * U
        print(f"   {pt.elements[Z].symbol}-{a} -> 2 {h.symbol}-{a//2}  {q:+.2f} MeV")

    print("6. 銅")
    print("  ", data[29], " 平均の質", round(2000 * data[29]["mean"]))
    print("   天然に質量数 64 を持つもの:",
          [f"{e.symbol}-64 {natural(e)[64]:.2f}%" for e in ELEMS if 64 in natural(e)])

    print("7. 元の表から A が変わる元素")
    old = [1,4,7,9,11,12,14,16,19,20,23,24,27,28,31,32,35,40,39,40,45,48,51,52,55,56,59,59,63,65,70,73,75,79,
           80,84,85,88,89,91,93,96,98,101,103,106,108,112,115,119,122,128,127,131,133,137,139,140,141,144,145,
           150,152,157,159,163,165,167,169,173,175,178,181,184,186,190,192,195,197,201,204,207,209]
    ch = [f"{pt.elements[z].symbol} {o}->{data[z]['A']}" for z, o in enumerate(old, 1) if data[z]["A"] != o]
    print("  ", len(ch), "元素:", ", ".join(ch))
    missing = [pt.elements[z].symbol for z, o in enumerate(old, 1) if data[z]["mean"] and o not in natural(pt.elements[z])]
    print("   元の A が天然に無かった元素:", ", ".join(missing))

    if "--write" in sys.argv:
        f = Path(__file__).resolve().parents[2] / "38-quality-number-definition/TTT-periodic-table.html"
        s = f.read_text(encoding="utf-8")
        js = json.dumps(data, separators=(",", ":"))
        s = re.sub(r"/\*DATA\*/.*?/\*END\*/", lambda _: f"/*DATA*/{js}/*END*/", s, flags=re.S)
        f.write_text(s, encoding="utf-8")


if __name__ == "__main__":
    main()
