# CODATA 2018 masses in MeV
me=0.51099895000; mp=938.27208816; mn=939.56542052
u=931.49410242
# atomic masses (u) AME2020
mH=1.00782503223; mD=2.01410177812; mHe=4.00260325413
H=mH*u; D=mD*u; He=mHe*u
md_nuc = D - me   # deuteron (ignoring 13.6eV)
mhe_nuc= He - 2*me
rows=[("電子 e",500,me),("陽子 p",1500,mp),("中性子 n",2000,mn),
("水素原子 H",2000,H),("重水素原子 D",4000,D),("ヘリウム原子 He-4",8000,He),("ヘリウム核",7000,mhe_nuc)]
for n,q,m in rows: print(f"{n}\t質{q}\t{m:.6f} MeV\t質あたり {m/q*1000:.4f} keV")
print("n-H (同じ質2000) =", (mn-H)*1000, "keV")
print("p+e-H =", (mp+me-H)*1e6, "eV")
print("p/e mass", mp/me, " 質比", 1500/500)
print("D: p+n+e-D =", mp+mn+me-D, "MeV")
print("He: 2p+2n+2e-He =", 2*mp+2*mn+2*me-He, "MeV")
print("He 質: 2*1500+2*2000+2*500 =", 2*1500+2*2000+2*500)
