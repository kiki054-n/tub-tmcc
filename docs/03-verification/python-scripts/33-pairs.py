# Pair of forces per element: I (release an electron) and A (take an electron), H..Ne
# Values in eV (NIST ASD ionization energies; electron affinities, unbound anions set to 0)
els = [("H",13.598,0.754),("He",24.587,0.0),("Li",5.392,0.618),("Be",9.323,0.0),
       ("B",8.298,0.280),("C",11.260,1.262),("N",14.534,0.0),("O",13.618,1.461),
       ("F",17.423,3.401),("Ne",21.565,0.0)]
print("el   I      A     (I+A)/2  (I-A)/2")
for e,I,A in els:
    print(f"{e:3s} {I:6.3f} {A:6.3f}  {(I+A)/2:6.3f}   {(I-A)/2:6.3f}")
# Isotopes of hydrogen: ionization energy depends on nuclear mass through the reduced mass
me=0.51099895; mp=938.27208816; md=1875.61294; mt=2808.92113
R=13.605693
print("\nisotope  I = R/(1+m_e/M) [eV]")
for n,M in (("H",mp),("D",md),("T",mt)):
    print(f"{n}  {R/(1+me/M):.6f}")
