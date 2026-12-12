# Carbon allotropes: amount released per atom and per unit quality (carbon atom quality 24000)
u=931.49410242
m_atom = 12.0*u*1e6          # eV, free C-12 atom
q = 24000            # 6 p x1500 + 6 n x2000 + 6 e x500
# cohesive energies (eV/atom, relative to free ground-state atoms, 0 K)
graphite = 7.371             # 711.2 kJ/mol
diamond  = graphite - 0.0196 # diamond less stable by 1.895 kJ/mol
graphene_lo, graphene_hi = graphite-0.065, graphite-0.039   # minus interlayer binding 39-65 meV/atom
rows=[("graphite (sp2, 3 sigma + 1 pi free)",graphite,3,1),
      ("diamond  (sp3, 4 sigma, 0 free)",diamond,4,0),
      ("graphene (sp2, 3 sigma + 1 pi free)",(graphene_lo+graphene_hi)/2,3,1)]
print(f"free C atom: mass {m_atom/1e6:.4f} MeV, quality {q}, per quality {m_atom/q/1e3:.6f} keV")
print("form                                   E_coh[eV/atom]  released per quality[meV]  relative mass decrease  bonds/atom")
for n,E,s,f in rows:
    print(f"{n:38s} {E:8.4f}       {E/q*1e3:8.5f}                 {E/m_atom:.3e}            {s/2:.1f}")
print(f"\ngraphene range from interlayer binding 39-65 meV/atom: {graphene_lo:.3f} - {graphene_hi:.3f} eV/atom")
print(f"graphite - diamond = {graphite-diamond:.4f} eV/atom = {(graphite-diamond)/q*1e6:.3f} micro-eV per quality")
print(f"energy per bond: diamond {diamond/2:.3f} eV (2 bonds/atom), graphite in-plane {graphite/1.5:.3f} eV (1.5 bonds/atom, sigma+pi)")
