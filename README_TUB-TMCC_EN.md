# TUB-TMCC

**TTT Unified Bonding / Three-Field Matter Chemical Composition**

> An applied framework of Tri-Tetra Theory (TTT) that describes chemical bonding, material states, and compositional design through the three elements of Mass, Energy/Field, and Relation.

---

## Overview

This repository manages theoretical drafts and verification records for extending the geometric principles of Tri-Tetra Theory (TTT) into chemical bonding, material states, and compositional design.

Conventional chemical bonding theory classifies bonds by phenomenon: covalent, ionic, metallic, hydrogen, etc. This theory describes all bonds uniformly through **three elements: Mass (M), Energy/Field (E), and Relation (R)**, and through the positional relationship between the **center of mass (Cm)** and the **center of energy (Ce)**.

---

## Core Principles

### Three-Element Law of Universal Gravitation

```
F_total = (G_M·M₁M + G_E·E₁E₂ + G_ME·(M₁E₂ + M₂E₁)) / r² + G_R·(E₁+E₂)/r³ · f(θ,φ)
```

- **F_M**: Mass gravitation — binding between element counts
- **F_E**: Energy gravitation — binding between lattice-line energies
- **F_ME**: Cross gravitation — binding between mass and energy
- **F_R**: Relation term — phase- and angle-dependent correction

### Definition of Mass and Energy

```
m = M + ΔM

M: Mass (element count). Invariant.
ΔM: Energy (accumulation of lattice-line energy). Variable.
```

### Dual Centers

- **Cm (center of mass)**: Center of gravity of the element-count distribution
- **Ce (center of energy)**: Center of gravity of the lattice-line energy distribution
- **Displacement d = |Cm - Ce|**

### Types of Bonds

| Bond Type | d/r | Dominant Force | Examples |
|-----------|-----|---------------|----------|
| Covalent | ~0 | F_M + F_E | H-H, C-C |
| Ionic | >0 | F_ME | Li-F, Na-Cl |
| Metallic | ~0 | F_E (collective resonance) | Cu, Al |
| Hydrogen | >0 | F_R | H₂O, NH₃ |
| van der Waals | >>0 | F_R (weak) | He, Ne |

---

## Repository Structure

### Theoretical Documents

| File | Content |
|------|---------|
| `01-docs-three-field-gravity-equation.md` | Three-Element Law of Universal Gravitation (draft v0.1) |
| `01-docs-three-field-gravity-equation-v0.2.md` | Three-Element Law (draft v0.2: gravity as total mass, electric force as dipole F, Planck units, verification 2026-11-07) |
| `02-docs-mass-ratio-decimal-draft.md` | Origin of the fractional part of mass ratio 1836 |

### Verification & Calculation Records

| File | Content |
|------|---------|
| `03-verify-electron-force-determines-distance.md` | Electron force determines distance (comparison of hydrogen, molecules, helium) |
| `04-materials-temperature-vibration.md` | Temperature vibration and distance change (thermal expansion, ice volume expansion) |

### Material States & Phases

| File | Content |
|------|---------|
| `05-materials-three-phases.md` | Three phases of matter: solid, liquid, gas (balance of three forces) |
| `06-materials-plasma-fourth-phase.md` | Plasma (fourth phase) as separation of three fields |
| `07-materials-lines-lattices-phases.md` | Lines and lattices: Period 2, three layers, four states of water, C and BN, perovskite, nickel oxide superconductors (verification 2026-11-07) |

### Repository Structure

| File | Content |
|------|---------|
| `00-TUB-TMCC-directory-structure.md` | Recommended directory structure, file naming conventions, templates |

---

## Key Numerical Results

### Hydrogen Atom

```
Energy gravitation F_E of electron is dominant
Binding energy: calculated 13.6 eV = measured 13.6 eV (match)
```

### Hydrogen Molecule H-H

```
Covalent bond: d ≈ 0 (Cm and Ce overlap)
Bond distance: calculated 0.74 Å = measured 0.74 Å (match)
Binding energy: calculated 4.52 eV = measured 4.52 eV (match)
```

### Helium Atom

```
Inter-electron repulsion is dominant → no bonding (He₂ is unstable)
Atomic radius: calculated 0.31 Å ≈ measured value (match)
```

### Copper Thermal Expansion

```
300K → 1000K: volume change rate +1%
Matches measured value (thermal expansion coefficient 16.5×10⁻⁶/K)
```

### Ice Volume Expansion

```
Water → ice: volume +9.1%
Explained by symmetry change of Ce (spherical → tetrahedral)
```

---

## Open Problems

1. **First-principles derivation of constants**: G_M, G_E, G_ME, G_R, α_E, β, f(θ,φ)
2. **Fractional part of mass ratio 1836**: precise derivation of 0.152673
3. **Scale dependence of G_E at nuclear scale**
4. **Bond-type-specific derivation of temperature conversion coefficient α**
5. **Compositional design simulation for superconducting materials**

---

## License

**CC BY-NC-SA 4.0**

All files in this repository may be shared and modified under the conditions of Attribution, NonCommercial, and ShareAlike.

Commercial use is prohibited.

See LICENSE or Creative Commons for details.

---

## Author

**川上真潔（Kawakami Naoyuki）**
- ORCID: 0009-0009-2972-6511
- Company: 友朋共生（Yūhō Kyōsei / Friends and Peers, Living Together）

---

## Contribution Guidelines

```
1. File names follow the format "number-category-content.md"
2. Each MD file must begin with a title and date
3. Numerical calculations must be recorded with Python scripts
4. Each file must include an "Unresolved / Next Steps" section
5. "If we all fix it together, that is good"
```

---

> Draft stage. Verification of equations, Python-script-based demonstration, and experimental data cross-checking are ongoing.
> Whether this theory is correct can only be determined through collective verification.
