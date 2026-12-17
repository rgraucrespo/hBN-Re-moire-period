# DFT data for the moiré periodicity of h-BN/Re(0001)

Data and scripts supporting the article

> M. Dene, I. Carrillo-Berdugo, B. Sarpi, R. A. Bennett and R. Grau-Crespo,
> *Strain vs chemisorption: interplay of factors determining the moiré periodicity of h-BN/Re(0001)*,
> *ChemRxiv* (2026), DOI to be added; submitted to *Nanoscale*.

The repository holds the total energies and input parameters of all density functional theory (DFT) calculations
in the article, the relaxed structures, and a script that computes the interface energies of Table 1 from them.

## Contents

| Folder | Contents |
|---|---|
| `data/energies.csv` | Final energy of every calculation (89 entries), one row each: free energy `F_eV` (VASP TOTEN) and `E0_eV` (energy extrapolated to σ → 0), composition, k-point mesh and state (relaxed or single point). Interface energies use `F_eV`. |
| `data/table1.csv` | Output of `scripts/table1.py` (unrounded Table 1). |
| `structures/` | Relaxed structures (VASP POSCAR format) of the α and β moirés, the six 1×1 registries, the bare Re slab and the imposed-lattice series; see `structures/README.md`. The same files are provided as ESI of the article. |
| `inputs/<group>/<id>/` | INCAR and KPOINTS of each calculation in `energies.csv`, under the same `id`. |
| `scripts/table1.py` | Computes Table 1 (strain, chemisorbed fraction, strain energy, k-corrected interface energy, interface energy per area) from `data/` and `structures/` only. |

Groups in `energies.csv` and `inputs/`:

| Group | Calculations |
|---|---|
| `moire` | α moirés (n+1)×(n+1) h-BN / n×n Re for n = 9–12, and β moirés for n = 10, 11 |
| `1x1_registry` | The six high-symmetry registries of commensurate 1×1 h-BN/Re(0001) |
| `reference` | Bare four-layer Re(0001) slab, 1×1 |
| `hBN_strain` | Free h-BN monolayer at a = 2.490–2.530 Å |
| `kpoint_reference` | k-matched references: bare Re slab, free h-BN and the 1×1 α and physisorbed interfaces on Γ-centred meshes from 9×9 to 60×60 |
| `kpoint_test` | 10×10/9×9 α moiré single points on other k-point meshes (k-point test, ESI) |
| `imposed_lattice` | 1×1 interfaces, bare slab and free sheet at imposed common lattice constants 2.511–2.760 Å (ESI Fig. S3) |

## Calculations

VASP 6, PBE with Grimme's D3(BJ) dispersion correction, plane-wave cutoff 400 eV, PREC = Accurate, LASPH,
Methfessel–Paxton smearing (σ = 0.2 eV), four-layer Re(0001) slabs with the bottom two layers fixed at the bulk
lattice parameter a = 2.7599 Å. Full details are in the Methods section of the article and in the INCAR files.
PAW datasets (not distributed, VASP licence): `B` (06Sep2000), `N` (08Apr2002), `Re` (17Jan2003).

The input files are those of the first segment of each relaxation; longer relaxations were continued from the last
geometry with the same settings. Energies and structures are from the final segment.

## Reproducing Table 1

```
pip install numpy ase
python scripts/table1.py
```

The interface energy per BN unit (eq. 2 of the article) uses references computed on k-point meshes that sample the
same points as the 2×2 mesh of the moiré cell (bare slab on 2n×2n, free h-BN on 2(n+1)×2(n+1)). The remaining
k-point error of the sheet–metal interaction is corrected with eq. 3, using the 1×1 α and physisorbed interfaces
weighted by the chemisorbed fraction f, which the script computes from the relaxed structures.

## Licences

Code (`scripts/`): MIT (`LICENSE`). Data and structures (`data/`, `structures/`, `inputs/`): CC BY 4.0
(`LICENSE-data`). If you use these data, please cite the article and this archive (`CITATION.cff`).

The experimental data of the article are available from the corresponding author on reasonable request.
