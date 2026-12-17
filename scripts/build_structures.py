"""Collect the relaxed structures of paper 1 into structures/ (VASP POSCAR format) and write structures/README.md.
Run from the working project (needs its data/dft tree): python build_structures.py /path/to/ReBN"""
import sys, shutil
from pathlib import Path

SRC = Path(sys.argv[1]) / "data/dft"
OUT = Path(__file__).resolve().parents[1] / "structures"
OUT.mkdir(exist_ok=True)
rows = []

def put(src, name, desc, where):
    src = SRC / src / "CONTCAR"
    lines = src.read_text().splitlines()
    lines[0] = f"{name}: {desc}"
    (OUT / f"{name}.vasp").write_text("\n".join(lines) + "\n")
    rows.append((f"{name}.vasp", desc, where))

R = "flatRe_final_results"
for n, src in ((10, "moire_10x10/moire_10x10_swap"), (11, f"{R}/moire_11x11_swap"), (12, f"{R}/moire_12x12_swap"),
               (13, "moire_13x13/moire_13x13_swap")):
    put(src, f"moire_alpha_{n}x{n}_on_{n-1}x{n-1}",
        f"{n}x{n} h-BN / {n-1}x{n-1} Re(0001), alpha registry in the chemisorbed region", "Table 1, Figs. 6-11, ESI Figs. S2, S4")
for n in (11, 12):
    put(f"{R}/moire_{n}x{n}_orig", f"moire_beta_{n}x{n}_on_{n-1}x{n-1}",
        f"{n}x{n} h-BN / {n-1}x{n-1} Re(0001), beta registry in the chemisorbed region", "Section 3.2, Fig. 6")
REG = {"Ntop_Bhcp": "alpha (N top, B hcp)", "Ntop_Bfcc": "beta (N top, B fcc)", "Nfcc_Bhcp": "N fcc, B hcp",
       "Nfcc_Btop": "N fcc, B top", "Nhcp_Bfcc": "N hcp, B fcc", "Nhcp_Btop": "N hcp, B top"}
for k, d in REG.items():
    put(f"{R}/flat_1x1_{k}", f"commensurate_1x1_{k}", f"1x1 h-BN / 1x1 Re(0001), registry {d}", "Section 3.2, Fig. 5, Table 1 (alpha)")
put(f"{R}/ref_Re4_1x1", "Re_slab_4L_1x1", "bare four-layer Re(0001) slab, 1x1 cell (reference)", "eq. 2")
T2 = "local/mechanism/t2_strain"
for a in sorted(p.name for p in (SRC / T2).iterdir()):
    for st, d in (("chem", "sheet started at the chemisorption height"), ("phys", "sheet started at the physisorption height")):
        if (SRC / T2 / a / st / "CONTCAR").exists():
            put(f"{T2}/{a}/{st}", f"imposed_lattice_alpha_{a}_{st}",
                f"commensurate alpha interface, sheet and slab at a = {a[1:]} A, {d}", "ESI Fig. S3")

with open(OUT / "README.md", "w") as f:
    f.write("# Relaxed structures\n\nVASP POSCAR format (PBE-D3, settings in the paper). The free h-BN monolayer is "
            "flat and fully determined by its lattice parameter, a_BN = 2.511 A.\n\n| File | Structure | Used in |\n|---|---|---|\n")
    for r in rows:
        f.write(f"| {r[0]} | {r[1]} | {r[2]} |\n")
print(len(rows), "structures written to", OUT)
