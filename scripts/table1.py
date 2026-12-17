"""Rebuild Table 1 of the paper (and the k-point corrections) from data/energies.csv and structures/.

E_int (eq. 2) with k-matched references: a moire n x n h-BN / m x m Re on a Gamma-centred 2x2 mesh samples the same
points as a 2m x 2m mesh of the 1x1 Re cell and a 2n x 2n mesh of the 1x1 h-BN cell.
k-point correction (eq. 3): E_corr = E_int - [f r_c(k) + (1 - f) r_p(k)],  r_s(k) = D_s(k) - D_s(60),
D_s = E(1x1 h-BN/Re4, registry s) - E(1x1 Re4); s = c (alpha, N top/B hcp) or p (physisorbed, N fcc/B hcp).
f = mean over N atoms of w(d) = 1/(1 + exp((d - 2.62)/0.03)), d = distance of N to the nearest Re atom.
E_strain: strain energy of free h-BN at the mean lattice constant m a_Re / n, from a fit to the free-sheet energies.
Writes data/table1.csv and prints the table.   python scripts/table1.py"""
import csv
from pathlib import Path
import numpy as np
from ase.io import read
from ase.neighborlist import neighbor_list

TOP = Path(__file__).resolve().parents[1]
E = {r["id"]: float(r["F_eV"]) for r in csv.DictReader(open(TOP / "data/energies.csv"))}
A_RE = np.linalg.norm(read(TOP / "structures/Re_slab_4L_1x1.vasp").cell[0])   # 2.7599 A (rounded to 2.760 in the text)
A1 = np.sqrt(3) / 2 * A_RE ** 2                                   # area of the 1x1 Re cell (A^2)

# free h-BN: equilibrium from a cubic fit; strain energy from a quartic fit that also uses the imposed-lattice sheets
am = np.array(sorted(float(k.split("_a")[-1]) for k in E if k.startswith("hBN_free_a")))
em = np.array([E[f"hBN_free_a{a:.3f}"] for a in am])
c3 = np.polyfit(am, em, 3); aa = np.linspace(am.min(), am.max(), 20001)
A0 = aa[np.polyval(c3, aa).argmin()]; EBN = np.polyval(c3, A0)
at2 = sorted(float(k.split("_a")[1].split("_")[0]) for k in E if k.startswith("imposed_a") and k.endswith("_bn"))
e2 = {a: E[f"imposed_a{a:.3f}_bn"] - E[f"imposed_a{at2[0]:.3f}_bn"] for a in at2}
X = np.r_[am - A0, [a - A0 for a in at2 if a > 2.52]]
Y = np.r_[em - EBN, [e2[a] for a in at2 if a > 2.52]]
W = np.r_[np.full(len(am), 1 / 0.5e-3), np.full(len(X) - len(am), 1 / 3e-3)]
kfit = np.linalg.lstsq(np.stack([X ** 2, X ** 3, X ** 4], 1) * W[:, None], Y * W, rcond=None)[0]
e_strain = lambda a: 1e3 * (kfit[0] * (a - A0) ** 2 + kfit[1] * (a - A0) ** 3 + kfit[2] * (a - A0) ** 4)   # meV/BN


def D(reg, k):
    if k == 60:
        return E[f"kref_{reg}_k60"] - E["kref_Re4_k60"]
    return E[f"kref_ads_{reg}_k{k}"] - E[f"kref_Re4_k{k}"]


r = lambda reg, k: 1e3 * (D(reg, k) - D(reg, 60))                 # meV per BN
corr = lambda k, f: f * r("Ntop_Bhcp", k) + (1 - f) * r("Nfcc_Bhcp", k)


def chem_fraction(path):
    at = read(path)
    i, j, d = neighbor_list("ijd", at, 4.5)
    s = np.array(at.get_chemical_symbols())
    dmin = {}
    for a, b, x in zip(i, j, d):
        if s[a] == "N" and s[b] == "Re":
            dmin[a] = min(dmin.get(a, 9.0), x)
    dn = np.array([dmin.get(a, 9.0) for a in np.where(s == "N")[0]])
    return float(np.mean(1 / (1 + np.exp((dn - 2.62) / 0.03))))


rows = []
for n in (10, 11, 12, 13, 14):
    cid = f"moire_alpha_{n}"
    if cid not in E:
        print(f"{n}x{n}: not available yet"); continue
    m = n - 1
    e = 1e3 * (E[cid] - m * m * E[f"kref_Re4_k{2 * m}"] - n * n * E[f"kref_hBN_k{2 * n}"]) / (n * n)
    f = chem_fraction(TOP / f"structures/moire_alpha_{n}x{n}_on_{m}x{m}.vasp")
    c = corr(2 * m, f)
    a = m * A_RE / n
    rows.append(dict(cell=f"{n}x{n}/{m}x{m}", m=m, period_nm=m * A_RE / 10, strain_pct=100 * (a / A0 - 1), f=f,
                     E_strain=e_strain(a), E_int_kmatched=e, c=c, E_int=e - c, rho=n * n / (m * m * A1)))
# commensurate 1x1 alpha (relaxed on the 20x20 mesh; k-matched references; correction with f = 1)
e1 = 1e3 * (E["1x1_Ntop_Bhcp"] - E["kref_Re4_k20"] - E["kref_hBN_k20"])
rows.append(dict(cell="1x1/1x1", m=1, period_nm=A_RE / 10, strain_pct=100 * (A_RE / A0 - 1), f=1.0,
                 E_strain=1e3 * (np.polyval(c3, A_RE) - EBN) if A_RE <= am.max() else np.nan,
                 E_int_kmatched=e1, c=r("Ntop_Bhcp", 20), E_int=e1 - r("Ntop_Bhcp", 20), rho=1 / A1))
ref = next(x["E_int"] for x in rows if x["m"] == 10)
for x in rows:
    x["E_rel"] = x["E_int"] - ref
    x["gamma_int"] = x["rho"] * x["E_int"]                    # meV/A^2 at Delta mu = 0
print(f"free h-BN: a_BN = {A0:.4f} A; Re: a = {A_RE:.4f} A")
print(f"{'cell':12s} {'m':>3s} {'period':>7s} {'strain':>7s} {'f':>6s} {'E_strain':>9s} {'E_int':>8s} {'c':>6s} {'E_rel':>7s} {'gamma':>7s}")
for x in rows:
    print(f"{x['cell']:12s} {x['m']:3d} {x['period_nm']:7.3f} {x['strain_pct']:+6.2f}% {x['f']:6.4f} {x['E_strain']:9.1f} "
          f"{x['E_int']:8.1f} {x['c']:+6.2f} {x['E_rel']:+7.1f} {x['gamma_int']:7.1f}")
with open(TOP / "data/table1.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
