import os
import glob
import json
import subprocess
import numpy as np
import matplotlib.pyplot as plt
from ase.spacegroup import crystal
from ase.io import write

# Paths
BASE_DIR = os.path.expanduser("~/projects/re-sno2-psc-multiscale")
PSEUDO_DIR = os.path.join(BASE_DIR, "pseudos")
WORK_DIR = os.path.join(BASE_DIR, "01_bulk_convergence")
os.makedirs(WORK_DIR, exist_ok=True)

# 1. Detect extracted UPF files and check SSSP recommended cutoffs
sn_upf = os.path.basename(glob.glob(os.path.join(PSEUDO_DIR, "Sn*.UPF"))[0])
o_upf = os.path.basename(glob.glob(os.path.join(PSEUDO_DIR, "O*.UPF"))[0])
print(f"Using pseudopotentials: Sn={sn_upf}, O={o_upf}")

json_path = os.path.join(PSEUDO_DIR, "SSSP_PBEsol_efficiency.json")
if os.path.exists(json_path):
    meta = json.load(open(json_path))
    print(f"SSSP recommended cutoffs -> Sn: {meta['Sn']['cutoff_wfc']} Ry, O: {meta['O']['cutoff_wfc']} Ry")

# 2. Build rutile SnO2 (space group 136, P4_2/mnm)
a, c, u = 4.737, 3.186, 0.306
sno2 = crystal(
    symbols=["Sn", "O"],
    basis=[(0.0, 0.0, 0.0), (u, u, 0.0)],
    spacegroup=136,
    cellpar=[a, a, c, 90, 90, 90],
)
cif_path = os.path.join(WORK_DIR, "sno2_primitive.cif")
write(cif_path, sno2)
print(f"Saved primitive cell ({len(sno2)} atoms) to {cif_path}")

def run_scf(label, ecutwfc, kgrid):
    run_dir = os.path.join(WORK_DIR, label)
    os.makedirs(run_dir, exist_ok=True)
    in_file = os.path.join(run_dir, "scf.in")
    out_file = os.path.join(run_dir, "scf.out")

    cell_str = "\n".join(f"  {v[0]:.10f}  {v[1]:.10f}  {v[2]:.10f}" for v in sno2.cell)
    pos_str = "\n".join(
        f"  {sym:<3} {pos[0]:.10f}  {pos[1]:.10f}  {pos[2]:.10f}"
        for sym, pos in zip(sno2.get_chemical_symbols(), sno2.get_scaled_positions())
    )

    qe_input = f"""&CONTROL
  calculation = 'scf'
  prefix = 'sno2'
  outdir = './tmp'
  pseudo_dir = '{PSEUDO_DIR}'
  tprnfor = .true.
  tstress = .true.
/
&SYSTEM
  ibrav = 0
  nat = {len(sno2)}
  ntyp = 2
  ecutwfc = {ecutwfc}
  ecutrho = {ecutwfc * 8}
  occupations = 'fixed'
/
&ELECTRONS
  conv_thr = 1.0d-8
/
ATOMIC_SPECIES
  Sn  118.710  {sn_upf}
  O    15.999  {o_upf}
CELL_PARAMETERS angstrom
{cell_str}
ATOMIC_POSITIONS crystal
{pos_str}
K_POINTS automatic
  {kgrid[0]} {kgrid[1]} {kgrid[2]} 0 0 0
"""
    with open(in_file, "w") as f:
        f.write(qe_input)

    print(f"Running {label} (ecutwfc={ecutwfc} Ry, k={kgrid})...")
    with open(in_file, "r") as fin, open(out_file, "w") as fout:
        subprocess.run(["pw.x"], stdin=fin, stdout=fout, cwd=run_dir, check=True)

    # Parse total energy (Ry -> eV)
    RY_TO_EV = 13.605693122994
    tot_energy_ry = None
    with open(out_file, "r") as f:
        for line in f:
            if line.strip().startswith("!    total energy"):
                tot_energy_ry = float(line.split("=")[1].split()[0])
    return tot_energy_ry * RY_TO_EV

# 3. Cutoff convergence sweep (fixed 6x6x9 k-mesh)
cutoffs = [40, 50, 60, 70, 80]
e_cut = [run_scf(f"ecut_{c}", c, (6, 6, 9)) for c in cutoffs]
de_cut_mev = [(e - e_cut[-1]) * 1000.0 / len(sno2) for e in e_cut]

# 4. k-point convergence sweep (fixed 70 Ry cutoff)
kgrids = [(4, 4, 6), (6, 6, 9), (8, 8, 12), (10, 10, 15)]
e_k = [run_scf(f"k_{k[0]}x{k[1]}x{k[2]}", 70, k) for k in kgrids]
de_k_mev = [(e - e_k[-1]) * 1000.0 / len(sno2) for e in e_k]

# 5. Summary & plot
print("\n--- Cutoff Convergence (meV/atom vs 80 Ry) ---")
for c, de in zip(cutoffs, de_cut_mev):
    print(f"  {c:3d} Ry : {de:8.3f} meV/atom")

print("\n--- k-point Convergence (meV/atom vs 10x10x15) ---")
for k, de in zip(kgrids, de_k_mev):
    print(f"  {k[0]}x{k[1]}x{k[2]} : {de:8.3f} meV/atom")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
ax1.plot(cutoffs, de_cut_mev, "o-", color="#1f77b4")
ax1.axhline(1.0, color="r", linestyle="--", label="1 meV/atom threshold")
ax1.set_xlabel("ecutwfc (Ry)")
ax1.set_ylabel("ΔE (meV/atom)")
ax1.set_title("Plane-Wave Cutoff Convergence")
ax1.legend()

k_labels = [f"{k[0]}x{k[1]}x{k[2]}" for k in kgrids]
ax2.plot(k_labels, de_k_mev, "s-", color="#2ca02c")
ax2.axhline(1.0, color="r", linestyle="--", label="1 meV/atom threshold")
ax2.set_xlabel("Γ-centered k-mesh")
ax2.set_ylabel("ΔE (meV/atom)")
ax2.set_title("k-Point Mesh Convergence")
ax2.legend()

plt.tight_layout()
plot_path = os.path.join(WORK_DIR, "bulk_sno2_convergence.png")
plt.savefig(plot_path, dpi=300)
print(f"\nSaved convergence plot to {plot_path}")
EOF