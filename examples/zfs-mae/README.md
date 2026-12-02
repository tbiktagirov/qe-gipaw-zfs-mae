# Examples

| Folder | System | Job | Shows |
|---|---|---|---|
| `01_O2` | O₂ molecule, S = 1 | `zfs` | Minimal run, both contributions |
| `02_NV_center` | NV⁻ center in diamond, 64-site supercell | `zfs` | Point defect in a small supercell |
| `03_CrCl3_monolayer` | CrCl3 monolayer, ferromagnetic | `mae` | 2D magnet, competing contributions |

Each folder contains the input files, the pseudopotentials (`pseudo/`) and reference outputs (`reference/`). Run each example in its own folder:

    pw.x    -in <name>.scf.in > <name>.scf.out
    gipaw.x -in <name>.zfs.in > <name>.zfs.out    # or <name>.mae.in

Use `mpirun -np N` as usual. 
Results may differ from the reference outputs in the last digits, depending on the number of MPI ranks.

All tensors and parameters are in cm⁻¹ (1 cm⁻¹ = 29.98 GHz = 124.0 µeV). For the input keywords and the output layout, see the user manual (`doc/zfs-mae/user-manual.pdf`).
