# CrCl3 monolayer: magnetic anisotropy of a 2D ferromagnet

A ferromagnetic CrCl3 monolayer (two Cr3+, S = 3/2 each, `tot_magnetization = 6`) in the primitive cell with about 20 Å of vacuum and a 6×6 k-mesh. For an extended magnet, the result is the MAE, not a ZFS, so `job = 'mae'`.

    pw.x    -in CrCl3.scf.in > CrCl3.scf.out
    gipaw.x -in CrCl3.mae.in > CrCl3.mae.out

## What to look for

- **Easy directions of the individual contributions:** the two contributions compete. The spin-spin contribution prefers in-plane magnetization, and the spin-orbit contribution prefers the out-of-plane axis.
- **Principal values and axes of the total MAE tensor:** the net easy axis and the MAE barrier.
- The MAE is given per simulation cell. Divide by the number of Cr atoms to compare different cells.

## Notes

The balance between the two contributions is delicate in CrCl3, so the net easy axis depends on the computational details. The example illustrates the workflow and is not meant as a converged prediction for CrCl3.

The calculations use the primitive cell, and since the spin-spin contribution may exhibit a finite-cell error (see the user manual, Practical considerations), the convergence with respect to the cell size should be checked.

The table below shows the MAE barriers of the two contributions per Cr versus supercell size, at constant k-point density (values in cm-1 per Cr):

| Cell | Cr atoms | k-mesh | MAE_SS | MAE_SO |
|---|---|---|---|---|
| 1×1 (this example) | 2 | 6×6 | 0.219 | 0.573 |
| 2×2 | 8 | 3×3 | 0.254 | 0.573 |
| 3×3 | 18 | 2×2 | 0.257 | 0.573 |

The spin-orbit contribution is identical in all three cells. The spin-spin contribution is not invariant under band folding, but converges quickly with increasing supercell size.
