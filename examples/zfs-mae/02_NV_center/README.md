# NV⁻ center in diamond: ZFS of a point defect

The negatively charged nitrogen-vacancy center (S = 1) in a 64-site diamond supercell, Γ point.

## What to look for

- **Cache memory estimate** at the start of the spin-spin section. It grows quickly with the cell size. Check it before running large supercells, and switch to `ss_cache_mode = 'low_memory'` if needed.
- **Principal axes:** the unique axis is the N–V axis, [111]; E = 0 by C3v symmetry.
- `conv_threshold = 1.0d-18`: the spin-orbit contribution is small here, so the Green's-function solver needs a tight threshold.
- **Units:** the ZFS value D is given in cm⁻¹. In frequency units, D = 0.109 cm⁻¹ × 29.98 GHz/cm⁻¹ = 3.28 GHz (experiment: 2.87 GHz).

## Notes

The 64-site cell is meant for a quick test and is not converged with respect to the cell size.
