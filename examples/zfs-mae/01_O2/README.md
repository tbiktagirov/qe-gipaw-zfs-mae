# O₂: spin-spin and spin-orbit ZFS of an isolated triplet molecule in vacuum

The minimal example: one molecule in a 15 Å box, Γ point, S = 1 (`tot_magnetization = 2`)

    pw.x    -in O2.scf.in  > O2.scf.out
    gipaw.x -in O2.zfs.in  > O2.zfs.out

## What to look for

- **Easy directions of the individual contributions:** both contributions have an easy plane perpendicular to the bond (z axis).
- **Zero-field splitting:** D_total = D_SS + D_SO, with E = 0 by axial symmetry.
