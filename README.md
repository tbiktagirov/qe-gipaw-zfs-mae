# QE-GIPAW-ZFS-MAE

Magnetic anisotropy energy (MAE) and zero-field splitting (ZFS) tensors for collinear
spin-polarized systems, as an extension of [QE-GIPAW](https://github.com/dceresoli/qe-gipaw) 7.5
for [Quantum ESPRESSO](https://www.quantum-espresso.org) 7.5.
Typical applications include spin defects in semiconductors, semiconducting magnetic materials,
and open-shell molecules (isolated or adsorbed at solid surfaces).

## Features
* Spin-spin (magnetic dipolar) contribution with PAW reconstruction
* Second-order spin-orbit contribution from the GIPAW spin-orbit operator and a Green's-function
  (linear-response) solution, without a sum over empty states
* MAE tensors with principal axes, easy/hard directions and anisotropy barrier
* ZFS tensors and D, E parameters for effective spins S >= 1, each contribution converted with the
  corresponding spin-dependent factor
* k-point sampling, MPI plane-wave parallelization (within a single k-point pool)

## Requirements
* Quantum ESPRESSO 7.5 (tag `qe-7.5`), compiled as usual. QE itself is not modified.
* Norm-conserving pseudopotentials with GIPAW reconstruction, e.g. from
  [here](https://sites.google.com/site/dceresoli/pseudopotentials).

## Build instructions
### Option A: complete source
```
git clone https://github.com/tbiktagirov/qe-gipaw-zfs-mae.git
cd qe-gipaw-zfs-mae
./configure --with-qe-source="QE folder containing make.inc"
make
```

### Option B: patch an existing QE-GIPAW 7.5
```
cd /path/to/qe-gipaw      # clean QE-GIPAW 7.5 tree
curl -LO https://github.com/tbiktagirov/qe-gipaw-zfs-mae/releases/download/v1.0.0/gipaw-7.5-zfs_ss_so.patch
git apply gipaw-7.5-zfs_ss_so.patch
./configure --with-qe-source="QE folder containing make.inc"
make
```
If the GIPAW tree was configured before patching, run `configure` again; it regenerates the
module dependencies.

## Usage
1. Run a spin-polarized SCF calculation with `pw.x` (`nspin = 2`, no `lspinorb`; for the
   spin-orbit part, fixed occupations with an integer `tot_magnetization`).
2. Run `gipaw.x` with the same `prefix` and `tmp_dir`:

```
&inputgipaw
  job = 'zfs'               ! or 'mae'
  prefix = 'pwscf_prefix'   ! same as in the SCF run
  tmp_dir = './tmp/'
  contributions = 'all'     ! or 'spin-spin', 'spin-orbit'
/
```

See the [user's manual](doc/zfs-mae/user-manual.pdf) for all input variables, the output
and the limitations.

## Examples
`examples/zfs-mae/` contains three examples (an O2 molecule, an NV center in diamond and a CrCl3
monolayer) with inputs, pseudopotentials and reference outputs; see `examples/zfs-mae/README.md`.

## What is added to QE-GIPAW 7.5

* New files in `src/`: `zfs.f90` (spin-spin); `zfs_so.f90`, `zfs_so_operator.f90`,
  `zfs_so_greenfunction.f90` (spin-orbit); `zfs_anisotropy.f90` (driver); `zfs_output.f90` (summary).
* Modified: `gipaw_main.f90`, `gipaw_module.f90`, `gipaw_routines.f90` (new jobs and input variables); `gipaw_version.f90`, `Makefile.in`, `CMakeLists.txt` (version and build).

## How to cite
* Spin-spin contribution: T. Biktagirov, W. G. Schmidt, U. Gerstmann,
  [Phys. Rev. B 97, 115135 (2018)](https://doi.org/10.1103/PhysRevB.97.115135)
* Spin-orbit contribution: T. Biktagirov, U. Gerstmann,
  [Phys. Rev. Research 2, 023071 (2020)](https://doi.org/10.1103/PhysRevResearch.2.023071)

Please also cite QE-GIPAW and Quantum ESPRESSO, as requested by those codes.

## Selected applications
* V3+ center in 4H-SiC: H. J. von Bardeleben et al.,
  [Phys. Rev. Materials 3, 124605 (2019)](https://doi.org/10.1103/PhysRevMaterials.3.124605)
* Mn2+ in a hybrid formate framework: M. Navickas et al.,
  [Phys. Chem. Chem. Phys. 22, 8513 (2020)](https://doi.org/10.1039/d0cp01612h)
* Triplet excitons at topological defects in carbon nanotubes: T. Biktagirov, U. Gerstmann,
  W. G. Schmidt, [Nanoscale 17, 6884 (2025)](https://doi.org/10.1039/d4nr03904a)
* Divacancies in p-type 4H-SiC: H. J. von Bardeleben, T. Biktagirov, U. Gerstmann,
  [Phys. Rev. B 113, 115205 (2026)](https://doi.org/10.1103/qpsg-yv2v)

## License
GNU General Public License, version 2 (see `LICENSE`), as QE-GIPAW (D. Ceresoli and contributors)
and Quantum ESPRESSO, on which this code is based.
