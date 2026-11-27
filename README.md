# Strain-Programmable-Topological-Channels

Strain-Programmable-Topological-Channels is a mechanical inverse-design framework to compute interior topological channels in material bulk. This repository contains code for interior-channel characterization, confinement-width scaling, Airy-based straight-channel design, displacement-based sinusoidal-channel design, and high-Chern-number topological networks in the Haldane model.

## Repository Structure

The calculation entry points are listed with their corresponding main-text figures.

```text
01_interior_channel_in_ribbon/
  ribbon_topology.m       Band dispersion, transverse position expectation,
                          and transverse density near the Fermi energy (Fig. 3(a,b)).
                          Hybrid Wannier function centers (Fig. 3(d)).
  ribbon_transport.m      Local current intensity and atom-resolved current vectors
                          with and without strain and edge disorder (Fig. 3(e,f)).
02_confinement_scaling/
  confinement_scaling.m   Channel width versus strain gradient (Fig. 4(a)).
03_desgin_airy_straight/
  airy_straight.m         Strain relative to the critical strain (Fig. 4(c)) and
                          left-injected spectral weight (Fig. 4(d)) for a straight
                          Airy-designed channel.
04_design_disp_sin/
  disp_sin.m              Local Haldane mass (Fig. 4(e)) and left-injected current
                          intensity (Fig. 4(f)) for a sinusoidal channel.
05_high_chern_channel_networks/
  Extended_Haldane_triaxial_stretch.m
                          Four-terminal transmission and current intensity in a
                          triaxially strained hexagon (Fig. 4(h)).
06_design_airy_mechanical_relaxation/
  generate_airy_structure.m, FEM_relaxed/, MD_relaxed/
                          Airy ribbon and mechanical relaxation inputs (Fig. S6).
  calculate_airy_results.m / plot_airy_results.m
                          Principal strain, valley mass, and two-terminal NEGF (Fig. S6).
common/                   Shared plotting functions and colormaps.
model/                    Lattice structures, deformation trajectories, and potentials.
```

## Installation

- MATLAB R2020b or later
- LAMMPS 2024 or later
- Abaqus/Standard 2024 or later

## Quick Start

### MATLAB

In MATLAB, set the current folder to the repository root and run the command for the desired calculation.

```matlab
run(fullfile('01_interior_channel_in_ribbon', 'ribbon_topology.m'))
run(fullfile('01_interior_channel_in_ribbon', 'ribbon_transport.m'))
run(fullfile('02_confinement_scaling', 'confinement_scaling.m'))
run(fullfile('03_desgin_airy_straight', 'airy_straight.m'))
run(fullfile('04_design_disp_sin', 'disp_sin.m'))
run(fullfile('05_high_chern_channel_networks', 'Extended_Haldane_triaxial_stretch.m'))
```

### LAMMPS

Run the triaxial stretching calculation from the repository root with an AIREBO-enabled LAMMPS executable on your path.

```sh
cd 05_high_chern_channel_networks
lmp -in in.triaxial_stretch
```

This run overwrites the included trajectory at `model/triaxial_hexagon/triaxial_Haldane_40_deformed.lammpstrj`.

### Airy mechanical relaxation (Fig. S6)

Run from the repository root with MATLAB, Abaqus/Standard, and MPI-enabled LAMMPS with AIREBO.

```sh
cd 06_design_airy_mechanical_relaxation
matlab -batch "run('generate_airy_structure.m')"
abaqus job=airy_fem input=FEM_relaxed/airy_fem.inp output_precision=full interactive
abaqus python FEM_relaxed/export_fem_atoms.py
mpiexec -n 8 lmp -in MD_relaxed/in.airy_md -log none
matlab -batch "run('calculate_airy_results.m')"
matlab -batch "run('plot_airy_results.m')"
```

Results are saved in `result/airy_sin/`. MATLAB generates `triangulation.mat` from the reference lattice, computes strain, valley mass, and NEGF, and plots Fig. S6.

For a new case, set `case_id` and the model parameters in `case.json`. Run `matlab -batch "run('FEM_relaxed/generate_fem_input.m')"` after structure generation to update the FEM input, and add `-var model <case_id>` to the LAMMPS command.

## Data

- [model/nanoribbon/](model/nanoribbon/) contains the zigzag nanoribbon structures for projects 01-04.
- [model/triaxial_hexagon/](model/triaxial_hexagon/) contains the hexagonal structure and the deformation trajectory used by the Fig. 4(h) calculation.
- [model/airy_sin/](model/airy_sin/) contains the undeformed, analytically deformed, FEM-relaxed, and MD-relaxed structures for Fig. S6.

Run the [nanoribbon generator](model/nanoribbon/generate_Haldane_nanoribbon.m) from the MATLAB repository root using `run(fullfile('model', 'nanoribbon', 'generate_Haldane_nanoribbon.m'))`. Generated `.dat` files are written to `model/nanoribbon/`, replacing any file with the same name.

## Citation

Bibliographic details and BibTeX are pending.
