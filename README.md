# CP2K CELL_OPT: conversion of the atomic gradients to the reference cell

Data for the CP2K pull request cp2k/cp2k#6753 (CELL_OPT gradients in the reference cell).

During CELL_OPT the optimiser keeps the atom positions x in the start cell h_ref; the real positions are r = h h_ref⁻¹ x (h: current cell). By the chain rule the optimiser needs ∂E/∂x = h_ref⁻ᵀ hᵀ ∂E/∂r. The current CP2K master converts the gradient like a position (h_ref h⁻¹ ∂E/∂r), and only for the atoms: the extra particles of the core-shell model (polarisable force fields) were not converted at all.

## `gradient_test/`

Ten crystals (GaSe, MoS₂, WSe₂, PbO, black P, h-BN, brucite, KTaO₃, NaCl, Si), each in six cells: the reference cell (l1.0), the stacking axis stretched by 1.1, 1.3, 1.5, 2.0 (l1.1 … l2.0), and a sheared cell. In each cell, ∂E/∂x from CP2K (current master and with the PR) is compared with a central finite difference of the energy (`gradtest/<case>/{c0,xp,xm,yp,ym,zp,zm}`: inputs and gzipped outputs). `gradient_test.txt`: a case counts as wrong when |CP2K − FD| exceeds 1 % of max |FD| + 2·10⁻⁶ Ha/bohr in any component (same criterion in `core_shell_model_test/`). Result: 48 of 60 wrong with the current master, 0 of 60 with the PR.

## `core_shell_model_test/`

ZrO₂ core-shell model of the regtest `Fist/regtest-opt/cell_sym_none`, c axis ×1.0, ×1.3, ×2.0 and sheared; gradient of one Zr and one O atom and of their extra core-shell particles (10⁻³ Ha/bohr): FD vs the current master, a variant with the correct conversion for the atoms only, and the PR. Atom gradients wrong: current master 6 of 8, PR 0 of 8; gradients of the extra particles wrong: current master 5 of 8, atoms-only variant 5 of 8, PR 0 of 8.

## `cell_opt_43_runs/cell_strain.txt`

The 43 CELL_OPT runs of the start-Hessian benchmark of cp2k/cp2k#6748 (31 compressed or expanded crystals and 12 sheared crystals, https://github.com/JWilhelm/CP2K_cell_opt_start_hessian_benchmark), each with and without the PR. Columns: force evaluations (left: without, right: with the PR), final energy difference (with − without) in meV per cell, largest difference of the final cell lengths in mÅ, largest strain of the final cell relative to the reference cell (both runs), resulting relative error of the gradient map of the current master, and convergence flags (1 = converged). Totals: current master 1122 → 1143 evaluations with the PR; #6748 536 → 540.

## `distorted_start_walks/walks_final.txt`

71 CELL_OPT runs from cells distorted by ×0.8–1.5 along the stacking axis or sheared, with BFGS, LBFGS and CG, current master (A) vs the PR (B): force evaluations, converged (1/0), number of energy rises along the optimisation and the largest rise (meV), final energy difference and largest final cell difference.

## `scripts/`

Scripts that build the inputs and analyse the outputs.
