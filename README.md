# CP2K CELL_OPT: conversion of the atomic gradients to the reference cell

Data for the CP2K pull request cp2k/cp2k#6753 (CELL_OPT gradients in the reference cell).

During CELL_OPT the optimiser keeps the atom positions x in the start cell h_ref; the real positions are r = h h_ref⁻¹ x (h: current cell). By the chain rule the optimiser needs ∂E/∂x = h_ref⁻ᵀ hᵀ ∂E/∂r. The current CP2K master converts the gradient like a position (h_ref h⁻¹ ∂E/∂r), and only for the atoms: the additional particles that polarisable force fields in Fist attach to the ions were not converted at all.

## `gradient_test/`

Ten crystals (GaSe, MoS₂, WSe₂, PbO, black P, h-BN, brucite, KTaO₃, NaCl, Si), each in six cells: the reference cell (l1.0), the stacking axis stretched by 1.1, 1.3, 1.5, 2.0 (l1.1 … l2.0), and a sheared cell. In each cell, ∂E/∂x from CP2K (current master and with the PR) is compared with a central finite difference of the energy (`gradtest/<case>/{c0,xp,xm,yp,ym,zp,zm}`: inputs and gzipped outputs). `gradient_test.txt`: a case counts as wrong when |CP2K − FD| exceeds 1 % of max |FD| + 2·10⁻⁶ Ha/bohr in any component (same criterion in `polarisable_force_field_test/`). Result: 48 of 60 wrong with the current master, 0 of 60 with the PR.

## `polarisable_force_field_test/`

Polarisable ZrO₂ force field of the regtest `Fist/regtest-opt/cell_sym_none`, c axis ×1.0, ×1.3, ×2.0 and sheared; gradient of one Zr and one O atom and of their additional particles (10⁻³ Ha/bohr; rows `ion` and `added`): FD vs the current master, a variant with the correct conversion for the atoms only, and the PR. Atom gradients wrong: current master 6 of 8, PR 0 of 8; gradients of the additional particles wrong: current master 5 of 8, atoms-only variant 5 of 8, PR 0 of 8.

## `cell_opt_43_runs/cell_strain.txt`

The 43 CELL_OPT runs of the start-Hessian benchmark of cp2k/cp2k#6748 (31 compressed or expanded crystals and 12 sheared crystals, https://github.com/JWilhelm/CP2K_cell_opt_start_hessian_benchmark), each with and without the PR. Columns: force evaluations (left: without, right: with the PR), final energy difference (with − without) in meV per cell, largest difference of the final cell lengths in mÅ, largest strain of the final cell relative to the reference cell (both runs), resulting relative error of the gradient map of the current master, and convergence flags (1 = converged). Totals: current master 1122 → 1143 evaluations with the PR; #6748 536 → 540.

## `distorted_start_walks/walks_final.txt`

71 CELL_OPT runs from cells distorted by ×0.8–1.5 along the stacking axis or sheared, with BFGS, LBFGS and CG, current master (A) vs the PR (B): force evaluations, converged (1/0), number of energy rises along the optimisation and the largest rise (meV), final energy difference and largest final cell difference.

## `scripts/`

Scripts that build the inputs and analyse the outputs.

## Updated regtest reference values

44 reference values in 44 CELL_OPT regtests change because the optimiser takes a different path (old → new reference, relative change). The force criteria of `cell_sym_none`, `_monoclinic`, `_triclinic` and `_orthorhombic` are tightened tenfold (MAX_FORCE 1e-5, RMS_FORCE 3e-6), so that their final energy is reproducible to 2.3e-10 relative instead of 3e-8 (tolerance 1e-8).

| test | matcher | old | new | relative change |
|---|---|---|---|---|
| `Fist/regtest-12/argon_opt_cell_ks.inp` | M007 | -0.1707331928 | -0.1705456252 | 1.1e-03 |
| `Fist/regtest-12/Si_tersoff.inp` | M007 | -4.9278639834 | -4.9278707734 | 1.4e-06 |
| `Fist/regtest-13/si_muc_cell_opt.inp` | M011 | -2.299840343378695 | -2.299840255454126 | 3.8e-08 |
| `Fist/regtest-opt/cell_opt_direct_bfgs.inp` | M011 | -35.644084205321462 | -35.64408420481669 | 1.4e-11 |
| `Fist/regtest-opt/cell_opt_direct_cg_2pnt.inp` | M011 | -35.64408417979653 | -35.64408411522495 | 1.8e-09 |
| `Fist/regtest-opt/cell_opt_direct_cg_gold.inp` | M011 | -35.64408416148384 | -35.64408420534787 | 1.2e-09 |
| `Fist/regtest-opt/cell_opt_direct_lbfgs.inp` | M011 | -35.644084204213243 | -35.64408418994552 | 4.0e-10 |
| `Fist/regtest-opt/cs_cell_opt_direct_bfgs.inp` | M011 | -34.187395867233498 | -34.18739586645613 | 2.3e-11 |
| `Fist/regtest-opt/cs_cell_opt_direct_cg_2pnt.inp` | M011 | -34.18739586859258 | -34.18739586939752 | 2.4e-11 |
| `Fist/regtest-opt/cs_cell_opt_direct_cg_gold.inp` | M011 | -34.187395868578747 | -34.18739586394115 | 1.4e-10 |
| `Fist/regtest-opt/cs_cell_opt_direct_lbfgs.inp` | M011 | -34.18739586621215 | -34.18739586871802 | 7.3e-11 |
| `Fist/regtest-opt/cell_sym_cubic.inp` | M011 | -129.12247913626771 | -129.12247795536365 | 9.1e-09 |
| `Fist/regtest-opt/cell_sym_hexagonal_gamma_120.inp` | M011 | -129.05206532631195 | -129.05206707204638 | 1.4e-08 |
| `Fist/regtest-opt/cell_sym_hexagonal_gamma_60.inp` | M011 | -129.05206533232612 | -129.05206706735825 | 1.3e-08 |
| `Fist/regtest-opt/cell_sym_hexagonal.inp` | M011 | -129.05206533232612 | -129.05206706644452 | 1.3e-08 |
| `Fist/regtest-opt/cell_sym_monoclinic.inp` | M011 | -129.28637033131494 | -129.28637046604567 | 1.0e-09 |
| `Fist/regtest-opt/cell_sym_none.inp` | M011 | -129.28637032411459 | -129.28637046849667 | 1.1e-09 |
| `Fist/regtest-opt/cell_sym_orthorhombic.inp` | M011 | -129.28636945323004 | -129.28637046290936 | 7.8e-09 |
| `Fist/regtest-opt/cell_sym_rhombohedral.inp` | M011 | -129.122478493516269 | -129.12247550517048 | 2.3e-08 |
| `Fist/regtest-opt/cell_sym_tetragonal_ab.inp` | M011 | -129.2369243617301 | -129.23692813667168 | 2.9e-08 |
| `Fist/regtest-opt/cell_sym_tetragonal_bc.inp` | M011 | -129.12318608682179 | -129.12318391377227 | 1.7e-08 |
| `Fist/regtest-opt/cell_sym_tetragonal.inp` | M011 | -129.2369243617301 | -129.23692823303023 | 3.0e-08 |
| `Fist/regtest-opt/cell_sym_triclinic.inp` | M011 | -129.28637032103501 | -129.28637046849667 | 1.1e-09 |
| `Fist/regtest-opt/cell_opt_constraint_z_keep_angles_smoke.inp` | M011 | -77.466559969627582 | -77.46655988267173 | 1.1e-09 |
| `Fist/regtest-opt/cell_opt_keep_volume.inp` | M011 | -16.144145384392772 | -16.142796945113172 | 8.4e-05 |
| `Fist/regtest-opt/cell_opt_keep_volume_symmetry.inp` | M011 | -16.144145384391454 | -16.14279694511836 | 8.4e-05 |
| `Fist/regtest-opt/cell_opt_keep_angles_hexagonal.inp` | M011 | -129.052065329952654 | -129.0520670664783 | 1.3e-08 |
| `Fist/regtest-opt/cell_opt_direct_bfgs_inverse.inp` | M011 | -35.644084205321576 | -35.6440842048167 | 1.4e-11 |
| `Fist/regtest-opt/cell_opt_bfgs_inverse_restart_direct.inp` | M011 | -35.644084205353230 | -35.64408420496479 | 1.1e-11 |
| `Fist/regtest-opt/cell_opt_bfgs_inverse_vib.inp` | M018 | 587.912968 | 499.997300 | 1.5e-01 |
| `Fist/regtest-opt/cell_opt_keep_volume_bfgs_part1.inp` | M011 | -0.007040086625465 | -0.007040106238038 | 2.8e-06 |
| `Fist/regtest-opt/cell_opt_keep_volume_bfgs_restart.inp` | M011 | -0.007219353938735 | -0.007219342594163 | 1.6e-06 |
| `Fist/regtest-opt/cell_opt_monoclinic_gamma_ab_pin.inp` | M011 | 0.003657785435698 | 0.003657822258183 | 1.0e-05 |
| `Fist/regtest-spgr/cell_opt_keep_volume_spacegroup.inp` | M011 | -16.132728327744840 | -16.13235479843607 | 2.3e-05 |
| `QS/regtest-dft-vdw-corr-3/argon08.inp` | E_total | -85.02675157124686 | -85.02675249484396 | 1.1e-08 |
| `QS/regtest-dft-vdw-corr-3/argon11.inp` | E_total | -84.67570251182893 | -84.6757030212995 | 6.0e-09 |
| `QS/regtest-dft-vdw-corr-3/argon12.inp` | E_total | -84.67572120688432 | -84.67572115534117 | 6.1e-10 |
| `QS/regtest-ec-stress/N2_t07.inp` | M031 | -5.09706561950E+06 | -5086823.16181 | 2.0e-03 |
| `QS/regtest-ec-stress/N2_t08b.inp` | M031 | -5.04243430029E+06 | -5031922.77676 | 2.1e-03 |
| `QS/regtest-ec-stress/N2_t09.inp` | M031 | -5.06200216422E+06 | -5050051.27521 | 2.4e-03 |
| `QS/regtest-ec-stress/N2_t12.inp` | M031 | -5.69368274518E+06 | -5688825.38089 | 8.5e-04 |
| `QS/regtest-ec-stress/N2_t13.inp` | M031 | -5.68693895220E+06 | -5681545.70447 | 9.5e-04 |
| `QS/regtest-ec-stress/N2_t14.inp` | M031 | -5.69208832157E+06 | -5687185.68515 | 8.6e-04 |
| `xTB/regtest-3-spglib/urea_gfn1_kp_spglib_cellopt.inp` | M011 | -30.888707186810628 | -30.888716724775186 | 3.1e-07 |
