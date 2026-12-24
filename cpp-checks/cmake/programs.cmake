# The programs, one per labelled statement of the paper, by section.
# LABEL quick (the default): seconds to a few minutes.  LABEL grid: searches and pixel grids, minutes to an hour.

add_check(s00-selftest selftest)

# Section 2
add_check(s02-setting eq_power_on_sheet)

# Section 3: the lifted iteration
add_check(s03-lift prop_lift_basic)
add_check(s03-lift eq_radii)
add_check(s03-lift lem_radii)
add_check(s03-lift prop_symmetry)
add_check(s03-lift prop_band)
add_check(s03-lift prop_small_c)
add_check(s03-lift thm_no_seam)
add_check(s03-lift prop_integer)
add_check(s03-lift obs_seam_reach LABEL grid TIMEOUT 7200)
add_check(s03-lift obs_Mall LABEL grid TIMEOUT 7200)

# Section 4: branch points
add_check(s04-branch-points prop_level2)
add_check(s04-branch-points thm_monodromy)
add_check(s04-branch-points thm_impossible)
add_check(s04-branch-points prop_circles)
add_check(s04-branch-points obs_centres LABEL grid TIMEOUT 7200)

# Section 5: the principal rule
add_check(s05-principal eq_beta_map)
add_check(s05-principal prop_mirror)
add_check(s05-principal sec_complex_principal)

# Section 6: the structure of the lift
add_check(s06-lift-structure sec_seam_trees)
add_check(s06-lift-structure eq_horizon)
add_check(s06-lift-structure prop_c_anchored)

# Section 7: continuation over a region
add_check(s07-continuation prop_cost)
add_check(s07-continuation prop_reference)

# Section 8: the sheets
add_check(s08-sheets thm_sheet_shift)
add_check(s08-sheets prop_roberts)
add_check(s08-sheets prop_symbol)

# Section 9: tetration and the exponential family
add_check(s09-tetration prop_tetration)
add_check(s09-tetration prop_complex_lift)

# Section 10: hashes, rotations and noise
add_check(s10-noise prop_sinhash)
add_check(s10-noise prop_circle)
add_check(s10-noise prop_beltrami)
add_check(s10-noise prop_julia)

# Section 11: algorithm
add_check(s11-algorithm alg_lift)
add_check(s11-algorithm obs_sampling)

# Appendix A
add_check(appA-metrics app_metrics)

# Pixel grids at 256 bits (minutes to an hour each): --width N, or CPPCHECKS_WIDTH, makes a smaller picture
add_grid(scene_A)
add_grid(scene_B)
add_grid(scene_C)
add_grid(scene_W)
add_grid(integer_controls)
add_grid(tetration)
add_grid(complex_exponents)
add_grid(sheets)

add_grid(frontier)
add_grid(rays_W)
add_grid(obs_reference)
add_grid(obs_de)
