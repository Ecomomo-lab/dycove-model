import numpy as np
import pytest
from scenario_params import BEDLEVEL, WL_SERIES, N_SUBSTEPS
from helpers import cell_to_column, assert_column, design_cells, idealized_flood_frac, build_vegetation_obj
import backend


# Number of substeps flooded (or dried) divided by total substeps, per cell
# This comes from the output of idealized_flood_frac() in helpers.py
FLOOD_FRAC_BY_COL = np.array([12, 9, 7, 7, 5, 3, 3, 0]) / N_SUBSTEPS
DRY_FRAC_BY_COL   = 1 - FLOOD_FRAC_BY_COL  # by definition

"""
The following cases represent grid cells that experience various outcomes related to mortality.
We track their easily computed values to make sure the model is always working correctly

Rule: potential_mort = (stressor - no_mort) / (all_mort - no_mort) --> clipped between 0 and 1
      applied_mort = ref_frac * potential_mort
      final_frac = max(existing_frac - sum(applied_mort), 0)
      ref_frac = fraction_0 if INIT_FRAC_MORT else existing_frac

The 4 values within a tuple are: (col, applied_flood, applied_desic, final_fraction)

"""
# specA: see mortality thresholds in specA.json
SPEC_A_CASES = [
    # col 1 (full flood): flood 9/12 = 0.75 > 0.7 --> potential_mort = 1; dry 3/12 < 0.6 --> 
    #   potential_mort = 0, applied_mort_flood = 0.6; final = 0
    (1, 0.6, 0.0, 0.0),
    # col 3 (partial flood): flood 7/12 --> (0.58333 - 0.3) / (0.7 - 0.3) = 0.708333; 
    #   dry 5/12 < 0.6 --> 0
    #   applied_mort_flood = 0.6 * 0.708333 = 0.425; final = 0.175
    (3, 0.425, 0.0, 0.175),
    # col 6 (desiccation only): flood 3/12 < 0.3 --> 0; dry 9/12 --> (0.75 - 0.6) / (0.9 - 0.6) = 0.5
    #   applied_mort_desic = 0.6 * 0.5 = 0.3; final = 0.3
    (6, 0.0, 0.3, 0.3),
]

# specB: see mortality thresholds in specB.json
# col 0 (no competition, colonized 0.5 = fraction_0): flood 1 --> potential 1; applied 0.5; final 0
# col 1: flood 9/12 --> (0.75 - 0.2) / (0.8 - 0.2) = 0.916667; dry 3/12 < 0.4 --> 0
#   0.5 * 0.916667 = 0.458333 > 0.4 present --> 0
# col 3: flood 7/12 --> (0.58333 - 0.2) / (0.8 - 0.2) = 0.638889; dry 5/12 --> (0.41667 - 0.4) / (0.8 - 0.4) = 0.041667
#   flood 0.5 * 0.638889 = 0.319444; desic 0.5 * 0.041667 = 0.020833; final = 0.4 - 0.340278 = 0.059722
# col 4: flood 5/12 --> (0.41667 - 0.2) / (0.8 - 0.2) = 0.361111; dry 7/12 --> (0.58333 - 0.4) / (0.8 - 0.4) = 0.458333
#   flood 0.5 * 0.361111 = 0.180556; desic 0.5 * 0.458333 = 0.229167; total 0.409722 > 0.4 --> final 0
SPEC_B_CASES = [
    (0, 0.5,      0.0,      0.0),
    (1, 0.458333, 0.0,      0.0),
    (3, 0.319444, 0.020833, 0.059722),
    (4, 0.180556, 0.229167, 0.0),
]


@pytest.fixture(scope="module")
def model_w_mort(run_dir_w_mort):
    multi_sp = build_vegetation_obj(run_dir_w_mort)
    return backend.build_model(run_dir_w_mort, multi_sp)    # 2 ETS: mortality runs right after colonization


@pytest.mark.integration
class TestMortalityTwoSpecies:

    # ----- Testing that stats entering mortality are what the derivations assume ----- #

    def test_sampling_setup(self, model_w_mort):
        assert model_w_mort.hydrostats.n_hydro_substeps == N_SUBSTEPS
        assert len(WL_SERIES) - 1 == N_SUBSTEPS


    def test_flood_and_dry_frac_pinned(self, model_w_mort, fl_dr):
        """ If this fails, check the above derivations """
        hs = model_w_mort.hydrostats

        col = cell_to_column(model_w_mort)
        mid_cells = design_cells(model_w_mort)

        fld_frac_mod = hs.flood_frac()[mid_cells]
        dry_frac_mod = hs.dry_frac()[mid_cells]
        fld_frac_exp = FLOOD_FRAC_BY_COL[col][mid_cells]
        dry_frac_exp = DRY_FRAC_BY_COL[col][mid_cells]

        fld_frac_ideal = idealized_flood_frac(BEDLEVEL[col], fl_dr)[mid_cells]

        np.testing.assert_allclose(fld_frac_mod, fld_frac_exp, atol=1e-9)
        np.testing.assert_allclose(dry_frac_mod, dry_frac_exp, atol=1e-9)
        # Comparing to flooding computed directly from the boundary series
        np.testing.assert_allclose(fld_frac_mod, fld_frac_ideal, atol=1e-9)


    # ----- Comparing expected cohort results for representative cells to modeled results ----- #

    @pytest.mark.parametrize("col_idx, flood, desic, final", SPEC_A_CASES)
    def test_specA_cells(self, model_w_mort, col_idx, flood, desic, final):
        assert_column(model_w_mort, "specA", "applied_mort_flood", col_idx, flood, centers_only=True)
        assert_column(model_w_mort, "specA", "applied_mort_desic", col_idx, desic, centers_only=True)
        assert_column(model_w_mort, "specA", "fraction",           col_idx, final, centers_only=True)


    @pytest.mark.parametrize("col_idx, flood, desic, final", SPEC_B_CASES)
    def test_specB_cells(self, model_w_mort, col_idx, flood, desic, final, init_frac_mort):
        if not init_frac_mort:
            pytest.skip("specB expected values assume INIT_FRAC_MORT = True (reference = fraction_0)")
        assert_column(model_w_mort, "specB", "applied_mort_flood", col_idx, flood, centers_only=True)
        assert_column(model_w_mort, "specB", "applied_mort_desic", col_idx, desic, centers_only=True)
        assert_column(model_w_mort, "specB", "fraction",           col_idx, final, centers_only=True)


@pytest.mark.unit
def test_literal_finals_are_above_min_fraction(min_fraction):
    """ Guard: surviving fractions must not be rounded to zero by MIN_FRACTION """
    finals = [f for *_, f in SPEC_A_CASES]
    finals += [f for *_, f in SPEC_A_CASES]
    assert all(f > min_fraction for f in finals if f > 0)