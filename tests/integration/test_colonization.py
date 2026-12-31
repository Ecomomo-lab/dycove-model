import json
import numpy as np
import pytest
from scenario_params import SPECIES, EXP_FRAC_NO_MORT
from helpers import cell_to_column, species_frac_attr, expected_depths, build_vegetation_obj
import backend


@pytest.fixture(scope="module")
def model_no_mort(run_dir_no_mort):
    multi_sp = build_vegetation_obj(run_dir_no_mort)
    return backend.build_model(run_dir_no_mort, multi_sp)


@pytest.mark.unit
def test_expected_cells(fl_dr):
    """ Protects hand-derived expectations so any bedlevel/waterlevel edits will fail here """
    exp_min_h, exp_max_h = expected_depths()
    exp_colonized_cols = np.where((exp_min_h < fl_dr) & (exp_max_h >= fl_dr))[0]
    assert exp_colonized_cols.tolist() == [1, 2, 3, 4, 5, 6]


@pytest.mark.integration
class TestColonizationTwoSpecies:
    """ Test that colonization occurs as expected and fractions are distributed correctly """

    @pytest.mark.parametrize("name", SPECIES)  # run once for each species
    def test_fraction_per_cell(self, model_no_mort, name):
        col = cell_to_column(model_no_mort)
        frac, _ = species_frac_attr(model_no_mort, name)
        np.testing.assert_allclose(frac, EXP_FRAC_NO_MORT[name][col], atol=1e-12)


    def test_no_cell_overoccupied(self, model_no_mort):
        total = sum(species_frac_attr(model_no_mort, n)[0] for n in SPECIES)
        assert np.all(total <= 1.0 + 1e-12)


    @pytest.mark.parametrize("name", SPECIES)  # run once for each species
    def test_initial_state(self, model_no_mort, name, run_dir_no_mort):
        # After one ETS (no growth yet), values must still be equal to initial values
        spec_attr = json.loads((run_dir_no_mort / f"{name}.json").read_text())
        _, c = species_frac_attr(model_no_mort, name)
        assert c.lifestage == 1
        assert c.height == pytest.approx(spec_attr["stemht_0"])
        assert c.density == pytest.approx(spec_attr["life_stage_attr"][c.lifestage-1]["stemdens"])
        assert c.diameter == pytest.approx(spec_attr["stemdiam_0"])
        assert c.rootlength == pytest.approx(spec_attr["rootlength_0"])
