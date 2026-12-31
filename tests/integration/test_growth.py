import pytest
from scenario_params import SPECIES, COLONIZED_COLS
from helpers import assert_column, build_vegetation_obj
import backend


# One growth step. Colonized at ETS 2; growth requires ets > start_growth_ets (2), so the
# first increment is applied at ETS 3, before colonization and mortality of that ETS. Mortality is off.
# See vegetation_data.py for growth rate formulas and specA.json for values.
#   height:   rate = (2.0 - 0.3) / (7 - 2) = 0.34
#             ht = 0.3 + 0.34 = 0.64
#   diameter: rate = (0.04 - 0.02) / (10 - 2) / 10
#             = 0.00025;  0.02 + 0.00025 = 0.02025
#   root:     rate = (1.0 - 0.5) / (10 - 2) / 10 = 0.00625
#             0.5 + 0.00625 = 0.50625
GROWN = dict(height=0.64, diameter=0.02025, rootlength=0.50625)


@pytest.fixture(scope="module")
def model_growth(run_dir_no_mort):
    multi_sp = build_vegetation_obj(run_dir_no_mort)
    # 0.75 days = 3 ETS: colonization at ETS 2, one growth step at ETS 3 (start_growth_ets = 3)
    return backend.build_model(run_dir_no_mort, multi_sp, sim_days=0.75)


@pytest.mark.integration
class TestGrowthTwoSpecies:
    """
    Compare each of the three growing parameters to the hand-computed values above after one growth ETS.

    This is technically 6 tests.
    """
    
    @pytest.mark.parametrize("name", SPECIES)
    @pytest.mark.parametrize("attr", ["height", "diameter", "rootlength"])
    def test_one_growth_step(self, model_growth, name, attr):
        for col_idx in COLONIZED_COLS[name]:
            assert_column(model_growth, name, attr, col_idx, GROWN[attr])