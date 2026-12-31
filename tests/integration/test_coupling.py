import numpy as np
import pytest
from scenario_params import ETS_SECONDS, MAP_INTERVAL, TEST_COL, VEG_COLS, COUPLING_COL_ETS, SLOWDOWN_FACTOR
from helpers import cell_to_column, bed_to_column, build_vegetation_obj
import backend


START_COL_ETS = COUPLING_COL_ETS[0]
SIM_DAYS = ETS_SECONDS / 86400 * START_COL_ETS


@pytest.fixture(scope="module")
def model_dense(run_dir_dense):
    multi_sp = build_vegetation_obj(run_dir_dense)
    return backend.build_model(run_dir_dense, multi_sp, sim_days=SIM_DAYS)  # shifted colonization


@pytest.fixture(scope="module")
def model_output(model_dense, run_dir_dense):  # model_dense as argument, while unused, guarantees a finished run
    return backend.read_model_output(run_dir_dense)


def ets_loops(t, vel, col_mask, n_loops=START_COL_ETS):
    """ Velocity snapshots per ETS, restricted to one test column """
    return [vel[(t > k * ETS_SECONDS) & (t <= (k + 1) * ETS_SECONDS)][:, col_mask] for k in range(n_loops)]


@pytest.mark.integration
class TestVegetationCoupling:
    """
    Test that vegetation is correctly pushed to the numerical model,
    and that vegetation has a substantial affect on flow. We apply a 
    high-density species (see DENSE_STEMDENS in scenario_params.py)
    and confirm here that there is a lag in water levels as the boun-
    dary water level goes from high to low to high again. Specifically,
    we confirm this by asserting that water levels at all time steps at
    column TEST_COL are identical between ETS 2 and # with no vegetation, 
    and show the lag occurs for ETS 4 after vegetation has been added.
    """

    def test_model_returns_veg_in_correct_cells(self, model_dense):
        n = model_dense.hydrostats.n_cells
        occupied_cells = np.isin(cell_to_column(model_dense), VEG_COLS)
        for arr in model_dense.engine.get_vegetation():   # iterate over (density, diameter, height)
            arr = arr[:n]
            assert np.all(arr[occupied_cells] > 0)
            assert np.all(arr[~occupied_cells] == 0)


    def test_readback_matches_pushed(self, model_dense):
        veg = model_dense.engine.veg
        received_veg = model_dense.engine.get_vegetation()
        for sent, received in zip((veg.stemdensity, veg.stemdiameter, veg.stemheight), received_veg):
            np.testing.assert_allclose(received[:len(sent)], sent, atol=1e-12)


    def test_map_cell_order_matches_bmi(self, model_dense, model_output):
        _, _, bed_z = model_output
        np.testing.assert_allclose(bed_z, model_dense.hydrostats.bedlevel_0, atol=1e-6)


    def test_map_covers_four_loops(self, model_output):
        t, _, _ = model_output
        outputs_per_loop = ETS_SECONDS // MAP_INTERVAL
        for k in range(START_COL_ETS):
            assert np.sum((t > k * ETS_SECONDS) & (t <= (k + 1) * ETS_SECONDS)) == outputs_per_loop
        assert t.max() == START_COL_ETS * ETS_SECONDS


    def test_unvegetated_loops_identical(self, model_output):
        t, vel, bed_z = model_output
        loops = ets_loops(t, vel, bed_to_column(bed_z) == TEST_COL)
        np.testing.assert_allclose(loops[2], loops[1], atol=1e-4)


    def test_vegetation_reduces_vel(self, model_output):
        t, vel, bed_z = model_output
        _, _, loop3, loop4 = ets_loops(t, vel, bed_to_column(bed_z) == TEST_COL)
        assert np.all(loop3[1] > 0.01)  # assert nonzero to guard against ratio assertion below
        assert np.all(loop4[1] < SLOWDOWN_FACTOR * loop3[1])  # assert there was slowdown due to vegetation
