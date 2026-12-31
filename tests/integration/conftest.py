import pytest
from pathlib import Path
from helpers import make_run_dir
from scenario_params import DENSE_STEMDENS, COUPLING_COL_ETS
import backend_dfm as backend


@pytest.fixture(scope="session")
def shared_file_path():
    return Path(__file__).parent / "shared_files"


@pytest.fixture(scope="session")
def dfm_model_path():
    return Path(__file__).parent / "dfm_model"


def staged_run_dir(tmp_path_factory, species_file_path, **kwargs):
    """ 
    Makes the run dir, copies model files if applicable.
    
    For DFM that's the whole model directory and config file, for 
    ANUGA we need the water level time series file.
    """
    d = make_run_dir(tmp_path_factory, species_file_path, **kwargs)
    backend.stage_model_files(d)
    return d


@pytest.fixture(scope="module")  # Module scope: each test file gets its own copy of run directory
def run_dir_no_mort(tmp_path_factory, shared_file_path):
    return staged_run_dir(tmp_path_factory, shared_file_path, mortality=False)


@pytest.fixture(scope="module")  # Module scope: each test file gets its own copy of run directory
def run_dir_w_mort(tmp_path_factory, shared_file_path):
    return staged_run_dir(tmp_path_factory, shared_file_path, mortality=True)


@pytest.fixture(scope="module")  # Module scope: each test file gets its own copy of run directory
def run_dir_dense(tmp_path_factory, shared_file_path):
    return staged_run_dir(tmp_path_factory, shared_file_path, 
                          mortality=False,
                          stemdens=DENSE_STEMDENS, 
                          col_ets=COUPLING_COL_ETS)
