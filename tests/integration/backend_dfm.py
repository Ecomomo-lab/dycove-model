import shutil
import numpy as np
from pathlib import Path

from scenario_params import ETS_SECONDS, N_ETS, HYDRO_INT


MODEL_DIR = Path(__file__).parent / "dfm_model"

# Update this if necessary/desired, to run Delft3D FM tests
DFM_DLL_PATH = Path(
    "C:/Program Files (x86)/"
    "Deltares/"
    "Delft3D Flexible Mesh Suite HM (2021.03)/"
    "plugins/"
    "DeltaShell.Dimr/"
    "kernels/"
    "x64"
    )


def build_model(run_dir, multi_veg_obj, sim_days=0.5):
    """ sim_days=0.5 is 2 ETS, as long as ETS_SECONDS = 21600 in scenario_params.py """
    from dycove import DFM_hydro

    model = DFM_hydro.DFM(DFM_DLL_PATH, 
                          run_dir / "dimr_config.xml",
                          run_dir / "dflowfm" / "FlowFM.mdu",
                          vegetation=multi_veg_obj
                          )
    
    model.run_simulation(sim_time=sim_days, 
                         sim_time_unit="hydrodynamic days", 
                         veg_interval=ETS_SECONDS, 
                         n_ets=N_ETS,
                         hydro_interval=HYDRO_INT)

    return model


def stage_model_files(test_run_dir):
    shutil.copytree(MODEL_DIR / "dflowfm", test_run_dir / "dflowfm")
    shutil.copy(MODEL_DIR / "dimr_config.xml", test_run_dir)


def read_model_output(run_dir):
    """ Time (s), velocity (n_times, n_cells) and bed level from the DFM map file """
    import xarray as xr
    path = next(run_dir.rglob("*_map.nc"))
    with xr.open_dataset(path, decode_times=False) as nc:  # keep time as raw seconds (starting from zero)
        t = nc["time"].values.astype(float)
        z = nc["mesh2d_flowelem_bl"].values
        v = np.hypot(nc["mesh2d_ucx"].values, nc["mesh2d_ucy"].values)
    return t, np.nan_to_num(v), z