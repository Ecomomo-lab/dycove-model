import numpy as np
from scenario_params import BEDLEVEL, WL_SERIES, ETS_SECONDS, N_ETS, HYDRO_INT


# ANUGA mesh parameters, must equal those of DFM model
ORIGIN = (100.0, 100.0)
NX, NY = 8, 2
DX, DY = 100.0, 100.0


def build_model(run_dir, multi_veg_obj, sim_days=0.5):
    """ sim_days=0.5 is 2 ETS, as long as ETS_SECONDS = 21600 in scenario_params.py """
    from dycove import ANUGA_hydro

    anuga_domain = make_anuga_domain(run_dir)

    model = ANUGA_hydro.ANUGA(anuga_domain, vegetation=multi_veg_obj)
    
    model.run_simulation(sim_time=sim_days, 
                         sim_time_unit="hydrodynamic days", 
                         veg_interval=ETS_SECONDS, 
                         n_ets=N_ETS,
                         hydro_interval=HYDRO_INT
                         )

    return model


def stage_model_files(test_run_dir):
    pass  # domain is built in Python, so no files needed


def read_model_output(run_dir):
    """ Time (s), velocity (n_times, n_cells) and bed level from the ANUGA sww file """
    import xarray as xr
    path = next(run_dir.rglob("*.sww"))
    with xr.open_dataset(path) as sww:
        t = sww["time"].values
        z = sww["elevation_c"].values
        w = sww["stage_c"].values
        xm = sww["xmomentum_c"].values
        ym = sww["ymomentum_c"].values
    with np.errstate(divide='ignore', invalid='ignore'):
        v = np.sqrt(xm**2 + ym**2) / (w - z)  # divide by depth to get velocity
    return t, np.nan_to_num(v), z


def topography(x, y):
    """ Bed elevation at points (x, y): one step per column, constant across both rows """
    col = np.floor((np.asarray(x) - ORIGIN[0]) / DX).astype(int)
    col = np.clip(col, 0, NX - 1)   # guards against points on the far edge or float round-off
    return BEDLEVEL[col]


def make_anuga_domain(run_dir):
    import anuga

    # Identical ANUGA domain as DFM but with each cell split into 4 triangles
    domain = anuga.rectangular_cross_domain(NX, NY, NX*DX, NY*DY, origin=ORIGIN)
    domain.set_datadir(str(run_dir))
    
    # Set uniform depth and momentum for tests that check quantities
    domain.set_quantity("stage", 1.5)
    domain.set_quantity("elevation", topography, location="centroids")
    domain.set_quantity("friction", 0.03)

    wall = anuga.Reflective_boundary(domain)
    def wl_func(t):
        """ Repeating boundary stage: one WL_SERIES cycle every ETS_SECONDS """
        return float(np.interp(t % ETS_SECONDS, 
                               np.arange(len(WL_SERIES)) * HYDRO_INT,
                               WL_SERIES))
    time_bndy = anuga.Time_boundary(domain, function=lambda t: [wl_func(t), 0.0, 0.0])
    domain.set_boundary({'left': time_bndy, 'right': wall, 'top': wall, 'bottom': wall}) 

    domain.set_low_froude(1)

    return domain