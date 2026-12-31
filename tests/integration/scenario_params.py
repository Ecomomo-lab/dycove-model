"""
This file contains inputs, constants, and expected values for the range of tests
  used for both DFM and ANUGA.
"""

import numpy as np

# Ramp/stepped bed level, one z value for each column
BEDLEVEL = np.array([-1.75, -1.25, -0.75, -0.25, 0.25, 0.75, 1.25, 1.75])

# Water levels prescribed at the boundary (every 30 mins, must be equal to HYDRO_INT)
WL_SERIES = np.array([1.5, 1.5, 0.75, 0, -0.75, -1.5, -1.5, -1.5, -0.75, 0, 0.75, 1.5, 1.5])

# Static simulation time frame parameters
ETS_SECONDS = 21600
N_ETS = 12
HYDRO_INT = 1800  # 900 seconds is default hydro interval, but we double it to match the WL_SERIES
N_SUBSTEPS = ETS_SECONDS // HYDRO_INT  #  number of samples taken in one ETS
MAP_INTERVAL = 3600  # interval for saving map outputs to *_map.nc file

SPECIES = ("specA", "specB")

# Attribute names used to signify no mortality, we adjust these if we turn mortality off
MORT_KEY_FLAGS = ["flood_no_mort", "desic_no_mort", "uproot_no_mort"]

# Expected fractions in each cell (one row) after colonization, without mortality
EXP_FRAC_NO_MORT = {
    "specA": np.array([0.0, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.0]),  # only wet & dry cells
    "specB": np.array([0.5, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.0]),  # only wet cells, less than 0.5 based on available room
}
COLONIZED_COLS = {"specA": [1, 2, 3, 4, 5, 6], "specB": [0, 1, 2, 3, 4, 5, 6]}

DENSE_STEMDENS = 1000  # stem density to use to test vegetation effect
VEG_COLS = [0, 1, 2, 3, 4, 5, 6]   # col 7 is always dry, so never colonized
TEST_COL = 3    # middle column to test to see velocity changes
COUPLING_COL_ETS = (4, 5)   # start_col_ets, end_col_ets for the coupling tests, need to shift it up by one

SLOWDOWN_FACTOR = 0.9  # should find a slowdown of at least this factor