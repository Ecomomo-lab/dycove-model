###############################################################
#  simulation_data.py
###############################################################

import datetime as dt
import numpy as np
import time
from dataclasses import dataclass, field

from dycove.utils.simulation_reporting import Reporter
from dycove.constants import FL_DR

r = Reporter()


@dataclass
class SimulationTimeState:
    """
    Tracks and manages simulation time state variables.

    This class handles both the hydrodynamic and eco-morphodynamic 
    time scales, including conversions between them.

    Attributes
    ----------
    eco_year : int
        Current ecological year in the simulation.
    ets : int
        Current ecological time step.
    sim_time : float
        Simulation time in units given by `sim_time_unit`.
    sim_time_unit : str
        Unit of `sim_time`. Must be either `'hydrodynamic days'` or 
        `'eco-morphodynamic years'`.
    n_ets : int
        Number of ecological time steps per year.
    veg_interval : int
        Time interval (in seconds) between vegetation updates.
    hydro_interval : int
        Time interval (in seconds) between hydrodynamic updates 
        (updates to :class:`HydrodynamicStats`).
    veg_active : bool
        Flag if vegetation is active.
    morfac : int
        Morphological acceleration factor from the morphodynamic model.
    vegfac : int, optional
        Vegetation acceleration factor. If None, it is computed automatically.
    refdate : datetime
        Reference start date of the simulation.
    hydrotime_seconds : int
        Accumulated hydrodynamic simulation time in seconds.

    Computed Attributes
    -------------------
    days_per_year : float
        Implied number of days per ecological year.
    hydro_sim_days : float
        Total hydrodynamic days elapsed in the simulation.
    veg_sim_years : float
        Total eco-morphodynamic years elapsed.
    time_0 : float
        Wall-clock timestamp of simulation start.
    times_elapsed : list
        List of elapsed wall-clock times at updates.
    n_veg_steps : int
        Total number of ecological steps in the simulation.
    n_hydro_substeps : int
        Number of hydrodynamic steps per ecological step.
    n_hydro_steps : int
        Number of loops for non-vegetation simulations.
    hydrotime_date : datetime
        Current simulation date based on hydrodynamic time.
    """
    
    eco_year: int
    ets: int
    sim_time: float
    sim_time_unit: str
    n_ets: int
    veg_interval: int
    hydro_interval: int
    veg_active: bool
    morfac: int | None = None
    ecofac: int | None = None
    refdate: dt.datetime = field(default_factory=lambda: dt.datetime.now())
    hydrotime_seconds: int = 0
    
    # Computed attributes
    days_per_year: float = field(init=False)
    hydro_sim_days: float = field(init=False)
    veg_sim_years: float = field(init=False)
    time_0: float = field(init=False)
    times_elapsed: list = field(init=False)
    n_veg_steps: int = field(init=False)
    n_hydro_substeps: int = field(init=False)
    n_hydro_steps: int = field(init=False)
    hydro_simstep_interval: int = field(init=False)
    hydrotime_date: dt.datetime = field(init=False)
    

    def __post_init__(self):
        """ Initialize computed attributes and validate inputs. """
        self.time_0 = time.time()
        self.times_elapsed = []
        
        # Compute/validate ecofac first
        self.compute_ecofac()
        
        # Compute days_per_year based on ecofac
        self.compute_days_per_year()
        
        # Use days_per_year to compute time conversions
        self.hydro_sim_days, self.veg_sim_years = self.compute_time_conversions()
        
        # Compute step counts for vegetation simulations
        self.n_veg_steps, self.n_hydro_substeps, self.n_hydro_steps = self.compute_step_counts()

        # Compute duration of simulation steps for non-vegetation simulations
        self.hydro_simstep_interval = self.compute_hydro_simstep_interval()


    @property
    def vegtime_date(self) -> dt.datetime:
        return self.refdate + dt.timedelta(seconds=self.hydrotime_seconds * self.ecofac)


    def advance_time(self, seconds: int):
        self.hydrotime_seconds += seconds


    def update_ets(self):
        if self.ets < self.n_ets:
            self.ets += 1
        else:
            self.ets = 1
            self.eco_year += 1


    def compute_ecofac(self):
        """
        Determine ecological acceleration factor, prioritizing: 
        model morfac > input value > derived value.
        """
        # Check that input ecofac matches morfac if morphology is on
        if self.ecofac is not None:
            if self.morfac and self.morfac != self.ecofac:
                msg = ("MORFAC mismatch: when morphology is on (.mor file exists), input ecofac must "
                       "either equal the DFM morfac value or be left as None.")
                r.report(msg, level="ERROR")
                raise ValueError(msg)
        else:
            # Use morfac from model if morphology is on
            if self.morfac:
                msg = f"Using morfac = {self.morfac:d} from morphology file as ecofac."
                r.report(msg, level="INFO")
                self.ecofac = self.morfac
            # Otherwise, compute ecofac implied from vegetation coupling times
            elif self.veg_active:
                # Compute ideal (continuous) ecofac
                ecofac_est = (86400 * 365.) / (self.veg_interval * self.n_ets)
                # Round to nearest whole number
                self.ecofac = int(round(ecofac_est))
                
                msg = (f"Computed ecofac = {self.ecofac:d}, derived from veg_interval and n_ets "
                       f"(rounded from {ecofac_est:.3f})")
                r.report(msg, level="INFO")
            # else: ecofac stays as None
    

    def compute_days_per_year(self):
        """
        Compute the implied 'days per year' from ecofac, veg_interval, and n_ets.
        Validate that the result is reasonable (350-380 days).
        """
        if self.ecofac:  # no ecofac at this point only if veg is not active and no morphology
            self.days_per_year = (self.ecofac * self.veg_interval * self.n_ets) / 86400.
            
            if 350 <= self.days_per_year <= 380:
                msg = f"ecofac = {self.ecofac:d} corresponds to {self.days_per_year:.2f} days per year, OK."
                r.report(msg, level="INFO")
            # Don't raise error if morph is on but no veg; default veg_interval/n_ets may not match with morfac/ecofac
            elif self.veg_active:
                msg = (f"Input parameters (ecofac = {self.ecofac:d}, veg_interval = {self.veg_interval}, "
                       f"and n_ets = {self.n_ets}) correspond to {self.days_per_year:.2f} days per year. "
                       "Please check these three inputs for consistency. "
                       "Note that the ecofac input argument can be left out (None) to have it computed "
                       "automatically based on veg_interval and n_ets.")
                r.report(msg, level="ERROR")
                raise ValueError(msg)


    def compute_time_conversions(self):
        """ Convert between hydrodynamic days and eco-morphodynamic years. """
        veg_sim_years = 0.
        if self.sim_time_unit == 'hydrodynamic days':
            hydro_sim_days = self.sim_time
            if self.ecofac:
                veg_sim_years = self.sim_time * self.ecofac / self.days_per_year
        elif self.sim_time_unit == 'eco-morphodynamic years':
            if self.ecofac:
                veg_sim_years = self.sim_time
                hydro_sim_days = self.sim_time * self.days_per_year / self.ecofac
            else:
                msg = ("No vegetation object was specified for this simulation and morphology "
                       "is not active/available, but sim_time_unit == 'eco-morphodynamic years'. "
                       "Either rerun the simulation using sim_time_unit == 'hydrodynamic days', "
                       "activate morphology/MORFAC, or add a vegetation object.")
                r.report(msg, level="ERROR")
                raise ValueError(msg)   
        else:
            msg = f"Invalid sim_time_unit: '{self.sim_time_unit}'. Must be 'hydrodynamic days' or 'eco-morphodynamic years'."
            r.report(msg, level="ERROR")
            raise ValueError(msg)
        
        return hydro_sim_days, veg_sim_years


    def compute_step_counts(self):
        n_veg_steps = 0
        n_hydro_substeps = 0
        n_hydro_steps = 0
        if self.veg_active:
            n_veg_steps = int(self.veg_sim_years * self.n_ets)
            n_hydro_substeps = int(self.veg_interval / self.hydro_interval)
        else:
            # Compute step counts for non-vegetation simulations
            n_hydro_steps = int(self.hydro_sim_days / self.veg_interval * 86400.)
        return n_veg_steps, n_hydro_substeps, n_hydro_steps


    def compute_hydro_simstep_interval(self):
        if self.veg_active:
            return 0
        else:
            # In case of uneven division with veg_interval, compute actual step duration
            return int(self.hydro_sim_days * 86400. / self.n_hydro_steps)


@dataclass
class HydrodynamicStats:
    """
    Stores hydrodynamic model outputs used to compute vegetation responses.

    Tracks water depths, velocities, and flood statistics across the computational grid.

    Attributes
    ----------
    n_hydro_substeps : int
        Number of hydrodynamic steps per ecological step. Passed from ``SimulationTimeState`` instance.
    n_cells : int
        Number of grid cell areas (length of model quantity arrays)
    fl_dr : float
        Wet/dry threshold [m]; passed from constants.py).   
    h_min : numpy.ndarray
        Minimum water depth observed in each cell during the hydrodynamic interval.
    h_max : numpy.ndarray
        Maximum water depth observed in each cell during the hydrodynamic interval.
    v_maxs : numpy.ndarray
        2-D array of max velocities observed during the hydrodynamic interval (``n_hydro_substeps``, ``n_cells``).
    flood_counts : numpy.ndarray
        Number of timesteps each cell was flooded during the hydrodynamic interval.
    bedlevel_0 : numpy.ndarray
        Bed elevations per cell before the hydrodynamic interval.
    bedlevel_f : numpy.ndarray
        Bed elevations per cell after the hydrodynamic interval.

    Properties
    ----------
    bedlevel_diff : numpy.ndarray
        Change in bed elevation (``bedlevel_f - bedlevel_0``).

    Methods
    -------
    flood_frac()
        Compute the fraction of time each cell was flooded over ``n_hydro_substeps``.
    dry_frac()
        Compute the fraction of time each cell was dry over ``n_hydro_substeps``.
    v_max_95th()
        Compute 95th percentile of velocity at each cell across ``n_hydro_substeps``.
    reset()
        Initialize or reset all arrays.
    update(i, vel, depth)
        Update minimum/maximum values and flood counts using new hydrodynamic data.
    """
    
    n_hydro_substeps: int
    n_cells: int
    fl_dr: float = FL_DR
    h_min: np.ndarray | None = None
    h_max: np.ndarray | None = None
    v_maxs: np.ndarray | None = None
    flood_counts: np.ndarray | None = None
    bedlevel_0: np.ndarray | None = None
    bedlevel_f: np.ndarray | None = None


    @property
    def bedlevel_diff(self) -> np.ndarray:
        return self.bedlevel_f - self.bedlevel_0
    

    def flood_frac(self) -> np.ndarray:
        # Fraction of time cells were flooded over ets
        return self.flood_counts / self.n_hydro_substeps
    

    def dry_frac(self) -> np.ndarray:
        # Fraction of time cells were dry over ets
        return (self.n_hydro_substeps - self.flood_counts) / self.n_hydro_substeps
    

    def v_max_95th(self) -> np.ndarray:
        return np.percentile(self.v_maxs, 95, axis=0)
    

    def reset(self):
        # Reset all entries to a non-limiting condition
        self.h_min = np.full(self.n_cells, np.inf)
        self.h_max = np.full(self.n_cells, -np.inf)
        self.v_maxs = np.zeros((self.n_hydro_substeps, self.n_cells))
        self.flood_counts = np.zeros(self.n_cells)


    def update(self, i, vel, depth):
        # Update arrays of min/max hydro variables
        np.minimum(self.h_min, depth, out=self.h_min)
        np.maximum(self.h_max, depth, out=self.h_max)
        self.v_maxs[i] = vel
        # Add to count of flooded/dry cells
        self.flood_counts[depth >= self.fl_dr] += 1
