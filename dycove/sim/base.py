###############################################################
#  base.py
###############################################################

from abc import ABC, abstractmethod
import traceback
from typing import Callable
import numpy as np

from dycove.sim.coupler import VegetationCoupler
from dycove.sim.simulation_data import SimulationTimeState, HydrodynamicStats
from dycove.sim.outputs import OutputManager
from dycove.utils.simulation_reporting import Reporter

r = Reporter()


class HydroSimulationBase(ABC):
    """
    Base class for running hydrodynamic simulations.

    This class is model-agnostic: it is a high-level wrapper that manages the time 
    stepping logic, both for the hydrodynamic and vegetation components.
    
    Model-specific computations are delegated to the appropriate 
    :class:`~dycove.sim.base.HydroEngineBase`.
    Tracking of simulation time state variables is delegated to the 
    :class:`~dycove.sim.simulation_data.SimulationTimeState` dataclass.
    Calculation of hydrodynamic statistics relevant for vegetation processes is 
    handled by the :class:`~dycove.sim.simulation_data.HydrodynamicStats` dataclass.
    Coupling logic between vegetation and hydrodynamic models is managed by 
    :class:`~dycove.sim.coupler.VegetationCoupler`.
    Writing of output files is performed by the 
    :class:`~dycove.sim.outputs.OutputManager` class.
    """

    def __init__(self, engine):
        self.engine = engine
        self.veg_active = True if self.engine.veg else False
        self.veg_coupler = VegetationCoupler(engine) if self.veg_active else None


    def run_simulation(self, 
                       sim_time,
                       sim_time_unit,
                       n_ets=14, 
                       veg_interval=43200, 
                       hydro_interval=900, 
                       save_interval=3600,
                       ecofac=None,
                       save_frequency=1,
                       save_mortality=True,
                       ):
        """
        Run a full simulation over the specified time period.

        This method handles the main simulation loop, including:
        
        - Initializing the engine
        - Creating :class:`~dycove.sim.simulation_data.SimulationTimeState` and
          :class:`~dycove.sim.simulation_data.HydrodynamicStats` objects
        - Running vegetation and hydrodynamic loops
        - Saving outputs

        Parameters
        ----------
        sim_time : float
            Simulation duration in units of ``sim_time_unit``.
        sim_time_unit : str
            Either ``'hydrodynamic days'`` or ``'eco-morphodynamic years'``.
            Determines interpretation of ``sim_time``.
        n_ets : int, optional
            Number of ecological time steps per vegetation year. Default is 14.
            Must be divisible by save_frequency.
        veg_interval : int, optional
            Time interval in seconds between vegetation updates.
            Default is 43200 (12 hours).
        hydro_interval : int, optional
            Time interval in seconds between hydrodynamic substeps.
            Default is 900 (15 minutes).
        save_interval : int, optional
            Interval in seconds for writing ANUGA outputs. Default is 3600 (1 hour).
        ecofac : int, optional
            Ecological (vegetation) acceleration factor relative to hydrodynamics.
            Must equal ``MORFAC`` if Delft3D morphology is enabled. If ``None``,
            it is computed automatically.
        save_frequency : int, optional
            Integer defining an output "skip" interval, e.g., 2 means skip every 
            other ETS when writing output files. Default is 1 (no skip). Must be a 
            factor of ``n_ets``.
        save_mortality : bool, optional
            Flag for saving mortality fractions with vegetation output.
        """

        eco_args = {"n_ets": (n_ets, 14),  # actual vs. default arguments
                    "veg_interval": (veg_interval, 43200),
                    "ecofac": (ecofac, None),
                    "save_freq": (save_frequency, 1)
                    }
        self.verify_eco_args(eco_args)

        self.outputs = OutputManager(self.engine, save_frequency, save_mortality)

        self.engine.initialize()

        # If engine has save_interval attribute (ANUGA), pass it here
        if hasattr(self.engine, "save_interval"):
            self.engine.save_interval = save_interval

        # Define object to hold all static and dynamic variables related to the simulation time frame
        self.simstate = SimulationTimeState(eco_year=1, ets=1, sim_time=sim_time, sim_time_unit=sim_time_unit,
                                            n_ets=n_ets, veg_interval=veg_interval, hydro_interval=hydro_interval,
                                            veg_active=self.veg_active,
                                            morfac=self.engine.get_morfac(),  # None if N/A
                                            ecofac=ecofac,
                                            refdate=self.engine.get_refdate()
                                            )
        # Define object to hold all hydrodynamic statistics relevant for vegetation processes
        self.hydrostats = HydrodynamicStats(n_hydro_substeps=self.simstate.n_hydro_substeps,
                                            n_cells=self.engine.get_cell_count()
                                            )

        self.engine.check_simulation_inputs(self.simstate)

        r.print_model_time_info(self.simstate, self.veg_active)

        # Loop over all Ecological Time Steps
        if not self.veg_active:
            self.run_simulation_without_vegetation()
        else:
            self.outputs.save_eco_sim_metadata(self.simstate)
            self.run_simulation_with_vegetation()

        self.finalize_simulation()


    def verify_eco_args(self, inputs: dict):
        non_default_inputs = [values[0] != values[1] for name, values in inputs.items()]
        if any(non_default_inputs) and not self.veg_active:
            msg = ("No vegetation object was specified for this simulation but one or more "
                   "vegetation-related inputs to run_simulation() (n_ets, veg_interval, "
                   "ecofac, and/or save_frequency) were given non-default values. If the "
                   "intent was to run a non-vegetation simulation, please leave vegetation-"
                   "related inputs as their default values.")
            r.report(msg, level="ERROR")
            raise ValueError(msg)

        if inputs["n_ets"][0] % inputs["save_freq"][0] != 0:
            msg = ("Argument save_frequency must be a factor of n_ets so that outputs are "
                   "saved at the same ETS every ecological year.")
            r.report(msg, level="ERROR")
            raise ValueError(msg)
        

    def run_simulation_without_vegetation(self):
        for hts in range(self.simstate.n_hydro_steps):
            r.print_runtime_updates(self.simstate, hts, self.veg_active)
            self.hydro_step(self.simstate.hydro_simstep_interval)  # run a big step


    def run_simulation_with_vegetation(self):
        for vts in range(self.simstate.n_veg_steps):
            r.print_runtime_updates(self.simstate, vts, self.veg_active)
            self.veg_coupler.update_vegetation(vts, self.simstate, self.hydrostats, self.outputs)
            self.eco_hydro_loop(self.simstate.n_hydro_substeps, self.simstate.hydro_interval)


    def eco_hydro_loop(self, n_substeps, interval):
        """
        Advance hydrodynamics over all substeps within the current vegetation step.

        Computes min/max water depths, maximum velocities, and flooding
        statistics (HydrodynamicStats) required for vegetation updates.
        """
        
        # Add empty placeholders for hydro stats like hmin, vmax, etc
        self.hydrostats.reset()

        # Get bed level before hydro loop (irrelevent if mor=0)
        self.hydrostats.bedlevel_0 = self.engine.get_elevation()

        # Run inner loop of smaller hydrodynamic intervals
        for hts in range(n_substeps):
            self.hydro_step(interval)
            velocity, depth = self.engine.get_velocity_and_depth()
            self.hydrostats.update(hts, velocity, depth)

        # Get bed level changes (irrelevent if mor=0)
        self.hydrostats.bedlevel_f = self.engine.get_elevation()


    def hydro_step(self, seconds):
        """ Advance hydrodynamics by a specified interval """
        self.engine.step(seconds)
        self.simstate.advance_time(seconds)


    def finalize_simulation(self):
        self.engine.barrier()
        r.report("Merging outputs, cleaning up, and finalizing simulation...")
        self.engine.map_merge()
        self.outputs.reconcile_vegetation_output()
        self.engine.cleanup()
        r.report("Simulation complete!")


class HydroEngineBase(ABC):
    """
    Abstract interface for hydrodynamic engines.
    
    All hydrodynamic models must implement these abstract methods to be compatible with the 
    base hydrodynamic simulation class.

    We have also added a constructor to abstract the MPI configuration here instead of
    separately in each engine class.
    """

    def __init__(self):
        """ Configure MPI state for serial or parallel model execution. """

        self.barrier: Callable[[], None]

        try:
            from mpi4py import MPI

        except ModuleNotFoundError as e:
            if e.name != "mpi4py":
                raise  # in case there's another error aside from not being installed

            # Fall back to serial mode
            r.report("mpi4py library not detected, running simulation in serial mode.")
            self.comm = None
            self.rank = 0
            self.numprocs = 1
            self.barrier = lambda: None
            return

        self.comm = MPI.COMM_WORLD
        self.rank = self.comm.rank
        self.numprocs = self.comm.size
        self.barrier = self.comm.Barrier


    def is_parallel(self):
        return self.numprocs > 1


    def get_morfac(self):
        """
        Return the simulation MORFAC value. If specific engine class has no get_morfac() method, 
        it inherits this method and returns None.
        """
        return None


    # --------------------------------------------------------
    # Common vegetation file merge methods
    # --------------------------------------------------------  

    def merge_parallel_veg(self, veg_output_dir, file_index, save_as_netcdf):
        """
        Merge rank-local DYCOVE vegetation files into a global file.

        This method bridges output handling from outputs.py with the merge method
        of the specific model engine.
        """
        
        self.barrier()
        assert self.comm is not None  # for Pylance...
        error = None

        if self.rank == 0:
            try:
                self.run_vegetation_file_merge(veg_output_dir, file_index, save_as_netcdf)
            except Exception as exc:
                r.report(traceback.format_exc(), level="ERROR")
                error = (f"Parallel vegetation file merge failed: {type(exc).__name__}: {exc}")

        # Share the error with all ranks
        error = self.comm.bcast(error, root=0)
        if error is not None:
            raise RuntimeError(error)


    @staticmethod
    def remove_proc_files(proc_files, missing_ok=True):
        """ Remove/unlink parallel files after merging is complete. """
        for proc_file in proc_files:
            try:
                proc_file.unlink(missing_ok=missing_ok)
            except OSError as exc:
                r.report(f"Could not remove {proc_file}: {exc}", level="WARNING")


    @staticmethod
    def remove_proc_dirs(n_procs, veg_dir):
        for p_rank in range(n_procs):
            veg_proc_dir = veg_dir / f"proc{p_rank}"
            try:
                veg_proc_dir.rmdir()
            except OSError as exc:
                r.report(f"Could not remove directory {veg_proc_dir}: {exc}", level="WARNING")


    # --------------------------------------------------------
    # Abstract methods
    # --------------------------------------------------------    

    @abstractmethod
    def initialize(self):
        """ Prepare engine to run (allocate memory, read/check inputs, print start, etc.) """
        pass

    @abstractmethod
    def step(self, seconds: int):
        """
        Advance the hydrodynamic model forward by a given number of seconds.
        
        ANUGA implements this by looping with domain.evolve(), while DFM calls dimr.update().
        """
        pass

    @abstractmethod
    def map_merge(self):
        """ Merge map files of hydro/morpho model. """
        pass

    @abstractmethod
    def cleanup(self):
        """ Clean up resources and remove parallel files. """
        pass

    # @abstractmethod
    # def get_rank(self):
    #     """ Get current parallel processor/rank. """
    #     pass
    # NT: leaving this here for now in case future models require another refactoring
    #     or different parallelization method

    @abstractmethod
    def get_refdate(self):
        """ 
        Get model reference date as a datetime object. 
        Required for now, only really used by DFM. 
        """
        pass

    @abstractmethod
    def get_cell_count(self) -> int:
        """ Return number of active grid cells in the model. """
        pass

    @abstractmethod
    def get_cell_xy_coords(self) -> int:
        """ Return arrays of x and y coordinates at cell centers. """
        pass

    @abstractmethod
    def get_elevation(self) -> np.ndarray:
        """ Return array of bed elevations at cell-centers. """
        pass

    @abstractmethod
    def get_velocity_and_depth(self) -> tuple[np.ndarray, np.ndarray]:
        """
        Return velocity magnitude and depth arrays at cell-centers.
        """
        pass

    @abstractmethod
    def get_vegetation(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """ Return stem dens., diam., and height arrays from numerical model. """
        pass

    @abstractmethod
    def set_vegetation(self, stemdens, stemdiam, stemheight):
        """ Push vegetation arrays back into the numerical model. """
        pass

    @abstractmethod
    def check_simulation_inputs(self, simstate):
        """ Perform checks on simulation time inputs. """
        pass

    @abstractmethod
    def run_vegetation_file_merge(self, outputdir, file_index, save_as_netcdf):
        """ 
        Merge vegetation output files across MPI subdomains into single files. 
        """
        pass

    # @abstractmethod
    # def merge_parallel_veg(self, outputdir, file_index, save_as_netcdf):
    #     """ 
    #     Merge vegetation output files across MPI subdomains into single files. 
        
    #     Arguments come from OutputManager in outputs.py.
    #     """
    #     pass