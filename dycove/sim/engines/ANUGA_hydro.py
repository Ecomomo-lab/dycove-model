###############################################################
#  ANUGA_hydro.py
###############################################################

from datetime import datetime
import numpy as np
import xarray as xr
from pathlib import Path
import traceback

from dycove.sim.base import HydroSimulationBase, HydroEngineBase
from dycove.sim.engines.ANUGA_baptist import Baptist_operator
from dycove.utils.simulation_reporting import Reporter
from dycove.constants import H_LIM_VELOCITY


r = Reporter()

class ANUGA(HydroSimulationBase):
    """
    Hydrodynamic simulation wrapper for the ANUGA model.

    This class connects the generic :class:`~dycove.sim.base.HydroSimulationBase` 
    interface to the ANUGA hydrodynamic engine 
    :class:`~dycove.sim.base.engines.ANUGA_hydro.AnugaEngine`.

    Notes
    -----
    - The ANUGA ``domain`` object is expected to be pre-constructed by the user.
      This preserves the typical ANUGA workflow where domains are created
      directly in Python scripts.
    - All higher-level logic that can be abstracted from the engine classes is
      handled in :class:`~dycove.sim.base.HydroSimulationBase`; all low-level 
      model interactions are delegated to 
      :class:`~dycove.sim.base.engines.ANUGA_hydro.AnugaEngine`.

    """

    def __init__(self, anuga_domain, vegetation=None):
        # Build ANUGA engine
        engine = AnugaEngine(anuga_domain, vegetation)
        # Pass ANUGA engine to the base class
        super().__init__(engine)
    

class AnugaEngine(HydroEngineBase):
    """ 
    Engine interface for ANUGA hydrodynamic model.

    This engine:
    
    - Holds the ANUGA domain object.
    - Reads/writes flow and vegetation state directly through Python objects
      (unlike BMI-based engine used for Delft3D FM).
    - Contains all methods that are specific to the ANUGA model.

    Parameters
    ----------
    anuga_domain : anuga.domain
        The pre-constructed computational domain.
    vegetation : VegetationSpecies or MultipleVegetationSpecies, optional
        Vegetation object passed down from the base simulation.

    Notes
    -----
    - ANUGA runs in many short `domain.evolve()` loops (see 
      :meth:`~dycove.sim.engines.ANUGA_hydro.AnugaEngine.step`) 
      rather than one long simulation call; the ``skip_step`` mechanism 
      prevents duplicate first timesteps across loops.
    - Parallel execution (if enabled) requires merging local vegetation states
      after simulation; see 
      :meth:`~dycove.sim.engines.ANUGA_hydro.AnugaEngine.merge_parallel_veg`.
    """

    def __init__(self, anuga_domain, vegetation=None):

        super().__init__()  # sets MPI attributes

        self.domain = anuga_domain
        self.model_dir = self.domain.get_datadir()

        # Passing vegetation as attribute of the engine
        self.veg = vegetation

        # With DYCOVE-ANUGA, we run many consecutive "domain.evolve" loops, rather than just one big loop.
        # We don't want to skip the first step for the first of these loops, but for every other loop, we do.
        # Otherwise, we get repeated steps.
        self.skip_step = False

        # Interval (seconds) for saving ANUGA output, this is just a placeholder.
        # Actual value is set via run_simulation() and used as argument to domain.evolve()
        self.save_interval = 3600


    def initialize(self):
        # ANUGA doesn't have an "initialize" method like DFM.
        # But we can include some required steps here rather than just having an empty method.
        if self.veg is not None:
            self.Baptist = Baptist_operator(self.domain, 
                                            veg_diameter=0, 
                                            veg_density=0, 
                                            veg_height=0, 
                                            drag=self.veg.get_drag())
        self.morphology = False
        

    def step(self, seconds):
        # Normally, all processes in ANUGA would be performed within the domain.evolve() loop at each
        #   yieldstep, but for consistency across all potential models, we wrap it up here under the 
        #   "step" method.
        # If performing a "big" step, reduce yieldstep so it equals save_interval
        yieldstep = min(seconds, self.save_interval)
        self.barrier()
        for t in self.domain.evolve(yieldstep=yieldstep, 
                                    outputstep=self.save_interval,
                                    duration=seconds,
                                    skip_initial_step=self.skip_step):
            if self.rank == 0:
                r.report(self.domain.timestepping_statistics())    
            # Skip initial yieldstep for all future loops, to avoid rerunning yieldsteps at "restart"
            self.skip_step = True

        # Enforces wait time for all cores so they catch up to each other when this is called (ignored if not parallel)
        self.barrier()


    def map_merge(self):
        if self.is_parallel():
            # Don't remove pll sww files yet because they are needed for vegetation file merging
            self.domain.sww_merge(delete_old=False)


    def cleanup(self):
        # Remove pll sww files
        if self.is_parallel() and self.rank == 0:
            self.remove_parallel_files()


    def get_refdate(self):
        # Hardcoded for now, because DFM requires this in input file. TODO: fix or remove
        return datetime(2001, 1, 1)   
    

    def get_cell_count(self):
        return len(self.get_elevation())


    def get_cell_xy_coords(self):
        # Return arrays of x and y coordinates at cell centers
        return self.domain.get_centroid_coordinates()

    
    def get_elevation(self):
        return self.domain.quantities["elevation"].centroid_values


    def get_velocity_and_depth(self):
        stage = self.domain.quantities["stage"].centroid_values
        depth = stage - self.get_elevation()
        xmom = self.domain.quantities["xmomentum"].centroid_values
        ymom = self.domain.quantities["ymomentum"].centroid_values
        # Convert depth-averaged momentum to velocity
        with np.errstate(divide="ignore", invalid="ignore"):
            # Ignore velocities where depth is insufficient
            xvel = np.where(depth < H_LIM_VELOCITY, 0., xmom/depth)
            yvel = np.where(depth < H_LIM_VELOCITY, 0., ymom/depth)
        velocity = np.sqrt(xvel**2 + yvel**2)
        return velocity, depth


    def get_vegetation(self):
        # Pull directly from Baptist operator
        stemdensity = self.Baptist.veg_density.centroid_values
        stemdiameter = self.Baptist.veg_diameter.centroid_values
        stemheight = self.Baptist.veg_height.centroid_values
        return stemdensity, stemdiameter, stemheight
    

    def set_vegetation(self, stemdensity, stemdiameter, stemheight):
        # Update Baptist operator with new quantities
        self.Baptist.set_vegetation(veg_diameter=stemdiameter,
                                    veg_density=stemdensity,
                                    veg_height=stemheight,
                                    )
            

    def check_simulation_inputs(self, simstate):
        # Nothing implemented/needed yet
        pass


    # --------------------------------------------------------
    # merge_parallel_veg
    # --------------------------------------------------------

    # def merge_parallel_veg(self, outputdir, file_index, save_as_netcdf):
    #     """ Abstracted to base.py """

    def run_vegetation_file_merge(self, veg_output_dir, file_index, save_as_netcdf):

        sww_file_list = self.get_sww_file_list()

        tris_l2g, tris_full_flag = [], []
        for sww_file in sww_file_list:
            with xr.open_dataset(sww_file, engine="scipy") as sww:
                tris_l2g.append(sww["tri_l2g"].values)
                tris_full_flag.append(sww["tri_full_flag"].values)

        n_global = int(max(tri.max() for tri in tris_l2g) + 1)

        proc_files_all = []
        n_merged, n_skipped = 0, 0

        for year in file_index:
            for ets in file_index[year]:
                for fname in file_index[year][ets]:

                    local_data, ranks = [], []
                    merged_attrs = None

                    for p_rank in range(self.numprocs):
                        proc_file = veg_output_dir / f"proc{p_rank}" / f"{fname}_proc{p_rank}.nc"

                        if not proc_file.exists():
                            continue

                        with xr.open_dataset(proc_file) as c_sub:
                            if merged_attrs is None:
                                merged_attrs = dict(c_sub.attrs)

                            local_data.append({k: v.values for k, v in c_sub.data_vars.items()})

                        ranks.append(p_rank)
                        proc_files_all.append(proc_file) 

                    if merged_attrs is None:
                        n_skipped += 1
                        continue

                    merged = self.merge_local_to_global(
                        local_data,
                        ranks, 
                        tris_l2g,
                        tris_full_flag,
                    )
        
                    # Add n_cells as output attribute for expanding to grid when plotting
                    merged_attrs["n_cells"] = n_global

                    save_as_netcdf(veg_output_dir, fname, merged, saved_attrs=merged_attrs)

                    n_merged += 1

        self.remove_proc_files(proc_files_all)
        self.remove_proc_dirs(self.numprocs, veg_output_dir)

        r.report(f"Vegetation file merge: {n_merged} cohort files written, "
                 f"{n_skipped} cohorts had no rank files. ")
        

    @staticmethod
    def merge_local_to_global(local_data: list[dict[str, np.ndarray]],
                              ranks: list[int],
                              tris_l2g: list[np.ndarray],
                              tris_full_flag: list[np.ndarray],
                              ) -> dict[str, np.ndarray]:
        """
        Merge per-processor local arrays into global arrays using
        local-to-global index mappings.
        """
        gid_parts = []
        merged_parts: dict[str, list[np.ndarray]] = {}

        for p_vars, p in zip(local_data, ranks):
            local_idx = np.asarray(p_vars["cell_idx"], dtype=np.int64).reshape(-1)
            local_idx_real = np.asarray(tris_full_flag[p][local_idx], dtype=bool)  # drop ghost cells
            gid_parts.append(tris_l2g[p][local_idx[local_idx_real]].astype(np.int64))

            for key, values in p_vars.items():
                if key == "cell_idx":
                    continue

                values = np.asarray(values).reshape(-1)
                if len(values) != len(local_idx):
                    raise RuntimeError(
                        f"Processor {p}: variable {key!r} has length {len(values)}, "
                        f"expected {len(local_idx)} (length of cell_idx)."
                    )
                merged_parts.setdefault(key, []).append(values[local_idx_real])

        merged_idx = np.concatenate(gid_parts)
        order = np.argsort(merged_idx)
        merged = {"cell_idx": merged_idx[order].astype(np.int32)}
        for key, parts in merged_parts.items():
            merged[key] = np.concatenate(parts)[order]

        return merged


    def remove_parallel_files(self):
        sww_file_list = self.get_sww_file_list()
        self.remove_proc_files(sww_file_list, missing_ok=False)


    def get_sww_file_list(self):
        sww_name = self.domain.get_name()
        base_name = sww_name[:-2]  # works because my_id == 0 for call to this method
        sww_dir = Path(self.domain.get_datadir()).resolve()  # absolute file path

        sww_file_list = [sww_dir / f"{base_name}_{p}.sww" for p in range(self.numprocs)]
        missing = [str(f) for f in sww_file_list if not f.exists()]
        if missing:
            raise FileNotFoundError("Missing parallel SWW file(s): " + ", ".join(missing))

        return sww_file_list