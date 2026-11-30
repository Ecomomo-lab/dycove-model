###############################################################
#  DFM_hydro.py
###############################################################

import traceback
import os
import sys
from types import ModuleType
from datetime import datetime
from pathlib import Path
import numpy as np
import xarray as xr

from dycove.sim.base import HydroSimulationBase, HydroEngineBase
from dycove.sim.engines.DFM_mdu_config import MduConfig
from dycove.sim.engines.DFM_parallel_config import PartitionMapper
from dycove.utils.simulation_reporting import Reporter
from dycove.constants import H_LIM_VELOCITY
from dycove import dfm_mdu_varnames as dvars


r = Reporter()

def _import_bmi():
    """ Lazy loading of bmi wrapper to avoid import errors when DFM will not be tested/used. """
    try:
         # need to mock this due to incompatibility with updated setuptools versions (python 3.7+)
        sys.modules['pkg_resources'] = ModuleType('pkg_resources')
        from bmi.wrapper import BMIWrapper
        return BMIWrapper
    except ImportError:
        msg = ("The `bmi` package is not installed. "
               "Refer to the documentation for installation instructions.")
        r.report(msg, level="ERROR")
        raise ImportError(msg)


class DFM(HydroSimulationBase):
    """
    Hydrodynamic simulation wrapper for the Delft3D FM model.

    This class connects the generic :class:`~dycove.sim.base.HydroSimulationBase`
    to :class:`~dycove.sim.base.engines.DFM_hydro.DFMEngine`, providing a
    consistent Python interface for running DFM through its BMI and DIMR.

    Parameters
    ----------
    dfm_path : Path or str
        Path to the root Delft3D-FM installation directory. Might look like this:
        'path/to/installation/Delft3D Flexible Mesh Suite HM (2021.03)/plugins/DeltaShell.Dimr/kernels/x64'
        or
        'path/to/installation/Delft3D FM Suite 2026.02.x64/x64/lib'
    config_path : Path or str
        Path to DIMR XML configuration file ``dimr_config.xml``
    mdu_path : Path or str
        Path to DFM MDU file.
    vegetation : VegetationSpecies or MultipleVegetationSpecies, optional
        Vegetation object.

    Notes
    -----
    - All higher-level logic that can be abstracted from the engine classes is
      handled in :class:`~dycove.sim.base.HydroSimulationBase`; all low-level model
      interactions are delegated to
      :class:`~dycove.sim.base.engines.DFM_hydro.DFMEngine`.
    """

    def __init__(self, dfm_path, config_path, mdu_path, vegetation=None):

        # Build DFM engine
        engine = DFMEngine(dfm_path, config_path, mdu_path, vegetation)
        # Pass DFM engine to the base class
        super().__init__(engine)


class DFMEngine(HydroEngineBase):
    """
    Engine interface for DFM hydro-morphodynamic model.

    This engine:

    - Loads and initializes DFM executables (DIMR + D-Flow FM BMI).
    - Manages exchange of hydrodynamic and vegetation state variables though
      DFM-specific ``BMI-python`` wrapper.
    - Ensures that required input files are present and are consistent
      with simulation settings.

    Notes
    -----
    - Vegetation files (.xyz) required by DFM vegetation module are auto-created
      if missing.
    - Parallel DFM execution is supported through MPI domain partitioning.
    - Parallel vegetation output is reconstructed using DFM global cell IDs
      and the native merged DFM map ordering.

    """

    def __init__(self, dfm_path, config_path, mdu_path, vegetation):

        super().__init__()  # sets MPI attributes

        self.dfm_path = Path(dfm_path)
        self.dll_dirs, self.dflowfm_path, self.dimr_path = self.configure_library_paths()

        self.BMIWrapper = _import_bmi()

        self.mdu_path     = mdu_path  # location of MDU file that contains model directions/inputs
        self.model_dir    = mdu_path.parent  # model directory containing MDU and other model files
        self.config_path  = config_path  # location of config file used for running DFM using dimr

        self.veg = vegetation

        self.open_bmi_wrappers()

        self.mdu_config = MduConfig(self.mdu_path, self.model_dir, veg=self.veg)


    def configure_library_paths(self):
        """Configure DFM and DIMR library paths for the current OS."""
        if os.name == "nt":
            dll_dirs, dflowfm_path, dimr_path = self.get_windows_paths()
        elif os.name == "posix":
            dll_dirs     = []
            dflowfm_path = self.dfm_path / "lib/libdflowfm.so"
            dimr_path    = self.dfm_path / "lib/libdimr.so"
        else:
            raise OSError(
                f"Unsupported operating system for DYCOVE-DFM: {os.name}"
            )
        return dll_dirs, dflowfm_path, dimr_path


    def get_windows_paths(self):
        """
        Find file paths for dflowfm and dimr dlls and call add_dll_directories() to add them to 
        the windows path.
        """

        # NT note: at some point this needs to be made more robust. It is not clear to me the
        #          extent to which these paths and file names (eg, 'dimr_dll.dll' vs 'dimr.dll') 
        #          can vary among installations.
        
        # DeltaShell path will have DLLs broken out into different folders
        deltashell_dirs = ["dflowfm/bin", "dimr/bin", "share/bin"]
        deltashell_dirs_exist = all((self.dfm_path / name).is_dir() for name in deltashell_dirs)

        # If DLLs are together in a single folder (dll_path), they *should* have these names
        dll_file_names = ["dflowfm.dll", "dimr.dll"]
        dll_files_exist_in_one_dir = all((self.dfm_path / name).is_file() for name in dll_file_names)

        if deltashell_dirs_exist:
            dll_dirs = [self.dfm_path / d / "bin" for d in ["dflowfm", "dimr", "share"]]
            dflowfm_path = self.dfm_path / "dflowfm/bin/dflowfm.dll"
            dimr_path    = self.dfm_path / "dimr/bin/dimr_dll.dll"
        
        elif dll_files_exist_in_one_dir:
            dll_dirs     = [self.dfm_path]
            dflowfm_path = self.dfm_path / "dflowfm.dll"
            dimr_path    = self.dfm_path / "dimr.dll"

        else:
            msg = ("The DLL path or file names specified do not match what is expected. "
                   "If the path is correct, this could be due to changes on the Deltares side: "
                   "please open an issue on GitHub.")
            r.report(msg, level="ERROR")
            raise ValueError(msg)

        if not dflowfm_path.exists():
            raise FileNotFoundError(f"D-Flow FM library not found: {dflowfm_path}")
        if not dimr_path.exists():
            raise FileNotFoundError(f"DIMR library not found: {dimr_path}")
        
        self.add_dll_directories(dll_dirs)

        return dll_dirs, dflowfm_path, dimr_path


    def add_dll_directories(self, directory_list):
        """
        Add DLL paths to env before calling BMI.

        Return list to retain handle and avoid accidental garbage collecting.

        Note that for versions of python 3.7 and earlier, you would need to set the env
        variables differently:

        os.environ['PATH'] = os.path.join(dfm_path, 'share', 'bin') + ";" +
                             os.path.join(dfm_path, 'dflowfm', 'bin') + ";" + ... )
        """
        return [os.add_dll_directory(d) for d in directory_list]


    def open_bmi_wrappers(self):
        """ Create BMI wrapper objects for DFM and DIMR """
        # BMI wrapper object that interacts with the actual numerical model (e.g., getting and setting variables)
        self.dflowfm = self.BMIWrapper(engine=str(self.dflowfm_path), configfile=str(self.mdu_path))
        # BMI wrapper object that handles the deployment of the model executables
        self.dimr = self.BMIWrapper(engine=str(self.dimr_path), configfile=str(self.config_path))


    def initialize(self):
        # Parse and modify MDU file for handling of vegetation module
        self.mdu_config.run_configuration()

        if self.is_parallel():
            self.setup_parallel()

        self.dimr.initialize()

        # Load MPI cell ownership/global numbering in DFM BMI order.
        if self.is_parallel():
            self.partition_mapping()


    def step(self, seconds):
        self.dimr.update(seconds)


    def cleanup(self):
        self.dimr.finalize()


    def get_cell_count(self):
        return int(self.dflowfm.get_var("ndxi"))  # number of non-boundary boxes, i.e. within-domain boxes


    def get_refdate(self):
        # This input has a line in the MDU file, but most other models probably don't care what the date is and we can just hardcode the date
        refdatestr = self.mdu_config.mdu_vars[dvars.REFDATE]
        return datetime(int(refdatestr[:4]), int(refdatestr[4:6]), int(refdatestr[6:]))


    def get_elevation(self):
        # DFM returns arrays with boundary values included, slice those out first
        n_cells = self.get_cell_count()
        return np.array(self.dflowfm.get_var("bl"))[:n_cells]


    def get_velocity_and_depth(self):
        n_cells = self.get_cell_count()
        depth = np.array(self.dflowfm.get_var("hs"))[:n_cells]
        velocity = np.array(self.dflowfm.get_var("ucmag"))[:n_cells]
        # Ignore velocities where depth is insufficient
        velocity = np.where(depth < H_LIM_VELOCITY, 0., velocity)

        return velocity, depth


    def get_morfac(self):
        return int(self.mdu_config.morph_vars["MorFac"]) if self.mdu_config.morphology else None


    def get_vegetation(self):
        # Convert to numpy arrays because DFM returns pointers and we don't want to accidentally modify them
        stemdensity = np.array(self.dflowfm.get_var("rnveg"))
        stemdiameter = np.array(self.dflowfm.get_var("diaveg"))
        stemheight = np.array(self.dflowfm.get_var("stemheight"))
        return stemdensity, stemdiameter, stemheight


    def set_vegetation(self, stemdensity, stemdiameter, stemheight):
        self.dflowfm.set_var("rnveg", stemdensity)
        self.dflowfm.set_var("diaveg", stemdiameter)
        self.dflowfm.set_var("stemheight", stemheight)


    def check_simulation_inputs(self, simstate):
        """
        Compare DYCOVE simulation time to MDU simulation time.

        All MDU files (DFM models) will have a simulation time specifed, but DYCOVE will run
        DFM for a period of time based on how many veg years we want to simulate. Basically,
        the time specified in the MDU needs to be arbitrarily large enough so that we never
        run into the issue of the model stopping prematurely.
        """
        if simstate.hydro_sim_days*86400 > int(self.mdu_config.mdu_vars[dvars.TSTOP]):
            msg = (f"Model simulation time specified in MDU file (TStop = {self.mdu_config.mdu_vars[dvars.TSTOP]}) not long enough based on "
                   "the inputs provided for sim_years, n_ets, and veg_interval, which give simulation length of "
                   f"{simstate.hydro_sim_days*86400}. Please provide an arbitrarily larger number for TStop in MDU file.")
            r.report(msg, level="ERROR")
            raise ValueError(msg)


    # --------------------------------------------------------
    # Parallel methods called from initialize()
    # --------------------------------------------------------

    def setup_parallel(self):
        """Setup parallel variables and partition mapping."""

        self.set_parallel_vars()

        print(
            f"DYCOVE DFM parallel setup: "
            f"rank={self.rank}, size={self.numprocs}",
            flush=True,
        )

        self.barrier()


    def set_parallel_vars(self):
        """Configure DIMR for MPI parallel execution."""

        self.dimr.set_var("useMPI", np.array([1], dtype=np.int32))
        self.dimr.set_var("myRank", np.array([self.rank], dtype=np.int32))
        self.dimr.set_var("numRanks", np.array([self.numprocs], dtype=np.int32))


    def partition_mapping(self):
        """Instantiate PartitionMapper and run all associated methods."""

        self.partition_mapper = PartitionMapper(
            rank=self.rank,
            comm=self.comm,
            model_dir=self.model_dir,
            mdu_path=self.mdu_path,
            n_cells=self.get_cell_count(),
            iglobal_s=self.dflowfm.get_var("iglobal_s"),
        )

        self.partition_maps = self.partition_mapper.build_mapping()


    # --------------------------------------------------------
    # merge_parallel_veg
    # --------------------------------------------------------

    def merge_parallel_veg(self, outputdir, file_index, save_as_netcdf):
        """
        Merge rank-local DYCOVE vegetation files into a global file.

        Uses the DFM BMI-order global-cell mappings collected during
        initialization. Only cells owned by each MPI rank are inserted
        into the reconstructed global arrays; ghost-cell copies are ignored.
        """

        self.barrier()
        error = None

        if self.rank == 0:
            try:
                # NT: removing this because any error should be caught by the Exception
                #     and I think it would be better to catch this via a test
                # if not hasattr(self, "partition_maps"):
                #     raise RuntimeError(
                #         "Parallel partition mappings are unavailable on rank 0."
                #     )

                # Merge DFM files
                self.run_dfm_mapmerge(
                    self.model_dir, 
                    self.dfm_path, 
                    self.mdu_path, 
                    self.partition_maps
                )

                # Merge vegetation files
                self.run_vegetation_file_merge(outputdir, file_index, save_as_netcdf)

            except Exception as exc:
                r.report(traceback.format_exc(), level="ERROR")
                error = (f"Parallel DFM map reconstruction failed: {type(exc).__name__}: {exc}")

        error = self.comm.bcast(error, root=0)
        if error is not None:
            raise RuntimeError(error)


    @staticmethod
    def run_dfm_mapmerge(model_dir, dfm_path, mdu_path, partition_maps):
        """
        Merge rank-local DFM map files into one global map file using
        Deltares' native ``dfmoutput mapmerge`` utility.

        This runs only on rank 0. The merged map provides the authoritative
        global DFM face ordering for reconstruction of DYCOVE vegetation output.
        """

        import subprocess

        output_dir = model_dir / "output"
        dfmoutput = dfm_path / "bin" / "dfmoutput"

        if not dfmoutput.exists():
            raise FileNotFoundError(f"DFM output utility not found: {dfmoutput}")

        nprocs = len(partition_maps)

        map_files = [
            output_dir / f"{mdu_path.stem}_{rank:04d}_map.nc"
            for rank in range(nprocs)
        ]

        missing = [str(f) for f in map_files if not f.exists()]

        if missing:
            raise FileNotFoundError(
                "Missing parallel DFM map file(s): "
                + ", ".join(missing)
            )

        merged_map = (output_dir / f"{mdu_path.stem}_map.nc")

        cmd = [
            str(dfmoutput),
            "mapmerge",
            "--infile",
            *[str(f) for f in map_files],
            "--outfile",
            str(merged_map),
            "--force",
        ]

        subprocess.run(cmd, check=True, cwd=output_dir)

        if not merged_map.exists():
            raise RuntimeError(f"DFM map merge did not create {merged_map}")


    def run_vegetation_file_merge(self, outputdir, file_index, save_as_netcdf):
        """
        Merge parallel vegetation files.

        Get subdomain cell ID mapping, loop over files that have been saved and 
        tracked in file_index, save merged files, then delete old parallel files.
        """

        owned_global_ids = self.get_owned_global_cell_ids(self.partition_maps)
        n_global = len(owned_global_ids)

        target_global_ids = self.get_merged_map_cell_order(
            self.model_dir, 
            self.mdu_path, 
            owned_global_ids
        )

        global_to_output = {int(gid): i for i, gid in enumerate(target_global_ids)}

        proc_files_all = []

        for year in file_index:
            for ets in file_index[year]:
                for fname in file_index[year][ets]:

                    merged, attrs, proc_files = self.merge_parallel_cohort_file(
                        outputdir,
                        fname,
                        self.partition_maps,
                        global_to_output,
                        n_global,
                    )

                    proc_files_all += proc_files
                    save_as_netcdf(outputdir, fname, merged, saved_attrs=attrs)

        self.remove_proc_files(proc_files_all)


    @staticmethod
    def get_owned_global_cell_ids(partition_maps):
        """Return unique global IDs for physical cells owned across all ranks."""

        all_owned_gids = []

        for globalnr, owned in partition_maps:
            gids = np.asarray(globalnr, dtype=np.int64)
            owned = np.asarray(owned, dtype=bool)
            all_owned_gids.append(gids[owned])

        owned_global_ids = np.concatenate(all_owned_gids)

        if len(np.unique(owned_global_ids)) != len(owned_global_ids):
            raise RuntimeError(
                "Duplicate owned global DFM cell IDs found during "
                "vegetation-output reconstruction."
            )

        return owned_global_ids


    @staticmethod
    def get_merged_map_cell_order(model_dir, mdu_path, owned_global_ids):
        """
        Return global cell IDs in the native merged DFM map ordering.

        The merged map order is authoritative for reconstructed DYCOVE
        vegetation output.
        """

        merged_map = (model_dir / "output" / f"{mdu_path.stem}_map.nc")

        if not merged_map.exists():
            raise FileNotFoundError(f"Merged DFM map file not found: {merged_map}")

        with xr.open_dataset(merged_map, decode_cf=False) as ds:
            if "mesh2d_flowelem_globalnr" not in ds:
                raise RuntimeError(
                    f"{merged_map.name} does not contain "
                    "mesh2d_flowelem_globalnr."
                )

            target_global_ids = np.asarray(
                ds["mesh2d_flowelem_globalnr"].values,
                dtype=np.int64,
            ).reshape(-1)

        n_global = len(owned_global_ids)

        if len(target_global_ids) != n_global:
            raise RuntimeError(
                f"Merged DFM map contains {len(target_global_ids)} cells, "
                f"but DYCOVE found {n_global} owned global cells."
            )

        if len(np.unique(target_global_ids)) != n_global:
            raise RuntimeError("Merged DFM map contains duplicate global cell IDs.")

        if not np.array_equal(
            np.sort(target_global_ids),
            np.sort(owned_global_ids),
        ):
            raise RuntimeError(
                "Merged DFM map global IDs do not match the complete "
                "set of owned DFM cells."
            )

        return target_global_ids


    @staticmethod
    def merge_parallel_cohort_file(
        outputdir,
        fname,
        partition_maps,
        global_to_output,
        n_global,
    ):
        """Merge one cohort output across all DFM MPI partitions."""

        nprocs = len(partition_maps)

        merged = {}
        merged_attrs = None
        proc_files = []

        for p_rank in range(nprocs):
            proc_file = (outputdir / f"{fname}_proc{p_rank}.nc")

            if not proc_file.exists():
                raise FileNotFoundError(
                    f"Parallel vegetation file not found: "
                    f"{proc_file}"
                )

            globalnr, owned = partition_maps[p_rank]
            globalnr = np.asarray(globalnr, dtype=np.int64)
            owned = np.asarray(owned, dtype=bool)
            owned_local_ids = np.flatnonzero(owned)

            # Map each owned physical DFM cell into the exact face
            # ordering of the native merged DFM map.
            owned_output_ids = np.asarray(
                [global_to_output[int(gid)] for gid in globalnr[owned]],
                dtype=np.int64,
            )

            with xr.open_dataset(proc_file) as c_sub:
                if merged_attrs is None:
                    merged_attrs = dict(c_sub.attrs)

                for key, var in c_sub.data_vars.items():
                    values = np.asarray(var.values).reshape(-1)

                    if len(values) != len(globalnr):
                        raise RuntimeError(
                            f"{proc_file.name}: variable "
                            f"{key!r} has length "
                            f"{len(values)}, expected "
                            f"{len(globalnr)}."
                        )

                    if key not in merged:
                        merged[key] = np.zeros(
                            n_global,
                            dtype=values.dtype,
                        )

                    merged[key][owned_output_ids] = values[owned_local_ids]

            proc_files.append(proc_file)

        return merged, merged_attrs, proc_files

    
    @staticmethod
    def remove_proc_files(proc_files):
        """ Remove/unlink parallel files after merging is complete. """
        for proc_file in proc_files:
            try:
                proc_file.unlink(missing_ok=True)
            except OSError as exc:
                r.report(f"Could not remove {proc_file}: {exc}", level="WARNING")