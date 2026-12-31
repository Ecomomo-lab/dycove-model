###############################################################
#  vegetation.py
###############################################################

from pathlib import Path
import numpy as np
from matplotlib import path as mpath
import json

from dycove.sim.vegetation_data import VegetationAttributes, VegCohort
from dycove.utils.simulation_reporting import Reporter
from dycove.utils.array_math import safe_array_division  ###cell_averaging, sum_product, sum_elementwise
from dycove.constants import MIN_FRACTION, BURIAL_FRACTION, SCOUR_FRACTION, INIT_FRAC_MORT

r = Reporter()


##### ---------- Shared methods ---------- #####
class SharedVegMethods:

    def compute_veg_model_quantities(self, n_cells):
        """
        Function to compute weighted area averages of model vegetation variables.

        Handles the various fractions that are tracked within each grid cell.

        This function works the same no matter the number of species, and so it is shared 
        by both classes.
        """

        # For single species, self.cohorts is a list of VegCohort objects
        # For multiple species, self.cohorts is a flattened list of VegCohort objects for all species
        cohorts = self.cohorts
        if not cohorts:
            self.stemdensity  = None
            self.stemdiameter = None
            self.stemheight   = None
            return

        sum_dens = np.zeros(n_cells)
        sum_frac = np.zeros(n_cells)
        sum_diam = np.zeros(n_cells)
        sum_ht   = np.zeros(n_cells)

        # Using accumulators instead of cell_averaging() to save memory
        for c in cohorts:
            sum_frac[c.cell_idx] += c.fraction
            sum_dens[c.cell_idx] += c.fraction * c.density
            sum_diam[c.cell_idx] += c.fraction * c.diameter
            sum_ht[c.cell_idx]   += c.fraction * c.height

        # Stem density in a single cell: sum of n_i*frac_i over all fractions frac_i in cell
        # Simple because we say that empty space (i.e., total frac < 1) has density of zero and is included in density calculation.
        self.stemdensity = sum_dens

        # For veg height/diameter we need a weighted average value in each cell based on cell fractions.
        # When a cell has a sum of fractions < 1, we need to divide by the sum of fractions.
        self.stemdiameter = safe_array_division(sum_diam, sum_frac)
        self.stemheight   = safe_array_division(sum_ht, sum_frac)


class VegetationSpecies(SharedVegMethods):
    """
    A single vegetation species. Can (and will) handle multiple cohorts of the species.

    Parameters
    ----------
    input_veg_filename : str or Path
        Path to JSON file containing vegetation attributes.
    species_name : str
        Name of species to save with cohorts. Default is input_veg_filename.
    mor : int
        1 if we want to consider morphology (burial/scour) for this vegetation unit, else 0
    rand_seed_frac : float
        Fraction of potentially colonized cells that will actually colonize, distributed randomly.
    rand_seed_method : str
        Options are 'random' or 'deterministic'. If rand_seed_frac is between 0 and 1, 
        'deterministic' will use a seed to evaluate the SAME set of cells for each colonization, 
        whereas 'random' will be truly random each time.
    seed_polygon_csv : str or Path
        Path to CSV file containing polygon vertex coordinates defining region for limiting
        colonization.
    """

    def __init__(self, 
                 input_veg_filename,
                 species_name=None,
                 mor=0,
                 rand_seed_frac=1.0,
                 rand_seed_method="random",
                 seed_polygon_csv=None,
                 ):

        self.attrs          = self.load_vegetation_attributes(Path(input_veg_filename))
        self.mor            = mor
        self.seed_frac      = rand_seed_frac
        self.seed_method    = rand_seed_method
        
        self.seed_poly_coords = self.read_verify_csv(seed_polygon_csv)
        self.seed_poly_mask = None

        if species_name is not None:
            self.name = species_name
        else:
            self.name = str(Path(input_veg_filename).stem)
            
        # Will become list of VegCohort objects, one for each cohort/colonization that occurs
        self.cohorts: list[VegCohort] = []
        self.cohort_id = 0  # running count of integer IDs for successive cohorts

    
    @staticmethod
    def load_vegetation_attributes(filename: Path) -> VegetationAttributes:
        """ Parse vegetation input json file and store attributes in a dataclass. """
        with open(filename, "r") as f:
            data = json.load(f)

        ls_data = data.pop("life_stage_attr")
        for key in ls_data[0].keys():
            data[key] = [stage[key] for stage in ls_data]

        return VegetationAttributes(**data)


    @staticmethod
    def read_verify_csv(csv_file):
        """ Read polygon CSV and return inside a list to match up with MultipleVegetationSpecies if necessary. """
        if csv_file is None:
            return None
        try:
            coords = np.loadtxt(csv_file, delimiter=",", ndmin=2)
        except ValueError as e:
            msg = (f"Could not read polygon CSV file '{csv_file}' as numeric x, y columns. "
                   "If it has a header row, remove it. Details: " + str(e))
            r.report(msg, level="ERROR")
            raise ValueError(msg) from e
        if coords.shape[1] != 2:
            msg = f"Input polygon CSV file '{csv_file}' must have exactly two columns (x, y)."
            r.report(msg, level="ERROR")
            raise ValueError(msg)
        if len(coords) < 3:
            msg = f"Input polygon CSV file '{csv_file}' must contain at least three vertices."
            r.report(msg, level="ERROR")
            raise ValueError(msg)
        return coords
        

# -------------------------------------------------- #
# Colonization
# ---------------------------------------------------#

    def colonization(self, ets, min_depths, max_depths, fl_dr, cell_xy, combined_cohorts=None):
        """
        Colonize a :class:`~dycove.sim.vegetation_data.VegCohort` by adding a new 
        fraction to cells.

        This method only adds new fractions. Effective stem diameters and heights are 
        computed elsewhere.

        Parameters
        ----------
        ets : int
            Current ecological timestep within current ecological year.
        min_depths : numpy.ndarray
            Array of minimum water depths [m] at each grid cell over the previous period.
        max_depths : numpy.ndarray
            Array of maximum water depths [m] at each grid cell over the previous period.
        fl_dr : float
            Wet/dry threshold [m]; passed from constants.py).  
        combined_cohorts : list of VegetationSpecies or None, optional
            Relevant only if multiple species are present. Provides information about
            other species occupying space in cells. See colonization method of 
            :class:`~dycove.sim.vegetation.MultipleVegetationSpecies` for the use-case.
        cell_xy : numpy.ndarray
            Array of x, y coordinate pairs for computing polygon seed mask inds.
        """

        if self.attrs.start_col_ets <= ets < self.attrs.end_col_ets:
            r.report(f"Doing colonization for species \"{self.name}\", at ETS {ets}")

            # Get conditions for colonization
            dry_cond = (min_depths <  fl_dr)
            fld_cond = (max_depths >= fl_dr)

            # Get indices for potential colonization
            wetdry_idx = self.find_wetdry_idx(dry_cond, fld_cond)

            # Create mask for potential colonization based on input fraction and method
            rand_mask = self.create_seed_fraction_mask(len(min_depths))

            # Intersect potential indices with random seed mask as integer indices
            candidate_idx = wetdry_idx[rand_mask[wetdry_idx]]

            # Restrict candidates to the cells inside seed polygon (optional)
            if self.seed_poly_coords is not None:
                if self.seed_poly_mask is None:
                    self.seed_poly_mask = mpath.Path(self.seed_poly_coords).contains_points(cell_xy)
                candidate_idx = candidate_idx[self.seed_poly_mask[candidate_idx]]

            # Compute new fraction based on available space
            existing_cohorts = combined_cohorts if combined_cohorts else self.cohorts
            new_cell_idx, new_fraction = self.compute_new_fraction(existing_cohorts,
                                                                   candidate_idx, 
                                                                   len(min_depths))

            # Create new cohort for latest colonization
            # Even if there are no fractions on local rank, create cohort anyway for tracking purposes
            new_cohort = VegCohort(
                name=self.name,
                cohort_id=self.cohort_id,
                n_ets=0,
                cell_idx=new_cell_idx,
                fraction=new_fraction,
                density=self.attrs.stemdens[0],
                diameter=self.attrs.stemdiam_0,
                height=self.attrs.stemht_0,
                rootlength=self.attrs.rootlength_0,
                lifestage=1,
                lifestage_year=1,
            )
            self.cohorts.append(new_cohort)
            self.cohort_id += 1


    def find_wetdry_idx(self, dry_cell_arr: np.ndarray, fld_cell_arr: np.ndarray):
        # Cells must experience both wet AND dry conditions during previous ETS
        if self.attrs.col_method == 1:
            return np.where(dry_cell_arr & fld_cell_arr)[0]
        # Cells must be wet at some point during previous ETS
        elif self.attrs.col_method == 2:
            return np.where(fld_cell_arr)[0]
        # Cells must be dry at some point during previous ETS
        elif self.attrs.col_method == 3:
            return np.where(dry_cell_arr)[0]
        # All cells can be colonized regardless of prior conditions
        elif self.attrs.col_method == 4:
            return np.arange(len(dry_cell_arr))
        else:
            msg = "A value of 1, 2, 3, or 4 must be specifed for 'col_method' in the input JSON file"
            r.report(msg, level="ERROR")
            raise ValueError(msg)
        

    def create_seed_fraction_mask(self, array_len: int):
        """ Create a mask based on random seeding """
        # Number of indices where we will allow colonization
        n_idx = int(np.floor(self.seed_frac*array_len))
        # Initialize mask with all False
        rand_mask = np.zeros(array_len, dtype=bool)
        # Set RNG depending on seeding style choice
        if self.seed_method == "deterministic":
            rng = np.random.default_rng(0) 
        else:
            rng = np.random.default_rng()
        idx = rng.choice(array_len, n_idx, replace=False)
        rand_mask[idx] = True
        return rand_mask


    def compute_new_fraction(self, existing_cohorts: list, inds2colonize: np.ndarray, n_cells: int):
        """
        Compute a new cohort's fractional cover based on available space.

        Returns
        -------
        cell_idx : numpy.ndarray
            1-D array of grid cell indices with nonzero new fraction.
        new_fraction : numpy.ndarray
            1-D array of positive new fractions corresponding to ``cell_idx``.
        n_cells : int
            Number of model grid cells.
        """
        inds2colonize = np.asarray(inds2colonize, dtype=int)
        if inds2colonize.size == 0:
            return np.empty(0, dtype=int), np.empty(0, dtype=float)

        # Add up existing vegetation on the full grid
        vegetated = np.zeros(n_cells)
        for c in existing_cohorts:
            vegetated[c.cell_idx] += c.fraction  # cell_idx and fraction are same length for given cohort c

        # Space available at candidate cells, capped at the initial fraction
        raw_fractions = np.minimum(1 - vegetated[inds2colonize], self.attrs.fraction_0)

        nonzero = raw_fractions > MIN_FRACTION
        return inds2colonize[nonzero].astype(np.int32), raw_fractions[nonzero]


# -------------------------------------------------- #
# Mortality
# ---------------------------------------------------#

    def mortality(self, hydro_vars, morpho_vars):
        """ Delegate to internal methods. """
        self.mortality_hydrodynamic(**hydro_vars)
        self.mortality_morphodynamic(**morpho_vars)
        self.apply_mortality()


    def mortality_hydrodynamic(self, fld_frac, dry_frac, vel_max):
        """
        Compute linear mortality functions for each hydrodynamic stressor (if activated).

        Hydrodynamic mortality is computed independently from vegetation characteristics
        like stem height, root length, etc. Mortality parameters can be dependent on life 
        stage though, so we compute mortality for each life stage and apply to the 
        fractions later (self.apply_mortality).

        Parameters
        ----------
        fld_frac : numpy.ndarray
            Array containing fractions of time that each cell was flooded during the 
            previous period.
        dry_frac : numpy.ndarray
            Array containing fractions of time that each cell was dry during the 
            previous period.
        vel_max : numpy.ndarray
            Array of maximum water velocities [m/s] at each cell over the previous period.
        """

        # These arrays of potential mortality get saved as cohort attributes, along with applied mortality below
        self.potential_mort_flood  = [None]*self.attrs.nls
        self.potential_mort_desic  = [None]*self.attrs.nls
        self.potential_mort_uproot = [None]*self.attrs.nls
        # Loop over life stages present in vegetation file, thresholds depend on lifestage
        for n in range(self.attrs.nls):
            if self.attrs.flood_no_mort[n] == 0:  # if flood mortality is turned off, flag = 0 (TODO: create a better flag)
                self.potential_mort_flood[n] = np.zeros_like(fld_frac)
            else:
                self.potential_mort_flood[n] = self.linear_mortality_func(fld_frac, 
                                                                          self.attrs.flood_no_mort[n], 
                                                                          self.attrs.flood_all_mort[n])
            if self.attrs.desic_no_mort[n] == 0:  # if dessication is turned off, flag = 0 (TODO: create a better flag)
                self.potential_mort_desic[n] = np.zeros_like(dry_frac)
            else:
                self.potential_mort_desic[n] = self.linear_mortality_func(dry_frac, 
                                                                          self.attrs.desic_no_mort[n], 
                                                                          self.attrs.desic_all_mort[n])
            if self.attrs.uproot_no_mort[n] == 0:  # if uprooting is turned off, flag = 0 (TODO: create a better flag)
                self.potential_mort_uproot[n] = np.zeros_like(vel_max)
            else:
                self.potential_mort_uproot[n] = self.linear_mortality_func(vel_max,
                                                                           self.attrs.uproot_no_mort[n],
                                                                           self.attrs.uproot_all_mort[n])
                

    # TODO: Verify that we want the default scour_frac to be 10%, previous codes have just used 100% same as stem burial
    def mortality_morphodynamic(self, bl_diff, burial_frac=BURIAL_FRACTION, scour_frac=SCOUR_FRACTION):
        """
        Compute linear mortality functions for each morphodynamic stressor (if activated).

        Morphodynamic stressors (burial, scour) are not currently functions of life stage,
        and they are binary (e.g., stem is either buried or not).

        Creates arrays of zeros if using a non-morphology model or with morphology turned 
        off.

        Parameters
        ----------
        bl_diff : numpy.ndarray
            Array of cell-wise differences in bed level [m], from beginning to end of the 
            previous period, where positive values signify burial.
        burial_frac : float
            Fraction of stem height above which vegetation is considered buried.
        scour_frac : float
            Fraction of root length above which vegetation is considered scoured.

        Notes
        -----
        - If morphology is turned on (mor=1), but morphology is not active in the model (e.g., ANUGA)
          bl_diff will be passed as zero-difference arrays, and scour/burial will be set to zero.
        """

        # Loop over fractions and their current shoot/root lengths and compare to erosion/sedimentation
        for c in self.cohorts:
            # If morphology is off, we still need these zero arrays for calculations in apply_mortality()
            if self.mor == 0: 
                c.potential_mort_burial = np.zeros_like(c.fraction)
                c.potential_mort_scour  = np.zeros_like(c.fraction)
            else:
                bl_diff_veg_cells = bl_diff[c.cell_idx]
                c.potential_mort_burial = np.where(bl_diff_veg_cells >= burial_frac*c.height, 1, 0)
                c.potential_mort_scour  = np.where(bl_diff_veg_cells <= -scour_frac*c.rootlength, 1, 0)


    def apply_mortality(self):
        """
        Multiply potential mortality by vegetation fractions to determine actual mortality.

        Populate mortality-related fields of each active VegCohort object.
        """

        # TODO: We track the fractions lost via each cause, but if all causes yield mortality fractions of 1,
        #       how should we track causes when, for instance, a cell only had a single fraction covering 40%?
        #       Is there an order of operations?
        for c in self.cohorts:
            # Reference fraction (initial or existing fraction) used in applied mortality calculations
            ref_fraction = self.attrs.fraction_0 if INIT_FRAC_MORT else c.fraction

            # Only operate on cells with active vegetation 
            active_veg = c.fraction > MIN_FRACTION

            # Potential mortality for the current cohort's lifestage, sliced to active vegetated cells
            c.potential_mort_flood  = self.potential_mort_flood[c.lifestage-1][c.cell_idx]
            c.potential_mort_desic  = self.potential_mort_desic[c.lifestage-1][c.cell_idx]
            c.potential_mort_uproot = self.potential_mort_uproot[c.lifestage-1][c.cell_idx]

            # Applied mortality
            c.applied_mort_flood  = np.where(active_veg, ref_fraction * c.potential_mort_flood, 0.)
            c.applied_mort_desic  = np.where(active_veg, ref_fraction * c.potential_mort_desic, 0.)
            c.applied_mort_uproot = np.where(active_veg, ref_fraction * c.potential_mort_uproot, 0.)
            c.applied_mort_burial = np.where(active_veg, ref_fraction * c.potential_mort_burial, 0.)
            c.applied_mort_scour  = np.where(active_veg, ref_fraction * c.potential_mort_scour, 0.)

            # Subtract all mortality fractions from actual fractions, but maintain minimum fraction of zero
            c.applied_mort_total = c.applied_mort_flood + c.applied_mort_desic + c.applied_mort_uproot + \
                                   c.applied_mort_burial + c.applied_mort_scour
            fractions_left = np.maximum(c.fraction - c.applied_mort_total, 0)  # no negative fractions

            # Update fractions in cohort
            # For fractions that decay slowly over time, round down to zero when they get small enough
            c.fraction = np.where(fractions_left > MIN_FRACTION, fractions_left, 0.)


    @staticmethod
    def linear_mortality_func(stressor, th_min, th_max):
        """
        Generic, hydrodynamic stressor mortality function (linear).

        Parameters
        ----------
        stressor : numpy.ndarray
            Array of relevant stressor magnitude for each cell. For flooding/dessication,
            it is an array of fraction of time where cells are wet/dry. For uprooting, 
            it is an array of maximum velocities.
        th_min : float
            Stressor value below which there is no mortality. Comes from JSON input file.
        th_max : float
            Stressor value above which there is total mortality. Comes from JSON input file.
        """

        # Compute fractional mortality based on linear interpolation
        mort_frac = (stressor - th_min)/(th_max - th_min)
        
        # Updated, cleaner method to just bring all fractions outside the 0-1 range to 0 and 1
        mort_frac[mort_frac > 1] = 1
        mort_frac[mort_frac < 0] = 0

        return mort_frac


# -------------------------------------------------- #
# Growth
# ---------------------------------------------------#
    
    def stemheight_growth(self, ets):
        """ Computes stem height based on growth functions in VegAttributes. """
        # During first growth ets, height starts at previous winter value, so no need to loop
        if ets > self.attrs.start_growth_ets:
            for c in self.cohorts:
                # If none of these conditions are met, height stays the same
                if ets <= self.attrs.end_growth_ets and c.height < self.attrs.stemht_max[c.lifestage-1]:
                    c.height += self.attrs.ht_growth_rates[c.lifestage-1]
                elif ets >= self.attrs.winter_ets:
                    # Drop down to winter height, but by some chance if we are already below winter max, do nothing
                    c.height = min(c.height, self.attrs.stemht_winter_max[c.lifestage-1])


    def stemdiam_growth(self, ets):
        """ Computes stem diameter based on growth functions in VegAttributes. """
        # During first growth ets, height starts at previous winter value, so no need to loop
        # (growth realized by next ETS)
        if self.attrs.start_growth_ets < ets <= self.attrs.end_growth_ets:
            for c in self.cohorts:
                if c.diameter < self.attrs.stemdiam_max[c.lifestage-1] and ets < self.attrs.winter_ets:
                    c.diameter += self.attrs.diam_growth_rates[c.lifestage-1]  # else, remains constant


    def root_growth(self, ets):  
        """ Computes root length based on growth functions in VegAttributes. """
        # During first growth ETS, height starts at previous winter value, so no need to loop
        # (growth realized by next ETS)
        if self.attrs.start_growth_ets < ets <= self.attrs.end_growth_ets:
            for c in self.cohorts:
                if c.rootlength < self.attrs.rootlength_max[c.lifestage-1] and ets < self.attrs.winter_ets:
                    c.rootlength += self.attrs.root_growth_rates[c.lifestage-1]  # else, remain constant


# -------------------------------------------------- #
# Miscellaneous
# ---------------------------------------------------#

    def update_n_cohort_ets(self):
        """ Advance the number of ETS each cohort has lived by one. """
        for c in self.cohorts:
            c.n_ets += 1


    def update_lifestage_and_stemdensity(self):
        """ 
        Function to be called at the end of every eco year (at ETS == 1, actually). 

        Updates the life stage and the year within the life stage for each cohort.

        Removes old cohorts.

        Stem density update is done here because it only depends on eco year and does not 
        change during the year.
        """

        retained_cohorts = []
        for c in self.cohorts:
            # if not c.fraction.any():
            #     continue  # No vegetation left
            if c.lifestage_year >= self.attrs.years_max[c.lifestage-1]:  # Should never be greater than
                if c.lifestage == self.attrs.nls:
                    continue  # Reached end of final life stage
                c.lifestage += 1      # Move this fraction to next life stage
                c.lifestage_year = 1  # Restart counter for years within life stage
                c.density = self.attrs.stemdens[c.lifestage-1]  # stemdens for the NEW lifestage
            else:
                c.lifestage_year += 1
            retained_cohorts.append(c)
        self.cohorts[:] = retained_cohorts


    def get_drag(self):
        # Return single drag coefficient for this species
        return self.attrs.drag
    

class MultipleVegetationSpecies(SharedVegMethods):
    """
    A class for handling multiple vegetation species.

    We want to keep the hydrodynamics code clean, avoiding extra if statements regarding 
    the number of species. This class handles the extra steps required, mostly containing 
    wrappers of functions from VegetationSpecies that distribute the tasks to each species
    present.

    Parameters
    ----------
    species_list : list[VegetationSpecies]
        A list of VegetationSpecies objects.

    """

    def __init__(self, species_list: list[VegetationSpecies]):

        # List of individual vegetation species objects
        self.species_list = species_list
        self.check_species_consistency()
        self.cohort_id = 0  # shared counter across all species

    @property
    def cohorts(self) -> list[VegCohort]:
        # Flatten vegetation cohorts across species into single list
        return [c for sp in self.species_list for c in sp.cohorts]

    def colonization(self, ets, min_depths, max_depths, fl_dr, cell_xy):
        for sp in self.species_list:
            # Sync current cohort count with individual species object
            sp.cohort_id = self.cohort_id
            # Passing flattened list of all cohorts for all species for colonization calculation
            sp.colonization(ets, min_depths, max_depths, fl_dr, cell_xy, combined_cohorts=self.cohorts)
            self.cohort_id = sp.cohort_id  # Retrieve updated cohort count after it has been advanced
        r.report(f"Number of veg fractions total: {len(self.cohorts)}")

    def stemheight_growth(self, ets):
        for sp in self.species_list:
            sp.stemheight_growth(ets)

    def stemdiam_growth(self, ets):
        for sp in self.species_list:
            sp.stemdiam_growth(ets)

    def root_growth(self, ets):
        for sp in self.species_list:
            sp.root_growth(ets)

    def mortality(self, hydro_vars, morpho_vars):
        for sp in self.species_list:
            sp.mortality(hydro_vars, morpho_vars)

    def update_n_cohort_ets(self):
        for sp in self.species_list:
            sp.update_n_cohort_ets()

    def update_lifestage_and_stemdensity(self):
        for sp in self.species_list:
            sp.update_lifestage_and_stemdensity()

    def check_species_consistency(self):
        # Inherit the "mor" input parameter from the individual species object
        # We cannot have some species with mor=1 and others with mor=0
        if len(set([sp.mor for sp in self.species_list])) != 1:
            msg = "All vegetation species inputs must have the same value for 'mor'"
            r.report(msg, level="ERROR")
            raise ValueError(msg)
        self.mor = self.species_list[0].mor

    def get_drag(self):
        """ 
        Return average of drag coefficients for all species.

        Theoretically, we could take the weighted average of drag attributes based on species and 
        lifestage, but DFM can only accept a single value. So for consistency we use a constant
        value throughout the simulation.
        """
        return np.mean([sp.get_drag() for sp in self.species_list])