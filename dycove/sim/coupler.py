###############################################################
#  coupler.py
###############################################################

class VegetationCoupler:
    """
    Class to handle coupling between hydrodynamic model and vegetation model.

    This class orchestrates the vegetation update cycle by coordinating between
    the hydrodynamic engine and vegetation model at each ecological timestep.

    Vegetation object (``self.veg``) may be an instance of 
    :class:`~dycove.sim.vegetation.VegetationSpecies` or 
    :class:`~dycove.sim.vegetation.MultipleVegetationSpecies`. If it is the latter, 
    the methods in :meth:`~dycove.sim.coupler.VegetationCoupler.update` are 
    distrubuted to each individual species under the methods of 
    :class:`~dycove.sim.vegetation.MultipleVegetationSpecies`.

    """

    def __init__(self, engine):
        self.engine = engine
        self.veg = engine.veg


    def update_vegetation_fractions(self, simstate, hydro):
        """
        Compute vegetation growth, colonization, and mortality.
        """
        self.apply_growth(simstate)
        self.do_colonization(simstate, hydro)
        self.compute_mortality(hydro)


    def update_vegetation_simulation(self, simstate):
        """
        Advance vegetation by one eco timestep, convert vegetation to format expected 
        by the model, and push vegetation to the model. 
        """
        self.lifestage_update(simstate)
        self.compute_veg_model_quantities()
        self.push_veg_to_hydro()
        


    def lifestage_update(self, simstate):
        """
        Update ETS and eco_year counter, then update vegetation life stage and stem density 
        if we started a new eco year.
        """
        simstate.update_ets()
        self.veg.update_n_cohort_ets()
        if simstate.ets == 1:
            self.veg.update_lifestage_and_stemdensity()


    def apply_growth(self, simstate):
        """ Apply precomputed growth rates for stem height, diameter, and root depth. """
        self.veg.stemheight_growth(simstate.ets)
        self.veg.stemdiam_growth(simstate.ets)
        self.veg.root_growth(simstate.ets)


    def do_colonization(self, simstate, hydro):
        """ Compute colonization based on hydrodynamic conditions. """
        self.veg.colonization(simstate.ets, hydro.h_min, hydro.h_max, hydro.fl_dr)


    def compute_mortality(self, hydrostats):
        """ Compute mortality based on hydrodynamic statistics. """
        hydro_vars  = {"fld_frac"   : hydrostats.flood_frac(),
                       "dry_frac"   : hydrostats.dry_frac(),
                       "vel_max"    : hydrostats.v_max_95th(),
                       }
        morpho_vars = {"bl_diff"    : hydrostats.bedlevel_diff}
        self.veg.mortality(hydro_vars, morpho_vars)


    def compute_veg_model_quantities(self):
        """ 
        Compute vegetation quantities (stem density, diameter, height), to be pushed to 
        hydro model as single values at each grid cell
        """
        self.veg.compute_veg_model_quantities()


    def push_veg_to_hydro(self):
        """
        Inject updated vegetation properties into hydrodynamic model arrays.
        
        Replaces the current vegetation arrays in the hydro model with values from the 
        vegetation module. Skips injection if no vegetation exists (due to delayed 
        colonization, total mortality, or absence on this subdomain).
        """
        # veg.stemdensity is given a value in compute_veg_model_quantities()
        if self.veg.stemdensity is None:
            return

        # Get vegetation variable arrays directly from hydro model
        stemdensity, stemdiameter, stemheight = self.engine.get_vegetation()
        
        # Replace the "active" part of the vegetation arrays with values from vegetation module (required for DFM, not ANUGA)
        stemdensity[:len(self.veg.stemdensity)] = self.veg.stemdensity
        stemdiameter[:len(self.veg.stemdiameter)] = self.veg.stemdiameter
        stemheight[:len(self.veg.stemheight)] = self.veg.stemheight

        # Replace the vegetation attributes in the hydro model
        self.engine.set_vegetation(stemdensity, stemdiameter, stemheight)
