import re
from dycove.utils.simulation_reporting import Reporter


r = Reporter()

class MduConfig:

    def __init__(self, mdu_path, model_dir, veg, parallel):
        self.mdu_path = mdu_path
        self.model_dir = model_dir
        self.veg = veg
        self.parallel = parallel

        self.mdu_vars = {}
        self.mdu_lines = []
        self.mdu_modified = False
        self.morphology = None
        self.morph_vars = {}


    def run_configuration(self):
        """ Read model inputs and run vegetation file setup """
        self.mdu_vars = self.get_model_inputs()
        self.morphology, self.morph_vars = self.get_morphodynamic_inputs()
        self.vegetation_file_check()


    def get_model_inputs(self):
        """ Read lines from MDU file into a dictionary """

        mdu_lines = self.mdu_path.read_text().splitlines()

        mdu_vars = {}
        for line in mdu_lines:
            if "=" in line:
                slist = re.split("=|#", line)
                mdu_vars[slist[0].strip()] = slist[1].strip()

        return mdu_vars


    def get_morphodynamic_inputs(self):
        """ Read lines from morphology file into a dictionary, if mprph files exist """

        # Same filename as MDU, different extension
        mor_filepath = self.model_dir / (self.mdu_path.stem + ".mor")

        morph_vars = {}
        if mor_filepath.exists():
            morphology = True
            
            with open(mor_filepath) as f:
                for line in f:
                    if "=" in line:
                        slist = re.split("=|#", line)
                        morph_vars[slist[0].strip()] = slist[1].strip()

        else:
            msg = "Morphology file NOT FOUND; proceeding with morphology off."
            r.report(msg, level="WARNING")
            morphology = False

        return morphology, morph_vars
    

    def vegetation_file_check(self):
        """
        MODIFIES .mdu file if certain vegetation-related lines are not present:

        - Adds a filename next to 'ExtForceFile' if blank, creates the file too
        - Adds drag coefficient from VegetationAttributes if [veg] block is present
        - Adds appropriate Baptist model number (1 if no morph, 2 if morph)
        - Adds [veg] block if it is not present, including drag coefficient from VegetationAttributes
          and appropriate Baptist model number

        Creates empty text files for stem density, stem diameter, and stem height, if they don't
        already exist.

        The filenames are those specified in the vegetation .ext file in the model directory
        (e.g., "FlowFM_veg.ext").

        These files can be created beforehand if prior vegetation establishment is desired.

        Otherwise, blank files are required so that DFM knows to store these variables through time.
        """

        if self.veg is None:
            return

        # Read .mdu file lines
        self.mdu_lines = self.mdu_path.read_text().splitlines()

        # Track for .mdu file modification
        self.mdu_modified = False

        # All only execute if self.veg is not None
        self.add_extforcefile_to_mdu()
        self.add_veg_module_to_mdu()
        self.create_extforcefile()
        self.create_veg_xyz_files()

        if self.mdu_modified:
            self.write_modified_mdu()


    def add_extforcefile_to_mdu(self):
        """
        Add ExtForceFile to .mdu line if it's not there (and if vegetation is active).

        [external forcing]
        ExtForceFile = FlowFM.ext  # Old format for external forcings file ...
        """
        assert self.veg is not None  # for Pylance...

        if self.mdu_vars["ExtForceFile"] == "":
            if self.parallel:
                msg = ("For parallel DFM runs, a FlowFM.ext file (or whatever the model name is) must be specified "
                       "in the .mdu file at line 'ExtForceFile'. If the file exists in the 'dflowfm' directory, it "
                       "must be blank.")
                r.report(msg, level="ERROR")
                raise ValueError(msg)
            
            self.mdu_modified = True

            # Get name of model/file based on name of "new" .ext file
            try:
                replacement = self.mdu_vars["ExtForceFileNew"].replace("_bnd", "")
            except KeyError:
                msg = ("Either the 'ExtForceFileNew' file name in the .mdu file does not end in the expected "
                       "'_bnd.ext', or there is no 'ExtForceFileNew' file defined in the .mdu file. If it was "
                       "purposeful that no boundaries were specified for this model, then this method must be "
                       "updated: please get in touch with us or create an Issue on GitHub.")
                r.report(msg, level="ERROR")
                raise ValueError(msg)

            self.mdu_vars["ExtForceFile"] = replacement

            for i, line in enumerate(self.mdu_lines):
                # Replace blank space with name of required .ext file
                if line.startswith("ExtForceFile "):
                    slist = re.split("=|#", line)
                    n_spaces = len(slist[1])
                    self.mdu_lines[i] = f"{slist[0]}= {replacement}{' '*max(n_spaces - len(replacement) - 1, 1)}#{slist[2]}"
                # Replace drag coefficient value with the one provided in input .json file (if [veg] block is present)
                if line.strip().startswith("Cdveg"):
                    slist = re.split("=|#", line)
                    drag = self.veg.get_drag()
                    self.mdu_lines[i] = f"{slist[0]}= {drag:.1f}{' '*13}#{slist[2]}"


    def add_veg_module_to_mdu(self):
        """
        Add [veg] section to .mdu if it's not there (and if vegetation is active).

        Format:
        [veg]
        Vegetationmodelnr = 2     # 1: Baptist, 2: Baptist with morphology correction factor (lambda)
        Clveg             = 0.8   # Stem distance factor, default=0.8
        Cdveg             = 1.1   # Drag coefficient, pulled from input veg.json file
        Cbveg             = 0.7   # Stem stiffness coefficient, default=0.7
        """
        assert self.veg is not None  # for Pylance...

        veg_block_present = any(line.strip().startswith("[veg]") for line in self.mdu_lines)
        if not veg_block_present:
            if self.parallel:
                msg = ("For parallel DFM runs with vegetation, a [veg] block must be added to the bottom of the "
                       ".mdu file. See example .mdu file in examples/DFM/tide_channel_parallel/ or docstring of "
                       "`DFM_mdu_config.MduConfig.add_veg_module_to_mdu()`.")
                r.report(msg, level="ERROR")
                raise ValueError(msg)

            self.mdu_modified = True
            
            drag = self.veg.get_drag()
            veg_model_num = 2 if self.veg.mor == 1 else 1

            self.mdu_lines.append("")
            self.mdu_lines.extend([
                "[veg]",
                f"Vegetationmodelnr                 = {veg_model_num}               # 1: Baptist et al. (2007) equation for calculation of vegetation roughness",
                "Clveg                             = 0.8             # Stem distance factor, default=0.8",
                f"Cdveg                             = {drag:.1f}             # Stem Cd coefficient, default=0.7",
                "Cbveg                             = 0.7             # Stem stiffness coefficient, default=0.7",
            ])


    def create_extforcefile(self):
        """ Create .ext file in the model directory if it doesn't exist """
        assert self.veg is not None  # for Pylance...

        ext_force_file = self.model_dir / self.mdu_vars["ExtForceFile"]
        content = """QUANTITY=stemdensity
FILENAME=stemdensity.xyz
FILETYPE=7
METHOD=5
OPERAND=O

QUANTITY=stemdiameter
FILENAME=stemdiameter.xyz
FILETYPE=7
METHOD=5
OPERAND=O

QUANTITY=stemheight
FILENAME=stemheight.xyz
FILETYPE=7
METHOD=5
OPERAND=O
"""
        if not ext_force_file.exists():
            with open(ext_force_file, "w") as f:
                f.write(content)
        # It may already exist if other spatially varying parameters are in use; need to append our content
        else:
            with open(ext_force_file, "r") as f:
                lines = f.read()
            # If the vegetation blocks are already there, skip this step (could have been copied from previous run dir)
            quantities = ["stemdensity", "stemdiameter", "stemheight"]
            if not all(s in lines for s in quantities):
                with open(ext_force_file, "w") as f:
                    f.write(lines)
                    f.write("\n")
                    f.write(content)


    def create_veg_xyz_files(self):
        """ Create required files for [veg] module to run, even if they are blank """
        assert self.veg is not None  # for Pylance...

        req_veg_files = ["stemdensity.xyz", "stemdiameter.xyz", "stemheight.xyz"]
        for filename in req_veg_files:
            veg_file = self.model_dir / filename
            if not veg_file.exists():
                with open(veg_file, "w") as f:
                    f.write("")


    def write_modified_mdu(self):
        """ Write modified .mdu lines back to file """
        self.mdu_path.write_text("\n".join(self.mdu_lines) + "\n")
        msg = "DFM MDU file updated and rewritten to include required inputs for vegetation module."
        r.report(msg)