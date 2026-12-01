"""
Variables names used in Delft3D FM's .mdu and .mor files.

Any future changes to these variable names on the Deltares side can be
changed here accordingly to fix KeyErrors that result from outdated 
names where they are called in DYCOVE.
"""

# ---------------------- #
# MDU file
# ---------------------- #

# Reference date [YYYY-MM-DD HH:MM:SS]
REFDATE = "RefDate"

# Stop  time w.r.t. RefDate (in TUnit)
TSTOP = "TStop"  # 2021
#TSTOP = "TStopSimulation"  # 2026

# Old format for external forcings file *.ext, link with tim/cmp-format boundary conditions specification
# In DFM 2021, this line in the mdu is often blank, but we ned to create it because DYCOVE will create and store the names of vegetation text files here
EXTFORCEFILE = "ExtForceFile"

# New format for external forcings file *.ext, link with bc-format boundary conditions specification
EXTFORCEFILENEW = "ExtForceFileNew"


# ---------------------- #
# MOR file
# ---------------------- #

MORFAC = "MorFac"