# CODE     : makeCOSMICcsv.py
# AUTHOR   : Shane L. Larson (slarson@clarkson.edu)
# DATE     : 06 July 2021
# MODIFIED : 17 Dec 2026
# --------------------------------------------------------------------
# This converts COSMIC HDF5 files to CSV files (suitable to be read
#   and used by other analysis codes (eg. those written in C)
#
# REQUIRES:
#    -- galaxy files from COSMIC (in directory with script)
#    -- file  "cosmicRuntimeValues.txt" with filenames and filepaths (same used to make galaxy)
# --------------------------------------------------------------------
#
# This script allows you to decide what columns to include in the output
# CSV file through cosmicRuntimeValues.txt. Unconfigured columns are retained.
# You can probe the columns in an hdf5 file in python via:
#
#   import pandas
#   fileIN = pandas.read_hdf('filename')
#   fileIN.columns
#
# Additionally, you need to know the KEYs in the file. You can also probe
# the keys in an hdf5 file in python via:
#
#   import h5py
#   fileIN = h5py.File('basename_He_He_ThinDisk_metallicity_0.017.h5', 'r')
#   list(fileIN.keys())
#
# --------------------------------------------------------------------
#
# VERSION NOTES
#  -- v 0.0 [2020] convert_COSMICtoCSV_v3.py from Julie Malewicz
#  -- v 1.0 [2021] makeCOSMICcsv.py, in tandem with my COSMIC galaxy building scripts
#  -- (v2) Winter 2022: updated to output spin columns for Minli
#
#  -- (v3) 17 Mar 2022: updated to run with auto script, so points up to
#      needed directories.
#
#  -- (v4) 25 Nov 2026 Updated runtime parser to dynamically read all non-comment
#      key = value lines from cosmicRuntimeValues.txt into a dictionary.
#  -- (v4.1) 1 Dec 2026 added back in some duplicative column drops to make
#      sure we don't screw up NS when we ask for them; will need to go
#      back and see if this is necessary later. For now, being safe. The
#      lines are commented (search for v4.1), should be better handled 
#      once we automate column choosing.
#  -- (v4.2) 17 Dec 2026: updated runtime parsing for consistency with the
#      current cosmicRuntimeValues.txt; aligned HDF5 input filenames with
#      makeGalaxy.py, removed obsolete dependencies, and completed the
#      mandatory CSV column declaration.
# --------------------------------------------------------------------

''' `makeCOSMICcsv`

# What does this do ?
#####################

This script converts Milky Way population files produced by makeGalaxy.py
from HDF5 (.h5 or .hdf) format to CSV (.csv).
HDF5 is used for storage and transfer of large datasets and can be read
directly with pandas or other HDF5-aware software.

MW COSMIC files are sampled from COSMIC fixed populations in order to go from a statistical representative
to an actual astrophysical realization of a given population.

The script is accompanied by comments so as to make it easier for the user to modify it to fit their purpose.

You can run the script by entering
    python makeCOSMICcsv.py

If you are a python user, you can also simply open the files in your python script with the following:
import pandas as pd
myfile = pd.read_hdf(filename, key='LISA_population')

Below, some info about the files themselves:
The galaxy maker writes the HDF5 key LISA_population. The columns below
describe that input to this CSV converter, not the full COSMIC output.

# file columns
##################################################################
# The 46 inherited columns are read from the COSMIC fixed-population
# HDF5 key 'conv', in the order listed below. Their names match the
# documented COSMIC v4.3.4 bpp schema; the upstream snapshot selection
# used to construct conv has not been independently verified.
# For components, the same quantity exists for both the PRIMARY (_1)
# and SECONDARY (_2) in the same units (writing both out suppressed
# here for space). Component values may be swapped by makeGalaxy.py
# for NS/BH populations, so labels need not retain initial mass ordering.
# A full accounting in the COSMIC documentation here:
#   https://cosmic-popsynth.github.io/docs/stable/pages/config_and_output/output_info.html
# All conv columns are inherited by MW_maker_lw.py; no explicit column
# selection is performed. For double white dwarfs, rad_1 and rad_2
# are overwritten using the Hurley (2000), Eq. 91 radius prescription.

bin_num              Binary identifier inherited from fixed population
                     (may repeat after sampling with replacement)
tphys                Elapsed evolution time                                  [Myr]
mass_1               Primary stellar mass                                    [Msun]
kstar_1              Primary stellar evolutionary state                      [see kstar section]
sep                  Orbital semimajor axis                                  [Rsun]
porb                 Orbital period                                          [days]
ecc                  Orbital eccentricity                                    [dimensionless]
RRLO_1               Ratio of stellar radius to Roche lobe radius            [dimensionless]
evol_type            Binary evolution event code                             [see evol_type section]
aj_1                 Effective stellar age                                   [Myr]
tms_1                Main sequence lifetime                                  [Myr]
massc_he_layer_1     Primary helium layer mass                          [Msun]
massc_co_layer_1     Primary carbon-oxygen layer mass                   [Msun]
rad_1                Primary stellar radius                                  [Rsun]
mass0_1              Primary mass at previous evolutionary stage             [Msun]
lum_1                Primary luminosity                                      [Lsun]
teff_1               Primary effective temperature                           [K]
radc_1               Primary core radius                                     [Rsun]
menv_1               Primary envelope mass                                   [Msun]
renv_1               Primary envelope radius                                 [Rsun]
omega_spin_1         Primary spin angular velocity                           [rad/yr]
B_1                  NS magnetic field                                       [G]
bacc_1               Accreted mass for pulsar field evolution                [Msun; see COSMIC Eq. 7]
tacc_1               Accretion time for magnetic field decay                 [Myr]
epoch_1              Primary evolutionary epoch                              [Myr]
bhspin_1             Black hole spin magnitude                               [dimensionless]

# Additional Milky Way population columns
##################################################################
# Added by gx_sample() in MW_maker_lw.py, in the order shown.
# The final orbital quantities describe GW evolution toward the adopted
# present Galactic epoch, rather than the original COSMIC snapshot.
# RL_1_final and RL_2_final are conditional: each is omitted if all
# stars in that component column of the sample are NSs or BHs.
t_birth              Binary birth time relative to Galactic formation        [Myr]
t_evol_GW            Galactic age minus t_birth minus tphys                  [Myr]
sep_final            Final orbital semimajor axis after GW evolution         [Rsun]
ecc_final            Final orbital eccentricity                              [dimensionless]
porb_final           Final orbital period                                    [days]
RL_1_final           Final primary Eggleton Roche lobe radius (conditional)  [Rsun]
RL_2_final           Final secondary Eggleton Roche lobe radius (conditional)[Rsun]
f_gw_peak            Estimated peak GW frequency at final orbit               [Hz]

# Added by assignGalacticPositions() in MW_maker_lw.py, called by
# LISA_Galaxy() after frequency filtering.
xGx, yGx, zGx        Galactocentric Cartesian coordinates                    [kpc]
dist                 Distance from adopted Solar position                    [kpc]

# Output schema: 46 inherited columns + 10 to 12 additional columns.
# For homogeneous WD-WD, NS/BH-WD and NS/BH-NS/BH populations,
# the expected totals are 58, 57 and 56 columns, respectively.
# Output HDF5 key: LISA_population.

# kstar:
0:  Low-mass main sequence (below 0.7 Msun)
1:  Higher-mass main sequence (above 0.7 Msun)
2:  Hertzsprung gap
3:  First giant branch
4:  Core He burning
5:  Early AGB
6:  Thermally pulsing AGB
7:  Stripped He star, main sequence
8:  Stripped He star, Hertzsprung gap
9:  Stripped He star, giant branch
10: Helium White Dwarf          [He]
11: Carbon Oxygen White Dwarf   [CO]
12: Oxygen Neon White Dwarf     [ONe]
13: Neutron Star                [NS]
14: Black Hole                  [BH]

15: Massless remnant

# evol_type:
1:   Initial configuration
2:   Stellar type transition
3:   Onset of RLOF
4:   Cessation of RLOF
5:   Contact
6:   Merger
7:   Common envelope onset
8:   Common envelope termination
9:   No surviving remnant
10:  Evolution time limit
11:  Disruption
12:  Symbiotic phase onset
13:  Symbiotic phase termination
14:  Blue straggler
15:  Primary SN
16:  Secondary SN
100: RLOF interpolation timeout

[Physical coordinates]
xGx, yGx and zGx are assigned by MC_samp.galactic_positions() using
model='McMillan'. The component mass prescription is attributed in
MC_samp.py to McMillan (2011); the exact spatial-model citation has
not been independently verified.
The right-handed spatial coordinate convention follows Astropy:
Sun on the negative x side, +y approximately toward Galactic longitude
l = 90 degrees, and +z toward the North Galactic Pole.
The fixed Astropy v4.0 Solar position parameters are:
    Sun-Galactic center distance: 8.122 kpc
    Solar height: 20.8 pc
    Cartesian position: (-8.1219734, 0, 0.0208) kpc
The x coordinate is derived from the distance and height, not rounded
for computation. Both population-size branches use the same constants
and heliocentricDistance() function maintained in MC_samp.py.
References:
    GRAVITY Collaboration (2018), A&A, 615, L15
    https://ui.adsabs.harvard.edu/abs/2018A%26A...615L..15G/abstract
    Bennett & Bovy (2019), MNRAS, 482, 1417
    https://ui.adsabs.harvard.edu/abs/2019MNRAS.482.1417B/abstract
    https://docs.astropy.org/en/stable/coordinates/galactocentric.html
This convention applies to newly generated files; legacy files may
use the previous positive-x Solar position and different heights.
Orbital orientation angles are generated but are not written to the output.

[Galactic time conventions]
ThinDisk:  Galactic age = 10000 Myr; uniform birth times 0-10000 Myr.
Bulge:     Galactic age = 10000 Myr; uniform birth times 0-1000 Myr.
ThickDisk: Galactic age = 11000 Myr; uniform birth times 0-1000 Myr.

[Compatibility note]
The supplied makeGalaxy.py still references massc_1 and massc_2 in
its component swapping blocks. These must be updated for the current
helium and carbon-oxygen layer columns before those blocks can run.
'''

import pandas as pd

# -----------------------------
# sll imports
# -----------------------------

from time import time, ctime
import re

# Numerical sentinel used to represent missing values in CSV output.
csvMissingValue = -9999.9
mandatoryColumns = {"bin_num", "gxComponent", "kstar_1", "kstar_2"}


# -----------------------------
# HELPER FUNCTIONS
# -----------------------------

def parseColumnFlag(cleanLine, columnFlags, lineNumber):
    """Read a column flag; bracketed units are documentation only."""
    match = re.fullmatch(r"([^\s=\[\]]+)\s+\[[^\[\]]+\]\s*=\s*([01])", cleanLine)
    if match is None:
        raise ValueError(f"Malformed CSV column flag at line {lineNumber}: {cleanLine}")
    columnName, flag = match.groups()
    if columnName in mandatoryColumns:
        raise ValueError(f"Mandatory CSV column cannot be configured: {columnName}")
    if columnName in columnFlags:
        raise ValueError(f"Duplicate CSV column flag: {columnName}")
    columnFlags[columnName] = int(flag)


def writeGalaxyCsv(frame, outputPath):
    """Preserve relative column order, with the mandatory binary ID first."""
    orderedColumns = ['bin_num'] + [name for name in frame.columns if name != 'bin_num']
    frame = frame.rename(columns={'bin_num': '#bin_num'})
    orderedColumns[0] = '#bin_num'
    frame.to_csv(outputPath, columns=orderedColumns, index=False, na_rep=str(csvMissingValue))


def reportColumnConfiguration(columnFlags, encounteredColumns, retainedColumns):
    """Report schema differences once; historical rejection rules still apply."""
    configuredColumns = set(columnFlags)
    unconfiguredColumns = retainedColumns - configuredColumns - mandatoryColumns
    missingColumns = configuredColumns - encounteredColumns
    # Distinguish unconfigured input columns removed by historical rules.
    suppressedColumns = encounteredColumns - configuredColumns - mandatoryColumns - retainedColumns
    reportLines = ["=" * 50, "CSV COLUMN CONFIGURATION REPORT", "=" * 50, "",
                   f"Configured columns: {len(configuredColumns):>30}",
                   f"Configured for retention: {sum(columnFlags.values()):>24}",
                   f"Configured for exclusion: {len(configuredColumns)-sum(columnFlags.values()):>24}",
                   f"Unique columns encountered: {len(encounteredColumns):>22}"]
    for heading, names in [("Unconfigured columns retained:", unconfiguredColumns),
                           ("Configured columns never encountered:", missingColumns),
                           ("Unconfigured columns suppressed by existing rules:", suppressedColumns)]:
        reportLines.extend(["", heading])
        reportLines.extend([f"    {name}" for name in sorted(names)] or ["    None"])
    reportLines.extend(["", "CSV conversion completed.", "=" * 50])
    print("\n".join(reportLines), flush=True)


# -----------------------------
# USER INPUT
# -----------------------------

# We offer the user the possibility to only convert NS+BH or DWD populations
# pop = input("Population to convert: all, NS+BH, DWD\n --> ")
#
# Display an error message if the input isn't recognized
# while pop not in ['NS+BH', 'all', 'DWD']:
#     pop = input("Please respond: all, NS+BH, or DWD \n --> ")

#pop = 'DWD'            # ### change at runtime; could also be  'NS+BH' or  'all'

fileformat = 'full'    # ### change at runtime; could also be 'kstar'  'comp'  or  'sep'


# Depending on the user's choice, the list of kstars to convert can be one of 3:
# if pop == 'DWD':
#     kstar_list = ['He_He','CO_He','CO_CO', 'ONe_He_ONe']
# elif pop == 'NS+BH':
#     kstar_list = ['NS_NS','BH_NS','BH_BH']
# elif pop == 'all':
#     kstar_list = ['He_He','CO_He','CO_CO',
#                   'ONe_He_ONe','NS_He_ONe','BH_He_ONe',
#                   'NS_NS','BH_NS','BH_BH']

# print(" ")
# print("Desired Output: \n",
#       "    - full == full galaxy (all components, all types) \n",
#       "    - comp == separate structure components (thinDisk, thickDisk, bulge) \n",
#       "    - kstar == separate files for each binary kstar type (up to 9 in total) \n",
#       "    - sep == separate files for each kstar AND each gx component (up to 27 total)")
# fileformat = input("Enter any other input for a more detailed explanation of those options \n --> ")
#
# while fileformat not in ['full', 'kstar', 'comp', 'sep']:
#     print(" full:  1 file only \n",
#           "       gx_dat_full.csv \n",
#           "comp:  3 files for a full gx\n",
#           "       gx_dat_Bulge.csv \n",
#           "       gx_dat_ThinDisk.csv \n",
#           "       gx_dat_ThickDisk.csv \n",
#           "kstar: 9 files for a full gx (4 for DWD and 3 for NS+BH) \n",
#           "       gx_dat_He_He.csv \n",
#           "       [...]\n",
#           "       gx_dat_BH_BH.csv \n",
#           "sep:   27 files for a full gx (12 for DWD and 9 for NS+BH) \n",
#           "       gx_dat_He_He_ThinDisk.csv \n",
#           "       gx_dat_He_He_ThickDisk.csv \n",
#           "       gx_dat_He_He_Bulge.csv \n",
#           "       [...]\n",
#           "       gx_dat_BH_BH_ThinDisk.csv \n",
#           "       gx_dat_BH_BH_ThickDisk.csv \n",
#           "       gx_dat_BH_BH_Bulge.csv \n")
#
#     fileformat = input("Enter Option: full, kstar, comp, sep? \n --> ")




print('==================================\n')
print('COSMIC hdf5 to CSV conversions\n')
print(" ")
print(" Converting .h5 galaxy files into .csv",
      " and counting number of binary systems in each file. \n",
      "Please be aware this might take up some time (> 2hrs).")


##############
# REAL STUFF #
##############

# Now the real stuff begins:
# We make 4 different loops, for each file format chosen by the user
# to make reading the code a bit easier maybe
#
#
# NB: If you have NS elements, then rejection should include RL_1_final and
#     RL_2_final -- these can always be computed from the stellar parameters
#     later if needed, using Eggleton+1983
#
# Historical column list for column rejection; now configured in cosmicRuntimeValues.txt:
#
# reject_col = ['bin_num', 'tphys', 'mass_1', 'mass_2', 'kstar_1', 'kstar_2', 'sep',
#              'porb', 'ecc', 'RRLO_1', 'RRLO_2', 'evol_type', 'aj_1', 'aj_2', 'tms_1',
#              'tms_2', 'massc_1', 'massc_2', 'rad_1', 'rad_2', 'mass0_1', 'mass0_2',
#              'lum_1', 'lum_2', 'teff_1', 'teff_2', 'radc_1', 'radc_2', 'menv_1',
#              'menv_2', 'renv_1', 'renv_2', 'omega_spin_1', 'omega_spin_2', 'B_1',
#              'B_2', 'bacc_1', 'bacc_2', 'tacc_1', 'tacc_2', 'epoch_1', 'epoch_2',
#              'bhspin_1', 'bhspin_2', 't_birth', 't_evol_GW', 'sep_final',
#              'ecc_final', 'porb_final', 'RL_1_final', 'RL_2_final', 'f_gw_peak',
#              'xGx', 'yGx', 'zGx', 'dist']

# my usual columns to reject...
# reject_col = ['sep', 'porb', 'ecc', 'RRLO_1', 'RRLO_2', 'evol_type', 'aj_1', 'aj_2', 'tms_1',
#              'tms_2', 'massc_1', 'massc_2', 'rad_1', 'rad_2', 'mass0_1', 'mass0_2',
#              'radc_1', 'radc_2', 'menv_1', 'menv_2', 'renv_1', 'renv_2',
#              'omega_spin_1', 'omega_spin_2', 'B_1', 'B_2', 'bacc_1', 'bacc_2',
#              'tacc_1', 'tacc_2', 'epoch_1', 'epoch_2',
#              'bhspin_1', 'bhspin_2', 'RL_1_final', 'RL_2_final', 'f_gw_peak']

# this set keeps the spin of the components
# reject_col = ['sep', 'porb', 'ecc', 'RRLO_1', 'RRLO_2', 'evol_type', 'aj_1', 'aj_2', 'tms_1',
#              'tms_2', 'massc_1', 'massc_2', 'rad_1', 'rad_2', 'mass0_1', 'mass0_2',
#              'radc_1', 'radc_2', 'menv_1', 'menv_2', 'renv_1', 'renv_2',
#              'B_1', 'B_2', 'bacc_1', 'bacc_2',
#              'tacc_1', 'tacc_2', 'epoch_1', 'epoch_2',
#              'bhspin_1', 'bhspin_2', 'RL_1_final', 'RL_2_final', 'f_gw_peak']

# this set keeps the spin of the components; also keeps evol_type for Patti
# reject_col = ['sep', 'porb', 'ecc', 'RRLO_1', 'RRLO_2', 'aj_1', 'aj_2', 'tms_1',
#              'tms_2', 'massc_1', 'massc_2', 'rad_1', 'rad_2', 'mass0_1', 'mass0_2',
#              'radc_1', 'radc_2', 'menv_1', 'menv_2', 'renv_1', 'renv_2',
#              'B_1', 'B_2', 'bacc_1', 'bacc_2',
#              'tacc_1', 'tacc_2', 'epoch_1', 'epoch_2',
#              'bhspin_1', 'bhspin_2', 'RL_1_final', 'RL_2_final', 'f_gw_peak']

# this set keeps the spin of the components; also keeps evol_type for Patti, B_1 for Nycole
# reject_col = ['sep', 'porb', 'ecc', 'RRLO_1', 'RRLO_2', 'aj_1', 'aj_2', 'tms_1',
#              'tms_2', 'massc_1', 'massc_2', 'rad_1', 'rad_2', 'mass0_1', 'mass0_2',
#              'radc_1', 'radc_2', 'menv_1', 'menv_2', 'renv_1', 'renv_2',
#              'bacc_1', 'bacc_2',
#              'tacc_1', 'tacc_2', 'epoch_1', 'epoch_2',
#              'bhspin_1', 'bhspin_2', 'f_gw_peak']


# this set keeps the spin of the components; evol_type, B_1, and RRLO radii
# Historical active rejection list (superseded by runtime flags):
# reject_col = ['sep', 'porb', 'ecc', 'aj_1', 'aj_2', 'tms_1',
#               'tms_2', 'massc_1', 'massc_2', 'mass0_1', 'mass0_2',
#               'radc_1', 'radc_2', 'menv_1', 'menv_2', 'renv_1', 'renv_2',
#               'bacc_1', 'bacc_2',
#               'tacc_1', 'tacc_2', 'epoch_1', 'epoch_2',
#               'bhspin_1', 'bhspin_2', 'f_gw_peak']

# ===========================================================
#  (sll) READ IN GALAXY METADATA FILE
#    Looks for the file "gxProcessInputs.txt" which has the
#    basefilename for this galaxy run.
# ===========================================================
#with open('../buildFiles/gxProcessInputs.txt','r') as gxProcess:
#    dataLine = gxProcess.readline()           # read in dataline
#    parseLine = dataLine.split("=")           # parses line around the = sign
#    basename = str(parseLine[-1]).strip()     # rstrip removes trailing \n

#    print("Galaxy Basename  = ", basename)    # echo to screen


# This is a more complicated version of doing the output that Julie's
# original script because I don't loop over the components, I instead have
# a separate section for EACH of the components, which allows me to build
# the filenames in a way consistent with how I do them when producing the
# galaxy from COSMIC

# ===========================================================
#  (sll) READ IN GALAXY METADATA FILE
#    Looks for the file "cosmicRuntimeValues.txt" which has
#    basefilename for this galaxy run and populations used.
#    Skips blank lines and lines starting with '#', parses
#    key = value pairs, and stores all RHS values in a dict.
# ===========================================================

startRun = time()  # get the starting time in seconds for elapsed time calculation
print('\n==================================\n')
print('Starting run at: ',ctime(time()))

# Dictionary to store ordinary parsed key-value pairs from cosmicRuntimeValues.txt
runtimeVals = {}
columnFlags = {}
encounteredColumns = set()
retainedColumns = set()
insideColumnSection = False
seenColumnSection = False

with open('../buildFiles/cosmicRuntimeValues.txt', 'r') as gxInputs:
    for lineNumber, rawLine in enumerate(gxInputs, 1):
        cleanLine = rawLine.strip()                     # strip leading/trailing whitespace and \n

        # Recognize section markers before skipping ordinary comments.
        if re.fullmatch(r"#\s*=+\s*CSV OUTPUT COLUMN SELECTION\s*=+", cleanLine):
            if seenColumnSection:
                raise ValueError("Duplicate CSV column-selection section")
            seenColumnSection = True
            insideColumnSection = True
            continue
        if re.fullmatch(r"#\s*=+\s*END CSV OUTPUT COLUMN SELECTION\s*=+", cleanLine):
            if not insideColumnSection:
                raise ValueError("Unexpected CSV column-selection ending marker")
            insideColumnSection = False
            continue

        if not cleanLine or cleanLine.startswith('#'):  # skip blank lines and '#' comment lines
            continue

        if insideColumnSection:
            parseColumnFlag(cleanLine, columnFlags, lineNumber)
            continue

        if '=' in cleanLine:
            key, val = cleanLine.split('=', 1)          # split only on the first '=' sign
            key = ' '.join(key.split())                 # normalize extra internal spaces in label
            val = val.strip()                           # remove whitespace around RHS value
            runtimeVals[key] = val                      # preserve RHS; convert when unpacking parameters

if not seenColumnSection or insideColumnSection:
    raise ValueError("Missing or unterminated CSV column-selection section")

# Only explicitly rejected columns are dropped; unfamiliar columns are retained.
rejectCol = [name for name, flag in columnFlags.items() if flag == 0]


# -----------------------------------------------------------
# Unpack parsed values into named variables for downstream use
# (All values remain accessible in runtimeVals['...'] as well)
# -----------------------------------------------------------

# Basename --------------------------------------------------
basename = str(runtimeVals['Galaxy File (BASENAME no extension)'])
print("Galaxy Basename  = ", basename)                  # echo to screen

# Metallicities ---------------------------------------------
metThin  = float(runtimeVals['thinDisk metal'])
metBulge = float(runtimeVals['bulge metal'])
metThick = float(runtimeVals['thickDisk metal'])
print("Thin Disk Metallicity   = ", metThin)
print("Bulge Metallicity       = ", metBulge)
print("Thick Disk Metallicity  = ", metThick)

# Galaxy Component Flags -----------------------------------
makeBulge     = int(runtimeVals['makeBulge'])
makeThinDisk  = int(runtimeVals['makeThinDisk'])
makeThickDisk = int(runtimeVals['makeThickDisk'])
print("Component Flags (Bulge, ThinDisk, ThickDisk) = ", makeBulge, makeThinDisk, makeThickDisk)
print("galaxy input info retrieved\n", flush=True)         # flush -- force stdout so I know its running

# Common White Dwarf Combos ---------------------------------
flagHeHe = int(runtimeVals['He_He [10,10]'])
flagCoHe = int(runtimeVals['CO_He [11,10]'])
flagCoCo = int(runtimeVals['CO_CO [11,11]'])
print("He_He Flag  = ", flagHeHe)
print("CO_He Flag  = ", flagCoHe)
print("CO_CO Flag  = ", flagCoCo)

# Less Common White Dwarf Combos ----------------------------
flagONeWD = int(runtimeVals['ONe_He_ONe [12,10,12]'])
flagONeNS = int(runtimeVals['NS_He_ONe [13,10,12]'])
flagONeBH = int(runtimeVals['BH_He_ONe [14,10,12]'])
print("ONe_He_ONe Flag  = ", flagONeWD)
print("NS_He_ONe Flag   = ", flagONeNS)
print("BH_He_ONe Flag   = ", flagONeBH)

# Heavy Remnant Combos --------------------------------------
flagNSNS = int(runtimeVals['NS_NS [13,13]'])
flagBHNS = int(runtimeVals['BH_NS [14,13]'])
flagBHBH = int(runtimeVals['BH_BH [14,14]'])
print("NS_NS Flag  = ", flagNSNS)
print("BH_NS Flag  = ", flagBHNS)
print("BH_BH Flag  = ", flagBHBH)

# ===========================================================
# The different subpopulations
# ===========================================================
gx_components = []  # empty list to start building our galaxy components
gxc_labels = []     # empty list for our component labels; was gx_component_labels

if (makeThinDisk == 1):
    gx_components.append('ThinDisk')
    gxc_labels.append('Thin Disk')
if (makeBulge == 1):
    gx_components.append('Bulge')
    gxc_labels.append('Bulge')
if (makeThickDisk == 1):
    gx_components.append('ThickDisk')
    gxc_labels.append('Thick Disk')

kstars = []                                  # empty list to start building our populations list
kstarsName = []                              # empty list for population names

if (flagHeHe == 1):
   kstars.append([10,10])
   kstarsName.append('He_He')
if (flagCoHe == 1):
   kstars.append([11,10])
   kstarsName.append('CO_He')
if (flagCoCo == 1):
   kstars.append([11,11])
   kstarsName.append('CO_CO')
if (flagNSNS == 1):
   kstars.append([13,13])
   kstarsName.append('NS_NS')
if (flagBHNS == 1):
   kstars.append([14,13])
   kstarsName.append('BH_NS')
if (flagBHBH == 1):
   kstars.append([14,14])
   kstarsName.append('BH_BH')

kstarsRare = []
kstarsRareName = []

if (flagONeWD == 1):
   kstarsRare.append([12,10,12])
   kstarsRareName.append('ONe_He_ONe')
if (flagONeNS == 1):
   kstarsRare.append([13,10,12])
   kstarsRareName.append('NS_He_ONe')
if (flagONeBH == 1):
   kstarsRare.append([14,10,12])
   kstarsRareName.append('BH_He_ONe')




# Now go through the combinations of files

# When making fixed populations, we needed to keep the COMMON and RARE
# cases separate, but here we can merge the two, so make a new master
# list to loop over.

kstarNameLoop = kstarsName + kstarsRareName    # concatenate the two name lists

if fileformat == 'sep':
    for kstarNameJJ in kstarNameLoop:
        print('Now converting ', kstarNameJJ)
        
        for gx_componentII in gx_components:
            if gx_componentII == 'ThickDisk':
                metComp = metThick
            elif gx_componentII == 'Bulge':
                metComp = metBulge
            else:
                metComp = metThin

            # list of columns to delete to save space
            col_to_del = rejectCol.copy()

            # Build the Filename and Load the File:
            datFileIN = '../gx_data/gx_' + basename + '_' + kstarNameJJ + '_' + gx_componentII + '_metallicity_' + str(metComp) +'.h5'
            gx = pd.read_hdf(datFileIN, key='LISA_population')
            encounteredColumns.update(gx.columns)
        
            gx = gx.drop(columns=col_to_del, errors='ignore')
            
            # sll - 16 Jun 2023 -- added this so create a column with what gxComponent star came from
            gx['gxComponent'] = gx_componentII
            encounteredColumns.add('gxComponent')
            retainedColumns.update(gx.columns)
        
            # some accounting: we add a `#` to the header, making it readable as such by C codes
            writeGalaxyCsv(gx, '../csv/gx_'+ basename + '_' + kstarNameJJ + '_' + gx_componentII + '.csv')
            print('  {:.2E} {} in the {}'.format(len(gx), kstarNameJJ, gx_componentII))

elif fileformat == 'comp':
    for gx_componentII in gx_components:
        if gx_componentII == 'ThickDisk':
            metComp = metThick
        elif gx_componentII == 'Bulge':
            metComp = metBulge
        else:
            metComp = metThin
        
        print('Now converting ', gx_componentII)
        # comp_gx = pd.DataFrame()
        comp_gx = []   # make galaxy a list, per Peggy Guo solution to errors; 18 Dec 2023
        for kstarNameJJ in kstarNameLoop:
            col_to_del = rejectCol.copy()
            datFileIN = '../gx_data/gx_' + basename + '_' + kstarNameJJ + '_' + gx_componentII + '_metallicity_' + str(metComp) +'.h5'
            gx = pd.read_hdf(datFileIN, key='LISA_population')
            encounteredColumns.update(gx.columns)
            
            # --- sll 1 Dec 2026: this is the NS trap added back in v4.1 ----
            if kstarNameJJ in ['He_He','CO_He','CO_CO','ONe_He_ONe']:
                col_to_del.extend(['RL_1_final', 'RL_2_final'])
            elif kstarNameJJ in ['NS_He_ONe','BH_He_ONe']:
                col_to_del.append('RL_2_final')   
            # --- sll 1 Dec 2026: above is the NS trap added back in v4.1 ----

            gx = gx.drop(columns=col_to_del, errors='ignore')

            # sll - 16 Jun 2023 -- added this so create a column with what gxComponent star came from
            gx['gxComponent'] = gx_componentII
            encounteredColumns.add('gxComponent')
            retainedColumns.update(gx.columns)
            print('  {:.2E} {} in the {}'.format(len(gx), kstarNameJJ, gx_componentII))
            comp_gx.append(gx)

        if comp_gx:
            comp_gx = pd.concat(comp_gx) # Convert list to dataframe, per Peggy Guo, 18 Dec 2023
            writeGalaxyCsv(comp_gx, '../csv/gx_'+ basename + '_' + gx_componentII + '.csv')
        else:
            print('  No data found for component ', gx_componentII, '; skipping CSV.')
            
elif fileformat == 'kstar':
    for kstarNameJJ in kstarNameLoop:
        print('Now converting ', kstarNameJJ)
        # kstar_gx = pd.DataFrame()
        kstar_gx = []       # make galaxy a list, per Peggy Guo solution to errors; 18 Dec 2023
        for gx_componentII in gx_components:
            if gx_componentII == 'ThickDisk':
                metComp = metThick
            elif gx_componentII == 'Bulge':
                metComp = metBulge
            else:
                metComp = metThin
            
            col_to_del = rejectCol.copy()
            
            datFileIN = '../gx_data/gx_' + basename + '_' + kstarNameJJ + '_' + gx_componentII + '_metallicity_' + str(metComp) +'.h5'
            gx = pd.read_hdf(datFileIN, key='LISA_population')
            encounteredColumns.update(gx.columns)
            
            # --- sll 1 Dec 2026: this is the NS trap added back in v4.1 ----
            if kstarNameJJ in ['He_He','CO_He','CO_CO','ONe_He_ONe']:
                col_to_del.extend(['RL_1_final', 'RL_2_final'])
            elif kstarNameJJ in ['NS_He_ONe','BH_He_ONe']:
                col_to_del.append('RL_2_final')   
            # --- sll 1 Dec 2026: above is the NS trap added back in v4.1 ----

            gx = gx.drop(columns=col_to_del, errors='ignore')
            
            # sll - 16 Jun 2023 -- added this so create a column with what gxComponent star came from
            gx['gxComponent'] = gx_componentII
            encounteredColumns.add('gxComponent')
            retainedColumns.update(gx.columns)
            print('  {:.2E} {} in the {}'.format(len(gx), kstarNameJJ, gx_componentII))
            kstar_gx.append(gx)
            
        if kstar_gx:
            kstar_gx = pd.concat(kstar_gx)      # Convert list to dataframe, per Peggy Guo, 18 Dec 2023
            writeGalaxyCsv(kstar_gx, '../csv/gx_'+ basename + '_' + kstarNameJJ + '.csv')
        else:
            print('  No data found for population ', kstarNameJJ, '; skipping CSV.')
        
        
elif fileformat == 'full':
    # full_gx = pd.DataFrame()
    full_gx = []   # make galaxy a list, per Peggy Guo solution to errors; 18 Dec 2023
    for kstarNameJJ in kstarNameLoop:
        print('Now converting', kstarNameJJ)
        for gx_componentII in gx_components:

            if gx_componentII=='ThickDisk':
                metComp = metThick
            elif gx_componentII=='Bulge':
                metComp = metBulge
            else:
                metComp = metThin
            
            col_to_del = rejectCol.copy()
            datFileIN = '../gx_data/gx_' + basename + '_' + kstarNameJJ + '_' + gx_componentII + '_metallicity_' + str(metComp) +'.h5'
            gx = pd.read_hdf(datFileIN, key='LISA_population')
            encounteredColumns.update(gx.columns)

            # --- sll 1 Dec 2026: this is the NS trap added back in v4.1 ----
            if kstarNameJJ in ['He_He','CO_He','CO_CO','ONe_He_ONe']:
                col_to_del.extend(['RL_1_final', 'RL_2_final'])
            elif kstarNameJJ in ['NS_He_ONe','BH_He_ONe']:
                col_to_del.append('RL_2_final')   
            # --- sll 1 Dec 2026: above is the NS trap added back in v4.1 ----
           
            gx = gx.drop(columns=col_to_del, errors='ignore')

            # sll - 16 Jun 2023 -- added this so create a column with what gxComponent star came from
            gx['gxComponent'] = gx_componentII
            encounteredColumns.add('gxComponent')
            retainedColumns.update(gx.columns)
            print('  {:.2E} {} in the {}'.format(len(gx), kstarNameJJ, gx_componentII))
            # print(type(full_gx))
            full_gx.append(gx)   # append gx to the list

    if full_gx:
        full_gx = pd.concat(full_gx)      # Convert list to dataframe, per Peggy Guo, 18 Dec 2023
        writeGalaxyCsv(full_gx, '../csv/gx_'+ basename + '_' + 'full.csv')
    else:
        print('No data found for full galaxy; skipping full.csv.')




# =============================
#  COMPLETE
# =============================

reportColumnConfiguration(columnFlags, encounteredColumns, retainedColumns)

print('Galaxy CSV conversion complete.\n', flush=True)

endRun = time()                        # ending time in seconds
secondsElapsed = endRun - startRun     # total elapsed time in seconds

print('----------------------------------\n')
print('Ending run at: ',ctime(time()))
print('Elapsed time: ', int(secondsElapsed // 3600),' HR ',int((secondsElapsed % 3600) // 60),' MIN\n')
print('==================================\n')
