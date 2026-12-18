#!/usr/bin/env python3

# ---------------------------------------------------------------
# SCRIPT      : checkRuntimeValues.py
# DESCRIPTION : Validate cosmicRuntimeValues.txt before starting
#               the COSMIC pipeline.
#               Schema based on the 137-parameter COSMIC 4.3.4
#               runtime file (cosmicRuntimeValues(10).txt).
#
# USAGE       : python checkRuntimeValues.py [runtimeFile]
#               Default: ../buildFiles/cosmicRuntimeValues.txt
#               relative to this script in buildCodes/.
#
# EXIT STATUS : 0 = validation passed; 1 = validation failed.
# REPORTING   : Validation messages are written to standard output.
# ---------------------------------------------------------------

import math
import re
import sys
from pathlib import Path

# Expected keys and data types for the current runtime format.
# This schema is independent of the user's editable runtime values.
schema = {}

def addKeys(valueType, keyList):
    for key in keyList.strip().splitlines():
        schema[key.strip()] = valueType

addKeys("string", """
Galaxy File (BASENAME no extension)
thinDisk Path
bulge Path
thickDisk Path
Sensitivity Curve FILENAME
""")

addKeys("real", """
SF start (Myr)
SF duration (Myr)
thinDisk metal
bulge metal
thickDisk metal
Tobs (YRS)
SNR Threshold
ALPHA (Fraction of bin for Chirp)
""")

schema["random Seed"] = "integer"
schema["wdFLAG (0: none, 1: CR, 2: HLRK, 3: HB)"] = "selector"

addKeys("flag", """
makeBulge
makeThinDisk
makeThickDisk
He_He [10,10]
CO_He [11,10]
CO_CO [11,11]
ONe_He_ONe [12,10,12]
NS_He_ONe [13,10,12]
BH_He_ONe [14,10,12]
NS_NS [13,13]
BH_NS [14,13]
BH_BH [14,14]
outputGXFile
outputGWFile
outputAllResolved
outputAllChirping
outputAllMonochromatic
outputAllConfused
sllUNIX
tphys [Myr]
sep [Rsun]
porb [days]
ecc [dimensionless]
evol_type [evolution code]
t_birth [Myr]
t_evol_GW [Myr]
sep_final [Rsun]
ecc_final [dimensionless]
porb_final [days]
f_gw_peak [Hz]
xGx [kpc]
yGx [kpc]
zGx [kpc]
dist [kpc]
RL_1_final [Rsun]
RL_2_final [Rsun]
""")

# Each named output subgroup has four independent output flags.
for subgroup in ("WD", "HeHe", "HeCO", "COCO", "ONeWD", "NS",
                 "BH", "NSWD", "NSNS", "BHWD", "BHNS", "BHBH"):
    for suffix in ("all", "resolved", "chirping", "monochromatic"):
        schema["output" + subgroup + suffix] = "flag"

# Stellar component columns appear as matched _1 and _2 pairs.
for columnName, unit in (
    ("mass", "Msun"), ("RRLO", "dimensionless"),
    ("aj", "Myr"), ("tms", "Myr"),
    ("massc_he_layer", "Msun"), ("massc_co_layer", "Msun"),
    ("rad", "Rsun"), ("mass0", "Msun"),
    ("lum", "Lsun"), ("teff", "K"), ("radc", "Rsun"),
    ("menv", "Msun"), ("renv", "Rsun"),
    ("omega_spin", "rad/yr"), ("B", "G"), ("bacc", "Msun"),
    ("tacc", "Myr"), ("epoch", "Myr"), ("bhspin", "dimensionless")
):
    for component in (1, 2):
        schema[f"{columnName}_{component} [{unit}]"] = "flag"

# Check each RHS against the type prescribed by the schema.
def validValue(value, valueType):
    if not value or "#" in value or "=" in value:
        return False
    if valueType == "flag":
        return value in ("0", "1")
    if valueType == "selector":
        return value in ("0", "1", "2", "3")
    if valueType == "integer":
        return re.fullmatch(r"[+-]?[0-9]+", value) is not None
    if valueType == "real":
        realPattern = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
        return (re.fullmatch(realPattern, value) is not None
                and math.isfinite(float(value)))
    return valueType == "string"


# ---------------------------------------------------------------
# FUNCTION    : checkRuntimeValues
# DESCRIPTION : Read each declaration, check its type against the
#               expected schema, and collect configuration errors.
#               Retain the basename for the success message.
# PARAMETERS  : runtimePath -- path to the runtime input file.
# RETURNS     : 0 on success; 1 on validation failure.
# ---------------------------------------------------------------

def checkRuntimeValues(runtimePath):

    seen = set()
    errors = []
    basename = ""

    # Read the configuration file without editing its contents.
    try:
        lines = runtimePath.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as error:
        print("Runtime file validation FAILED:")
        print(f"  Cannot read {runtimePath}: {error}")
        return 1

    # Check every non-comment declaration, retaining the full key.
    for lineNumber, line in enumerate(lines, 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue

        if "=" not in line:
            errors.append(f"Line {lineNumber}: missing '='")
            continue

        key, value = line.split("=", 1)
        key = " ".join(key.split())
        value = value.strip()

        if key in seen:
            errors.append(f"Line {lineNumber}: duplicate key: {key}")
        seen.add(key)

        if key not in schema:
            errors.append(f"Line {lineNumber}: unrecognized key: {key}")
        elif not validValue(value, schema[key]):
            errors.append(
                f"Line {lineNumber}: {key}: expected {schema[key]}, got {value!r}"
            )
        elif key == "Galaxy File (BASENAME no extension)":
            basename = value

    # Compare with the independent schema to detect missing keys.
    for key in sorted(schema.keys() - seen):
        errors.append(f"Missing parameter: {key}")

    # Report all errors together before returning failure.
    if errors:
        print("Runtime file validation FAILED:")
        for error in errors:
            print(f"  {error}")
        return 1

    print(f"{runtimePath.name}  passes validation ({len(schema)} parameters)"
          f" --> Proceeding with {basename} run.")
    return 0


# ---------------------------------------------------------------
# MAIN PROGRAM
# ---------------------------------------------------------------

if __name__ == "__main__":

    if len(sys.argv) > 2:
        print("Runtime file validation FAILED:")
        print("  Usage: python checkRuntimeValues.py [runtimeFile]")
        sys.exit(1)

    if len(sys.argv) == 2:
        runtimePath = Path(sys.argv[1])
    else:
        runtimePath = (Path(__file__).resolve().parent / ".."
                       / "buildFiles" / "cosmicRuntimeValues.txt").resolve()

    sys.exit(checkRuntimeValues(runtimePath))
