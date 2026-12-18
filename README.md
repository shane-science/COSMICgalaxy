# COSMICgalaxy
A series of scripts to build a galaxy of ultra-compact binaries (UCBs) for LISA work.

## Changes History
**2026 Dec 17:** Complete overhaul of pipeline to use single-touch point philosophy -- user only edits `cosmicRuntimeValues.txt`, then runs `runCosmicFull.sh`. 
- major overhaul of column selection flags for COSMIC output (deprecates old `reject_col` in `makeCOSMICcsv.py`)
- Major revision of `gxProcessCOSMIC.c` (driven by column selection)
- new python validation code `checkRuntimeValues.py` which validates `cosmicRuntimeValues.txt` to guard against inadvertent typos and changes
- `cosmicRuntimeInjection.md` documents input of `cosmicRuntimeValues.txt` throughout pipeline
  
**2026 Nov:** Working versions with automated shell scripts that read flags from cosmicRuntimeValues.txt. Makes code so only `cosmicRuntimeValues.txt` needs editing, then `runCosmicFull.sh` executes the entire run.

**2025 May:** This is a work in progress, currently debugging and validating this end-to-end script (independent push button: run and return when it is done).

