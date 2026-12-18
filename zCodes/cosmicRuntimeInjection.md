---
title: COSMIC Runtime Injection Reference
date: 2026-12-17
---

# 1. Purpose and use

This is the source-level dependency reference for `cosmicRuntimeValues.txt` and the COSMIC galaxy-processing pipeline. It records the current baseline, not a proposed redesign. The nine files in Section 2 are the authoritative companion sources; no pipeline file is modified by this document.

**Recommended format:** a maintained interface reference, organized in pipeline order, with (a) file identity, (b) stable code anchors plus snapshot line ranges, (c) parsing and type contracts, (d) how the parsed values enter the computation or file-management operations, and (e) a reverse dependency matrix for individual declarations. Line numbers are navigational aids, not permanent identifiers: re-find functions, literal keys and nearby statements after a revision. The table in Section 12 is suitable for both human lookup and chat-assisted impact analysis.

Scope includes direct file readers, validation, indirect argument passing, filename construction, CSV selection, physical units and runtime logging. Scientific algorithms not affected by runtime injection are outside scope. Names below are canonical, without upload-version suffixes.

# 2. Baseline manifest and pipeline map

Snapshot: December 17, 2026. Intended COSMIC version: 4.3.4 (informational header; not enforced). The SHA-256 values identify exact source bytes, even if a file is renamed. Compare before relying on the line ranges.

| Pipeline order | Canonical source | Lines | Role |
|---:|---|---:|---|
| 1 | `cosmicRuntimeValues.txt` | 312 | Contract/schema source |
| 2 | `runCosmicFull.sh` | 196 | Orchestrator; invokes validator |
| 3 | `checkRuntimeValues.py` | 212 | Full-schema validation |
| 4 | `makeFixedPops.sh` | 372 | Direct reader; population selection |
| 5 | `makeGalaxy.py` | 526 | Direct reader; galaxy construction |
| 6 | `MC_samp.py` | 352 | Indirect module; sampling |
| 7 | `MW_maker_lw.py` | 622 | Indirect module; HDF5 and evolution |
| 8 | `makeCOSMICcsv.py` | 774 | Direct reader; CSV assembly |
| 9 | `gxProcess_COSMIC.c` | 3497 | Direct reader; GW processing and log |

**SHA-256 manifest**

- `cosmicRuntimeValues.txt`: `989b8e19c92c87f7c72bc33e9e9fba05cb53608b82ffb1afee9720a99aef3734`
- `runCosmicFull.sh`: `a8837f14d8d0c5d55c51a3c60aeaf512cfc2b45db3785488593bdef6b5c10e25`
- `checkRuntimeValues.py`: `028fe11126b131c188dadcdc7cee3cfd5d94fb9f132409660c73343000c3faa8`
- `makeFixedPops.sh`: `07cd7aab3a1530f7cfc990cafb92324b2ad383c6978114c8446277c904c91bb5`
- `makeGalaxy.py`: `71140b7833830462d7126b3654b01a05ddb19026dcae905c936d3b6792f67866`
- `MC_samp.py`: `778db51fbcbc981b95ae69087180252d403d4998053f98dff3d56032ec05b5f1`
- `MW_maker_lw.py`: `38fa11072cb1b72f3daa6a09df0a9c321eeb28b235c988a655c1bdd8cdf9607b`
- `makeCOSMICcsv.py`: `9749372f43cf893b9d080f7a1103c1f995b508de62549965bf98631063e025a8`
- `gxProcess_COSMIC.c`: `1262f2589ce68b87282098c59572e173b58fc575a5dd99e7b93fa526d85b9ff2`


Execution/data flow (module order follows the requested pipeline order, not the chronological order of function calls):

```text
cosmicRuntimeValues.txt
   |--> runCosmicFull.sh --> checkRuntimeValues.py (preflight gate)
   |--> makeFixedPops.sh --> fixed-population HDF5 files
   |--> makeGalaxy.py --> MW_maker_lw.py --> MC_samp.py (sampling calls)
   |         |                    |
   |         +--------------------+--> galaxy HDF5 files
   |--> makeCOSMICcsv.py <-------------- galaxy HDF5 files
   |         +--> full native CSV (default mode)
   +--> gxProcess_COSMIC.c <----------- full native CSV
             +--> gx_ and GW_ output CSVs; runtime log
```

The orchestrator calls the stages; the configuration is not forwarded as a common object. Each direct reader independently opens the file. The two galaxy helper modules do not parse it.

# 3. cosmicRuntimeValues.txt — authoritative interface

## 3.1 File structure and contract

The file lives in `buildFiles/`, adjacent to the `buildCodes/` directory. An ordinary declaration is `key = value`; blank and full-line `#` comments are not declarations. The user contract is to edit only the RHS, preserving the key text, bracketed metadata and section markers. The declared type comes from the schema, never from the appearance of the entered value. A numeric-looking basename remains a string; metallicity remains real if written as an integer.

| Section / anchor | Source lines | Declaration count |
|---|---:|---:|
| BASENAME | 3–7 | 1 |
| GALAXY MODEL INPUTS | 11–36 | 12 |
| BINARY SUB-POPULATIONS | 40–53 | 9 |
| LISA PROCESSING INPUTS | 57–65 | 5 |
| OUTPUT FILE SELECTION | 69–150 | 54 |
| Environment / sllUNIX | 152–171 | 1 |
| CSV OUTPUT COLUMN SELECTION | 176–311 | 55 |
| **Total** | | **137** |

Types: 122 binary flags (literal 0 or 1); 5 strings; 8 finite reals; 1 integer seed; 1 selector (wdFLAG, literal 0–3). Ordinary settings total 82; CSV column flags total 55. The Galaxy File key denotes the bare run basename (no gx_/GW_ prefix or extension). The actual C constraints are narrower than preflight validation (Section 11).

Two distinct bracket conventions:

- Binary population codes, e.g. `He_He [10,10]`: the complete text is a lookup key. No current consumer derives the numerical stellar-type list from these brackets; the operational lists are separately hardcoded.
- CSV physical units, e.g. `mass_1 [Msun]`: the name identifies a CSV column and the unit is authoritative metadata for downstream conversion. Upstream codes do not rescale quantities according to this metadata. In C, seven columns have actual unit conversion; the remaining declarations are retained for logging.

The CSV section header and ending marker are structural. The two subheadings for binary level quantities and stellar component quantities organize the declarations for readers. Each component quantity is written as a distinct _1 and _2 flag. Mandatory CSV columns are not configurable here: bin_num (exported as #bin_num, first), gxComponent (provenance), kstar_1 and kstar_2. See Section 10.

# 4. runCosmicFull.sh — preflight and stage coordination

**Role:** indirect ingestion only. Does not extract a runtime key itself.

| Source anchor | Lines | Function |
|---|---:|---|
| VALIDATE COSMIC RUNTIME VALUES / `if ! python ./checkRuntimeValues.py` | 60–71 | Preflight before directory creation and scientific stages. |
| Stage invocations | 109, 134, 153, 172–174 | Calls fixed-population, galaxy and CSV programs, then compiles/runs C. |

`checkRuntimeValues.py` lives alongside the driver; the driver assumes execution from buildCodes. A nonzero Python return triggers the negated conditional, prints the stop message and exits 1. No subsequent stage begins on preflight failure. Subsequent stage failures do not have the same explicit exit guard in this snapshot.

**Change impact:** modifying schema or adding checks belongs in the validator; changing directory layout or partial-stage orchestration may also require this driver. A partial-run user is responsible for running the validator before any independent stage.

# 5. checkRuntimeValues.py — independent schema and gate

**Input:** by default, script-relative `../buildFiles/cosmicRuntimeValues.txt`; optional CLI path override. Exit 0 on success, 1 on failure. Does not modify the configuration.

| Code anchor | Lines | Function |
|---|---:|---|
| `schema`, `addKeys` | 23–29 | Build independent map of expected complete key to prescribed type. |
| Explicit string, real, integer, selector and flag declarations | 31–90 | Base schema, including binary and LISA keys. |
| Output subgroup loop | 92–96 | Generates 12 subgroups × 4 suffixes. |
| Stellar component loop | 98–110 | Generates paired column names and required units. |
| `validValue` | 113–126 | Checks type, strict flag spelling and finite real values. |
| `checkRuntimeValues` | 138–192 | Read UTF-8; skip comments; split first =; normalize key whitespace; reject duplicates, unknown/missing keys or invalid RHS; report all errors. |
| Main / default path and exit | 199–212 | Select file and return validation status to shell. |

Success stdout:

```text
cosmicRuntimeValues.txt  passes validation (137 parameters) --> Proceeding with sandstone run.
```

Failure uses the header `Runtime file validation FAILED:` followed by diagnostic lines, and returns nonzero. Value rules: nonempty RHS, no # or =; flags and selector exact permitted spellings; signed decimal integer seed; finite decimal/scientific-notation real (including integer spelling); strings preserved as text. Key normalization compresses internal whitespace. Consequently it does not enforce the exact whitespace layout required by the C log key list, nor validate section markers or downstream semantic constraints. It validates membership rather than declaration order. It does not infer types from defaults at runtime.

**Change impact:** every key addition, removal, rename, unit declaration change or type change requires the schema to be reviewed. For a new semantic restriction, consider whether the gate should reject it before downstream code does. Compare the runtime keys with the independent schema, not a schema generated from the file submitted for validation.

# 6. makeFixedPops.sh — initial population production

**Input:** relative `../buildFiles/cosmicRuntimeValues.txt`. Reads all ordinary assignment lines into parallel arrays; uses 13 flags only (three components, nine binary populations and sllUNIX).

| Code anchor | Lines | Function |
|---|---:|---|
| `CONFIG_FILE` and existence check | 71–77 | Locate file. |
| read loop, `keys`, `values` | 95–118 | Skip comment/blank lines; split first =; use xargs to clean both sides; retain bracketed key. |
| `get_config` | 128–138 | Return first matching value or status 1 if not found. |
| `run_component_pops` | 146–186 | Select component flag and choose component-specific ini file and output location. |
| Nine binary flag tests | 191, 206, 221, 236, 251, 266, 281, 296, 311 | Enable hardcoded COSMIC kstar combinations. |
| sllUNIX test | 334–340 | Choose MV or mv and move dat/log files. |
| Component dispatch | 356–358 | Bulge, ThickDisk, ThinDisk. |

All operational flag tests compare text to literal "1". No kstar numbers are parsed from brackets; they are part of the exact lookup key and hardcoded into COSMIC commands. SF time, metallicities, paths, and basename are not consumed here: fixed-population settings come from the selected ini files. A missing key returns no value and can silently skip a population; preflight is the protection. xargs also applies quote/escape and whitespace processing, unlike Python. Only flags are operational here.

**File-management dependency:** sllUNIX=1 moves into `../fixed/${target_subdir}/.`; sllUNIX=0 uses `./${target_subdir}/.`. Record this difference when reviewing partial-run file management, rather than assuming only the executable spelling changes.

**Change impact:** component and population flags, full key labels, ini mapping, hardcoded stellar-type lists and environment flag. Changes to fixed-population filenames/ini parameters must agree with makeGalaxy's input filename tags.

# 7. makeGalaxy.py — galaxy settings and HDF5 naming

**Input:** relative `../buildFiles/cosmicRuntimeValues.txt`. Reads all declarations into runtimeVals as strings; 28 ordinary keys are explicitly unpacked (22 operational, 6 reporting only).

| Code anchor | Lines | Function |
|---|---:|---|
| `dat_save_path` | 102 | Galaxy HDF5 destination ../gx_data/. |
| `runtimeVals` and read loop | 127–145 | Skip comments/blanks, split first =, normalize key whitespace, preserve RHS as string. |
| `basename` | 149 | Explicit string conversion. |
| SF start and duration | 153–160 | Float conversion and fixed-population filename tag. |
| Metallicity and fixed-population path inputs | 163–179 | Explicit float and string conversions. |
| `gxSeed` | 183 | Integer seed. |
| Component flags | 188–194 | Integer conversion. |
| Binary flags | 198–224 | Integer conversion, full bracketed keys. |
| LISA settings and sllUNIX | 229–246 | Read and report, not used to change galaxy generation. |
| `gx_components`, `kstars`, `kstarsRare` | 258–304 | Build active component/population lists from flags; numerical lists hardcoded. |
| `np.random.seed(gxSeed)` | 319 | Seed the NumPy RNG. |
| Common population filenames | 350–351 | Construct input and output HDF5 names. |
| Common population calls | 358, 401 | Pass dataframe, component, mass, stellar selection and output path to MW_maker_lw. |
| Rare population filenames | 447–448 | Equivalent naming with rare population input form. |
| Rare population calls | 455, 498 | Pass rare population's data and path to MW_maker_lw. |

SF tag: `SFstart_<float string>_SFduration_<float string>` (line 159). Common input name: `dat_kstar1_<kstar1>_kstar2_<kstar2>_<SF tag>_metallicity_<met>.h5`; rare input uses two secondary stellar codes. The output name in both cases is:

```text
../gx_data/gx_<basename>_<population>_<component>_metallicity_<met>.h5
```

The metallicity tag is Python str(float(value)); CSV construction must do the same. SF start/duration identify upstream files, NOT the actual internal star formation history. Paths are passed to MW_maker_lw.read_dat. The seed affects NumPy sampling through imported modules; no general claim that every random generator is seeded. The LISA values (5) and sllUNIX (1) are reporting only. CSV selection flags have no effect on HDF5 contents. The deprecated csvFLAG is not a dependency.

**Change impact:** type declarations, selection lists, filename contract and argument passing. A missing explicit key raises KeyError; duplicate normalized keys overwrite earlier entries in this dictionary (preflight rejects duplicates).

# 8. MC_samp.py — indirect runtime injection

**No direct read** of cosmicRuntimeValues.txt. Do not add a separate parser to this module simply because it is in the pipeline.

| Anchor | Lines | Dependency |
|---|---:|---|
| `mass_weighted_number` | 86–110 | Count sampling based on supplied data and component mass. |
| `select_component_mass(gx_component)` | 111–134 | Component string selects hardcoded mass. |
| Sampling functions | 135–228 | Draw spatial distributions. |
| `galactic_positions(gx_component, size, model='McMillan')` | 229–end of function | Component and sample size enter coordinate generation. |

The active component originates in makeGalaxy; MW_maker_lw passes it to MC_samp. The NumPy random state is seeded in makeGalaxy (line 319). Galactic model parameters, component masses and solar spatial convention are internally defined, not runtime declarations.

# 9. MW_maker_lw.py — indirect injection and HDF5 writing

**No direct read** of cosmicRuntimeValues.txt. Receives resolved argument values from makeGalaxy and imports MC_samp. 

| Anchor | Lines | Dependency |
|---|---:|---|
| `SFH(n_pop, gx_component)` | 190–209 | Internal component-specific history; does not accept SF start/duration from runtime. |
| `t_evol_GW` | 210–235 | Uses component and sampled times. |
| `read_dat(dat_path, dat_file, kstar_types)` | 266–305 | Opens resolved fixed-population HDF5; reads mass_stars and conv data. |
| `gx_sample` | 446–527 | Samples and evolves selected population. |
| `assignGalacticPositions` | 528–552 | Passes selected component and size to MC_samp. |
| `LISA_Galaxy` | 553–622 | Uses resolved component/population and sampled mass; writes output path supplied by makeGalaxy. |
| HDFStore and population output | 572, 599, 612, 616 | Opens/writes LISA_population, then closes. |

The runtime basename is already embedded in dat_write; no reconstruction here. SFH configurability is deferred work, not an implemented runtime setting. Existing HDF output uses append-capable storage; review stale output handling if changing partial-run or repeated-run file management.

# 10. makeCOSMICcsv.py — runtime settings, column flags and CSV generation

**Input:** relative `../buildFiles/cosmicRuntimeValues.txt`. Version 4.2 parser. Distinguishes ordinary settings (82) from column flags (55); explicitly retrieves 16 ordinary keys: basename, 3 metallicities, 3 component flags and 9 population flags.

| Anchor | Lines | Function |
|---|---:|---|
| `csvMissingValue`, `mandatoryColumns` | 232–233 | Sentinel -9999.9, mandatory identifier/type columns. |
| `parseColumnFlag` | 240–250 | Strict column name [unit] = 0/1 syntax; rejects mandatory and duplicate column flags; stores column name only. |
| `writeGalaxyCsv` | 253–258 | Place bin_num first, rename #bin_num, write CSV without index, missing value sentinel. |
| `reportColumnConfiguration` | 261 onward | Summarize configured, encountered and retained columns. |
| Runtime input dictionaries/read loop | 448–489 | Recognize section markers before skipping comments; split ordinary declarations, normalize keys, preserve RHS. Build rejectCol from flags equal to 0. |
| Typed retrieval | 498–535 | Explicit str, float and int conversions. |
| Component and subpopulation list building | 543–594 | Hardcoded labels and stellar codes selected by flags. |
| sep HDF input / CSV output | 618 / 630 | Separate population × component CSVs. |
| comp HDF input / CSV output | 647 / 669 | One CSV per component. |
| kstar HDF input / CSV output | 688 / 710 | One CSV per population. |
| full HDF input / CSV output | 730 / 753 | Combined full CSV, required by current C stage. |

Section markers match the exact start/end phrases surrounded by comment equals delimiters (regex permits spacing variation). Missing, duplicate or unterminated section fails. Bracketed unit text satisfies syntax but does not drive conversion. The selection policy is denylist: flags 0 drop matching columns, 1 retains if present, other unfamiliar columns remain. Mandatory flags are not configurable; this declaration alone does not check that every HDF5 input actually contains every required column. C enforces mandatory header presence. Historical type-specific RL rejection in comp/kstar/full may override the RL flags; sep retains available flagged quantities.

All four modes read the same `../gx_data/gx_<basename>_<population>_<component>_metallicity_<met>.h5` naming convention. All CSV outputs begin gx_:

| Mode (hardcoded at line 295, not runtime) | Output path |
|---|---|
| sep | ../csv/gx_<basename>_<population>_<component>.csv |
| comp | ../csv/gx_<basename>_<component>.csv |
| kstar | ../csv/gx_<basename>_<population>.csv |
| full (current default) | ../csv/gx_<basename>_full.csv |

**Change impact:** filename matching with makeGalaxy and C; key types; section markers; selection semantics; header/mandatory columns; downstream required physical properties. Adding optional flags requires validator changes, although the parser accepts valid new column names. csvFLAG is deprecated and absent.

# 11. gxProcess_COSMIC.c — identity, processing controls, units and reproducibility

**Input:** relative `../buildFiles/cosmicRuntimeValues.txt` and the full combined native CSV. C has two distinct runtime ingestion mechanisms: complete-key recognition for configuration records, and physical-column interpretation for unit conversion.

| Anchor | Lines | Function |
|---|---:|---|
| `knownKeys[]` | 98–236 | Full key registry used to store/log settings; exact literal match. |
| `selectionKeys[]` | 246–311 | Output-selection registry (52 entries, plus 2 global family flags handled separately). |
| `values`, `physicalNames`, factors/indexes/coordFlags | 355–361 | Runtime value storage and physical column mapping. |
| First runtime scan | 711–741 | Read basename before other startup checks; start logs; rewind. |
| READ RUNTIME CONFIGURATION | 748–838 | Detect column section; skip comments; split first =; trim outside whitespace; recognize keys and store text; reject duplicates of known keys. |
| Physical declarations within read loop | 798–834 | Match seven names, extract brackets, validate numeric flag, derive dimensional factor. |
| VALIDATE LISA AND OUTPUT PARAMETERS | 844–863 | Typed LISA constraints; global and subgroup output flags. |
| GET LISA SENSITIVITY CURVE | 872–884 | Sensitivity path and foreground models. |
| READ GALAXY HEADER AND MAP COLUMNS | 890–943 | Construct full input name; parse and validate mandatory columns; map physical columns; enable/disable distance diagnostic. |
| RUNTIME CONFIGURATION log | 952–974 | Report all recognized settings, grouped by category; omission if key did not match. |
| Output initialization | 1024–1041 | Select output files using enabled flags. |
| `parseDouble`, `parseInteger` | 2178–2230 | Numeric parsing helpers. |
| `get`, `requiredNumber`, `flag` | 2249–2323 | Retrieve text and enforce required numeric/flag values. |
| `unitFactor` | 2744–2773 | Recognize units according to dimension, converting to SI. |
| `readASDcurve` | 2797 onward | Read sensitivity or foreground ASD data. |
| `outputPath` | 3389–3402 | Select gx_ or GW_ prefix and append basename, suffix, .csv. |
| `startLogs` | 3428–3497 | Run identity and unique timestamped log. |

Operational ordinary settings: basename, all five LISA settings, all 54 output flags. Other ordinary settings are for provenance logging only; the C code does not reselect initial population types based on their runtime flags. Actual stellar identities are derived from the CSV's kstar_1/kstar_2 values.

C semantic requirements beyond the validator:

- Bare basename consists only of ASCII letters, digits, underscore or hyphen; cannot start gx_ or GW_. No extension or spaces.
- Tobs must be positive whole years, representable as C int; foreground mode 1 accepts only 1, 2 or 4 years. SNR threshold must be nonnegative, ALPHA greater than zero. wdFLAG integer 0–3.
- Sensitivity curve path must be readable. Foreground modes 2/3 additionally use fixed ../lisaFiles/hlrkBackground.csv or ../lisaFiles/hilsBenderBackground.csv paths.
- C's flag parsing is numeric; preflight requires literal 0 or 1.
- Mandatory CSV identifiers: #bin_num first, gxComponent, kstar_1, kstar_2; duplicate header columns fail.

| Physical column | Baseline native unit | C behavior |
|---|---|---|
| mass_1, mass_2 | Msun | Both required, enabled, present, valid mass units |
| porb_final | days | Required, enabled, present, valid time units |
| dist | kpc | Required, enabled, present, valid length units |
| xGx, yGx, zGx | kpc | Optional; if any missing/disabled/invalid, disable distance comparison |

Other column flags are logged but not interpreted for conversion. Changing a unit requires both C dimensional support and agreement with the actual native data; merely editing the label never converts upstream data. Input is ../csv/gx_<basename>_full.csv; output families use gx_<basename>_<suffix>.csv and GW_<basename>_<suffix>.csv. Output family and specific selection flags both participate.

**Exact key matching:** all 137 declarations in the adopted runtime exactly match the C knownKeys registry. GX02 was resolved by removing one extra space from the BH_He_ONe key at line 117. The registry still assumes exact internal padding between CSV names and unit brackets; physical-name/unit parsing is independent of the exact log-key match.

**Change impact:** update knownKeys for every revised key/metadata even if log-only, selectionKeys for output switches, physicalNames/unitFactor and header requirements for physical changes, section recognition for marker changes, and semantic checks as appropriate.

# 12. Reverse dependency matrix (all 137 declarations)

Every row is validated by checkRuntimeValues.py. runCosmicFull.sh invokes that validator but accesses no individual parameter. MC_samp and MW_maker_lw receive indirect inputs, described above, rather than accessing these keys.

Rows follow the runtime source order. Line = line in cosmicRuntimeValues.txt. Keys display normalized whitespace for readability; use the actual baseline file for exact LHS padding. Default = the literal RHS in this snapshot, not a replacement for the file.

Legend: **use** = operational; **report** = retrieved to display but not used in galaxy construction; **flag** = CSV column-selection parser; **unit** = processed by C's physical flag/unit interpreter; **log** = recognized for configuration reporting only; **—** = no explicit operational retrieval (generic parser may still read/store the assignment); numbers in MG/CSV are typed retrieval lines, and numbers in C are knownKeys registry lines. C operational keys also log.

| Line | Key | Type | Default | FixedPops | MakeGalaxy | MakeCSV | gxProcess |
|---:|---|---|---|---|---|---|---|
| 7 | `Galaxy File (BASENAME no extension)` | string | `sandstone` | — | use 149 | use 498 | use 99 |
| 18 | `SF start (Myr)` | real | `13700.0` | — | use 153 | — | log 100 |
| 19 | `SF duration (Myr)` | real | `0.0` | — | use 156 | — | log 101 |
| 21 | `thinDisk metal` | real | `0.014` | — | use 163 | use 502 | log 102 |
| 22 | `bulge metal` | real | `0.014` | — | use 166 | use 503 | log 103 |
| 23 | `thickDisk metal` | real | `0.00210` | — | use 169 | use 504 | log 104 |
| 27 | `thinDisk Path` | string | `../fixed/fixed_thinDisk/` | — | use 173 | — | log 105 |
| 28 | `bulge Path` | string | `../fixed/fixed_bulge/` | — | use 176 | — | log 106 |
| 29 | `thickDisk Path` | string | `../fixed/fixed_thickDisk/` | — | use 179 | — | log 107 |
| 32 | `random Seed` | integer | `6113` | — | use 183 | — | log 108 |
| 34 | `makeBulge` | flag | `1` | use | use 188 | use 510 | log 109 |
| 35 | `makeThinDisk` | flag | `1` | use | use 191 | use 511 | log 110 |
| 36 | `makeThickDisk` | flag | `1` | use | use 194 | use 512 | log 111 |
| 45 | `He_He [10,10]` | flag | `1` | use | use 198 | use 517 | log 112 |
| 46 | `CO_He [11,10]` | flag | `1` | use | use 201 | use 518 | log 113 |
| 47 | `CO_CO [11,11]` | flag | `1` | use | use 204 | use 519 | log 114 |
| 48 | `ONe_He_ONe [12,10,12]` | flag | `1` | use | use 208 | use 525 | log 115 |
| 49 | `NS_He_ONe [13,10,12]` | flag | `0` | use | use 211 | use 526 | log 116 |
| 50 | `BH_He_ONe [14,10,12]` | flag | `0` | use | use 214 | use 527 | log 117 |
| 51 | `NS_NS [13,13]` | flag | `0` | use | use 218 | use 533 | log 118 |
| 52 | `BH_NS [14,13]` | flag | `0` | use | use 221 | use 534 | log 119 |
| 53 | `BH_BH [14,14]` | flag | `0` | use | use 224 | use 535 | log 120 |
| 61 | `Sensitivity Curve FILENAME` | string | `../lisaFiles/LISA2018_esaSTD.csv` | — | report 229 | — | use 121 |
| 62 | `Tobs (YRS)` | real | `4` | — | report 230 | — | use 122 |
| 63 | `SNR Threshold` | real | `5.0` | — | report 231 | — | use 123 |
| 64 | `ALPHA (Fraction of bin for Chirp)` | real | `0.5` | — | report 232 | — | use 124 |
| 65 | `wdFLAG (0: none, 1: CR, 2: HLRK, 3: HB)` | selector | `1` | — | report 233 | — | use 125 |
| 77 | `outputGXFile` | flag | `1` | — | — | — | use 126 |
| 78 | `outputGWFile` | flag | `1` | — | — | — | use 127 |
| 87 | `outputAllResolved` | flag | `1` | — | — | — | use 128 |
| 88 | `outputAllChirping` | flag | `1` | — | — | — | use 129 |
| 89 | `outputAllMonochromatic` | flag | `1` | — | — | — | use 130 |
| 90 | `outputAllConfused` | flag | `1` | — | — | — | use 131 |
| 92 | `outputWDall` | flag | `0` | — | — | — | use 132 |
| 93 | `outputWDresolved` | flag | `0` | — | — | — | use 133 |
| 94 | `outputWDchirping` | flag | `1` | — | — | — | use 134 |
| 95 | `outputWDmonochromatic` | flag | `0` | — | — | — | use 135 |
| 97 | `outputHeHeall` | flag | `0` | — | — | — | use 136 |
| 98 | `outputHeHeresolved` | flag | `0` | — | — | — | use 137 |
| 99 | `outputHeHechirping` | flag | `0` | — | — | — | use 138 |
| 100 | `outputHeHemonochromatic` | flag | `0` | — | — | — | use 139 |
| 102 | `outputHeCOall` | flag | `0` | — | — | — | use 140 |
| 103 | `outputHeCOresolved` | flag | `0` | — | — | — | use 141 |
| 104 | `outputHeCOchirping` | flag | `0` | — | — | — | use 142 |
| 105 | `outputHeCOmonochromatic` | flag | `0` | — | — | — | use 143 |
| 107 | `outputCOCOall` | flag | `0` | — | — | — | use 144 |
| 108 | `outputCOCOresolved` | flag | `0` | — | — | — | use 145 |
| 109 | `outputCOCOchirping` | flag | `0` | — | — | — | use 146 |
| 110 | `outputCOCOmonochromatic` | flag | `0` | — | — | — | use 147 |
| 112 | `outputONeWDall` | flag | `0` | — | — | — | use 148 |
| 113 | `outputONeWDresolved` | flag | `0` | — | — | — | use 149 |
| 114 | `outputONeWDchirping` | flag | `0` | — | — | — | use 150 |
| 115 | `outputONeWDmonochromatic` | flag | `0` | — | — | — | use 151 |
| 117 | `outputNSall` | flag | `0` | — | — | — | use 152 |
| 118 | `outputNSresolved` | flag | `0` | — | — | — | use 153 |
| 119 | `outputNSchirping` | flag | `0` | — | — | — | use 154 |
| 120 | `outputNSmonochromatic` | flag | `0` | — | — | — | use 155 |
| 122 | `outputBHall` | flag | `0` | — | — | — | use 156 |
| 123 | `outputBHresolved` | flag | `0` | — | — | — | use 157 |
| 124 | `outputBHchirping` | flag | `0` | — | — | — | use 158 |
| 125 | `outputBHmonochromatic` | flag | `0` | — | — | — | use 159 |
| 127 | `outputNSWDall` | flag | `0` | — | — | — | use 160 |
| 128 | `outputNSWDresolved` | flag | `0` | — | — | — | use 161 |
| 129 | `outputNSWDchirping` | flag | `0` | — | — | — | use 162 |
| 130 | `outputNSWDmonochromatic` | flag | `0` | — | — | — | use 163 |
| 132 | `outputNSNSall` | flag | `0` | — | — | — | use 164 |
| 133 | `outputNSNSresolved` | flag | `0` | — | — | — | use 165 |
| 134 | `outputNSNSchirping` | flag | `0` | — | — | — | use 166 |
| 135 | `outputNSNSmonochromatic` | flag | `0` | — | — | — | use 167 |
| 137 | `outputBHWDall` | flag | `0` | — | — | — | use 168 |
| 138 | `outputBHWDresolved` | flag | `0` | — | — | — | use 169 |
| 139 | `outputBHWDchirping` | flag | `0` | — | — | — | use 170 |
| 140 | `outputBHWDmonochromatic` | flag | `0` | — | — | — | use 171 |
| 142 | `outputBHNSall` | flag | `0` | — | — | — | use 172 |
| 143 | `outputBHNSresolved` | flag | `0` | — | — | — | use 173 |
| 144 | `outputBHNSchirping` | flag | `0` | — | — | — | use 174 |
| 145 | `outputBHNSmonochromatic` | flag | `0` | — | — | — | use 175 |
| 147 | `outputBHBHall` | flag | `0` | — | — | — | use 176 |
| 148 | `outputBHBHresolved` | flag | `0` | — | — | — | use 177 |
| 149 | `outputBHBHchirping` | flag | `0` | — | — | — | use 178 |
| 150 | `outputBHBHmonochromatic` | flag | `0` | — | — | — | use 179 |
| 171 | `sllUNIX` | flag | `1` | use | report 245 | — | log 180 |
| 204 | `tphys [Myr]` | flag | `1` | — | — | flag | log 181 |
| 205 | `sep [Rsun]` | flag | `0` | — | — | flag | log 182 |
| 206 | `porb [days]` | flag | `0` | — | — | flag | log 183 |
| 207 | `ecc [dimensionless]` | flag | `0` | — | — | flag | log 184 |
| 208 | `evol_type [evolution code]` | flag | `1` | — | — | flag | log 185 |
| 211 | `t_birth [Myr]` | flag | `1` | — | — | flag | log 186 |
| 212 | `t_evol_GW [Myr]` | flag | `1` | — | — | flag | log 187 |
| 213 | `sep_final [Rsun]` | flag | `1` | — | — | flag | log 188 |
| 214 | `ecc_final [dimensionless]` | flag | `1` | — | — | flag | log 189 |
| 215 | `porb_final [days]` | flag | `1` | — | — | flag | unit 190 |
| 216 | `f_gw_peak [Hz]` | flag | `0` | — | — | flag | log 191 |
| 219 | `xGx [kpc]` | flag | `1` | — | — | flag | unit 192 |
| 220 | `yGx [kpc]` | flag | `1` | — | — | flag | unit 193 |
| 221 | `zGx [kpc]` | flag | `1` | — | — | flag | unit 194 |
| 222 | `dist [kpc]` | flag | `1` | — | — | flag | unit 195 |
| 227 | `mass_1 [Msun]` | flag | `1` | — | — | flag | unit 196 |
| 228 | `mass_2 [Msun]` | flag | `1` | — | — | flag | unit 197 |
| 233 | `RRLO_1 [dimensionless]` | flag | `1` | — | — | flag | log 198 |
| 234 | `RRLO_2 [dimensionless]` | flag | `1` | — | — | flag | log 199 |
| 238 | `aj_1 [Myr]` | flag | `0` | — | — | flag | log 200 |
| 239 | `aj_2 [Myr]` | flag | `0` | — | — | flag | log 201 |
| 241 | `tms_1 [Myr]` | flag | `0` | — | — | flag | log 202 |
| 242 | `tms_2 [Myr]` | flag | `0` | — | — | flag | log 203 |
| 246 | `massc_he_layer_1 [Msun]` | flag | `0` | — | — | flag | log 204 |
| 247 | `massc_he_layer_2 [Msun]` | flag | `0` | — | — | flag | log 205 |
| 249 | `massc_co_layer_1 [Msun]` | flag | `0` | — | — | flag | log 206 |
| 250 | `massc_co_layer_2 [Msun]` | flag | `0` | — | — | flag | log 207 |
| 254 | `rad_1 [Rsun]` | flag | `1` | — | — | flag | log 208 |
| 255 | `rad_2 [Rsun]` | flag | `1` | — | — | flag | log 209 |
| 257 | `mass0_1 [Msun]` | flag | `0` | — | — | flag | log 210 |
| 258 | `mass0_2 [Msun]` | flag | `0` | — | — | flag | log 211 |
| 262 | `lum_1 [Lsun]` | flag | `1` | — | — | flag | log 212 |
| 263 | `lum_2 [Lsun]` | flag | `1` | — | — | flag | log 213 |
| 265 | `teff_1 [K]` | flag | `1` | — | — | flag | log 214 |
| 266 | `teff_2 [K]` | flag | `1` | — | — | flag | log 215 |
| 270 | `radc_1 [Rsun]` | flag | `0` | — | — | flag | log 216 |
| 271 | `radc_2 [Rsun]` | flag | `0` | — | — | flag | log 217 |
| 273 | `menv_1 [Msun]` | flag | `0` | — | — | flag | log 218 |
| 274 | `menv_2 [Msun]` | flag | `0` | — | — | flag | log 219 |
| 276 | `renv_1 [Rsun]` | flag | `0` | — | — | flag | log 220 |
| 277 | `renv_2 [Rsun]` | flag | `0` | — | — | flag | log 221 |
| 281 | `omega_spin_1 [rad/yr]` | flag | `1` | — | — | flag | log 222 |
| 282 | `omega_spin_2 [rad/yr]` | flag | `1` | — | — | flag | log 223 |
| 286 | `B_1 [G]` | flag | `1` | — | — | flag | log 224 |
| 287 | `B_2 [G]` | flag | `1` | — | — | flag | log 225 |
| 289 | `bacc_1 [Msun]` | flag | `0` | — | — | flag | log 226 |
| 290 | `bacc_2 [Msun]` | flag | `0` | — | — | flag | log 227 |
| 292 | `tacc_1 [Myr]` | flag | `0` | — | — | flag | log 228 |
| 293 | `tacc_2 [Myr]` | flag | `0` | — | — | flag | log 229 |
| 297 | `epoch_1 [Myr]` | flag | `0` | — | — | flag | log 230 |
| 298 | `epoch_2 [Myr]` | flag | `0` | — | — | flag | log 231 |
| 300 | `bhspin_1 [dimensionless]` | flag | `0` | — | — | flag | log 232 |
| 301 | `bhspin_2 [dimensionless]` | flag | `0` | — | — | flag | log 233 |
| 307 | `RL_1_final [Rsun]` | flag | `1` | — | — | flag | log 234 |
| 308 | `RL_2_final [Rsun]` | flag | `1` | — | — | flag | log 235 |


# 13. Change procedure and outstanding interface considerations

## 13.1 Change checklist

1. Identify the exact baseline and proposed change: RHS only, new/removed key, key rename, type change, metadata/units, section marker or naming convention.
2. Use Section 12 to locate every direct consumer, including C log-only references. Then inspect indirect argument and data dependencies in Sections 8–9.
3. Update cosmicRuntimeValues.txt and the independently maintained schema together for structural/type changes. Preserve user-edit-only-RHS contract; record any intentional new contract.
4. Update typed retrieval and every full-key literal reference, filename construction, population-code mapping, output selection registry and reporting as applicable. Keep authoritative units synchronized with native data and dimensional checks.
5. Check paths, exact spelling and section delimiters; preserve mandatory columns and the gx_/GW_ run naming contract across producer/consumer handoffs.
6. Run the validator against the baseline, then negative test cases (missing, duplicate, malformed, incorrect type). For new semantics, test boundary values. Confirm the full driver exits on preflight failure.
7. Test the affected stages with representative HDF5/CSV fixtures: population flags, integer-looking basename and metallicities, common/rare filename matches, all CSV modes, column availability, physical flags and units, C logs and output names; then conduct a scientific end-to-end smoke run with real inputs if appropriate.
8. Refresh this manifest, code anchor line numbers, the matrix and validation status after adopting revised sources.

## 13.2 Known interface discrepancies and deferred items

These are recorded observations and deferred work, plus the verified closure of GX02. The remaining open items are not adopted corrections.

- Bracketed population metadata (RT01): full key retained throughout, but stellar-type numbers not parsed from brackets. Any move to data-driven population definitions requires a coordinated design decision, not an incidental parser change.
- GX02 (closed, verified December 17, 2026): corrected the extra space in the C registry at line 117. All 137 keys now match exactly. No other C source changes were made.
- Validation scope: checks types/membership, not precise layout/markers, basename restrictions, required physical columns or LISA semantic combinations. Independent scripts must be prevalidated by the user.
- Full driver stage failure propagation beyond the initial validator: not explicitly guarded in this baseline.
- Star formation history (MG05, deferred): SF filename tags are runtime inputs; actual SFH remains internal.
- Partial runs: planned runCosmicPartial.sh should support stage selection, appropriate file management and validation. It is not part of the baseline. Existing file move and append behavior should be considered.
- Historical RL-column filtering and fixed-population/galaxy schema issues are separate scientific or cleanup concerns, not changes adopted by this reference.

## 13.3 Validation scope of this reference

Source inspection of the nine baseline files, a successful execution of the validator on this baseline (137 parameters; sandstone), and programmatic comparison of the 137 runtime declarations with the independent Python schema and literal C key registry; the matrix was generated using these declarations and the Python typed retrieval sites. The updated C source was compared byte-for-byte to the previous baseline; the only change was deletion of the extra space on line 117. All 137 C registry keys exactly match their corresponding runtime declarations, and the updated source compiles successfully with GCC in C11 mode (-Wall -Wextra -pedantic, linked with -lm). Prior stage-specific synthetic checks in the audit were useful evidence of parsing and naming compatibility, not a complete scientific full-pipeline validation. This document does not claim a new real-data end-to-end run.

# 14. Using this reference in a future chat

Supply this Markdown reference and the nine canonical source files from Section 2, plus any changed runtime proposal or representative data required for testing. A suggested launch prompt:

> Treat cosmicRuntimeInjection.md as the interface map for the current COSMIC pipeline. First compare the supplied files to its baseline manifest, re-locate the recorded parsing and use sites, and report any missing files or discrepancies. The supplied authoritative source files govern if the reference is stale. Preserve the existing fixed-key, fixed-type and RHS-only user contract unless a change is explicitly adopted. For the proposed runtime-format change, identify direct readers, validator changes, indirect arguments, filename contracts, column selection, units and C reporting dependencies. Separate recommendations from adopted decisions; do not change unrelated code. Provide precise replacements or revised files as requested, tests and updated reference sections.

The reference is a living engineering document, not a substitute for the source code and not a handoff of unrelated scientific implementation work.
