// ******************************************************************
//
//  MODULE  : gxProcess_COSMIC.c
//  MODIFIED: 17 Dec 2026
//
//  AUTHORS : Shane L. Larson (Clarkson University)
//           slarson@clarkson.edu
//
//  COMPILE COMMAND: gcc -std=c11 -Wall -Wextra gxProcess_COSMIC.c -lm
//
//  OTHER REQUIRED FILES:
//      ../buildFiles/cosmicRuntimeValues.txt
//      ../csv/gx_<basename>_full.csv
//      <sensitivityFilePath>
//      ../lisaFiles/hlrkBackground.csv
//      ../lisaFiles/hilsBenderBackground.csv
//
//  Galaxy basename and complete sensitivity file path are
//  specified in cosmicRuntimeValues.txt. Background files are
//  required only when their corresponding background mode
//  is selected.
//
//  VERSIONS (incomplete record) ------------------------------------
//  2023 Jun 16: Added galactic component to column records
//
//  2022 May 23: Inserts paths for directories to output files.
//
//  2022 Jun 20: Added 2 processing outputs -- my files, and just the
//               standard COSMIC file output but separated by processing
//
//  2024 Sep 27: Changed input file to use cosmicRuntimeValues.txt which
//               is a collected file with all parameters for a given
//               COSMIC run, rather than two files.
//
//  2026 Nov 24: Streamlined read from cosmicRuntimeValues.txt; should be
//               more robust against future changes in cosmicRuntime values
//
//  2026 Dec 16: Structural changes, consistency fixes, column input
//               read from `cosmicRuntimeValues.txt' coinciding with
//               implementation of COSMIC 4.3.4 [evolution developed
//               with input from chatGPT 6.2]
//
//  2026 Dec 17: Added monochromatic population outputs and restored
//               readable run summaries, diagnostics and progress reporting.
//
//  2026 Dec 17: Made heartbeat count configurable and grouped progress
//               binary counts with comma separators.
//
//  DESCRIPTION
//  ----------------------------------------------------------------
//   This program looks through a processed COSMIC galaxy, and computes
//   the SNR of each source against a standard sensitivity curve, and
//   sorts the stars into {MONOCHROME, CHIRPING, CONFUSED} and writes
//   separate files. It also makes a RESOLVED file of MONO + CHIRPING.
//
//   INPUT GALAXY FILE: COSMIC 4.3.4 pipeline CSV
//   OUTPUT: GX native records and GW derived records
// ******************************************************************


// ============ INCLUDE LIBRARIES ============

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>


// ============ CONSTANTS DEFINED ============

#define MSun            1.989E30                   //  solar mass in kg
#define AU              149597900000.0             //  m in an AU
#define lyr             9.46052840488E15           //  m in a lyr
#define pc              3.08567818585E16           //  m in a pc
#define yr              31558149.7635456           // seconds per sidereal year

#define PI              3.14159265358979323846264338327950288  //  Why ask pi?
#define deg2rad         1.7453292519943295769236907684886e-2   //  radians per degree
#define rad2deg         57.295779513082320876798154814105      //  degrees per radian

#define G               6.67408E-11                //  Newton G, mks PDG
#define C               299792458.0                //  Speed of light, mks

#include <errno.h>
#include <ctype.h>
#include <stdarg.h>
#include <limits.h>


// =========================================================
//    RUNTIME CONFIGURATION KEYS
// =========================================================

// --- Runtime configuration key variables ---------
// These are the static text strings that appear in
// cosmicRuntimeValues.txt for the user to set flags
static const char *knownKeys[] = {
    "Galaxy File (BASENAME no extension)",
    "SF start (Myr)",
    "SF duration (Myr)",
    "thinDisk metal",
    "bulge metal",
    "thickDisk metal",
    "thinDisk Path",
    "bulge Path",
    "thickDisk Path",
    "random Seed",
    "makeBulge",
    "makeThinDisk",
    "makeThickDisk",
    "He_He [10,10]",
    "CO_He [11,10]",
    "CO_CO [11,11]",
    "ONe_He_ONe [12,10,12]",
    "NS_He_ONe [13,10,12]",
    "BH_He_ONe [14,10,12]",
    "NS_NS [13,13]",
    "BH_NS [14,13]",
    "BH_BH [14,14]",
    "Sensitivity Curve FILENAME",
    "Tobs (YRS)",
    "SNR Threshold",
    "ALPHA (Fraction of bin for Chirp)",
    "wdFLAG (0: none, 1: CR, 2: HLRK, 3: HB)",
    "outputGXFile",
    "outputGWFile",
    "outputAllResolved",
    "outputAllChirping",
    "outputAllMonochromatic",
    "outputAllConfused",
    "outputWDall",
    "outputWDresolved",
    "outputWDchirping",
    "outputWDmonochromatic",
    "outputHeHeall",
    "outputHeHeresolved",
    "outputHeHechirping",
    "outputHeHemonochromatic",
    "outputHeCOall",
    "outputHeCOresolved",
    "outputHeCOchirping",
    "outputHeCOmonochromatic",
    "outputCOCOall",
    "outputCOCOresolved",
    "outputCOCOchirping",
    "outputCOCOmonochromatic",
    "outputONeWDall",
    "outputONeWDresolved",
    "outputONeWDchirping",
    "outputONeWDmonochromatic",
    "outputNSall",
    "outputNSresolved",
    "outputNSchirping",
    "outputNSmonochromatic",
    "outputBHall",
    "outputBHresolved",
    "outputBHchirping",
    "outputBHmonochromatic",
    "outputNSWDall",
    "outputNSWDresolved",
    "outputNSWDchirping",
    "outputNSWDmonochromatic",
    "outputNSNSall",
    "outputNSNSresolved",
    "outputNSNSchirping",
    "outputNSNSmonochromatic",
    "outputBHWDall",
    "outputBHWDresolved",
    "outputBHWDchirping",
    "outputBHWDmonochromatic",
    "outputBHNSall",
    "outputBHNSresolved",
    "outputBHNSchirping",
    "outputBHNSmonochromatic",
    "outputBHBHall",
    "outputBHBHresolved",
    "outputBHBHchirping",
    "outputBHBHmonochromatic",
    "sllUNIX",
    "tphys                [Myr]",
    "sep                  [Rsun]",
    "porb                 [days]",
    "ecc                  [dimensionless]",
    "evol_type            [evolution code]",
    "t_birth              [Myr]",
    "t_evol_GW            [Myr]",
    "sep_final            [Rsun]",
    "ecc_final            [dimensionless]",
    "porb_final           [days]",
    "f_gw_peak            [Hz]",
    "xGx                  [kpc]",
    "yGx                  [kpc]",
    "zGx                  [kpc]",
    "dist                 [kpc]",
    "mass_1               [Msun]",
    "mass_2               [Msun]",
    "RRLO_1               [dimensionless]",
    "RRLO_2               [dimensionless]",
    "aj_1                 [Myr]",
    "aj_2                 [Myr]",
    "tms_1                [Myr]",
    "tms_2                [Myr]",
    "massc_he_layer_1     [Msun]",
    "massc_he_layer_2     [Msun]",
    "massc_co_layer_1     [Msun]",
    "massc_co_layer_2     [Msun]",
    "rad_1                [Rsun]",
    "rad_2                [Rsun]",
    "mass0_1              [Msun]",
    "mass0_2              [Msun]",
    "lum_1                [Lsun]",
    "lum_2                [Lsun]",
    "teff_1               [K]",
    "teff_2               [K]",
    "radc_1               [Rsun]",
    "radc_2               [Rsun]",
    "menv_1               [Msun]",
    "menv_2               [Msun]",
    "renv_1               [Rsun]",
    "renv_2               [Rsun]",
    "omega_spin_1         [rad/yr]",
    "omega_spin_2         [rad/yr]",
    "B_1                  [G]",
    "B_2                  [G]",
    "bacc_1               [Msun]",
    "bacc_2               [Msun]",
    "tacc_1               [Myr]",
    "tacc_2               [Myr]",
    "epoch_1              [Myr]",
    "epoch_2              [Myr]",
    "bhspin_1             [dimensionless]",
    "bhspin_2             [dimensionless]",
    "RL_1_final           [Rsun]",
    "RL_2_final           [Rsun]",
};


// =========================================================
//    OUTPUT SELECTION KEYS
// =========================================================

// --- Output selection key variables ---------
// key variable names for storing user flag
// values in cosmicRuntimeValues.txt
static const char *selectionKeys[] = {
    "outputAllResolved",
    "outputAllChirping",
    "outputAllMonochromatic",
    "outputAllConfused",

    "outputWDall",
    "outputWDresolved",
    "outputWDchirping",
    "outputWDmonochromatic",

    "outputHeHeall",
    "outputHeHeresolved",
    "outputHeHechirping",
    "outputHeHemonochromatic",

    "outputHeCOall",
    "outputHeCOresolved",
    "outputHeCOchirping",
    "outputHeCOmonochromatic",

    "outputCOCOall",
    "outputCOCOresolved",
    "outputCOCOchirping",
    "outputCOCOmonochromatic",

    "outputONeWDall",
    "outputONeWDresolved",
    "outputONeWDchirping",
    "outputONeWDmonochromatic",

    "outputNSall",
    "outputNSresolved",
    "outputNSchirping",
    "outputNSmonochromatic",

    "outputBHall",
    "outputBHresolved",
    "outputBHchirping",
    "outputBHmonochromatic",

    "outputNSWDall",
    "outputNSWDresolved",
    "outputNSWDchirping",
    "outputNSWDmonochromatic",

    "outputNSNSall",
    "outputNSNSresolved",
    "outputNSNSchirping",
    "outputNSNSmonochromatic",

    "outputBHWDall",
    "outputBHWDresolved",
    "outputBHWDchirping",
    "outputBHWDmonochromatic",

    "outputBHNSall",
    "outputBHNSresolved",
    "outputBHNSchirping",
    "outputBHNSmonochromatic",

    "outputBHBHall",
    "outputBHBHresolved",
    "outputBHBHchirping",
    "outputBHBHmonochromatic",
};


// =========================================================
//    OUTPUT AND DISTANCE DIAGNOSTIC CONSTANTS
// =========================================================

#define gwFormat "%.12g"
#define sunX (-8122.0)
#define sunY 0.0
#define sunZ 20.8
#define absTolerance 0.01
#define relTolerance 1e-6
#define selectionCount 52
#define maxStringLength 16384
const long progressUpdateInterval = 500000;  // interval specified in number of binaries processed
const int numberOfHeartbeats = 20;            // number of heartbeat dots per progress update interval


// =========================================================
//    SHARED TYPES AND VARIABLES
// =========================================================

// --- Run logging variables ---------
static FILE *logFile;
static int touched;

// --- Progress reporting state ---------
// Checkpoints count completed input records, including rejected binaries.
typedef struct
{
    time_t checkpointTime;
    unsigned long long checkpointCount;
    unsigned long long nextUpdate;
    int dotCount;
} progressData;

// --- Population names for human-readable reports (order matches populations()) ---------
static const char *populationNames[] = {"WD", "HeHe", "HeCO", "COCO", "ONeWD", "NS", "BH",
                                        "NSWD", "NSNS", "BHWD", "BHNS", "BHBH"};

static const char *orderingNames[] = {"NS-WD", "BH-WD", "NS-BH", "NS-Star", "BH-Star"};

// --- Runtime configuration variables ---------
static char *values[sizeof knownKeys / sizeof *knownKeys];

// --- Physical column mapping variables ---------
static const char *physicalNames[] = {"mass_1", "mass_2", "porb_final", "dist", "xGx", "yGx", "zGx"};
static double factors[7];
static int indexes[7];
static int coordFlags[7];

// asdCurve typedef: structure for passing ASD curves with their length
// protects against having to have fixed array lengths predefined and known
// structure carries size
typedef struct
{
    // --- Curve sample variables ---------
    double *freq;
    double *spectralAmplitude;
    int nDAT;
} asdCurve;

// --- GW output schema variables ---------
// this structure is for accumulating the column content for output to the
// processed GW *.csv files
static const char *gwHeader =
    "#bin_num,gxComponent,kstar1,kstar2,mass1 [Msun],mass2 [Msun],porb [s],dist [pc],chirpMass [Msun],fEnd [Hz],deltaFgw [Hz],fgw [Hz],fdot [Hz/s],ho [dimensionless],hf [Hz^-1/2],snr [dimensionless],isResolved,isChirping";
typedef struct
{
    // --- GW parameter variables ---------
    double gwValues[12];

    // --- Indexing and flag variables ---------
    int resolved;
    int chirping;
} gwData;


// =========================================================
//    FUNCTION PROTOTYPES
// =========================================================

//  --- Run logging and diagnostics ---
static void report(const char *format, ...);
static void reportLog(const char *format, ...);
static void reportRun(const char *format, ...);
static void flushReport(FILE *outputFile);
static time_t captureRunTime(void);
static void formatRunTime(time_t runTime, char *timeString, size_t stringSize);
static void formatElapsed(double elapsed, char *timeString, size_t stringSize);
static void formatBinaryCount(unsigned long long binaryCount, char *countString, size_t stringSize);
static unsigned long long progressOffset(int dotNumber);
static void updateProgress(progressData *progress, unsigned long long totalBinaries, time_t startTime, int finalUpdate);
static void writeRunSummary(FILE *outputFile, unsigned long long totalBinaries, const unsigned long long *selectionCounts,
                            const unsigned long long *rejectionCounts, const int *selectionEnabled, const int *globalOutputFlags);
static void writeTimingBlock(FILE *outputFile, time_t startTime, time_t finishTime);
static _Noreturn void fail(const char *message);
static void startLogs(const char *galaxyBasename);
static void appendReason(char *reason, size_t *reasonSize, int *truncated, const char *format, ...);

//  --- Memory and file management ---
static void *resize(void *originalMemory, size_t allocationSize);
static char *copy(const char *sourceString);
static FILE *openFile(const char *path, const char *mode);
static void closeFile(FILE *file);
static FILE *openScientificFile(const char *path);
static char *pathFor(const char *prefix, const char *base, const char *suffix);
static char *outputPath(const char *galaxyBasename, int outputKind, const char *suffix);

//  --- Text and CSV parsing ---
static char *trimWhitespace(char *inputString);
static int parseDouble(const char *inputString, double *parsedNumber);
static int parseInteger(const char *inputString, long long *parsedInteger);
static int readLine(FILE *inputFile, char *inputLine);
static void lineEnd(char *inputLine);
static char **parseCSVfields(const char *recordCursor, size_t *fieldCount);
static void freeCSVfields(char **parsedFields, size_t fieldCount);
static void quoteToCSV(FILE *outputFile, const char *fieldString);
static int findCSVcolumn(char **header, size_t headerCount, const char *columnName);

//  --- Runtime configuration and physical units ---
static const char *get(const char *key);
static double requiredNumber(const char *key);
static int flag(const char *key);
static double unitFactor(const char *unit, int dimension);

//  --- Sensitivity curves and GW calculations ---
static asdCurve readASDcurve(const char *path);
double GetSensitivity(int wdFLAG, double fgw, double fL[], double hfL[], double fHB[], double hfHB[],
                      int nCURVE, int nHBCURVE, int Tyr);
static const char *calculate(double *physicalValues, double Tobs, double alpha, double threshold, int backgroundMode, int observationYears, asdCurve lisaCurve,
                             asdCurve confusionForegroundCurve, gwData *gwResult);
static void writeGW(FILE *outputFile, long long binaryId, const char *galaxyComponent, long long stellarType1, long long stellarType2, gwData *gwResult, const char *reason);

//  --- Stellar population classification ---
static int wdType(long long stellarType);
static void populations(long long stellarType1, long long stellarType2, int *populationFlags);


// =========================================================
//    MAIN  ROUTINE
// =========================================================

// *************************************************************************
// FUNCTION: main [int]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Read the runtime configuration, process galaxy binaries, route
//        scientific outputs and report run diagnostics.
// -------------------------------------------------------------------------
// PARAMETERS:
//     None
// -------------------------------------------------------------------------
// VARIABLES:
//     startTime [time_t]: start time for elapsed runtime reporting
//     finishTime [time_t]: single captured finish time for both summaries
//     progress [progressData]: heartbeat and interval checkpoint state
//     startTimeString [char[80]]: formatted local execution start time
//     runtimeLogToClose [FILE *]: log stream detached before final closure
//     inputLine [char[maxStringLength + 2]]: physical input record buffer
//        including line ending
//     rawHeader [char *]: copy of original input CSV header
//     trimmedConfigLine [char *]: configuration line after trimming whitespace
//     equalsPosition [char *]: pointer to configuration assignment separator
//     key [char *]: trimmed configuration key
//     value [char *]: trimmed configuration value
//     columnNameLength [size_t]: length of the expected physical column name
//     unitStart [char *]: pointer to opening unit bracket
//     unitEnd [char *]: pointer to closing unit bracket
//     physicalFieldString [const char *]: text of the required physical CSV
//        field
//     runtimeInputFile [FILE *]: runtime configuration input stream
//     galaxyFile [FILE *]: input galaxy CSV stream
//     outputFiles [FILE *[2][selectionCount]]: GX and GW streams indexed by
//        output selection
//     rejectionFiles [FILE *[2]]: lazily opened GX and GW rejection streams
//     galaxyBasename [char *]: configured bare galaxy identifier
//     curvePath [const char *]: configured complete sensitivity file path
//     inputPath [char *]: constructed input galaxy CSV path
//     rejectionPaths [char *[2]]: GX and GW rejection file paths
//     selectionSuffix [char[80]]: output selection suffix used in CSV path
//     csvPath [char *]: constructed CSV file path
//     ii [int]: looping index
//     jj [int]: looping index
//     kk [size_t]: looping index
//     ll [size_t]: looping index
//     inColumnSection [int]: flag indicating the runtime column-selection
//        section
//     globalOutputFlags [int[2]]: enable flags for GX and GW output families
//     selectionEnabled [int[selectionCount]]: enable flags for individual
//        output selections
//     componentColumn [int]: index of the galaxy component field
//     stellarType1Column [int]: index of the first stellar type field
//     stellarType2Column [int]: index of the second stellar type field
//     compareDistance [int]: flag enabling coordinate-based distance
//        comparison
//     columnFlag [double]: numeric retain/exclude flag from the configuration
//     outputKind [int]: output family index (0 GX, 1 GW)
//     stellarTypesValid [int]: flag indicating that both stellar codes parsed
//     populationFlags [int[12]]: stellar population membership flags
//     selectionFlags [int[selectionCount]]: output selection membership
//        flags for the current binary
//     forwardOrderFlags [int[5]]: membership flags for forward component
//        ordering
//     reverseOrderFlags [int[5]]: membership flags for reversed component
//        ordering
//     coordinatesValid [int]: flag indicating all three coordinates are usable
//     observationYearsValue [double]: raw numeric observation duration in
//        years
//     snrThreshold [double]: minimum SNR threshold for resolution
//     chirpBinFraction [double]: frequency-bin fraction used to classify
//        chirping
//     backgroundModeValue [double]: raw numeric background-mode configuration
//     observationYears [int]: validated observation duration in whole years
//     backgroundMode [int]: validated Galactic background selection
//     lisaCurve [asdCurve]: loaded instrumental sensitivity curve
//     confusionForegroundCurve [asdCurve]: loaded optional Galactic
//        background curve
//     headerCount [size_t]: number of fields in the CSV header
//     header [char **]: allocated parsed CSV header fields
//     rowFieldCount [size_t]: number of fields in the current galaxy record
//     rowFields [char **]: allocated parsed fields of the current galaxy
//        record
//     selectionCounts [unsigned long long[selectionCount]]: valid binary
//        counts indexed by output selection
//     populationSeenCounts [unsigned long long[12]]: population counts
//        before scientific validation
//     populationValidCounts [unsigned long long[12]]: population counts
//        after scientific validation
//     totalBinaries [unsigned long long]: number of nonempty galaxy records
//        processed
//     rejectionCounts [unsigned long long[2]]: GX and GW rejection counts
//     validBinaries [unsigned long long]: number of binaries passing GX and
//        GW validation
//     orderingAudit [unsigned long long[10]]: forward and reverse
//        component-order counts for five pairings
//     type15Count [unsigned long long]: count of parsed binaries containing
//        stellar type 15
//     distanceComparedCount [unsigned long long]: number of binaries with a
//        coordinate-distance comparison
//     distanceDiscrepantCount [unsigned long long]: number of distance
//        comparisons exceeding tolerance
//     distanceUnavailableCount [unsigned long long]: number with unusable
//        coordinates when comparison enabled
//     distanceErrorSum [double]: sum of absolute distance differences in
//        parsecs
//     distanceErrorMax [double]: maximum absolute distance difference in
//        parsecs
//     relativeErrorMax [double]: maximum fractional distance difference
//     inputDistancePc [double]: reported heliocentric distance converted to
//        parsecs
//     distanceErrorPc [double]: absolute coordinate-derived versus reported
//        distance difference in parsecs
//     maxSNR [double]: maximum SNR among valid binaries
//     gwResult [gwData]: derived GW record and classification flags
//     binaryId [long long]: numeric binary identifier from bin_num
//     stellarType1 [long long]: first COSMIC stellar type code
//     stellarType2 [long long]: second COSMIC stellar type code
//     physicalValues [double[7]]: masses, period, distance and optional
//        coordinates converted during validation
//     rejectionReason [char[maxStringLength + 1]]: bounded text buffer
//        accumulating invalid-field reasons
//     rejectionReasonSize [size_t]: number of characters in rejection reason
//     reasonTruncated [int]: flag indicating diagnostic message was truncated
//     gwError [const char *]: GW rejection reason or null on successful
//        calculation
// *************************************************************************
int main(void)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Run timing variables ---------
    time_t startTime;
    time_t finishTime;
    progressData progress;

    // --- String handling variables ---------
    char startTimeString[80];
    char inputLine[maxStringLength + 2];
    char *rawHeader;
    char *trimmedConfigLine;
    char *equalsPosition;
    char *key;
    char *value;
    size_t columnNameLength;
    char *unitStart;
    char *unitEnd;
    const char *physicalFieldString;

    // --- File handling variables ---------
    FILE *runtimeLogToClose;
    FILE *runtimeInputFile;
    FILE *galaxyFile;
    FILE *outputFiles[2][selectionCount];
    FILE *rejectionFiles[2];

    // --- File path variables ---------
    char *galaxyBasename;
    const char *curvePath;
    char *inputPath;
    char *rejectionPaths[2];
    char selectionSuffix[80];
    char *csvPath;

    // --- Indexing and flag variables ---------
    int ii;
    int jj;
    size_t kk;
    size_t ll;
    int inColumnSection;
    int globalOutputFlags[2];
    int selectionEnabled[selectionCount];
    int componentColumn;
    int stellarType1Column;
    int stellarType2Column;
    int compareDistance;
    double columnFlag;
    int outputKind;
    int stellarTypesValid;
    int populationFlags[12];
    int selectionFlags[selectionCount];
    int forwardOrderFlags[5];
    int reverseOrderFlags[5];
    int coordinatesValid;

    // --- Observation and sensitivity variables ---------
    double observationYearsValue;
    double snrThreshold;
    double chirpBinFraction;
    double backgroundModeValue;
    int observationYears;
    int backgroundMode;
    asdCurve lisaCurve;
    asdCurve confusionForegroundCurve;

    // --- CSV field variables ---------
    size_t headerCount;
    char **header;
    size_t rowFieldCount;
    char **rowFields;

    // --- Population and output count variables ---------
    unsigned long long selectionCounts[selectionCount];
    unsigned long long populationSeenCounts[12];
    unsigned long long populationValidCounts[12];
    unsigned long long totalBinaries;
    unsigned long long rejectionCounts[2];
    unsigned long long validBinaries;
    unsigned long long orderingAudit[10];
    unsigned long long type15Count;

    // --- Distance diagnostic variables ---------
    unsigned long long distanceComparedCount;
    unsigned long long distanceDiscrepantCount;
    unsigned long long distanceUnavailableCount;
    double distanceErrorSum;
    double distanceErrorMax;
    double relativeErrorMax;
    double inputDistancePc;
    double distanceErrorPc;

    // --- GW parameter variables ---------
    double maxSNR;
    gwData gwResult;

    // --- Binary parameter variables ---------
    long long binaryId;
    long long stellarType1;
    long long stellarType2;
    double physicalValues[7];

    // --- Diagnostic message variables ---------
    char rejectionReason[maxStringLength + 1];
    size_t rejectionReasonSize;
    int reasonTruncated;
    const char *gwError;

    // ============= START ROUTINE HERE =============

    //  -----------------------------------------------------------------
    //  --- INITIALIZE RUN
    //  -----------------------------------------------------------------

    // =============== INITIALIZATION VALUES ===============

    startTime = captureRunTime();
    formatRunTime(startTime, startTimeString, sizeof startTimeString);
    reportRun("\n============================================================\n"
              "GALACTIC LISA PROCESSOR DELUXE\n"
              "gxProcess_COSMIC (COSMIC 4.3.4)\n"
              "============================================================\n\n"
              "Start Time   : %s\n", startTimeString);

    // Require one or more distinct heartbeat positions within a full checkpoint.
    if (numberOfHeartbeats <= 0)
        fail("number of heartbeats must be positive");

    if (progressUpdateInterval < numberOfHeartbeats)
        fail("progress update interval must be at least the number of heartbeats");

    runtimeInputFile = openFile("../buildFiles/cosmicRuntimeValues.txt", "r");
    /* Find run identity first so subsequent startup failures are logged. */
    galaxyBasename = NULL;

    while (readLine(runtimeInputFile, inputLine))
    {
        // trimmedConfigLine: trim configuration line during identity scan
        trimmedConfigLine = trimWhitespace(inputLine);
        // equalsPosition: locate assignment separator during identity scan
        equalsPosition = strchr(trimmedConfigLine, '=');

        if ( (!equalsPosition) || (*trimmedConfigLine == '#') )
            continue;

        *equalsPosition = 0;

        if (!strcmp(trimWhitespace(trimmedConfigLine), "Galaxy File (BASENAME no extension)"))
        {
            galaxyBasename = copy(trimWhitespace(equalsPosition + 1));
            break;
        }
    }

    if ( (!galaxyBasename) || (!*galaxyBasename) ||
        (strspn(galaxyBasename, "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-") != strlen(galaxyBasename)) ||
        (!strncmp(galaxyBasename, "gx_", 3)) || (!strncmp(galaxyBasename, "GW_", 3)) )
        fail("missing or invalid bare basename; no run identity");

    startLogs(galaxyBasename);
    reportLog("GALACTIC LISA PROCESSOR DELUXE\nStart Time   : %s\n", startTimeString);
    rewind(runtimeInputFile);

    //  -----------------------------------------------------------------
    //  --- READ RUNTIME CONFIGURATION
    //      PARSE USER FLAGS FROM cosmicRuntimeValues.txt
    //  -----------------------------------------------------------------

    // Start outside the CSV output column-selection section
    inColumnSection = 0;

    while (readLine(runtimeInputFile, inputLine))
    {
        // trimmedConfigLine: remove surrounding whitespace from user runtime values
        trimmedConfigLine = trimWhitespace(inputLine);

        // Track whether the current line belongs to the column-selection section
        if (strstr(trimmedConfigLine, "END CSV OUTPUT COLUMN SELECTION"))
            inColumnSection = 0;
        else if (strstr(trimmedConfigLine, "CSV OUTPUT COLUMN SELECTION"))
            inColumnSection = 1;

        // Skip blank lines and user comments
        if ( (!*trimmedConfigLine) || (*trimmedConfigLine == '#') )
            continue;

        // equalsPosition: locate assignment separator in user runtime values
        equalsPosition = strchr(trimmedConfigLine, '=');

        // Warn if a non-comment line does not contain a key-value assignment
        if (!equalsPosition)
        {
            report("WARNING unknown config: %s\n", trimmedConfigLine);
            continue;
        }

        // Separate the key name and the user-specified value
        *equalsPosition = 0;
        key = trimWhitespace(trimmedConfigLine);
        value = trimWhitespace(equalsPosition + 1);

        for (kk = 0; kk < sizeof knownKeys / sizeof *knownKeys; kk++)  // kk: match recognized user runtime value keys
            if (!strcmp(key, knownKeys[kk]))
                break;

        if (kk < sizeof knownKeys / sizeof *knownKeys)
        {
            // Reject duplicate declarations of the same runtime key
            if (values[kk])
                fail("duplicate configuration key");

            // Store the user runtime value as text for subsequent validation
            values[kk] = copy(value);
        }
        else if (!strchr(key, '['))
            // Warn about unknown keys lacking a bracketed designation
            report("WARNING unknown config: %s\n", key);

        // Interpret physical quantity declarations in the column-selection section
        if (inColumnSection)
        {
            for (jj = 0; jj < 7; jj++)  // jj: match physical quantity names to user runtime values
            {
                // Identify the physical quantity named in the user runtime key
                columnNameLength = strlen(physicalNames[jj]);

                if ( (strncmp(key, physicalNames[jj], columnNameLength)) || (!isspace((unsigned char)key[columnNameLength])) )
                    continue;

                // Locate the declared units of the physical quantity
                unitStart = strchr(key, '[');
                unitEnd = strchr(key, ']');

                // Skip declarations without correctly placed unit brackets
                if ( (!unitStart) || (!unitEnd) || (unitEnd < unitStart) )
                    continue;

                // Reject duplicate declarations of the same physical quantity
                if (coordFlags[jj])
                    fail("duplicate physical declaration");

                // Isolate the unit text for conversion
                *unitEnd = 0;

                // Validate that the user selection flag is 0 or 1
                if ( (!parseDouble(value, &columnFlag)) || ((columnFlag != 0) && (columnFlag != 1)) )
                    fail("invalid column flag");

                // Record the selection state: 0 undeclared, 1 disabled, 2 enabled
                coordFlags[jj] = (int)columnFlag + 1;

                // Determine physical units and calculate the conversion factor to SI
                factors[jj] = unitFactor(unitStart + 1, jj < 2 ? 0 : jj == 2 ? 1 : 2);
            }
        }
    }

    // Close the runtime input file after all user runtime values are read
    closeFile(runtimeInputFile);

    //  -----------------------------------------------------------------
    //  --- VALIDATE LISA AND OUTPUT PARAMETERS
    //  -----------------------------------------------------------------

    observationYearsValue = requiredNumber("Tobs (YRS)");
    snrThreshold = requiredNumber("SNR Threshold");
    chirpBinFraction = requiredNumber("ALPHA (Fraction of bin for Chirp)");
    backgroundModeValue = requiredNumber("wdFLAG (0: none, 1: CR, 2: HLRK, 3: HB)");

    if ( (observationYearsValue <= 0) || (observationYearsValue > INT_MAX) || (floor(observationYearsValue) != observationYearsValue) || (snrThreshold < 0) || (chirpBinFraction <= 0) ||
        (backgroundModeValue < 0) || (backgroundModeValue > 3) || (floor(backgroundModeValue) != backgroundModeValue) )
        fail("invalid LISA configuration");

    observationYears = (int)observationYearsValue;
    backgroundMode = (int)backgroundModeValue;

    if ( (backgroundMode == 1) && (observationYears != 1) && (observationYears != 2) && (observationYears != 4) )
        fail("unsupported Cornish Robson duration");

    globalOutputFlags[0] = flag("outputGXFile");
    globalOutputFlags[1] = flag("outputGWFile");

    for (ii = 0; ii < selectionCount; ii++)  // ii: read output-selection switches
        selectionEnabled[ii] = flag(selectionKeys[ii]);

    reportRun("Galaxy       : gx_%s_full.csv\nSNR Threshold: %.6f\n\n"
              "Reading runtime configuration ... OK\n", galaxyBasename, snrThreshold);

    //  -----------------------------------------------------------------
    //  --- GET LISA SENSITIVITY CURVE
    //  -----------------------------------------------------------------

    curvePath = get("Sensitivity Curve FILENAME");

    if (!curvePath)
        fail("missing sensitivity path");

    lisaCurve = readASDcurve(curvePath);
    reportRun("Reading sensitivity curve ...... OK\n");
    confusionForegroundCurve = (asdCurve){0};

    if (backgroundMode >= 2)
        confusionForegroundCurve = readASDcurve(backgroundMode == 2 ? "../lisaFiles/hlrkBackground.csv" : "../lisaFiles/hilsBenderBackground.csv");

    reportRun("Initializing foreground model .. OK (mode %d)\n", backgroundMode);

    //  -----------------------------------------------------------------
    //  --- READ GALAXY HEADER AND MAP COLUMNS
    //  -----------------------------------------------------------------

    // Construct the full galaxy dataset filename from the run basename
    inputPath = outputPath(galaxyBasename, 0, "full");
    galaxyFile = openFile(inputPath, "r");

    // Require the header record before processing any binaries
    if (!readLine(galaxyFile, inputLine))
        fail("missing galaxy header");

    // Retain the original header without its line ending for GX output
    lineEnd(inputLine);
    rawHeader = copy(inputLine);

    // Separate column names and determine the number of header fields
    header = parseCSVfields(inputLine, &headerCount);

    // Require the binary identifier to be the first column
    if ( (!headerCount) || (strcmp(header[0], "#bin_num")) )
        fail("first header must be #bin_num");

    // Reject ambiguous headers containing duplicate column names
    for (kk = 0; kk < headerCount; kk++)  // kk: scan header for duplicates
    {
        for (ll = 0; ll < kk; ll++)  // ll: check earlier header fields for duplicates
            if (!strcmp(header[kk], header[ll]))
                fail("duplicate CSV header");
    }

    // Locate mandatory galactic component and stellar type identifiers
    componentColumn = findCSVcolumn(header, headerCount, "gxComponent");
    stellarType1Column = findCSVcolumn(header, headerCount, "kstar_1");
    stellarType2Column = findCSVcolumn(header, headerCount, "kstar_2");

    // Terminate the run if a mandatory identifier column is absent
    if ( (componentColumn < 0) || (stellarType1Column < 0) || (stellarType2Column < 0) )
        fail("missing mandatory column");

    // Enable the distance diagnostic provisionally; check coordinates below
    compareDistance = 1;

    for (ii = 0; ii < 7; ii++)  // ii: map physical columns and units
    {
        // Map each physical quantity to its actual input column index
        indexes[ii] = findCSVcolumn(header, headerCount, physicalNames[ii]);

        // Require enabled, present mass, period and distance columns
        // with recognized physical units; otherwise terminate the run
        if ( (ii < 4) && ((indexes[ii] < 0) || (coordFlags[ii] != 2) || (!factors[ii])) )
            fail("missing/disabled required physical column or invalid unit");

        // Galactic coordinates are optional; disable only the distance
        // diagnostic if any coordinate is missing, disabled or has invalid units
        if ( (ii >= 4) && ((indexes[ii] < 0) || (coordFlags[ii] != 2) || (!factors[ii])) )
            compareDistance = 0;
    }

    // Record input and output schemas and distance diagnostic status in log
    reportRun("Reading galaxy header ........... OK\n");
    reportLog("\n# Output File Columns are COMMA DELIMITED. Headers and Units are:\n"
              "#\n# GX FORMAT: %s\n# GW FORMAT: %s\n\n"
              "Input path         : %s\nDistance comparison: %s\n", rawHeader, gwHeader, inputPath,
              compareDistance ? "enabled" : "disabled/unavailable");

    // Log all recognized user runtime values for reproducibility
    reportLog("\n------------------------------\nRUNTIME CONFIGURATION\n------------------------------\n");
    for (kk = 0; kk < sizeof knownKeys / sizeof *knownKeys; kk++)  // kk: report recognized runtime settings
    {
        // Use the first key in each configuration category as a section marker.
        if (!strcmp(knownKeys[kk], "Galaxy File (BASENAME no extension)"))
            reportLog("\nGalaxy identification\n");
        else if (!strcmp(knownKeys[kk], "SF start (Myr)"))
            reportLog("\nGalaxy model inputs\n");
        else if (!strcmp(knownKeys[kk], "He_He [10,10]"))
            reportLog("\nBinary sub-populations\n");
        else if (!strcmp(knownKeys[kk], "Sensitivity Curve FILENAME"))
            reportLog("\nLISA processing inputs\n");
        else if (!strcmp(knownKeys[kk], "outputGXFile"))
            reportLog("\nOutput file selection\n");
        else if (!strcmp(knownKeys[kk], "sllUNIX"))
            reportLog("\nEnvironment\n");
        else if (!strcmp(knownKeys[kk], "tphys                [Myr]"))
            reportLog("\nCSV output column selection\n");

        if (values[kk])
            reportLog("  %-39s = %s\n", knownKeys[kk], values[kk]);
    }

    //  -----------------------------------------------------------------
    //  --- INITIALIZE OUTPUT FILES AND COUNTERS
    //  -----------------------------------------------------------------

    // =============== INITIALIZATION VALUES ===============

    for (ii = 0; ii < 2; ii++)  // ii: initialize GX/GW file rows
        for (jj = 0; jj < selectionCount; jj++)  // jj: initialize output-selection stream columns
            outputFiles[ii][jj] = NULL;

    for (ii = 0; ii < 2; ii++)  // ii: initialize rejection streams
        rejectionFiles[ii] = NULL;

    for (ii = 0; ii < selectionCount; ii++)  // ii: zero selection counts
        selectionCounts[ii] = 0;

    for (ii = 0; ii < 12; ii++)  // ii: zero population seen counts
        populationSeenCounts[ii] = 0;

    for (ii = 0; ii < 12; ii++)  // ii: zero population valid counts
        populationValidCounts[ii] = 0;

    totalBinaries = 0;

    for (ii = 0; ii < 2; ii++)  // ii: zero rejection counters
        rejectionCounts[ii] = 0;

    validBinaries = 0;

    distanceComparedCount = 0;
    distanceDiscrepantCount = 0;
    distanceUnavailableCount = 0;

    distanceErrorSum = 0;
    distanceErrorMax = 0;
    relativeErrorMax = 0;

    maxSNR = 0;

    for (ii = 0; ii < 10; ii++)  // ii: zero ordering audit counts
        orderingAudit[ii] = 0;

    type15Count = 0;

    //  -----------------------------------------------------------------
    //  --- OPEN ENABLED FILES
    //  -----------------------------------------------------------------

    for (outputKind = 0; outputKind < 2; outputKind++)  // outputKind: iterate GX/GW families when opening outputs
    {
        for (ii = 0; ii < selectionCount; ii++)  // ii: enumerate enabled output selections
        {
            snprintf(selectionSuffix, sizeof selectionSuffix, "%s", selectionKeys[ii] + 6);

            if (ii < 4)
                selectionSuffix[0] = 'a';

            csvPath = outputPath(galaxyBasename, outputKind, selectionSuffix);

            if ( (globalOutputFlags[outputKind]) && (selectionEnabled[ii]) )
            {
                outputFiles[outputKind][ii] = openScientificFile(csvPath);
                fprintf(outputFiles[outputKind][ii], "%s\n", outputKind ? gwHeader : rawHeader);
            }

            free(csvPath);
        }

        rejectionPaths[outputKind] = outputPath(galaxyBasename, outputKind, "badBinary");
    }

    //  -----------------------------------------------------------------
    //  --- PROCESS GALAXY RECORDS
    //  -----------------------------------------------------------------

    reportRun("Opening selected output files ... OK\n");
    reportRun("\nPROCESSING GALAXY\n");
    reportLog("Progress checkpoint interval: %ld binaries\n", progressUpdateInterval);
    reportLog("Heartbeats per checkpoint: %d\n", numberOfHeartbeats);
    printf("\n%*s %12s %12s %12s %15s\n", numberOfHeartbeats, "", "Binaries", "Runtime", "Elapsed", "Binaries/sec");
    flushReport(stdout);

    // Initialize progress timing immediately before record processing.
    progress.checkpointTime = captureRunTime();
    progress.checkpointCount = 0;
    progress.dotCount = 0;
    progress.nextUpdate = progressOffset(1);

    // Process one physical input record per iteration
    while (readLine(galaxyFile, inputLine))
    {
        // Strip the record line ending before parsing
        lineEnd(inputLine);

        // Ignore empty records without incrementing the binary count
        if (!*inputLine)
            continue;

        // Count all nonempty binary records, including subsequent rejections
        totalBinaries++;

        // Parse the CSV record into individually accessible fields
        rowFields = parseCSVfields(inputLine, &rowFieldCount);

        // Stop on malformed records that cannot support rectangular diagnostics
        if (rowFieldCount != headerCount)
            fail("malformed CSV row: cannot preserve rectangular diagnostic");

        // Reset binary identifiers and extract both integer stellar type codes
        binaryId = 0;
        stellarType1 = 0;
        stellarType2 = 0;
        // This flag checks integer parsing only; it does not check code ranges
        stellarTypesValid = ( (parseInteger(rowFields[stellarType1Column], &stellarType1)) && (parseInteger(rowFields[stellarType2Column], &stellarType2)) );

        for (ii = 0; ii < 12; ii++)  // ii: zero binary population flags
            populationFlags[ii] = 0;

        // Classify the population before physical and GW validation
        if (stellarTypesValid)
        {
            // Set membership flags for the twelve supported population classes
            populations(stellarType1, stellarType2, populationFlags);

            // Accumulate preliminary population membership, including later rejections
            for (ii = 0; ii < 12; ii++)  // ii: update population seen counts
                populationSeenCounts[ii] += populationFlags[ii];

            // Count records containing at least one type-15 stellar component
            type15Count += ((stellarType1 == 15) || (stellarType2 == 15));

            // --- Audit stellar component ordering ---------
            // Count forward and reverse component orderings
            // for mixed stellar populations in the input galaxy.
            //
            // Index 0: NS-WD
            // Index 1: BH-WD
            // Index 2: NS-BH
            // Index 3: NS-Star
            // Index 4: BH-Star
            //
            // Candidate for deletion: check if component ordering
            // is established upstream (makeFixedPops or makeGalaxy).
            // If so, deprecate this audit block.
            forwardOrderFlags[0] = ( (stellarType1 == 13) && (wdType(stellarType2)) );
            forwardOrderFlags[1] = ( (stellarType1 == 14) && (wdType(stellarType2)) );
            forwardOrderFlags[2] = ( (stellarType1 == 13) && (stellarType2 == 14) );
            forwardOrderFlags[3] = ( (stellarType1 == 13) && (stellarType2 >= 0) && (stellarType2 < 10) );
            forwardOrderFlags[4] = ( (stellarType1 == 14) && (stellarType2 >= 0) && (stellarType2 < 10) );

            // Check the same five populations with the component order reversed
            reverseOrderFlags[0] = ( (stellarType2 == 13) && (wdType(stellarType1)) );
            reverseOrderFlags[1] = ( (stellarType2 == 14) && (wdType(stellarType1)) );
            reverseOrderFlags[2] = ( (stellarType2 == 13) && (stellarType1 == 14) );
            reverseOrderFlags[3] = ( (stellarType2 == 13) && (stellarType1 >= 0) && (stellarType1 < 10) );
            reverseOrderFlags[4] = ( (stellarType2 == 14) && (stellarType1 >= 0) && (stellarType1 < 10) );

            // Accumulate separate forward and reverse counters for each population
            for (ii = 0; ii < 5; ii++)  // ii: update component-order audit counts
            {
                orderingAudit[2 * ii] += forwardOrderFlags[ii];
                orderingAudit[2 * ii + 1] += reverseOrderFlags[ii];
            }
        }

        /* GX badBinary: original record plus all safely detectable invalid required fields. */
        // Reset the diagnostic buffer before collecting all detectable errors
        rejectionReason[0] = 0;
        rejectionReasonSize = 0;
        reasonTruncated = 0;

        // Validate binary identity and record any parsing failure
        if (!parseInteger(rowFields[0], &binaryId))
            appendReason(rejectionReason, &rejectionReasonSize, &reasonTruncated, "bin_num invalid [%s]; ", rowFields[0]);

        // Reject missing or sentinel-valued galactic component labels
        if ( (!*rowFields[componentColumn]) || (!strcmp(rowFields[componentColumn], "-9999.9")) )
            appendReason(rejectionReason, &rejectionReasonSize, &reasonTruncated, "gxComponent empty; ");

        // Record failure to parse either stellar type code as an integer
        if (!stellarTypesValid)
            appendReason(rejectionReason, &rejectionReasonSize, &reasonTruncated, "stellar codes invalid [%s,%s]; ", rowFields[stellarType1Column], rowFields[stellarType2Column]);

        for (ii = 0; ii < 7; ii++)  // ii: zero physical values
            physicalValues[ii] = 0;

        // Validate the two masses, orbital period and heliocentric distance
        for (ii = 0; ii < 4; ii++)  // ii: validate required physical fields
        {
            // Retrieve the field for the current required physical quantity
            physicalFieldString = rowFields[indexes[ii]];

            // Require positive finite quantities and positive finite SI conversions
            if ( (!parseDouble(physicalFieldString, &physicalValues[ii])) || (physicalValues[ii] <= 0) || (!isfinite(physicalValues[ii] * factors[ii])) || (physicalValues[ii] * factors[ii] <= 0) )
                appendReason(rejectionReason, &rejectionReasonSize, &reasonTruncated, "%s invalid [%s]; ", physicalNames[ii], physicalFieldString);
            else
                physicalValues[ii] *= factors[ii];  // convert valid quantity to SI
        }

        // Record any invalid GX binary and bypass all subsequent GW processing
        if (rejectionReasonSize)
        {
            // Create the GX rejection file and its header only on first rejection
            if (!rejectionFiles[0])
            {
                rejectionFiles[0] = openScientificFile(rejectionPaths[0]);
                fprintf(rejectionFiles[0], "%s,rejectionReason\n", rawHeader);
            }

            // Preserve the original record and append its quoted rejection reason
            fprintf(rejectionFiles[0], "%s,", inputLine);
            quoteToCSV(rejectionFiles[0], rejectionReason);
            fputc('\n', rejectionFiles[0]);

            // Count and log the rejection; release record storage before continuing
            rejectionCounts[0]++;
            report("badGX row %llu: %s\n", totalBinaries, rejectionReason);
            freeCSVfields(rowFields, rowFieldCount);

            // Rejected records count as completed processing for progress reporting.
            if (totalBinaries == progress.nextUpdate)
                updateProgress(&progress, totalBinaries, startTime, 0);

            continue;
        }

        //  -----------------------------------------------------------------
        //  --- DISTANCE CONSISTENCY DIAGNOSTIC
        //  -----------------------------------------------------------------

        // Compare supplied and coordinate-derived distances only if enabled
        if (compareDistance)
        {
            // Assume coordinates are usable until an invalid component is found
            coordinatesValid = 1;

            for (ii = 4; ii < 7; ii++)  // ii: check and convert coordinates
            {
                // Check numeric coordinates, missing-value sentinel and finite conversion
                if ( (!parseDouble(rowFields[indexes[ii]], &physicalValues[ii])) || (physicalValues[ii] == -9999.9) || (!isfinite(physicalValues[ii] * factors[ii])) )
                    coordinatesValid = 0;
                else
                    physicalValues[ii] *= factors[ii] / pc;  // convert to parsecs
            }

            // Compute absolute discrepancy from the heliocentric distance
            // inferred from Galactic coordinates and the adopted solar position
            if (coordinatesValid)
            {
                inputDistancePc = physicalValues[3] / pc;
                distanceErrorPc = fabs(hypot(hypot(physicalValues[4] - sunX, physicalValues[5] - sunY), physicalValues[6] - sunZ) - inputDistancePc);

                // Accumulate absolute and relative discrepancy statistics
                distanceComparedCount++;
                distanceErrorSum += distanceErrorPc;
                distanceErrorMax = fmax(distanceErrorMax, distanceErrorPc);
                relativeErrorMax = fmax(relativeErrorMax, distanceErrorPc / inputDistancePc);
                // Count discrepancies beyond the combined absolute and relative tolerance
                distanceDiscrepantCount += distanceErrorPc > absTolerance + relTolerance * inputDistancePc;
            }
            else
                distanceUnavailableCount++;  // unusable coordinates; not a rejection
        }

        //  -----------------------------------------------------------------
        //  --- COMPUTE GW SOURCE AND SNR
        //  -----------------------------------------------------------------

        // Calculate GW quantities and classification from validated source inputs
        gwError = calculate(physicalValues, observationYears * yr, chirpBinFraction, snrThreshold, backgroundMode, observationYears, lisaCurve, confusionForegroundCurve, &gwResult);

        // Preserve available GW quantities if a subsequent calculation fails
        if (gwError)
        {
            // Create GW rejection output and write its header on first rejection
            if (!rejectionFiles[1])
            {
                rejectionFiles[1] = openScientificFile(rejectionPaths[1]);
                fprintf(rejectionFiles[1], "%s,rejectionReason\n", gwHeader);
            }

            // Write partially calculated GW record and the reason for rejection
            writeGW(rejectionFiles[1], binaryId, rowFields[componentColumn], stellarType1, stellarType2, &gwResult, gwError);

            // Count and log the GW rejection; release storage before continuing
            rejectionCounts[1]++;
            report("badGW row %llu: %s\n", totalBinaries, gwError);
            freeCSVfields(rowFields, rowFieldCount);

            // Rejected records count as completed processing for progress reporting.
            if (totalBinaries == progress.nextUpdate)
                updateProgress(&progress, totalBinaries, startTime, 0);

            continue;
        }

        //  -----------------------------------------------------------------
        //  --- CLASSIFY AND WRITE VALID SOURCE
        //  -----------------------------------------------------------------

        // Count successful GX/GW records and update the maximum valid SNR
        validBinaries++;
        maxSNR = fmax(maxSNR, gwResult.gwValues[11]);

        // Set global resolved, chirping, monochromatic and confused selections
        selectionFlags[0] = gwResult.resolved;
        selectionFlags[1] = gwResult.chirping;
        selectionFlags[2] = ( (gwResult.resolved) && (!gwResult.chirping) );
        selectionFlags[3] = !gwResult.resolved;

        // Reset population-specific selections before setting membership flags
        for (ii = 4; ii < selectionCount; ii++)  // ii: zero remaining selection flags
            selectionFlags[ii] = 0;

        for (ii = 0; ii < 12; ii++)  // ii: set population output flags and valid counts
        {
            // Count validated population membership, then set all/resolved/chirping/
            // monochromatic selection flags for this population
            populationValidCounts[ii] += populationFlags[ii];
            selectionFlags[4 + 4 * ii] = populationFlags[ii];
            selectionFlags[5 + 4 * ii] = ( (populationFlags[ii]) && (gwResult.resolved) );
            selectionFlags[6 + 4 * ii] = ( (populationFlags[ii]) && (gwResult.chirping) );
            selectionFlags[7 + 4 * ii] = ( (populationFlags[ii]) && (gwResult.resolved) && (!gwResult.chirping) );
        }

        // Count every matching selection and route records to enabled outputs
        for (ii = 0; ii < selectionCount; ii++)  // ii: route source to enabled output streams
            if (selectionFlags[ii])
            {
                selectionCounts[ii]++;

                // Write the original galaxy record if its GX output is enabled
                if (outputFiles[0][ii])
                {
                    fprintf(outputFiles[0][ii], "%s\n", inputLine);

                    // Terminate if writing the GX data fails
                    if (ferror(outputFiles[0][ii]))
                        fail("GX write");
                }

                // Write the derived GW quantities if its GW output is enabled
                if (outputFiles[1][ii])
                    writeGW(outputFiles[1][ii], binaryId, rowFields[componentColumn], stellarType1, stellarType2, &gwResult, NULL);
            }

        // Release parsed field storage before reading the next binary
        freeCSVfields(rowFields, rowFieldCount);

        // Update progress only after all processing for the current binary.
        if (totalBinaries == progress.nextUpdate)
            updateProgress(&progress, totalBinaries, startTime, 0);
    }

    //  -----------------------------------------------------------------
    //  --- CLOSE OUTPUTS AND REPORT COUNTS
    //  -----------------------------------------------------------------

    if (!feof(galaxyFile))
        fail("input read failure");

    // Finish a partial progress line, but do not duplicate a full checkpoint.
    if (totalBinaries > progress.checkpointCount)
        updateProgress(&progress, totalBinaries, startTime, 1);

    closeFile(galaxyFile);

    for (outputKind = 0; outputKind < 2; outputKind++)  // outputKind: iterate GX/GW families when closing outputs
    {
        for (ii = 0; ii < selectionCount; ii++)  // ii: close output selection streams
        {
            if (outputFiles[outputKind][ii])
                closeFile(outputFiles[outputKind][ii]);
        }

        if (rejectionFiles[outputKind])
            closeFile(rejectionFiles[outputKind]);


    }

    // Use the selection and family switches to report successfully closed normal outputs.
    // A single row represents both GX and GW files for each selection.
    reportLog("\n------------------------------\nOUTPUT FILE SUMMARY\n------------------------------\n");
    reportLog("%-28s %12s  %-9s %-9s\n", "Selection", "Records", "GX", "GW");
    for (ii = 0; ii < selectionCount; ii++)  // ii: summarize both output families
    {
        if ( (ii == 4) || ((ii > 4) && ((ii - 4) % 4 == 0)) )
            reportLog("\n");

        reportLog("%-28s %12llu  %-9s %-9s\n", selectionKeys[ii], selectionCounts[ii],
                  (globalOutputFlags[0] && selectionEnabled[ii]) ? "created" : "disabled",
                  (globalOutputFlags[1] && selectionEnabled[ii]) ? "created" : "disabled");
    }

    reportLog("\nRejection files (lazy creation)\n");
    for (outputKind = 0; outputKind < 2; outputKind++)  // outputKind: summarize rejection streams
        reportLog("badBinary %s: %llu (%s)\n", outputKind ? "GW" : "GX", rejectionCounts[outputKind],
                  rejectionCounts[outputKind] ? "created" : "absent");

    reportLog("\n------------------------------\nPOPULATION STATISTICS\n------------------------------\n");
    reportLog("%-12s %12s %12s %12s %12s %12s\n", "Population", "Seen", "Valid", "Resolved", "Chirping", "Monochrome");
    for (ii = 0; ii < 12; ii++)  // ii: report population counts
        reportLog("%-12s %12llu %12llu %12llu %12llu %12llu\n", populationNames[ii],
                  populationSeenCounts[ii], populationValidCounts[ii], selectionCounts[5 + 4 * ii],
                  selectionCounts[6 + 4 * ii], selectionCounts[7 + 4 * ii]);

    reportLog("\n------------------------------\nRUN DIAGNOSTICS\n------------------------------\n");
    reportLog("Valid binaries      : %llu\nConfused binaries   : %llu\nMaximum SNR         : %g\n",
              validBinaries, selectionCounts[3], maxSNR);
    reportLog("Type 15 binaries    : %llu\n", type15Count);
    for (ii = 0; ii < 5; ii++)  // ii: report component-order counts
        reportLog("Ordering audit %d (%-7s): forward=%llu reverse=%llu\n", ii, orderingNames[ii], orderingAudit[2 * ii], orderingAudit[2 * ii + 1]);

    reportLog("\nDistance consistency\n"
              "  Compared         : %llu\n  Discrepant       : %llu\n  Unavailable      : %llu\n"
              "  Maximum error pc : %g\n  Mean error pc    : %g\n  Maximum relative : %g\n",
              distanceComparedCount, distanceDiscrepantCount, distanceUnavailableCount, distanceErrorMax,
              distanceComparedCount ? distanceErrorSum / distanceComparedCount : 0, relativeErrorMax);

    //  -----------------------------------------------------------------
    //  --- CHECK CONSERVATION AND FINALIZE RUN
    //  -----------------------------------------------------------------

    if ( (totalBinaries != validBinaries + rejectionCounts[0] + rejectionCounts[1]) || (validBinaries != selectionCounts[0] + selectionCounts[3]) ||
        (selectionCounts[0] != selectionCounts[1] + selectionCounts[2]) || (populationValidCounts[0] != populationValidCounts[1] + populationValidCounts[2] + populationValidCounts[3] + populationValidCounts[4]) )
        fail("conservation failure");

    // Each resolved population must partition into chirping and monochromatic sources.
    for (ii = 0; ii < 12; ii++)  // ii: check subgroup conservation independently of file selection
        if ( (selectionCounts[4 + 4 * ii] != populationValidCounts[ii]) ||
            (selectionCounts[5 + 4 * ii] != selectionCounts[6 + 4 * ii] + selectionCounts[7 + 4 * ii]) ||
            (selectionCounts[5 + 4 * ii] > selectionCounts[4 + 4 * ii]) )
            fail("population conservation failure");

    finishTime = captureRunTime();

    // The runtime log and stdout use the same summary and captured times.
    reportLog("\nCOMPLETE/VALID\n\n");
    writeRunSummary(logFile, totalBinaries, selectionCounts, rejectionCounts, selectionEnabled, globalOutputFlags);
    writeTimingBlock(logFile, startTime, finishTime);

    // Detach the log before closing so a close failure cannot write into a closed stream.
    runtimeLogToClose = logFile;
    logFile = NULL;
    closeFile(runtimeLogToClose);

    // Announce successful completion onscreen only after the runtime log is closed.
    printf("\n============================================================\n\n");
    writeRunSummary(stdout, totalBinaries, selectionCounts, rejectionCounts, selectionEnabled, globalOutputFlags);
    writeTimingBlock(stdout, startTime, finishTime);
    printf("\nCOMPLETE/VALID\nALL DONE!  Whoo hoo!\n");
    flushReport(stdout);

    return EXIT_SUCCESS;
}


// =========================================================
//    RUN LOGGING AND ERROR HANDLING
// =========================================================

// *************************************************************************
// FUNCTION: report [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Write and flush a formatted message to stderr and the active run log.
// -------------------------------------------------------------------------
// PARAMETERS:
//     format [const char *]: printf-style log message format
//     ... [variadic]: values consumed by the format string
// -------------------------------------------------------------------------
// VARIABLES:
//     formatArguments [va_list]: variadic argument list for logging
//     logTargets [FILE *[2]]: stderr and active attempt log streams
//     ii [int]: looping index
// *************************************************************************
static void report(const char *format, ...)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Formatted output variables ---------
    va_list formatArguments;

    // --- File handling variables ---------
    FILE *logTargets[2];

    // --- Indexing and flag variables ---------
    int ii;

    // ============= START ROUTINE HERE =============

    // =============== INITIALIZATION VALUES ===============

    logTargets[0] = stderr;
    logTargets[1] = logFile;

    for (ii = 0; ii < 2; ii++)  // ii: iterate stderr and log stream targets
        if (logTargets[ii])
        {
            va_start(formatArguments, format);
            vfprintf(logTargets[ii], format, formatArguments);
            va_end(formatArguments);

            if ( (fflush(logTargets[ii])) || (ferror(logTargets[ii])) )
            {
                perror("log write");
                exit(EXIT_FAILURE);
            }
        }
}


// *************************************************************************
// FUNCTION: flushReport [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Flush reporting output so it is visible during redirected runs.
// -------------------------------------------------------------------------
// PARAMETERS:
//     outputFile [FILE *]: reporting stream to flush and check
// -------------------------------------------------------------------------
// VARIABLES:
//     None
// *************************************************************************
static void flushReport(FILE *outputFile)
{
    if (outputFile == stdout)
    {
        if ( (fflush(stdout)) || (ferror(stdout)) )
            fail("stdout write");
        return;
    }

    if ( (fflush(outputFile)) || (ferror(outputFile)) )
    {
        perror("log write");
        exit(EXIT_FAILURE);
    }
}


// *************************************************************************
// FUNCTION: reportLog [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Write a formatted message only to the active runtime log.
// -------------------------------------------------------------------------
// PARAMETERS:
//     format [const char *]: printf-style message format
//     ... [variadic]: message values
// -------------------------------------------------------------------------
// VARIABLES:
//     formatArguments [va_list]: variadic argument list
// *************************************************************************
static void reportLog(const char *format, ...)
{
    // ============= VARIABLE DECLARATIONS =============
    va_list formatArguments;

    // ============= START ROUTINE HERE =============

    if (logFile)
    {
        va_start(formatArguments, format);
        vfprintf(logFile, format, formatArguments);
        va_end(formatArguments);
        flushReport(logFile);
    }
}


// *************************************************************************
// FUNCTION: reportRun [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Write an initialization milestone to stdout and the runtime log.
//        Before log creation, report to stdout only.
// -------------------------------------------------------------------------
// PARAMETERS:
//     format [const char *]: printf-style message format
//     ... [variadic]: message values
// -------------------------------------------------------------------------
// VARIABLES:
//     formatArguments [va_list]: variadic argument list
//     logTargets [FILE *[2]]: stdout and the active runtime log
//     ii [int]: looping index
// *************************************************************************
static void reportRun(const char *format, ...)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Formatted output variables ---------
    va_list formatArguments;

    // --- File handling variables ---------
    FILE *logTargets[2];

    // --- Indexing and flag variables ---------
    int ii;

    // ============= START ROUTINE HERE =============

    // =============== INITIALIZATION VALUES ===============

    logTargets[0] = stdout;
    logTargets[1] = logFile;

    for (ii = 0; ii < 2; ii++)  // ii: iterate stdout and runtime log targets
        if (logTargets[ii])
        {
            va_start(formatArguments, format);
            vfprintf(logTargets[ii], format, formatArguments);
            va_end(formatArguments);
            flushReport(logTargets[ii]);
        }
}


// *************************************************************************
// FUNCTION: captureRunTime [time_t]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Obtain the current wall-clock time using standard C time functions.
// -------------------------------------------------------------------------
// PARAMETERS:
//     None
// -------------------------------------------------------------------------
// VARIABLES:
//     runTime [time_t]: captured execution time
// *************************************************************************
static time_t captureRunTime(void)
{
    // ============= VARIABLE DECLARATIONS =============
    time_t runTime;

    // ============= START ROUTINE HERE =============

    runTime = time(NULL);

    if (runTime == (time_t)-1)
        fail("cannot obtain run time");

    return runTime;
}


// *************************************************************************
// FUNCTION: formatRunTime [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Format a captured wall-clock time with local date, time and zone.
// -------------------------------------------------------------------------
// PARAMETERS:
//     runTime [time_t]: captured wall-clock time
//     timeString [char *]: destination text buffer
//     stringSize [size_t]: capacity of destination buffer
// -------------------------------------------------------------------------
// VARIABLES:
//     localRunTime [struct tm *]: local calendar time
// *************************************************************************
static void formatRunTime(time_t runTime, char *timeString, size_t stringSize)
{
    // ============= VARIABLE DECLARATIONS =============
    struct tm *localRunTime;

    // ============= START ROUTINE HERE =============

    localRunTime = localtime(&runTime);

    if (!localRunTime)
        fail("cannot obtain local run time");

    if (!strftime(timeString, stringSize, "%a %d %b %Y  %I:%M:%S %p %Z", localRunTime))
        fail("cannot format run time");
}


// *************************************************************************
// FUNCTION: formatElapsed [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Format elapsed seconds for progress reporting (HH:MM:SS).
//        Hours may exceed 24; an invalid wall-clock interval is unavailable.
// -------------------------------------------------------------------------
// PARAMETERS:
//     elapsed [double]: difference between captured wall-clock times
//     timeString [char *]: destination text buffer
//     stringSize [size_t]: capacity of destination buffer
// -------------------------------------------------------------------------
// VARIABLES:
//     seconds [unsigned long long]: elapsed whole seconds
// *************************************************************************
static void formatElapsed(double elapsed, char *timeString, size_t stringSize)
{
    // ============= VARIABLE DECLARATIONS =============
    unsigned long long seconds;

    // ============= START ROUTINE HERE =============

    if ( (!isfinite(elapsed)) || (elapsed < 0) || (elapsed >= (double)ULLONG_MAX) )
        snprintf(timeString, stringSize, "unavailable");
    else
    {
        seconds = (unsigned long long)elapsed;
        snprintf(timeString, stringSize, "%02llu:%02llu:%02llu", seconds / 3600, (seconds / 60) % 60, seconds % 60);
    }
}


// *************************************************************************
// FUNCTION: formatBinaryCount [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Format a binary count with comma separators every three digits.
//        Use standard C11 formatting independent of the operating-system locale.
// -------------------------------------------------------------------------
// PARAMETERS:
//     binaryCount [unsigned long long]: number of completed input records
//     countString [char *]: destination text buffer
//     stringSize [size_t]: capacity of destination buffer
// -------------------------------------------------------------------------
// VARIABLES:
//     digits [char[]]: ungrouped decimal digits, with space for the largest count
//     digitCount [int]: number of characters returned by snprintf
//     ii [size_t]: index of current ungrouped digit
//     jj [size_t]: index of next character in the destination buffer
// *************************************************************************
static void formatBinaryCount(unsigned long long binaryCount, char *countString, size_t stringSize)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- String handling variables ---------
    char digits[sizeof(unsigned long long) * CHAR_BIT + 1];
    int digitCount;

    // --- Indexing variables ---------
    size_t ii;
    size_t jj;

    // ============= START ROUTINE HERE =============

    digitCount = snprintf(digits, sizeof digits, "%llu", binaryCount);

    // Reserve room for all digits, separators and the terminating null character.
    if ( (digitCount <= 0) || ((size_t)digitCount >= sizeof digits) )
        fail("cannot format binary count");

    if ( (size_t)digitCount + ((size_t)digitCount - 1) / 3 + 1 > stringSize )
        fail("binary count string is too short");

    jj = 0;

    for (ii = 0; ii < (size_t)digitCount; ii++)  // ii: copy digits from left to right
    {
        // Insert a comma before each group of three remaining digits.
        if ( (ii > 0) && (((size_t)digitCount - ii) % 3 == 0) )
        {
            countString[jj] = ',';
            jj++;
        }

        countString[jj] = digits[ii];
        jj++;
    }

    countString[jj] = '\0';
}


// *************************************************************************
// FUNCTION: progressOffset [unsigned long long]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Compute the position of a heartbeat within one checkpoint interval.
//        Round up to the next whole binary for intervals not divisible by
//        the number of heartbeats.
// -------------------------------------------------------------------------
// PARAMETERS:
//     dotNumber [int]: heartbeat number (1 through numberOfHeartbeats)
// -------------------------------------------------------------------------
// VARIABLES:
//     interval [unsigned long long]: binaries per quantitative checkpoint
//     heartbeatCount [unsigned long long]: heartbeat positions per checkpoint
// *************************************************************************
static unsigned long long progressOffset(int dotNumber)
{
    // ============= VARIABLE DECLARATIONS =============
    unsigned long long interval;
    unsigned long long heartbeatCount;

    // ============= START ROUTINE HERE =============

    interval = (unsigned long long)progressUpdateInterval;
    heartbeatCount = (unsigned long long)numberOfHeartbeats;

    // Split the division to avoid overflowing the product interval * dotNumber.
    return (interval / heartbeatCount) * (unsigned long long)dotNumber +
           ((interval % heartbeatCount) * (unsigned long long)dotNumber + heartbeatCount - 1) / heartbeatCount;
}


// *************************************************************************
// FUNCTION: updateProgress [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Print a heartbeat or checkpoint after completed binary processing.
//        The final dot completes a checkpoint; EOF can complete a partial line.
// -------------------------------------------------------------------------
// PARAMETERS:
//     progress [progressData *]: checkpoint time, count and next heartbeat
//     totalBinaries [unsigned long long]: completed input binary count
//     startTime [time_t]: start time of the full execution
//     finalUpdate [int]: flag requesting the final partial checkpoint
// -------------------------------------------------------------------------
// VARIABLES:
//     currentTime [time_t]: captured time of checkpoint
//     runtime [double]: wall-clock seconds since preceding checkpoint
//     elapsed [double]: wall-clock seconds since execution start
//     runtimeString [char[80]]: formatted interval runtime
//     elapsedString [char[80]]: formatted cumulative elapsed time
//     binaryCountString [char[]]: comma-separated cumulative binary count
//     rate [double]: binaries processed per second during current interval
// *************************************************************************
static void updateProgress(progressData *progress, unsigned long long totalBinaries, time_t startTime, int finalUpdate)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Run timing variables ---------
    time_t currentTime;
    double runtime;
    double elapsed;

    // --- String handling variables ---------
    char runtimeString[80];
    char elapsedString[80];
    char binaryCountString[2 * sizeof(unsigned long long) * CHAR_BIT + 1];

    // --- Processing performance variables ---------
    double rate;

    // ============= START ROUTINE HERE =============

    if (!finalUpdate)
    {
        fputc('.', stdout);
        progress->dotCount++;
        flushReport(stdout);
    }

    if ( (progress->dotCount == numberOfHeartbeats) || (finalUpdate) )
    {
        currentTime = captureRunTime();
        runtime = difftime(currentTime, progress->checkpointTime);
        elapsed = difftime(currentTime, startTime);
        formatElapsed(runtime, runtimeString, sizeof runtimeString);
        formatElapsed(elapsed, elapsedString, sizeof elapsedString);

        formatBinaryCount(totalBinaries, binaryCountString, sizeof binaryCountString);

        // Pad an unfinished heartbeat line to align all checkpoint columns.
        printf("%*s %12s %12s %12s ", numberOfHeartbeats - progress->dotCount, "", binaryCountString, runtimeString, elapsedString);

        // The C11 wall clock may have one-second resolution. Do not divide by
        // zero or report a misleading rate if a checkpoint is too fast to time.
        if ( (isfinite(runtime)) && (runtime > 0) )
        {
            rate = (double)(totalBinaries - progress->checkpointCount) / runtime;
            printf("%15.0f\n", rate);
        }
        else
            printf("%15s\n", "n/a");

        flushReport(stdout);

        // Establish the start of the next checkpoint interval.
        progress->checkpointCount = totalBinaries;
        progress->checkpointTime = currentTime;
        progress->dotCount = 0;
    }

    progress->nextUpdate = progress->checkpointCount + progressOffset(progress->dotCount + 1);
}


// *************************************************************************
// FUNCTION: writeRunSummary [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Write the global totals and complete summaries of requested populations.
//        Counts are independent of which files were requested.
// -------------------------------------------------------------------------
// PARAMETERS:
//     outputFile [FILE *]: stdout or runtime log
//     totalBinaries [unsigned long long]: all nonempty input records
//     selectionCounts [const unsigned long long *]: valid selection counts
//     rejectionCounts [const unsigned long long *]: GX and GW rejection counts
//     selectionEnabled [const int *]: per-selection runtime switches
//     globalOutputFlags [const int *]: GX and GW family enable switches
// -------------------------------------------------------------------------
// VARIABLES:
//     anyOutput [int]: whether either output family is enabled
//     populationIndex [int]: index of first selection for current population
//     ii [int]: loop index for population summaries
//     notRequested [const char *]: annotation for an unrequested file
//     populationLabel [char[32]]: formatted label for a population count
// *************************************************************************
static void writeRunSummary(FILE *outputFile, unsigned long long totalBinaries, const unsigned long long *selectionCounts,
                            const unsigned long long *rejectionCounts, const int *selectionEnabled, const int *globalOutputFlags)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Indexing and flag variables ---------
    int anyOutput;
    int populationIndex;
    int ii;

    // --- String handling variables ---------
    const char *notRequested;
    char populationLabel[32];

    // ============= START ROUTINE HERE =============

    // =============== INITIALIZATION VALUES ===============

    anyOutput = (globalOutputFlags[0] || globalOutputFlags[1]);
    notRequested = "    // file not requested";

    // The input total and rejection total have no normal output selection flag.
    fprintf(outputFile, "TOTAL BINARIES    = %llu\n", totalBinaries);
    fprintf(outputFile, "TOTAL RESOLVED    = %llu%s\n", selectionCounts[0], (anyOutput && selectionEnabled[0]) ? "" : notRequested);
    fprintf(outputFile, "TOTAL MONOCHROME  = %llu%s\n", selectionCounts[2], (anyOutput && selectionEnabled[2]) ? "" : notRequested);
    fprintf(outputFile, "TOTAL CHIRPING    = %llu%s\n", selectionCounts[1], (anyOutput && selectionEnabled[1]) ? "" : notRequested);
    fprintf(outputFile, "TOTAL CONFUSED    = %llu%s\n", selectionCounts[3], (anyOutput && selectionEnabled[3]) ? "" : notRequested);
    fprintf(outputFile, "BAD BINARIES      = %llu\n", rejectionCounts[0] + rejectionCounts[1]);

    for (ii = 0; ii < 12; ii++)  // ii: report each requested population once
    {
        populationIndex = 4 + 4 * ii;

        if ( (!selectionEnabled[populationIndex]) && (!selectionEnabled[populationIndex + 1]) &&
            (!selectionEnabled[populationIndex + 2]) && (!selectionEnabled[populationIndex + 3]) )
            continue;

        // Subgroup BINARIES counts valid members (the corresponding all file);
        // seen counts including rejections are retained in population diagnostics.
        snprintf(populationLabel, sizeof populationLabel, "%s BINARIES", populationNames[ii]);
        fprintf(outputFile, "\n%-18s= %llu%s\n", populationLabel, selectionCounts[populationIndex],
                (anyOutput && selectionEnabled[populationIndex]) ? "" : notRequested);
        snprintf(populationLabel, sizeof populationLabel, "%s RESOLVED", populationNames[ii]);
        fprintf(outputFile, "%-18s= %llu%s\n", populationLabel, selectionCounts[populationIndex + 1],
                (anyOutput && selectionEnabled[populationIndex + 1]) ? "" : notRequested);
        snprintf(populationLabel, sizeof populationLabel, "%s MONOCHROME", populationNames[ii]);
        fprintf(outputFile, "%-18s= %llu%s\n", populationLabel, selectionCounts[populationIndex + 3],
                (anyOutput && selectionEnabled[populationIndex + 3]) ? "" : notRequested);
        snprintf(populationLabel, sizeof populationLabel, "%s CHIRPING", populationNames[ii]);
        fprintf(outputFile, "%-18s= %llu%s\n", populationLabel, selectionCounts[populationIndex + 2],
                (anyOutput && selectionEnabled[populationIndex + 2]) ? "" : notRequested);
    }

    flushReport(outputFile);
}


// *************************************************************************
// FUNCTION: writeTimingBlock [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Write the final local start/finish times and elapsed wall-clock duration.
// -------------------------------------------------------------------------
// PARAMETERS:
//     outputFile [FILE *]: stdout or runtime log
//     startTime [time_t]: captured execution start
//     finishTime [time_t]: captured execution finish
// -------------------------------------------------------------------------
// VARIABLES:
//     startString [char[80]]: formatted start time
//     finishString [char[80]]: formatted finish time
//     elapsed [double]: difference between captured times in seconds
//     seconds [unsigned long long]: elapsed whole seconds
// *************************************************************************
static void writeTimingBlock(FILE *outputFile, time_t startTime, time_t finishTime)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- String handling variables ---------
    char startString[80];
    char finishString[80];

    // --- Run timing variables ---------
    double elapsed;
    unsigned long long seconds;

    // ============= START ROUTINE HERE =============

    formatRunTime(startTime, startString, sizeof startString);
    formatRunTime(finishTime, finishString, sizeof finishString);
    elapsed = difftime(finishTime, startTime);

    fprintf(outputFile, "\n------------------------------\n"
            "START TIME   : %s\nFINISH TIME  : %s\n\n", startString, finishString);

    if ( (!isfinite(elapsed)) || (elapsed < 0) || (elapsed >= (double)ULLONG_MAX) )
        fprintf(outputFile, "TOTAL RUNTIME = unavailable\n");
    else
    {
        seconds = (unsigned long long)elapsed;
        fprintf(outputFile, "TOTAL RUNTIME = %llu DAY %llu HR %llu MIN %llu SEC\n",
                seconds / 86400, (seconds / 3600) % 24, (seconds / 60) % 60, seconds % 60);
    }

    fprintf(outputFile, "------------------------------\n");
    flushReport(outputFile);
}


// *************************************************************************
// FUNCTION: fail [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Report a fatal error and terminate with the appropriate output status.
// -------------------------------------------------------------------------
// PARAMETERS:
//     message [const char *]: fatal error message
// -------------------------------------------------------------------------
// VARIABLES:
//     None
// *************************************************************************
static _Noreturn void fail(const char *message)
{
    report("ERROR: %s\nFAILED/%s\n", message, touched ? "INCOMPLETE" : "UNTOUCHED");
    exit(EXIT_FAILURE);
}


// =========================================================
//    MEMORY AND FILE HELPERS
// =========================================================

// *************************************************************************
// FUNCTION: resize [void *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Allocate or resize memory, terminating if allocation fails.
// -------------------------------------------------------------------------
// PARAMETERS:
//     originalMemory [void *]: existing allocation or null for a new
//        allocation
//     allocationSize [size_t]: requested allocation size in bytes
// -------------------------------------------------------------------------
// VARIABLES:
//     resizedMemory [void *]: allocated or reallocated memory pointer
// *************************************************************************
static void *resize(void *originalMemory, size_t allocationSize)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Memory handling variables ---------
    void *resizedMemory;

    // ============= START ROUTINE HERE =============

    resizedMemory = realloc(originalMemory, allocationSize);

    if (!resizedMemory)
        fail("allocation");

    return resizedMemory;
}


// *************************************************************************
// FUNCTION: copy [char *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Duplicate a string, terminating if allocation fails.
// -------------------------------------------------------------------------
// PARAMETERS:
//     sourceString [const char *]: null-terminated string to duplicate
// -------------------------------------------------------------------------
// VARIABLES:
//     outString [char *]: allocated duplicate of the source string
// *************************************************************************
static char *copy(const char *sourceString)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- String handling variables ---------
    char *outString;

    // ============= START ROUTINE HERE =============

    outString = malloc(strlen(sourceString) + 1);

    if (!outString)
        fail("allocation");

    strcpy(outString, sourceString);
    return outString;
}


// *************************************************************************
// FUNCTION: openFile [FILE *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Open a file in the requested mode, terminating if it cannot be opened.
// -------------------------------------------------------------------------
// PARAMETERS:
//     path [const char *]: path to the file to open
//     mode [const char *]: standard fopen access mode
// -------------------------------------------------------------------------
// VARIABLES:
//     outFile [FILE *]: newly opened file stream
// *************************************************************************
static FILE *openFile(const char *path, const char *mode)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- File handling variables ---------
    FILE *outFile;

    // ============= START ROUTINE HERE =============

    outFile = fopen(path, mode);

    if (!outFile)
        fail(path);

    return outFile;
}


// *************************************************************************
// FUNCTION: closeFile [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Close a file and check for write or close errors.
// -------------------------------------------------------------------------
// PARAMETERS:
//     file [FILE *]: stream to check and close
// -------------------------------------------------------------------------
// VARIABLES:
//     writeError [int]: saved stream error indicator before closing
// *************************************************************************
static void closeFile(FILE *file)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- File handling variables ---------
    int writeError;

    // ============= START ROUTINE HERE =============

    writeError = ferror(file);

    if ( (fclose(file)) || (writeError) )
        fail("file close/write");
}


// =========================================================
//    VALUE PARSING
// =========================================================

// *************************************************************************
// FUNCTION: trimWhitespace [char *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Remove leading and trailing whitespace from a string.
// -------------------------------------------------------------------------
// PARAMETERS:
//     inputString [char *]: modifiable string to trim in place
// -------------------------------------------------------------------------
// VARIABLES:
//     stringLength [size_t]: length of the string after leading whitespace
// *************************************************************************
static char *trimWhitespace(char *inputString)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- String handling variables ---------
    size_t stringLength;

    // ============= START ROUTINE HERE =============

    while (isspace((unsigned char)*inputString))
        inputString++;

    stringLength = strlen(inputString);

    while ( (stringLength) && (isspace((unsigned char)inputString[stringLength - 1])) )
        inputString[--stringLength] = 0;

    return inputString;
}


// *************************************************************************
// FUNCTION: parseDouble [int]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Parse a finite floating-point value and reject invalid trailing
//        characters.
// -------------------------------------------------------------------------
// PARAMETERS:
//     inputString [const char *]: text to parse as a finite floating-point
//        value
//     parsedNumber [double *]: destination for the parsed numeric value
// -------------------------------------------------------------------------
// VARIABLES:
//     parseEnd [char *]: first character not consumed by numeric conversion
// *************************************************************************
static int parseDouble(const char *inputString, double *parsedNumber)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- String handling variables ---------
    char *parseEnd;

    // ============= START ROUTINE HERE =============

    errno = 0;
    *parsedNumber = strtod(inputString, &parseEnd);

    if ( (parseEnd == inputString) || (errno) || (!isfinite(*parsedNumber)) )
        return 0;

    while (isspace((unsigned char)*parseEnd))
        parseEnd++;

    return !*parseEnd;
}


// *************************************************************************
// FUNCTION: parseInteger [int]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Parse a base-10 integer and reject invalid trailing characters.
// -------------------------------------------------------------------------
// PARAMETERS:
//     inputString [const char *]: text to parse as a base-10 integer
//     parsedInteger [long long *]: destination for the parsed integer value
// -------------------------------------------------------------------------
// VARIABLES:
//     parseEnd [char *]: first character not consumed by numeric conversion
// *************************************************************************
static int parseInteger(const char *inputString, long long *parsedInteger)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- String handling variables ---------
    char *parseEnd;

    // ============= START ROUTINE HERE =============

    errno = 0;
    *parsedInteger = strtoll(inputString, &parseEnd, 10);

    if ( (parseEnd == inputString) || (errno) )
        return 0;

    while (isspace((unsigned char)*parseEnd))
        parseEnd++;

    return !*parseEnd;
}


// =========================================================
//    RUNTIME CONFIGURATION ACCESS
// =========================================================

// *************************************************************************
// FUNCTION: get [const char *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Look up the stored runtime configuration value for a recognized key.
// -------------------------------------------------------------------------
// PARAMETERS:
//     key [const char *]: recognized runtime configuration key
// -------------------------------------------------------------------------
// VARIABLES:
//     ii [size_t]: looping index
// *************************************************************************
static const char *get(const char *key)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Indexing and flag variables ---------
    size_t ii;

    // ============= START ROUTINE HERE =============

    for (ii = 0; ii < sizeof knownKeys / sizeof *knownKeys; ii++)  // ii: scan recognized runtime configuration keys
        if (!strcmp(key, knownKeys[ii]))
            return values[ii];

    return NULL;
}


// *************************************************************************
// FUNCTION: requiredNumber [double]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Read a required numeric runtime value, terminating if missing or
//        invalid.
// -------------------------------------------------------------------------
// PARAMETERS:
//     key [const char *]: required runtime configuration key
// -------------------------------------------------------------------------
// VARIABLES:
//     numericValue [double]: parsed numeric runtime value
//     configValue [const char *]: stored text of the requested runtime value
// *************************************************************************
static double requiredNumber(const char *key)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Runtime configuration variables ---------
    double numericValue;
    const char *configValue;

    // ============= START ROUTINE HERE =============

    configValue = get(key);

    if ( (!configValue) || (!parseDouble(configValue, &numericValue)) )
        fail(key);

    return numericValue;
}


// *************************************************************************
// FUNCTION: flag [int]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Read a required runtime flag and enforce a value of zero or one.
// -------------------------------------------------------------------------
// PARAMETERS:
//     key [const char *]: runtime key whose value must be zero or one
// -------------------------------------------------------------------------
// VARIABLES:
//     flagValue [double]: numeric value of the required runtime flag
// *************************************************************************
static int flag(const char *key)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Indexing and flag variables ---------
    double flagValue;

    // ============= START ROUTINE HERE =============

    flagValue = requiredNumber(key);

    if ( (flagValue != 0) && (flagValue != 1) )
        fail(key);

    return (int)flagValue;
}


// =========================================================
//    FILE PATH AND RECORD HELPERS
// =========================================================

// *************************************************************************
// FUNCTION: pathFor [char *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Construct a path by concatenating its prefix, basename and suffix.
// -------------------------------------------------------------------------
// PARAMETERS:
//     prefix [const char *]: path prefix
//     base [const char *]: central basename or path component
//     suffix [const char *]: path suffix
// -------------------------------------------------------------------------
// VARIABLES:
//     pathLength [size_t]: allocated path length including terminating null
//     combinedPath [char *]: allocated concatenated file path
// *************************************************************************
static char *pathFor(const char *prefix, const char *base, const char *suffix)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- File path variables ---------
    size_t pathLength;
    char *combinedPath;

    // ============= START ROUTINE HERE =============

    pathLength = strlen(prefix) + strlen(base) + strlen(suffix) + 1;
    combinedPath = resize(NULL, pathLength);
    snprintf(combinedPath, pathLength, "%s%s%s", prefix, base, suffix);
    return combinedPath;
}


// *************************************************************************
// FUNCTION: readLine [int]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Read one complete physical line, accepting a final line without a
//        newline.
// -------------------------------------------------------------------------
// PARAMETERS:
//     inputFile [FILE *]: stream from which to read a physical record
//     inputLine [char *]: caller-provided buffer of maxStringLength + 2
//        characters
// -------------------------------------------------------------------------
// VARIABLES:
//     lineLength [size_t]: length of the physical input line read
//     nextCharacter [int]: character read beyond the line buffer at CRLF
//        boundary
// *************************************************************************
static int readLine(FILE *inputFile, char *inputLine)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- String handling variables ---------
    size_t lineLength;
    int nextCharacter;

    // ============= START ROUTINE HERE =============

    if (!fgets(inputLine, maxStringLength + 2, inputFile))
    {
        if (ferror(inputFile))
            fail("input read failure");

        return 0;
    }

    if (ferror(inputFile))
        fail("input read failure");

    lineLength = strlen(inputLine);

    if ( (lineLength) && (inputLine[lineLength - 1] == '\n') )
        return 1;

    if (lineLength > maxStringLength)
    {
        //  A maximum-length CRLF record may have its LF outside the buffer.
        if (inputLine[lineLength - 1] == '\r')
        {
            nextCharacter = fgetc(inputFile);

            if (nextCharacter == '\n')
                return 1;
        }

        fail("input line exceeds maxStringLength");
    }

    if (!feof(inputFile))
        fail("incomplete input line");

    return 1;
}


// *************************************************************************
// FUNCTION: appendReason [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Append a rejection reason without exceeding the fixed diagnostic
//        capacity.
// -------------------------------------------------------------------------
// PARAMETERS:
//     reason [char *]: destination rejection reason buffer
//     reasonSize [size_t *]: current stored length of rejection reason
//     truncated [int *]: pointer to diagnostic truncation flag
//     format [const char *]: printf-style reason format
//     ... [variadic]: values consumed by the format string
// -------------------------------------------------------------------------
// VARIABLES:
//     arguments [va_list]: variadic argument list for diagnostic formatting
//     written [int]: character count returned by diagnostic formatting
//     remaining [size_t]: space remaining in diagnostic buffer including null
//     notice [const char *]: diagnostic truncation notice text
//     noticeLength [size_t]: length of truncation notice
// *************************************************************************
static void appendReason(char *reason, size_t *reasonSize, int *truncated, const char *format, ...)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Formatted output variables ---------
    va_list arguments;

    // --- Diagnostic message variables ---------
    int written;
    size_t remaining;
    const char *notice;
    size_t noticeLength;

    // ============= START ROUTINE HERE =============

    if (*truncated)
        return;

    remaining = maxStringLength + 1 - *reasonSize;

    va_start(arguments, format);
    written = vsnprintf(reason + *reasonSize, remaining, format, arguments);
    va_end(arguments);

    if (written < 0)
        fail("rejection diagnostic formatting failure");

    if ((size_t)written >= remaining)
    {
        notice = "[DIAGNOSTIC MESSAGE TRUNCATED] ";
        noticeLength = strlen(notice);
        memmove(reason + noticeLength, reason, maxStringLength - noticeLength);
        memcpy(reason, notice, noticeLength);
        reason[maxStringLength] = 0;
        *reasonSize = maxStringLength;
        *truncated = 1;
    }
    else
        *reasonSize += (size_t)written;
}


// *************************************************************************
// FUNCTION: openScientificFile [FILE *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Mark the first attempted scientific output mutation before opening a
//        file.
// -------------------------------------------------------------------------
// PARAMETERS:
//     path [const char *]: path to a scientific output CSV
// -------------------------------------------------------------------------
// VARIABLES:
//     None
// *************************************************************************
static FILE *openScientificFile(const char *path)
{
    if (!touched)
    {
        touched = 1;
        reportLog("RUNNING/INCOMPLETE\n");
    }

    return openFile(path, "w");
}


// *************************************************************************
// FUNCTION: lineEnd [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Remove the line ending from an input record.
// -------------------------------------------------------------------------
// PARAMETERS:
//     inputLine [char *]: modifiable physical input record
// -------------------------------------------------------------------------
// VARIABLES:
//     None
// *************************************************************************
static void lineEnd(char *inputLine)
{
    inputLine[strcspn(inputLine, "\r\n")] = 0;
}


// =========================================================
//    CSV FIELD PARSING AND OUTPUT
// =========================================================

/* CSV fields support quoted commas and doubled quotes; upstream records are single physical lines. */
// *************************************************************************
// FUNCTION: parseCSVfields [char **]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Split a CSV record into fields, handling quoted values and malformed
//        records.
// -------------------------------------------------------------------------
// PARAMETERS:
//     recordCursor [const char *]: cursor into null-terminated CSV record text
//     fieldCount [size_t *]: destination for parsed field count
// -------------------------------------------------------------------------
// VARIABLES:
//     parsedFields [char **]: allocated array of parsed CSV field strings
//     fieldString [char *]: allocated current CSV field text
//     fieldLength [size_t]: number of characters stored in the current field
//     ii [size_t]: looping index
// *************************************************************************
static char **parseCSVfields(const char *recordCursor, size_t *fieldCount)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- CSV field variables ---------
    char **parsedFields;
    char *fieldString;
    size_t fieldLength;

    // --- Indexing and flag variables ---------
    size_t ii;

    // ============= START ROUTINE HERE =============

    // =============== INITIALIZATION VALUES ===============

    parsedFields = NULL;
    *fieldCount = 0;

    for (;;)
    {
        fieldString = resize(NULL, strlen(recordCursor) + 1);
        fieldLength = 0;

        if (*recordCursor == '"')
        {
            recordCursor++;

            for (;;)
            {
                if (!*recordCursor)
                {
                    free(fieldString);
                    goto bad;
                }

                if (*recordCursor == '"')
                {
                    recordCursor++;

                    if (*recordCursor != '"')
                        break;
                }

                fieldString[fieldLength++] = *recordCursor++;
            }

            if ( (*recordCursor) && (*recordCursor != ',') )
            {
                free(fieldString);
                goto bad;
            }
        }
        else
        {
            while ( (*recordCursor) && (*recordCursor != ',') )
            {
                if (*recordCursor == '"')
                {
                    free(fieldString);
                    goto bad;
                }

                fieldString[fieldLength++] = *recordCursor++;
            }
        }

        fieldString[fieldLength] = 0;

        parsedFields = resize(parsedFields, (*fieldCount + 1) * sizeof *parsedFields);
        parsedFields[(*fieldCount)++] = fieldString;

        if (!*recordCursor)
            return parsedFields;

        recordCursor++;
    }

bad:
    for (ii = 0; ii < *fieldCount; ii++)  // ii: release each already-parsed field after failure
        free(parsedFields[ii]);

    free(parsedFields);
    *fieldCount = 0;
    return NULL;
}


// *************************************************************************
// FUNCTION: freeCSVfields [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Release the strings and array allocated by the CSV field parser.
// -------------------------------------------------------------------------
// PARAMETERS:
//     parsedFields [char **]: allocated array of parsed field strings
//     fieldCount [size_t]: number of parsed fields to release
// -------------------------------------------------------------------------
// VARIABLES:
//     ii [size_t]: looping index
// *************************************************************************
static void freeCSVfields(char **parsedFields, size_t fieldCount)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Indexing and flag variables ---------
    size_t ii;

    // ============= START ROUTINE HERE =============

    for (ii = 0; ii < fieldCount; ii++)  // ii: release each allocated field string
        free(parsedFields[ii]);

    free(parsedFields);
}


// *************************************************************************
// FUNCTION: quoteToCSV [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Write a quoted CSV field, escaping embedded quotation marks.
// -------------------------------------------------------------------------
// PARAMETERS:
//     outputFile [FILE *]: stream to receive quoted CSV field
//     fieldString [const char *]: null-terminated text of the field
// -------------------------------------------------------------------------
// VARIABLES:
//     None
// *************************************************************************
static void quoteToCSV(FILE *outputFile, const char *fieldString)
{
    fputc('"', outputFile);

    for (; *fieldString; fieldString++)
    {
        if (*fieldString == '"')
            fputc('"', outputFile);

        fputc(*fieldString, outputFile);
    }

    fputc('"', outputFile);
}


// *************************************************************************
// FUNCTION: findCSVcolumn [int]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Find a named CSV header column and return its index, or -1 if absent.
// -------------------------------------------------------------------------
// PARAMETERS:
//     header [char **]: array of parsed header field names
//     headerCount [size_t]: number of header fields
//     columnName [const char *]: name of requested column
// -------------------------------------------------------------------------
// VARIABLES:
//     ii [size_t]: looping index
// *************************************************************************
static int findCSVcolumn(char **header, size_t headerCount, const char *columnName)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Indexing and flag variables ---------
    size_t ii;

    // ============= START ROUTINE HERE =============

    for (ii = 0; ii < headerCount; ii++)  // ii: scan header field names for a match
        if (!strcmp(header[ii], columnName))
            return (int)ii;

    return -1;
}


// =========================================================
//    PHYSICAL COLUMN AND UNIT MAPPING
// =========================================================

// *************************************************************************
// FUNCTION: unitFactor [double]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Return the SI conversion factor for a unit of the requested dimension.
// -------------------------------------------------------------------------
// PARAMETERS:
//     unit [const char *]: unit string to find in the conversion table
//     dimension [int]: dimension code (0 mass, 1 time, 2 length)
// -------------------------------------------------------------------------
// VARIABLES:
//     units [const struct Unit[]]: lookup table of unit names, dimension
//        codes and SI conversion factors
//     ii [size_t]: looping index
// *************************************************************************
static double unitFactor(const char *unit, int dimension)
{
    struct Unit
    {
        // --- Unit table member variables ---------
        const char *name;
        int dimension;
        double factor;
    };

    // ============= VARIABLE DECLARATIONS =============
    // --- Unit conversion variables ---------
    static const struct Unit units[] = {{"Msun", 0, MSun}, {"kg", 0, 1},  {"g", 0, 0.001},      {"days", 1, 86400},
                                        {"s", 1, 1},       {"yr", 1, yr}, {"Myr", 1, 1e6 * yr}, {"kpc", 2, 1000 * pc},
                                        {"pc", 2, pc},     {"m", 2, 1},   {"km", 2, 1000}};

    // --- Indexing and flag variables ---------
    size_t ii;

    // ============= START ROUTINE HERE =============

    for (ii = 0; ii < sizeof units / sizeof *units; ii++)  // ii: scan unit conversion table
        if ( (units[ii].dimension == dimension) && (!strcmp(unit, units[ii].name)) )
            return units[ii].factor;

    return 0;
}


// =========================================================
//    SENSITIVITY CURVE INPUT
// =========================================================

// *************************************************************************
// FUNCTION: readASDcurve [asdCurve]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Read and validate a two-column sensitivity or background curve.
// -------------------------------------------------------------------------
// PARAMETERS:
//     path [const char *]: path of sensitivity or background curve CSV
// -------------------------------------------------------------------------
// VARIABLES:
//     curve [asdCurve]: curve arrays and sample count being constructed
//     frequency [double]: parsed curve sample frequency in Hz
//     spectralAmplitude [double]: parsed curve sample amplitude spectral
//        density
//     curveFile [FILE *]: sensitivity or background curve input stream
//     line [char[maxStringLength + 2]]: input curve physical line buffer
//     trimmedLine [char *]: curve line after whitespace removal
//     fieldCount [size_t]: number of fields parsed from the curve record
//     curveFields [char **]: allocated parsed sensitivity curve fields
// *************************************************************************
static asdCurve readASDcurve(const char *path)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Observation and sensitivity variables ---------
    asdCurve curve;
    double frequency;
    double spectralAmplitude;

    // --- File handling variables ---------
    FILE *curveFile;

    // --- String handling variables ---------
    char line[maxStringLength + 2];
    char *trimmedLine;

    // --- CSV field variables ---------
    size_t fieldCount;
    char **curveFields;

    // ============= START ROUTINE HERE =============

    // =============== INITIALIZATION VALUES ===============

    curve = (asdCurve){0};
    curveFile = openFile(path, "r");

    while (readLine(curveFile, line))
    {
        trimmedLine = trimWhitespace(line);

        if ( (!*trimmedLine) || (*trimmedLine == '#') )
            continue;

        curveFields = parseCSVfields(trimmedLine, &fieldCount);

        if ( (fieldCount != 2) || (!parseDouble(curveFields[0], &frequency)) || (!parseDouble(curveFields[1], &spectralAmplitude)) || (frequency <= 0) || (spectralAmplitude <= 0) || ((curve.nDAT) && (frequency <= curve.freq[curve.nDAT - 1])) )
            fail("invalid sensitivity/background curve");

        curve.freq = resize(curve.freq, (curve.nDAT + 1) * sizeof(double));
        curve.spectralAmplitude = resize(curve.spectralAmplitude, (curve.nDAT + 1) * sizeof(double));

        curve.freq[curve.nDAT] = frequency;
        curve.spectralAmplitude[curve.nDAT++] = spectralAmplitude;
        freeCSVfields(curveFields, fieldCount);
    }

    if (!feof(curveFile))
        fail("curve read failure");

    closeFile(curveFile);

    if (curve.nDAT < 2)
        fail("curve needs two points");

    return curve;
}


// =========================================================
//    LISA SENSITIVITY AND GALACTIC BACKGROUND
// =========================================================

// *************************************************************************
// FUNCTION: GetSensitivity [double]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Evaluate instrumental sensitivity and the selected Galactic
//        background at the requested GW frequency.
// -------------------------------------------------------------------------
// PARAMETERS:
//     wdFLAG [int]: Galactic background mode (0 none, 1 CR, 2 HLRK, 3 HB)
//     fgw [double]: evaluation GW frequency in Hz
//     fL [double[]]: instrumental frequency samples
//     hfL [double[]]: instrumental amplitude spectral density samples
//     fHB [double[]]: background frequency samples
//     hfHB [double[]]: background amplitude spectral density samples
//     nCURVE [int]: number of instrumental samples
//     nHBCURVE [int]: number of background samples
//     Tyr [int]: observation duration in years
// -------------------------------------------------------------------------
// VARIABLES:
//     jj [int]: looping index
//     m [double]: log-log interpolation slope
//     b [double]: log-log interpolation intercept
//     hfi [double]: combined amplitude spectral density returned by the
//        routine
//     hfiL [double]: interpolated instrumental amplitude spectral density
//     hfiHB [double]: interpolated or fitted Galactic background amplitude
//        spectral density
//     Sc [double]: Galactic confusion noise power spectral density
//     Ab [double]: normalization coefficient of the Cornish Robson fit
//     aCR [double]: power-law exponent in the fit exponential
//     bCR [double]: coefficient of the sinusoidal exponential term
//     kCR [double]: frequency coefficient inside the sinusoidal term
//     gCR [double]: steepness coefficient of the hyperbolic-tangent cutoff
//     fk [double]: knee frequency of the confusion background fit
//     Tmp1 [double]: frequency power-law and cutoff product in the fit
//     Tmp2 [double]: exponential contribution to the fit
// *************************************************************************
double GetSensitivity(int wdFLAG, double fgw, double fL[], double hfL[], double fHB[], double hfHB[],
                      int nCURVE, int nHBCURVE, int Tyr)
{
    // =============== VARIABLES ===============
    // --- Indexing and flag variables ---------
    int jj;

    // --- Interpolation variables ---------
    double m;
    double b;
    double hfi;
    double hfiL;
    double hfiHB;

    // --- Cornish Robson background fit variables ---------
    double Sc;
    double Ab;
    double aCR;
    double bCR;
    double kCR;
    double gCR;
    double fk;
    double Tmp1;
    double Tmp2;

    // =============== INITIALIZATION VALUES ===============

    hfi = NAN;
    hfiL = NAN;     // interpolated spectral amplitude values

    aCR = 0;
    bCR = 0;
    kCR = 0;
    gCR = 0;
    fk = 0;  // Cornish Robson wd noise fit parameters

    // =============== START ROUTINE HERE ===============

    // -----------------------------------------------------------------------
    //  --------- COMPUTE THE LISA CURVE VALUE FOR SNR ESTIMATE --------------

    //  look for frequency of interest in LISA curve
    if ( (fgw > fL[0]) && (fgw < fL[nCURVE-1]) )  // make sure the src is in the band covered by the sensitivity curve
    {
        jj = 0;
        while (fL[jj] <= fgw) jj++;  // jj locates bracketing instrumental curve samples

        //  straight line fit on log-log graph

        m = (log10(hfL[jj]/hfL[jj-1]))/(log10(fL[jj]/fL[jj-1])); //  Slope btwn LISA pts
        b = log10(hfL[jj]) - m*log10(fL[jj]);    //  Intercept for fit btwn LISA pts

        hfiL = pow(10.0,m*log10(fgw) + b);         //  Interpolated LISA value

        hfi = hfiL;    //  set value we use to LISA value, in case there is no WD contribution
    }

    // -----------------------------------------------------------------------
    //  --------- WHITE DWARF BACKGROUND VALUE FOR SNR ESTIMATE --------------
    //     WD FLAG -->  0 = NO WD;   1 = Cornish Robson;    2 = HLRK;    3 = Hils Bender

    if (wdFLAG == 1)
    {
        //  --- Cornish Robson Galactic Background ---
        Ab = 1.80e-44;

        if (Tyr == 1)
        {
            // --- 1 year parameters ---
            aCR = 0.171;
            bCR = 292.0;
            kCR = 1020.0;
            gCR = 1680.0;
            fk = 0.00215;
        }

        if (Tyr == 2)
        {
            // --- 2 year parameters ---
            aCR = 0.165;
            bCR = 299.0;
            kCR = 611.0;
            gCR = 1340.0;
            fk = 0.00173;
        }

        if (Tyr == 4)
        {
            // --- 4 year parameters ---
            aCR = 0.138;
            bCR = -221.0;
            kCR = 521.0;
            gCR = 1680.0;
            fk = 0.00113;
        }

        if ( (Tyr != 1) && (Tyr != 2) && (Tyr !=4) )
            return NAN;

        // --- Eq.3  in arxiv/1703.09858
        Tmp1 = pow(fgw,-7.0/3.0)*(1.0 + tanh(gCR*(fk - fgw)));
        Tmp2 = exp(-1.0*pow(fgw,aCR) + bCR*fgw*sin(kCR*fgw));
        Sc = Ab*Tmp1*Tmp2;

        hfiHB = sqrt(Sc);
        hfi = sqrt(hfiL*hfiL + hfiHB*hfiHB);   //  compute reference value from LISA + WD
    }

    if ( (wdFLAG == 2) || (wdFLAG == 3) )
    {
        //  look for frequency of interest in wd curve
        if ( (fgw > fHB[0]) &&  (fgw < fHB[nHBCURVE-1]) )
        {
            jj = 0;
            while (fHB[jj] <= fgw) jj++;  // jj locates bracketing background curve samples

            //  straight line fit on log-log graph

            m = (log10(hfHB[jj]/hfHB[jj-1]))/(log10(fHB[jj]/fHB[jj-1])); //  Slope btwn bkgnd pts
            b = log10(hfHB[jj]) - m*log10(fHB[jj]);    //  Intercept for fit btwn bkgnd pts

            hfiHB = pow(10.0,m*log10(fgw) + b);         //  Interpolated LISA value

            hfi = sqrt(hfiL*hfiL + hfiHB*hfiHB);   //  compute reference value from LISA + WD
        }
    }

    return hfi;   // return estimated value of LISA sensitivity curve at requested frequency
}


// =========================================================
//    GW OUTPUT SCHEMA AND SOURCE CALCULATION
// =========================================================

/* GW badBinary: preserve valid derived values; unavailable values are NaN, flags blank. */
// *************************************************************************
// FUNCTION: calculate [const char *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Calculate the binary GW properties, signal-to-noise ratio and
//        resolution/chirp classification; return a rejection reason on
//        failure.
// -------------------------------------------------------------------------
// PARAMETERS:
//     physicalValues [double *]: array of validated physical values,
//        including masses, period and distance in SI
//     Tobs [double]: observation duration in seconds
//     alpha [double]: frequency-bin fraction used to identify chirping
//     threshold [double]: SNR threshold for resolution
//     backgroundMode [int]: Galactic background mode
//     observationYears [int]: observation duration in whole years
//     lisaCurve [asdCurve]: instrumental sensitivity curve
//     confusionForegroundCurve [asdCurve]: optional tabulated background curve
//     gwResult [gwData *]: destination for derived values and
//        classification flags
// -------------------------------------------------------------------------
// VARIABLES:
//     m1 [double]: first component mass in geometric metres
//     m2 [double]: second component mass in geometric metres
//     mc [double]: binary chirp mass in geometric metres
//     fgw [double]: initial GW frequency in Hz
//     ho [double]: dimensionless GW scaling amplitude
//     hfSRC [double]: source amplitude spectral density for the observation
//     fdot [double]: initial GW frequency derivative in Hz/s
//     fEnd [double]: GW frequency at end of observation in Hz
//     snr [double]: computed signal-to-noise ratio
//     kappa [double]: coefficient relating frequency to inspiral evolution
//        time
//     evolutionTerm [double]: frequency evolution expression before inversion
//     ii [int]: looping index
//     kk [int]: looping index
//     frequencyChirps [int]: flag indicating the source drifts by at least
//        the configured bin fraction
//     noiseAmplitude [double]: noise amplitude spectral density at the
//        evaluation frequency
//     sumSNR [double]: accumulated squared SNR over frequency steps
//     fNow [double]: current frequency of the chirp integration
//     dFreq [double]: frequency step size in Hz
//     tFreq [double]: evolution time across the current frequency step in
//        seconds
//     hoFreq [double]: dimensionless scaling amplitude at the current
//        frequency
// *************************************************************************
static const char *calculate(double *physicalValues, double Tobs, double alpha, double threshold, int backgroundMode, int observationYears, asdCurve lisaCurve,
                             asdCurve confusionForegroundCurve, gwData *gwResult)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Binary parameter variables ---------
    double m1;
    double m2;
    double mc;

    // --- GW parameter variables ---------
    double fgw;
    double ho;
    double hfSRC;
    double fdot;
    double fEnd;
    double snr;

    // --- GW evolution variables ---------
    double kappa;
    double evolutionTerm;

    // --- Indexing and flag variables ---------
    int ii;
    int kk;
    int frequencyChirps;

    // --- Observation and sensitivity variables ---------
    double noiseAmplitude;

    // --- Chirp integration variables ---------
    double sumSNR;
    double fNow;
    double dFreq;
    double tFreq;
    double hoFreq;

    // ============= START ROUTINE HERE =============

    // =============== INITIALIZATION VALUES ===============

    for (ii = 0; ii < 12; ii++)  // ii: initialize all derived values to NaN
        gwResult->gwValues[ii] = NAN;

    // Initialize classification flags to undefined for rejected records
    gwResult->resolved = gwResult->chirping = -1;

    gwResult->gwValues[0] = physicalValues[0] / MSun;
    gwResult->gwValues[1] = physicalValues[1] / MSun;
    gwResult->gwValues[2] = physicalValues[2];
    gwResult->gwValues[3] = physicalValues[3] / pc;

    m1 = physicalValues[0] * (G / (C * C));
    m2 = physicalValues[1] * (G / (C * C)); // geometric masses in metres
    mc = pow(m1 * m2, 3.0 / 5.0) / pow(m1 + m2, 1.0 / 5.0);

    fgw = 2.0 / physicalValues[2]; // GW frequency in Hz, CIRCULAR ORBITS

    // Require finite positive geometric masses, chirp mass and GW frequency
    // before accepting the derived mass and proceeding with GW calculations
    if ( (!isfinite(mc)) || (mc <= 0) || (!isfinite(fgw)) || (fgw <= 0) || (!isfinite(m1)) || (!isfinite(m2)) || (m1 <= 0) || (m2 <= 0) )
        return "invalid geometric mass or frequency";  // bad binary, reject

    gwResult->gwValues[4] = mc * C * C / (G * MSun);
    gwResult->gwValues[7] = fgw;

    ho = 4.0 * (mc / physicalValues[3]) * pow(PI * fgw * mc / C, 2.0 / 3.0); // scaling amplitude
    hfSRC = sqrt(Tobs) * ho;                                    // spectral amplitude of the source
    fdot = (96.0 / 5.0) * fgw * pow(PI * fgw * mc / C, 8.0 / 3.0) / (mc / C);

    // These guards serve two distinct purposes: numerical validation and
    // preservation of successfully calculated scientific data when a binary
    // fails validation.
    // Retain each numerically valid GW quantity independently
    // so partial results are available for rejected binaries.
    if ( (isfinite(ho)) && (ho >= 0) )
        gwResult->gwValues[9] = ho;      // store value if valid

    if ( (isfinite(hfSRC)) && (hfSRC >= 0) )
        gwResult->gwValues[10] = hfSRC;  // store value if valid

    if ( (isfinite(fdot)) && (fdot >= 0) )
        gwResult->gwValues[8] = fdot;   // store value if valid

    // Reject binary if any required GW quantity remains undefined.
    if ( (!isfinite(gwResult->gwValues[8])) || (!isfinite(gwResult->gwValues[9])) || (!isfinite(gwResult->gwValues[10])) )
        return "invalid strain, spectral amplitude or fdot";  // bad binary, reject

    kappa = (5.0 / 256.0) * pow(mc / C, -5.0 / 3.0) * pow(PI, -8.0 / 3.0); // s^-5/3

    evolutionTerm = pow(fgw, -8.0 / 3.0) - Tobs / kappa;                            // s^8/3

    // Require a valid inspiral evolution domain for the observation duration
    // (nonpositive evolution term can indicate merger during observation)
    if ( (!isfinite(kappa)) || (kappa <= 0) || (!isfinite(evolutionTerm)) || (evolutionTerm <= 0) )
        return "frequency evolution domain (possible merger during observation)";  // bad binary, reject

    fEnd = pow(evolutionTerm, -3.0 / 8.0);

    // Require a finite final GW frequency not below the initial frequency
    if ( (!isfinite(fEnd)) || (fEnd < fgw) )
        return "invalid fEnd";  // bad binary, reject

    gwResult->gwValues[5] = fEnd;
    gwResult->gwValues[6] = fEnd - fgw;

    // Test whether evolution spans at least the specified fraction of a bin
    frequencyChirps = (fEnd - fgw) >= alpha / Tobs;

    // Default to zero SNR for sources outside the instrumental frequency range
    snr = 0;

    // Compute SNR only for sources initially within the tabulated LISA band
    if ( (fgw >= lisaCurve.freq[0]) && (fgw <= lisaCurve.freq[lisaCurve.nDAT - 1]) )
    {
        // Choose monochromatic calculation or frequency-stepped chirp integration
        if (!frequencyChirps)
        {
            // noiseAmplitude: noise amplitude spectral density at initial frequency
            noiseAmplitude = GetSensitivity(backgroundMode, fgw, lisaCurve.freq, lisaCurve.spectralAmplitude, confusionForegroundCurve.freq, confusionForegroundCurve.spectralAmplitude, lisaCurve.nDAT, confusionForegroundCurve.nDAT, observationYears);

            // Require finite positive noise ASD before dividing source ASD by noise ASD
            if ( (!isfinite(noiseAmplitude)) || (noiseAmplitude <= 0) )
                return "invalid sensitivity";  // bad binary, reject

            snr = hfSRC / noiseAmplitude;
        }
        else
        {
            sumSNR = 0;
            fNow = fgw;
            dFreq = (fEnd - fgw) / 100.0;

            for (kk = 0; kk < 100; kk++)  // kk: iterate 100 chirp integration steps
            {
                tFreq = kappa * (pow(fNow, -8.0 / 3.0) -
                                        pow(fNow + dFreq, -8.0 / 3.0)); // evolution time across frequency step (s)

                hoFreq = 4.0 * (mc / physicalValues[3]) * pow(PI * fNow * mc / C, 2.0 / 3.0); // scaling amplitude at current frequency
                // noiseAmplitude: noise amplitude spectral density at current integration frequency
                noiseAmplitude = GetSensitivity(backgroundMode, fNow, lisaCurve.freq, lisaCurve.spectralAmplitude, confusionForegroundCurve.freq, confusionForegroundCurve.spectralAmplitude, lisaCurve.nDAT, confusionForegroundCurve.nDAT, observationYears);

                // Require finite positive noise ASD, finite nonnegative evolution time
                // and finite source amplitude before accumulating this SNR contribution
                if ( (!isfinite(noiseAmplitude)) || (noiseAmplitude <= 0) || (!isfinite(tFreq)) || (tFreq < 0) || (!isfinite(hoFreq)) )
                    return "invalid chirp integration operand";  // bad binary, reject

                sumSNR += (hoFreq * hoFreq) * tFreq / (noiseAmplitude * noiseAmplitude);

                fNow += dFreq;
            }

            snr = sqrt(sumSNR);
        }
    }

    // Require finite nonnegative SNR before classifying source
    if ( (!isfinite(snr)) || (snr < 0) )
        return "invalid SNR";  // bad binary, reject

    gwResult->gwValues[11] = snr;
    gwResult->resolved = snr > threshold;
    gwResult->chirping = ( (gwResult->resolved) && (frequencyChirps) );
    return NULL;
}


// =========================================================
//    GW RECORD OUTPUT
// =========================================================

// *************************************************************************
// FUNCTION: writeGW [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Write a GW record and its optional rejection reason to a CSV file.
// -------------------------------------------------------------------------
// PARAMETERS:
//     outputFile [FILE *]: destination GW CSV stream
//     binaryId [long long]: binary identifier
//     galaxyComponent [const char *]: galaxy component field
//     stellarType1 [long long]: first COSMIC stellar type
//     stellarType2 [long long]: second COSMIC stellar type
//     gwResult [gwData *]: derived GW record and classification flags
//     reason [const char *]: optional rejection reason or null
// -------------------------------------------------------------------------
// VARIABLES:
//     ii [int]: looping index
// *************************************************************************
static void writeGW(FILE *outputFile, long long binaryId, const char *galaxyComponent, long long stellarType1, long long stellarType2, gwData *gwResult, const char *reason)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Indexing and flag variables ---------
    int ii;

    // ============= START ROUTINE HERE =============

    fprintf(outputFile, "%lld,", binaryId);
    quoteToCSV(outputFile, galaxyComponent);
    fprintf(outputFile, ",%lld,%lld", stellarType1, stellarType2);

    for (ii = 0; ii < 12; ii++)  // ii: write each derived GW numeric field
        fprintf(outputFile, "," gwFormat, gwResult->gwValues[ii]);

    if (gwResult->resolved < 0)
        fputs(",,", outputFile);
    else
        fprintf(outputFile, ",%d,%d", gwResult->resolved, gwResult->chirping);

    if (reason)
    {
        fputc(',', outputFile);
        quoteToCSV(outputFile, reason);
    }

    fputc('\n', outputFile);

    if (ferror(outputFile))
        fail("GW write");
}


// =========================================================
//    STELLAR POPULATION CLASSIFICATION
// =========================================================

// *************************************************************************
// FUNCTION: wdType [int]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Test whether a stellar type code represents a white dwarf.
// -------------------------------------------------------------------------
// PARAMETERS:
//     stellarType [long long]: COSMIC stellar type code to test
// -------------------------------------------------------------------------
// VARIABLES:
//     None
// *************************************************************************
static int wdType(long long stellarType)
{
    return ( (stellarType >= 10) && (stellarType <= 12) );
}


// *************************************************************************
// FUNCTION: populations [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Classify a binary into the applicable stellar population groups.
// -------------------------------------------------------------------------
// PARAMETERS:
//     stellarType1 [long long]: first COSMIC stellar type code
//     stellarType2 [long long]: second COSMIC stellar type code
//     populationFlags [int *]: destination array of 12 population
//        membership flags
// -------------------------------------------------------------------------
// VARIABLES:
//     firstIsWhiteDwarf [int]: flag indicating star 1 has a white dwarf
//        type code
//     secondIsWhiteDwarf [int]: flag indicating star 2 has a white dwarf
//        type code
// *************************************************************************
static void populations(long long stellarType1, long long stellarType2, int *populationFlags)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- Indexing and flag variables ---------
    int firstIsWhiteDwarf;
    int secondIsWhiteDwarf;

    // ============= START ROUTINE HERE =============

    firstIsWhiteDwarf = wdType(stellarType1);
    secondIsWhiteDwarf = wdType(stellarType2);

    populationFlags[0] = ( (firstIsWhiteDwarf) && (secondIsWhiteDwarf) );
    populationFlags[1] = ( (stellarType1 == 10) && (stellarType2 == 10) );
    populationFlags[2] = ( ((stellarType1 == 10) && (stellarType2 == 11)) || ((stellarType1 == 11) && (stellarType2 == 10)) );
    populationFlags[3] = ( (stellarType1 == 11) && (stellarType2 == 11) );
    populationFlags[4] = ( (populationFlags[0]) && ((stellarType1 == 12) || (stellarType2 == 12)) );

    populationFlags[5] = ( (stellarType1 == 13) || (stellarType2 == 13) );
    populationFlags[6] = ( (stellarType1 == 14) || (stellarType2 == 14) );

    populationFlags[7] = ( ((stellarType1 == 13) && (secondIsWhiteDwarf)) || ((stellarType2 == 13) && (firstIsWhiteDwarf)) );
    populationFlags[8] = ( (stellarType1 == 13) && (stellarType2 == 13) );
    populationFlags[9] = ( ((stellarType1 == 14) && (secondIsWhiteDwarf)) || ((stellarType2 == 14) && (firstIsWhiteDwarf)) );
    populationFlags[10] = ( ((stellarType1 == 14) && (stellarType2 == 13)) || ((stellarType1 == 13) && (stellarType2 == 14)) );
    populationFlags[11] = ( (stellarType1 == 14) && (stellarType2 == 14) );
}


// =========================================================
//    OUTPUT PATHS AND RUN LOG INITIALIZATION
// =========================================================

// *************************************************************************
// FUNCTION: outputPath [char *]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Construct the GX or GW output CSV path for a named selection.
// -------------------------------------------------------------------------
// PARAMETERS:
//     galaxyBasename [const char *]: bare galaxy identifier
//     outputKind [int]: output family index (0 GX, 1 GW)
//     suffix [const char *]: selection or rejection suffix
// -------------------------------------------------------------------------
// VARIABLES:
//     pathStem [char *]: output path prefix and galaxy basename
//     csvPath [char *]: constructed CSV file path
// *************************************************************************
static char *outputPath(const char *galaxyBasename, int outputKind, const char *suffix)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- File path variables ---------
    char *pathStem;
    char *csvPath;

    // ============= START ROUTINE HERE =============

    pathStem = pathFor(outputKind ? "../csv/GW_" : "../csv/gx_", galaxyBasename, "_");
    csvPath = pathFor(pathStem, suffix, ".csv");
    free(pathStem);
    return csvPath;
}


// *************************************************************************
// FUNCTION: startLogs [void]
// -------------------------------------------------------------------------
// DESCRIPTION:
//     Open one exclusive timestamped attempt log and report the initial run
//        status.
// -------------------------------------------------------------------------
// PARAMETERS:
//     galaxyBasename [const char *]: bare galaxy identifier for log filename
// -------------------------------------------------------------------------
// VARIABLES:
//     logPathStem [char *]: prefix of the timestamped attempt log path
//     logPath [char *]: candidate attempt log path
//     runTime [time_t]: current time for naming the attempt log
//     localRunTime [struct tm *]: local calendar representation of the run
//        time
//     timeStamp [char[80]]: formatted local run timestamp
//     formattedLength [int]: length returned by log filename formatting
//     logSuffix [char[120]]: timestamp and optional collision suffix for
//        the log path
//     stampCursor [char *]: cursor used to lowercase timestamp characters
//     selectedSuffix [int]: candidate log suffix number for exclusive creation
// *************************************************************************
static void startLogs(const char *galaxyBasename)
{
    // ============= VARIABLE DECLARATIONS =============
    // --- File path variables ---------
    char *logPathStem;
    char *logPath;

    // --- Run timing variables ---------
    time_t runTime;
    struct tm *localRunTime;

    // --- String handling variables ---------
    char timeStamp[80];
    int formattedLength;
    char logSuffix[120];
    char *stampCursor;

    // --- Indexing and flag variables ---------
    int selectedSuffix;

    // ============= START ROUTINE HERE =============

    runTime = time(NULL);

    if (runTime == (time_t)-1)
        fail("cannot obtain run time");

    localRunTime = localtime(&runTime);

    if (!localRunTime)
        fail("cannot obtain local run time");

    if (!strftime(timeStamp, sizeof timeStamp, "_%Y_%m_%d_%I%M%p", localRunTime))
        fail("cannot format run timestamp");

    for (stampCursor = timeStamp; *stampCursor; stampCursor++)  // stampCursor: cursor used to lowercase timestamp characters
        *stampCursor = (char)tolower((unsigned char)*stampCursor);

    logPathStem = pathFor("../errLogs/gx_", galaxyBasename, "_runtimeData");

    for (selectedSuffix = 1; selectedSuffix <= 99; selectedSuffix++)  // selectedSuffix: candidate log suffix number for exclusive creation
    {
        if (selectedSuffix == 1)
            formattedLength = snprintf(logSuffix, sizeof logSuffix, "%s.log", timeStamp);
        else
            formattedLength = snprintf(logSuffix, sizeof logSuffix, "%s_%02d.log", timeStamp, selectedSuffix);

        if ( (formattedLength < 0) || ((size_t)formattedLength >= sizeof logSuffix) )
            fail("cannot format log filename");

        logPath = pathFor(logPathStem, logSuffix, "");
        logFile = fopen(logPath, "wx");
        free(logPath);

        if (logFile)
            break;
    }

    free(logPathStem);

    if (!logFile)
    {
        report("Log creation failed: directory ../errLogs/ basename %s timestamp %s; 99 attempts. Possible causes: existing files, missing directory, permissions or storage failure.\n", galaxyBasename, timeStamp);
        fail("attempt log creation");
    }

    reportLog("# CODE: gxProcess_COSMIC (COSMIC 4.3.4)\n#\n# Galaxy Input File: gx_%s_full.csv\n#\n", galaxyBasename);
    reportLog("RUNNING/UNTOUCHED\nCOSMIC target 4.3.4; start %s\n", timeStamp);
    reportLog("Log suffix=%d; failed creation attempts=%d\n", selectedSuffix, selectedSuffix - 1);
}
