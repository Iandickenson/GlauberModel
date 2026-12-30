_A Glauber Monte Carlo code for the simulation of relativistic heavy-ion collisions._

# Overview
The GlauberEvent class contains the information about the nucleus relevant to the collision—the mass number, nucleon-nucleon cross section (corresponding to a center-of-mass energy), and skin depth—and is instantiated at a singular collision event. Batches of collisions are simulated event-by-event, and the Glauber quantities (impact parameter, ncoll, npart) can be written as histograms or trees.

The simulation generates multiplicity distributions using a Negative Binomial Distribution (NBD) parametrization, which are then fitted to experimental data by scanning over NBD parameters `k` (width) and `μ` (mean), optionally with a third "hardness" parameter `x` that interpolates between participant (`x = 0`) and binary collision (`x = 1`) scaling.

# Prerequisites

- **CERN ROOT** (with math, hist, tree, graf, and RooFit libraries)
- A C++ compiler (g++, clang++)
- Bash shell
- CMake ≥ 3.10

# Building

```bash
mkdir -p build && cd build
cmake ..
make -j$(nproc)
```

This produces three executables in `build/`:

| Executable | Purpose |
|---|---|
| `run_glauber_simulation` | Generate Glauber collision events |
| `run_data_fitting` | Standard (k, μ) fit to experimental data |
| `run_hardness_data_fitting` | Hardness-scan fit (k, μ, x) |

# Quick Start

Run from the project root:

```bash
cd scripts
./runGlauberSimulation.sh          # generate events
./runDataFitting.sh                # standard fit
./runHardnessDataFitting.sh        # hardness scan
```

Each script prompts for an output filename. The compiled binaries accept arguments directly:

```bash
./build/run_glauber_simulation 10000 197 0.535 30.39 "events.root" "hprop"
./build/run_data_fitting 10000 197 0.535 30.39 "fit.root" "hprop" 50 15 20 1 16 0.58 0.65
```

Arguments: `N A a sigmaNN filename option [additional grid params]`

# Project Structure

```
├── inc/GlauberEvent.h          # Core GlauberEvent class header
├── src/
│   ├── GlauberEvent.cxx        # GlauberEvent implementation
│   ├── RunGlauberSimulation.cxx  # Standalone event generator
│   ├── RunDataFitting.cxx      # Standard (k, μ) fit to data
│   └── RunHardnessDataFitting.cxx # Hardness-scan fit (k, μ, x)
├── macros/
│   ├── HardnessFit.cxx         # Plots optimal μ vs. hardness from scan files
│   └── StandardizedPole.cxx    # Visualization: data vs. simulation with residuals
├── scripts/
│   ├── runGlauberSimulation.sh # Batch event generator wrapper
│   ├── runDataFitting.sh       # Standard fit wrapper
│   └── runHardnessDataFitting.sh # Hardness-scan wrapper
├── data/                       # Experimental multiplicity ROOT files
├── hardnessScan/               # Output from hardness parameter scans
└── simulations/                # Output from standalone simulation runs
```

# Configuration

### Nucleus parameters (constant across all fits)
| Parameter | Symbol | Value | Description |
|-----------|--------|-------|-------------|
| Mass number | A | 197 | Gold nucleus (Au) |
| Skin depth | a | 0.535 fm | Woods-Saxon distribution parameter |

### Nucleon-nucleon cross section (`sigmaNN`)
Set `sigmaNN` in the script corresponding to your center-of-mass energy. Values are:

| √s_NN (GeV) | sigmaNN (mb) |
|-------------|-------------|
| 3.0 | 28.1 |
| 7.2 | 30.39 |
| 9.2 | 30.83 |
| 11.5 | 31.1 |
| 13.7 | 31.39 |

In `scripts/runDataFitting.sh` and `scripts/runHardnessDataFitting.sh`, uncomment the line for your desired energy:

```bash
# sigmaNN=28.1 # 3.0 GeV
# sigmaNN=30.83 # 9.2 GeV
sigmaNN=30.39 # 7.2 GeV   <-- active
# sigmaNN=31.1 # 11.5 GeV
# sigmaNN=31.39 # 13.7 GeV
```

### Energy / data selection
Inside the source files, a `#define` at the top selects which experimental data file and histogram to use:

**`src/RunDataFitting.cxx`:**
```cpp
//#define _THREEGEV_
#define _SEVENTWOGEV_          // active
//#define _SEVENTWOGEVMINBIAS_
//#define _NINETWOGEV_
//#define _ELEVENFIVEGEV_
//#define _THIRTEENSEVENGEV_
```

**`src/RunHardnessDataFitting.cxx`:**
```cpp
//#define _THREEGEV_
//#define _NINETWOGEV_
#define _ELEVENFIVEGEVMB_      // minimum-bias data (active)
//#define _ELEVENFIVEGEVYBS_   // yellow beam sync data
//#define _THIRTEENSEVENGEV_
```

### Fit grid parameters
Tune the scan range and resolution in the shell scripts:

```bash
# In runDataFitting.sh or runHardnessDataFitting.sh:
N=10000                  # Number of Glauber events to simulate
normStartBin=50           # First bin included in normalization/fit
pointsK=15                # Number of k values to scan
pointsMu=20               # Number of μ values to scan
kMin=1                    # Minimum k value
kMax=16                   # Maximum k value
muMin=0.58                # Minimum μ value
muMax=0.65                # Maximum μ value
```

For the hardness scan (`RunHardnessDataFitting`), additional parameters control the x (hardness) grid:
```bash
pointsX=10                # Number of x values to scan
xMin=0                    # Minimum hardness (pure participant scaling)
xMax=1                    # Maximum hardness (pure binary collision scaling)
```

# Running the Pipeline

## Option 1: End-to-end fitting (recommended)

Use the provided bash scripts, which run the simulation and fitting in one step:

### Standard fit (2-parameter: k, μ)
```bash
cd scripts
./runDataFitting.sh
# Enter output filename when prompted, e.g.: fit_output.root
```

This will:
1. Simulate `N` Glauber events
2. Generate multiplicity histograms for each `(k, μ)` point on the grid
3. Compute chi-squared against experimental data at each point
4. Write a 2D chi-squared surface (`TGraph2D`), the optimal parameters (`TVectorD` named `optimalParameters`), and the best-fit multiplicity histogram to the output ROOT file

### Hardness scan fit (3-parameter: k, μ, x)
```bash
cd scripts
./runHardnessDataFitting.sh
# Enter output filename when prompted, e.g.: hardness_scan.root
```

This performs a 3D grid search over `(k, μ, x)` and writes the best-fit parameters to `optimalParameters` in the output file.

## Option 2: Standalone simulation + manual fitting

### Step 1 — Generate Glauber events
```bash
cd scripts
./runGlauberSimulation.sh
# Enter number of events, then output filename, e.g.: glauber_events.root
```

Or directly with the compiled binary:
```bash
./build/run_glauber_simulation 100000 197 0.535 30.39 "glauber_events.root" "hprop"
```

Options for the `option` string (comma-separated, any combination):
- `hists` — fill impact parameter, Npart, and Ncoll histograms
- `trees` — write per-event trees (required for hardness-mode multiplicity generation)
- `progress` — print progress percentage to stdout

### Step 2 — Fit manually with the compiled binary
```bash
./build/run_data_fitting 10000 197 0.535 30.39 "fit_output.root" "hprop" 50 15 20 1 16 0.58 0.65
```

Arguments: `N A a sigmaNN filename option startBin pointsK pointsMu kMin kMax muMin muMax`

For the hardness scan:
```bash
./build/run_hardness_data_fitting 10000 197 0.535 30.39 "hardness_scan.root" "hprop" 50 1 16 0 1 15 20 10
```

Additional arguments for the hardness version: `kMin kMax xMin xMax pointsK pointsMu pointsX`.

## Post-fit visualization

### Plot optimal μ vs. hardness from a scan
After running a hardness scan with multiple files (e.g., `x001.root` through `x1.root` in the `hardnessScan/` directory):

```bash
cd macros
root -l -b -q HardnessFit.cxx
```

### Plot data vs. simulation with residuals
Run from inside ROOT after loading your output file:

```bash
root -l fit_output.root
.L src/GlauberEvent.cxx+
.L macros/StandardizedPole.cxx+
// Load your histograms, then:
StandardizedPole(dataHist, simHist, 50, optimalParams);
```

# Output Files

The fitting scripts produce a ROOT file containing:
- **`optimalParameters`** (`TVectorD`) — three values: `[k, μ, x]` for the best-fit point
- **`ChiSquaredGrid`** (`TGraph2D`) — chi-squared surface over the scanned parameter space (standard fit)
- The experimental data histogram (copied from input)
- Generated multiplicity histograms (if `hists` option is set)

