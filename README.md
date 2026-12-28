# caseSetup: OpenFOAM Case Setup, Internal Flow & FEA Framework

## Contents

- [Overview](#overview)
- [Compatibility](#compatibility)
- Aero (caseSetup)
  - [Quick Start](#quick-start)
  - [Demo Cases](#demo-cases)
  - [Usage Workflow](#usage-workflow)
  - [Setup & Configuration](#setup--configuration)
  - [Additional Features](#additional-features)
  - [Per-Component Transform System](#per-component-transform-system)
  - [Cornering (SRF) Simulation](#cornering-srf-simulation)
  - [Customizing post-processing views and variables](#customizing-post-processing-views-and-variables)
- Internal flow (internalSetup)
  - [Internal Flow (internalSetup)](#internal-flow-internalsetup)
- Reference
  - [Directory Structure](#directory-structure)
  - [Core Modules](#core-modules)
  - [Compilation](#compilation)
  - [Troubleshooting](#troubleshooting)
  - [Performance & Scalability](#performance--scalability)
  - [Version History](#version-history)
  - [License & Attribution](#license--attribution)
  - [Support & Contact](#support--contact)

---

## Overview

caseSetup is a python framework that sets up OpenFOAM cases for external automotive aero. it handles the mesh config, boundary conditions, solver setup, cluster scripts and post-processing so you don't have to hand edit every dict.

two bigger features beyond the basic straight-line case:

- double wishbone + pushrod kinematic solver - works out the per-component transforms (translation, rotation, pivot) from a ride-height input and deforms the geometry so it follows the actual suspension motion, not just a vertical wheel shift.
- cornering (SRF) - solves the whole domain in a single rotating frame so the car follows a steady curved path. the rotating-frame solver, BCs, per-wheel rolling speeds and post fields are all set up automatically, and it ties into the ride-height study for per-point radius/direction.

v5.0 adds a second tool, `internalSetup.py`, for closed internal flows (Stirling engines): moving displacer and power piston, heated/cooled walls, crank drive with a generator load. see [Internal Flow (internalSetup)](#internal-flow-internalsetup) below.

---

## Compatibility

| Aspect | Support |
|--------|---------|
| **OpenFOAM Versions** | v2012 - v2606 (newer versions untested, should work though) |
| **internalSetup** | ESI OpenFOAM v2412 and v2606 (tested); `foamLibs` and the porous sources need a compiler (wmake) where the job runs |
| **Operating Systems** | Ubuntu 22.XX (preferred); Windows/macOS untested |
| **Python** | 3.8+ |

---

## Quick Start

1. Ensure your preferred version of OpenFOAM (v2012+) is installed
2. Create a directory structure as such:
```
projectDirectory/
├── 02_reference/                    # Location where reference files reside
│    └── MSH/                        # Where geometry files reside (.obj,.stl)
│
└── CASES/                           # Run directories reside in here
    ├── 001/                         # Run directory, where your simulation case resides
    │   ├── system/
    │   ├── constant/
    ├── 002/                        
    │   ├── system/
    │   ├── constant/
    ...
```
3. Navigate into your case directory and run the following:
```bash
python /path/to/caseSetup.py --new
```
This will generate a new caseSetup file that looks like this:
```
[DEFAULTS]
DEFAULT_MODULES = defaultGlobalControl defaultGlobalSimControl defaultBCSetup defaultGlobalDecomposition defaultGlobalMaterial defaultGlobalRefinement defaultRideHeight defaultCornering defaultPost
ADDON_MODULES =

[TITLES]
CASENAME = casename
CASEDESCRP = default description
JOBCODE = TS

[GEOMETRY]
GEOM = default.stl,1,8,5,1.1,high
```
The `DEFAULT_MODULES` line consists of the modules that are set to default values. To edit, remove that module from the line and re-run `caseSetup.py` to reveal the hidden module for editing. The coordinate system follows SAEJ1594. Remove `defaultBCSetup` to expose the settings for the inlet velocity and reference values, and to set the center of rotation for pitching moment.

4. Specifying your geometry can be done easily in the `[GEOMETRY]` section, for example:
```
[GEOMETRY]
GEOM = frontWing.obj.gz,1,8,5,1.1,high
  rearWing.obj.gz,1,8,5,1.1,high
  body.obj.gz,1,8,5,1.1,high
  ROTA-front-wheel-lhs.obj.gz,1,8,5,1.1,high
  ROTA-front-wheel-rhs.obj.gz,1,8,5,1.1,high
  ROTA-rear-wheel-lhs.obj.gz,1,8,5,1.1,high
  ROTA-rear-wheel-rhs.obj.gz,1,8,5,1.1,high
```
The `GEOM` columns are as follows:

`GEOMETRY_FILE, SCALE_FACTOR, REFINEMENT_LEVEL, NLAYERS, EXPANSION_RATIO, WALL_MODELLING`

`GEOMETRY_FILE` - Geometry file name (.obj/.stl, .gz compression is fine, must be ASCII format!)

`SCALE_FACTOR` - Scale factor to scale the geometry, unit conversion (Only works with snappyHexMesh)

`REFINEMENT_LEVEL` - Base refinement level for specified geometry, additional curvature and edge refinements added on where required, global settings exposed with `defaultGlobalRefinement`

`NLAYERS` - Number of inflation layers 

`EXPANSION_RATIO` - Expansion ratio

`WALL_MODELLING` - high/low, high: uses wall model, low: no wall model

NOTE: the `ROTA` prefix is to specify that part will get a rotating wall boundary condition, more information in the `documentation/source/caseSetupTUG.pdf`!

5. When all geometry is setup and your `BC_SETUP` is all done, run `caseSetup.py` to finish setting up the case.
6. Submit `meshingScript`, `solveScript` and `exportScript` by hand, in that order, each once the previous one has finished. `exportScript` submits `postScript` itself when it is done.
    
    NOTE: make sure to replace `/path/to/zeroTemplates` with the `zeroTemplates` path in this repo in `setupTemplates/default/defaultCluster/slurm/clusterDict`. Likewise replace `/path/to/bin/pvbatch` with the path to your local Paraview `pvbatch` installation, and `/path/to/postUtilities/` with the path to this local repo.

For more information about the options and settings, refer to the `documentation/source/caseSetupTUG.pdf` or reach out to me for clarification!

---

## Demo Cases

A motorbike demo case has been provided in the `motorbikeDemoCase` directory. Copy that file to a desired location and execute `caseSetup.py` in either the `baseDemo` or `cornerDemo` directories. Submit the scripts by hand in the order `meshingScript`, `solveScript`, `exportScript` (`exportScript` submits `postScript`). 

NOTE: Make sure to replace `/path/to/zeroTemplates` with the `zeroTemplates` path in this repo in `setupTemplates/default/defaultCluster/slurm/clusterDict`. Likewise replace `/path/to/bin/pvbatch` with the path to your local Paraview `pvbatch` installation, and `/path/to/postUtilities/` with the path to this local repo. An example `clusterDict` has been provided in `setupTemplates/default-local`

![baseDemo](motorbikeDemoCase/CASES/baseDemo-slice.png)

![cornerDemo](motorbikeDemoCase/CASES/cornerDemo-slice.png)

---

## Usage Workflow

### Step 1: Create New Case

```bash
cd CASES/001
python /path/to/caseSetup.py --new
# edit the caseSetup file with your parameters
```

### Step 2: Enable Kinematic Solver (Optional)

edit `caseSetup` and set up the `[RIDE_HEIGHT_SETUP]` block:
```ini
[RIDE_HEIGHT_SETUP]
RUN_RIDE_HEIGHT = True              # master switch for ride-height study
RIDE_HEIGHT_FILE = rideHeightConfig # CSV of ride-height points
RUN_RH_POINTS = 1 2 3 4 5           # subset of point indices to build
USE_DEPEND = True
RH_UNIT = mm                        # unit of corner displacements (mm | m)
INIT_RH =
RH_REF_WIDTH =
RH_REF_LEN =
USE_KINEMATIC_SOLVER = True         # enable double-wishbone + pushrod solver
HARDPOINT_FILE = /path/to/suspensionHardpoints_template.cfg
HARDPOINT_SCALE = 0.001             # 0.001 if hardpoints in mm, 1.0 if in m
SUSP_REQUIRE_ALL_PIDS_MATCHED = False
```

| Key | Description |
|-----|-------------|
| `RUN_RIDE_HEIGHT` | master switch, `True` builds one child case per ride-height point |
| `RIDE_HEIGHT_FILE` | name/path of the ride-height CSV |
| `RUN_RH_POINTS` | space-separated list of point indices (from the CSV) to build |
| `USE_DEPEND` | how `executeAll.sh` submits the child cases: `True` runs them one at a time (each child starts once the previous child's export finishes), `False` submits them all at once |
| `RH_UNIT` | unit of the corner displacements in the CSV (`mm` or `m`) |
| `INIT_RH` | optional initial/reference ride-height offset, not operational at this moment |
| `RH_REF_WIDTH`, `RH_REF_LEN` | optional reference track width / wheelbase, not operational at this moment |
| `USE_KINEMATIC_SOLVER` | turn on the per-component kinematic deform (otherwise just a vertical wheel shift) |
| `HARDPOINT_FILE` | path to the suspension hardpoint CFG (needed if the solver's on) |
| `HARDPOINT_SCALE` | coordinate-to-metre multiplier (`0.001` for mm, `1.0` for m) |
| `SUSP_REQUIRE_ALL_PIDS_MATCHED` | `True` errors on any unmatched part, `False` leaves it alone with a warning |

prep the hardpoint file (copy the template and update the coordinates):
```bash
cp rideHeightUtils/suspensionHardpoints_template.cfg /path/to/suspensionHardpoints.cfg
# edit the suspension coordinates in the CFG
```

add the PID keywords to the geometry (any key with `PID` in the hardpoint CFG sections):
```ini
[SUSP_FL]
...
FL_WHEEL_PID = flwheel
FL_UCA_PID = fluca
FL_LCA_PID = fllca
FL_ROCKER_PID = flrocker
FL_PUSHROD_PID = flprod
FL_DAMPER_PID = fldamper
FL_TIE_PID = fltie
...
```
the key name decides which transform a part gets (`FL_LCA_PID` = front-left lower wishbone), the value is a keyword that has to be a substring of the actual part/group name in the OBJ/STL, case-sensitive (e.g. `fllca` matches a part named `body_susp_fllca`). see [suspensionHardpoints_template.cfg](#suspensionhardpoints_templatecfg) for the components and for more than one part per component.

check the motion before meshing anything:
```bash
python /path/to/caseSetup.py --animateSuspension
```
it links the geometry and writes `suspensionAnimation.gif` (front/side/top views over the ride-height map) in the case, then stops without setting up the rest.

### Step 3: Setup Case

```bash
# standard mesh + BC setup. if RUN_RIDE_HEIGHT = True this
# builds the per-point child cases for you.
python /path/to/caseSetup.py
```

> **Note:** `--rideHeightMode` is what caseSetup passes to itself when it sets up each child case. it skips the ride height mapping module and doesn't relink the geometries, so it's also handy for debugging one child case. for a study don't pass it, just set `RUN_RIDE_HEIGHT = True` and run caseSetup normally.

### Step 4: Process Ride-Height Points

if ride-height mode is on, you get one child case per point:
```
001_1/     # ride-height point 1
001_2/     # ride-height point 2
...
```

each child case has:
- the geometry deformed to follow the suspension
- domain pitch/roll/heave updated
- its own caseSetup with the point's parameters

### Step 5: Run Solver

submit the three scripts by hand, in order, each once the previous one has finished:
```bash
cd 001_1/
sbatch meshingScript      # ./meshingScript if the template writes plain bash scripts
sbatch solveScript
sbatch exportScript       # submits postScript itself when it's done
```

for a ride-height study, run every child case at once from the parent case:
```bash
cd 001/
./executeAll.sh
```
- **SLURM scripts:** each child's mesh, solve and export are chained with `sbatch --dependency`. With `USE_DEPEND = True` the children run one after another (child N starts once child N-1's export is done, whether or not it succeeded), which keeps the queue open for other jobs. With `USE_DEPEND = False` all children are submitted at once. If a step fails, the rest of that child is cancelled.
- **plain bash scripts (no `#SBATCH` headers):** the children are run one after another with bash.

### Step 6: Post-Process Results

```bash
python /path/to/caseSetup/postUtilities/postRun.py
# gives you:
# - force convergence plots
# - pressure/velocity field plots
# - summary stats
# - powerpoint report (optional)
```

---

## Setup & Configuration

### Case Directory Structure

```
CASES/
└── 001/
    ├── caseSetup                      # Configuration file (INI format)
    ├── constant/
    │   ├── triSurface/               # Geometry files (OBJ/STL)
    │   ├── transportProperties
    │   ├── turbulenceProperties
    │   └── ...
    ├── system/
    │   ├── blockMeshDict
    │   ├── snappyHexMeshDict
    │   ├── controlDict
    │   ├── fvSchemes
    │   ├── fvSolution
    │   └── ...
    ├── 0/                            # Initial conditions (created after mesh)
    └── postProcessing/               # (Generated after solver run)
```



### Ride-Height Input CSV

```csv
point,fl,fr,rl,rr,yaw,steer
1,0.05,0.05,0.02,0.02,0.0,0
2,0.10,0.10,0.05,0.05,0.0,5
3,-0.05,-0.05,-0.02,-0.02,0.0,0
```

Where:
- `fl, fr, rl, rr` = wheel vertical displacements (meters or mm depending on `RH_UNIT`)
- `yaw` = vehicle yaw angle (degrees, 0 for straight)
- `steer` = optional front road-wheel steer angle in degrees at the reference (front-left) wheel. the kinematic solver finds the rack travel that gives this angle at the front-left, then applies the same rack to the front-right so the Ackermann difference falls out on its own. the tie-rod inner joint slides along the rack axis (`RACK_AXIS` in the hardpoint file, default lateral `0 1 0`) and the tie-rod length is kept. leave blank or `0` for no steer. rear wheels aren't steered.

---

## Additional Features

### Multi-Point Ride-Height Mapping

one case per ride-height point (e.g. accel, braking, cornering):

```csv
point,fl,fr,rl,rr,yaw
1,0.05,0.02,-0.02,-0.05,0.0      # accel
2,-0.02,-0.05,0.05,0.02,0.0      # braking
3,0.00,-0.08,0.08,0.00,5.0       # yaw + roll
```

set `RUN_RIDE_HEIGHT = True` in `[RIDE_HEIGHT_SETUP]` and run caseSetup as normal:
```bash
python /path/to/caseSetup.py
```

builds a child case per point with the suspension geometry already deformed, plus `executeAll.sh` to submit them all (see step 5). to pick which ride-height points to run from a vehicle-dynamics export, `preUtilities/rideHeightPointGenerator.py` chooses the runs (`design`, `sweeps`) and builds the maps from the results (`table`), the steps are in the header of the script.

### Mesh Fidelity Control

refinement regions live in `defaultRefinements/`:
- surface layers
- local refinement zones
- boundary layer y+

### Turbulence Models

`TURB_MODEL` in `[GLOBAL_SIM_CONTROL]`, depends on `SIM_TYPE`:

| `SIM_TYPE` | `TURB_MODEL` | OpenFOAM model |
|------------|--------------|----------------|
| `steady` (RAS) | `kosst` | `kOmegaSST` |
| | `sa` | `SpalartAllmaras` |
| | `geko` | `GEKO` |
| `transient` (hybrid RANS-LES) | `kosst` | `kOmegaSSTIDDES` |
| | `sa` | `SpalartAllmarasIDDES` |

internalSetup (`[GLOBAL_SIM_CONTROL] TURB_MODEL`): `laminar` (default), `kOmegaSST` (or `kosst`), `kEpsilon`, `kOmega`, all transient (URANS with rhoPimpleFoam / pimpleFoam) or steady with the steady solvers.

the field templates for `createZeroDirectory` are in `zeroTemplates/models/turbulence`: `GEKO`, `SpalartAllmaras`, `SpalartAllmarasDDES`, `SpalartAllmarasIDDES`, `kEpsilon`, `kOmega`, `kOmegaSST`, `kOmegaSSTIDDES`, `laminar`. a new model needs its template there and its name in the model table (`writeSystem.py` for aero, `getTurbulence` in `writeInternal.py` for internal).

When `INIT_K`, `INIT_OMEGA`, or `INIT_NUTILDA` are set to `default`, `writeBoundaries` computes scaled freestream values from `INLET_MAG` and `VISCOSITY` ($Tu = 1\%$, $\nu_t/\nu = 10$, $\tilde{\nu}/\nu = 5$). `lowReynolds` (`wallmodel = low`) uses `nutLowReWallFunction`, `k = 1e-10`, `omegaWallFunction`, `epsilonWallFunction`, and `nuTilda = 0`.

### External Aero StokesMesh (`TEMPLATE_TYPE = stokesmesh`)

External aero cases can use the StokesMesh (`cartesianMesh` + `stokesmesh` CLI) backend instead of `snappyHexMesh` by setting `TEMPLATE_TYPE = stokesmesh` under `[GLOBAL_REFINEMENT]` (no changes required to existing `caseSetup` files):

```ini
[GEOMETRY]
GEOM = motorBike.obj.gz,1,5,20,1.2,low

[GLOBAL_REFINEMENT]
TEMPLATE_TYPE = stokesmesh
LAYER_TYPE = absolute
FIRST_LAYER_HEIGHT = 4.726e-5
```

- `writeStokesMesh.py` builds `constant/triSurface/combined.stl` (domain box tilted to match `DOMAIN_PITCH`/`DOMAIN_ROLL` plus aero wall geometries) and writes `system/meshDict` (`cellSize = BASE_CELL_SIZE / 2^refinement`, wake boxes from `defaultRefinements`, `patchBoundaryLayers` with `maxFirstLayerThickness` when `LAYER_TYPE = absolute`, and `renameBoundary`).
- Optional `[GLOBAL_REFINEMENT]` keys (with defaults): `SURFACE_CLEAN_MERGE = 1e-4` (`0` skips `surface-clean`), `STOKESMESH_IMPROVE = on`, `STOKESMESH_NON_ORTHO = 65`, `STOKESMESH_SKEWNESS = 3.5`, `STOKESMESH_IMPROVE_PASSES = 5`, `STOKESMESH_JOIN = off`, `STOKESMESH_THREADS = 16`.
- `meshingScript` auto-discovers binaries (`$STOKESMESH_BIN`, `thirdParty/stokesmesh/bin`, `$FOAM_USER_APPBIN`, or `PATH`) and runs: `surface-clean` → `cartesianMesh` → `improve` → `check` → `layers-seen` → `topoSet` (if `system/topoSetDict` exists for `MRFG`/`POR` zones) → `decomposePar`.
- For half-domain runs (`SIM_SYM = half`), clip the input geometry to the `y = 0` symmetry plane so `y-max` remains planar.
- On `MRFG` regions, `writeMRFG` uses `calcLoadedRadius` (pitch/roll/heave-aware) and applies cornering `localSpeed` when `RUN_CORNERING = true`.

### PID Rule Table (`pidRules`)

`pidRules.py` is a pure-stdlib INI rule resolver shared across `snappyHexMesh`, `StokesMesh`, and `ansaMesh` (with legacy `ref_table` fallback in `ansaMesh.py`).

- **Locations:** template defaults in `setupTemplates/<setup>/defaultPidRules`, overridden by an optional `<caseDir>/pidRules` file (prepended so case rules take priority).
- **Matching:** evaluated top-to-bottom; **first match wins** by PID `prefix` (use `[RULE_DEFAULT]` with an empty `prefix =` last; note `[DEFAULT]` is reserved by Python `configparser`).
- **Refinement levels:** plain integers (`+1`, `0`, `-1`) are **deltas** relative to the parent `GEOM` row; prefix with `ABSOLUTE` (e.g. `ref_level = ABSOLUTE 9`, `dist_ref = ABSOLUTE (0.02 9) (0.08 8)`) for absolute levels.
- **Per-rule keys:** `prefix`, `ref_level`, `cell_size`, `dist_ref`, `edge_level_inc`, `layer_type` (`relative` | `absolute`), `layers`, `expansion`, `first_layer_height`, `final_layer_ratio`, `min_layer_thickness`, `wall_model` (`high` | `low` | `ally`), and `bc_type` (`wall` | `slip` | `symmetry` | `rotating` | `porous` | `fan` | `mrf` | `ignore`).
- When rules are loaded, `caseSetup.py` writes `pidRulesReport.txt` summarizing the resolved settings for every PID, `StokesMesh` emits one sanitized STL solid per PID (`:`/`%`/etc. replaced with `_`), and `snappyHexMesh` appends matched per-PID overrides (excluding `RULE_DEFAULT`/`NONE`/`ignore`) into `system/snappyRefinementDict` (`level`, `patchInfo`), `layers` (`nSurfaceLayers -1` when `layers = 0`), and `refinementRegions` (`mode distance`).

### Cluster Submission

caseSetup writes `meshingScript`, `solveScript`, `exportScript` and `postScript` (and `postMeshScript` if the template has a `postMesh` section) from the selected template's `defaultCluster/slurm/clusterDict`. the template decides the format: Slurm job scripts with `#SBATCH` headers (`local`, `local2606`, `otr`, `otr2606`) or plain bash scripts (`default` and its variants). Slurm only, there's no PBS/SGE.

submit `meshingScript`, `solveScript` and `exportScript` by hand, in that order; `exportScript` submits `postScript` when it finishes. a ride-height study chains all of it for every child case with `executeAll.sh`. in the template's clusterDict you need to:
- point the solve section at the `zeroTemplates` dir in this repo
- point the post section at your ParaView `pvbatch` and at `postUtilities/` in this repo

### Fan pressure-jump condition
The `FAN` geometry prefix adds an ESI OpenFOAM `fan` pressure-jump condition for a planar fan disk. This is useful for modelling a fan in front of a radiator without resolving the blades. Use a separate `POR` geometry for the radiator porous region if a radiator pressure drop is also required. The FAN disk must be a single, approximately planar circular ASCII OBJ/STL surface and is currently supported through the snappyHexMesh path.

Example:

```ini
[GEOMETRY]
GEOM = body.obj.gz,1,8,5,1.1,high
  POR-radiator.obj.gz,1,10,6,1.4,high
  FAN-radiator-fan.obj.gz,1,10,0,1.0,high

[FAN-radiator-fan]
FAN_MODEL = fan
FAN_CENTER = default
FAN_DIRECTION = default
FAN_TARGET_GEOMETRY = POR-radiator
FAN_DIAMETER = default
FAN_PRESSURE_RISE = 250
SAMPLE_FAN = True
```

`FAN_CENTER` and `FAN_DIAMETER` can be calculated automatically from the disk. With `FAN_DIRECTION = default`, the surface normal is oriented toward `FAN_TARGET_GEOMETRY`; an explicit direction overrides the target. `FAN_PRESSURE_RISE` is in Pa. `SAMPLE_FAN` is retained in the generated setup metadata, but dedicated FAN reporting is not yet implemented. Validate the generated `fan` boundary condition with the installed ESI OpenFOAM release (`of2206` or `of2606`) before production runs.

---

## Per-Component Transform System

### How It Works

ride-height point (corner displacements + yaw) goes in, the kinematic solver works out the wheel position, rotation, rocker angle and damper stroke, then for each component it builds a transform (translation, rotation axis-angle in radians, pivot). those get applied to the matching PIDs in the OBJ/STL, and out comes geometry that follows the suspension motion.

### Component Transform Details

| Component | Translation | Rotation | Pivot |
|-----------|-------------|----------|-------|
| **WHEEL** | Wheel center displacement from solver | Rotation vector from solver (camber/toe) | Static wheel center |
| **UCA** | Outer point moves with wheel | Computed from linkage geometry change | Midpoint of chassis mounts |
| **LCA** | Outer point moves with wheel | Computed from linkage geometry change | Midpoint of chassis mounts |
| **ROCKER** | Zero (rotates in place) | Rocker angle × rocker axis | Rocker pivot |
| **PUSHROD** | Inherits from rocker | Inherits from rocker | Rocker pivot |
| **DAMPER** | Inherits from rocker | Inherits from rocker | Rocker pivot |
| **TIE** | Follows wheel translation | Computed from linkage geometry change | TIE_INNER (chassis mount) |

### Rotation Computation (UCA/LCA/TIE)

rigid-body fit off the linkage vectors:
1. static linkage vector: chassis mount to wheel attachment in the static config
2. current linkage vector: same thing after the wheel has moved
3. rotation axis: cross product of the normalised vectors (perpendicular to both)
4. rotation angle: arccos of the dot product
5. rotation vector: `axis x angle` (axis-angle, radians)

that way the arms swing the way they actually would while keeping the pivot distances fixed.

---

## Cornering (SRF) Simulation

cornering solves the whole domain in a single rotating frame (SRF) spinning at `omega` about a vertical axis through the corner centre, so the car follows a steady circle of radius `CORNER_RADIUS` at `INLET_MAG`:

```
|omega| = INLET_MAG / CORNER_RADIUS    (rad/s)
```

set `RUN_CORNERING = True` and the case reconfigures itself:

- **solver**: the SRF solver (steady `SRFSimpleFoam`, transient auto-upgrades to `SRFPimpleFoam`). it solves the relative velocity `Urel`.
- **BCs**: the x/y outer walls become `srfFreestream`, the ground becomes an SRF moving wall, the roof stays slip. the inertial freestream `UInf` is zero - all the wind comes from the rotation.
- **per-wheel rolling speed**: each wheel rolls at `V_local = |omega| * (distance from the corner axis to the wheel centre)`, so inner wheels spin slower and outer wheels faster than `INLET_MAG`.
- **symmetry**: the flow isn't laterally symmetric, so `SIM_SYM = half` gets forced to `full`.
- **post**: anything that would read `UMean` switches to `UrelMean` (the rotating-frame average).
- **domain check**: the box only looks like a curved tunnel when it's narrow next to the radius, so it requires `CORNER_RADIUS >= CORNER_CLEARANCE_FACTOR * (DOMAIN_SIZE_y / 2)` and bails with the min radius otherwise.

### Configuration

edit the `[CORNERING_SETUP]` block in `caseSetup`:

```ini
[CORNERING_SETUP]
RUN_CORNERING = False           # master switch
CORNER_RADIUS =                 # turn radius of REFCOR (m); required when enabled
CORNER_DIR = left               # turn direction: left | right
CORNER_CENTER = default         # rotation centre 'x y z', or 'default' to derive from REFCOR
CORNER_CLEARANCE_FACTOR = 3     # min radius = factor * (DOMAIN_SIZE_y / 2)
CORNER_SOLVER = SRFSimpleFoam   # SRF solver app
```

| Key | Default | Description |
|-----|---------|-------------|
| `RUN_CORNERING` | `False` | master switch, `True` solves the case as an SRF cornering frame |
| `CORNER_RADIUS` | (empty) | path radius of REFCOR in metres. needed when cornering is on (or supply a per-point `corner_radius` CSV column) |
| `CORNER_DIR` | `left` | turn direction. `left` puts the centre on the car's left (-y), `right` on the right (+y) |
| `CORNER_CENTER` | `default` | explicit centre as three floats `x y z`, or `default` to derive it from REFCOR with a `+/- CORNER_RADIUS` offset in y |
| `CORNER_CLEARANCE_FACTOR` | `3` | sets the min radius relative to the domain half-width, keeps the box-vs-annulus approximation honest |
| `CORNER_SOLVER` | `SRFSimpleFoam` | SRF solver app. steady uses `SRFSimpleFoam`, transient auto-upgrades to `SRFPimpleFoam` |

### Cornering With Ride-Height Studies

with both `RUN_CORNERING` and `RUN_RIDE_HEIGHT` on, the ride-height CSV can drive the corner per point with two optional columns:

```csv
point,fl,fr,rl,rr,yaw,steer,corner_radius,corner_dir
1,0.05,0.05,0.02,0.02,0.0,8,30,left
2,0.10,0.10,0.05,0.05,0.0,-6,45,right
```

- `corner_radius` - per-point radius (m), overrides the base `CORNER_RADIUS` for that child case. bad/missing values fall back to the base.
- `corner_dir` - per-point `left`/`right`, overrides the base `CORNER_DIR`. bad/missing values fall back to the base.

every child case re-runs the domain check, so an out-of-range per-point radius fails fast.

---

## Customizing post-processing views and variables

The ParaView post-processing configuration is controlled by the `pvPostSetup` file in the case directory. When a case is generated, the default file is copied from `postUtilities/default/pvPostSetup`. Edit the copied case file rather than the repository default when changing one case.

The main switches are:

```ini
[PV_POST_MAIN]
CAMERA_VIEWS = default
VARIABLE_DICT = default

[SURFACE]
VIEWS = default
VARIABLES = default

[SLICE]
VIEWS = default
VARIABLES = default
LIC_VARIABLES = default

[ISO_SURFACE]
VIEWS = default
VARIABLES = default
```

`default` uses the built-in settings. To use custom settings, replace `VARIABLE_DICT` and/or `CAMERA_VIEWS` with paths to JSON-style dictionary files. The path must be readable from the directory where `pvPost.py` is run.

### Adding or changing a plotted variable

Copy [postUtilities/default/defaultVariables](postUtilities/default/defaultVariables) to a custom file, for example `myVariables`, and change the relevant entries. Variables are grouped by output type: `surfaceVariables`, `sliceVariables`, and `isoVariables`. Each variable has an equation, label, display range, and ParaView colour map.

For example, this entry adds a normalized mean streamwise velocity variable to the surface and slice dictionaries:

```json
"UMeanStreamwise": {
  "equation": "UMean_X/UREF",
  "label": "Umean,x/Uref",
  "range": [0, 1.2],
  "color": "Viridis (matplotlib)"
}
```

The variable name (`UMeanStreamwise`) is the name used in `pvPostSetup`. The equation may reference fields exported by OpenFOAM and the reference tokens `UREF`, `LREF`, and `WREF`; these tokens are replaced automatically using the case reference values. The field used by the equation must exist in the exported EnSight data.

Select the new variable for a plot by changing the corresponding `pvPostSetup` section. Multiple names are separated by spaces:

```ini
[PV_POST_MAIN]
VARIABLE_DICT = myVariables

[SURFACE]
VARIABLES = CpMean UMeanStreamwise CfMean

[SLICE]
VARIABLES = CpMean UMeanStreamwise
LIC_VARIABLES = UMean
```

The available variable groups and their display settings are defined in the custom variable file; the `VARIABLES` entries only select which names are rendered.

### Adding or changing camera views

Copy [postUtilities/default/defaultViews](postUtilities/default/defaultViews) to a custom JSON file, for example `myViews`. Each view contains:

```json
"DriverSide": {
  "pp": 1,
  "campos": "[0,-LREF*10,0]",
  "focalpos": "[1.18,0,0.85]",
  "viewup": "[0,0,1]",
  "parallelscale": "WREF/2"
}
```

`campos` is the camera position, `focalpos` is the point being viewed, `viewup` defines the top direction, and `parallelscale` controls the orthographic zoom. The expressions can use `LREF`, `WREF`, `CREF`, and `FREF`. Then select the custom views and names in `pvPostSetup`:

```ini
[PV_POST_MAIN]
CAMERA_VIEWS = myViews

[GEOM]
VIEWS = DriverSide

[SURFACE]
VIEWS = DriverSide FrontLeft

[SLICE]
VIEWS = DriverSide

[ISO_SURFACE]
VIEWS = DriverSide
```

The view names in `VIEWS` must exactly match keys in the custom view file. If a custom view file is not specified, the built-in views are generated automatically from the case reference dimensions.

### Front- and rear-wing pressure sections

`pvPost` can extract `CpMean` where a y-normal plane intersects the front or rear wing surface. Enable either section in the case `pvPostSetup` file. The default patch patterns are `frontWing.*` and `rearWing.*`, and matching is case-insensitive.

```ini
[FRONT_WING_PRESSURE]
ENABLE = True
PATCH_PATTERN = frontWing.*
NORMAL = default
Y_RANGE = default
N_PLANES = 11
VARIABLE = CpMean
OUTPUT_DIR = postProcessing/wingPressure

[REAR_WING_PRESSURE]
ENABLE = True
PATCH_PATTERN = rearWing.*
NORMAL = default
Y_RANGE = default
N_PLANES = 11
VARIABLE = CpMean
OUTPUT_DIR = postProcessing/wingPressure
```

With `NORMAL = default`, the plane normal is the SAE y direction `(0 1 0)`. `Y_RANGE = default` samples from `CREF_y - 0.5 WREF` to `CREF_y + 0.5 WREF`; use two values such as `[-0.4,0.4]` for an explicit range. `N_PLANES` controls the number of evenly spaced planes. An explicit normal can be supplied as three values, for example `NORMAL = 0 1 0`.

Each intersection is written as a CSV file containing `x`, `y`, `z`, and `CpMean` columns under `OUTPUT_DIR`. The feature is disabled by default and produces CSV data only; it does not change the existing surface, slice, or LIC image generation.

When using a generated cluster case, enable the required sections in the case copy of `pvPostSetup` before submitting the post-processing job. The standard `postPro` workflow runs `pvPost.py` first, which creates the CSV files when the sections are enabled, and then runs `postRun.py --wingPressure` to create the plots. No additional cluster setting is required beyond enabling the relevant section. The generated cluster command is available in the `post` section of the selected `clusterDict` template.

For local/manual processing, run `postRun.py` with `--wingPressure` after `pvPost.py` has completed. The selected cases are supplied with `--trial` in the same way as force plots:

```bash
python postUtilities/postRun.py --wingPressure --trial case001 case002 --saveFormat png
```

For each selected case, `postRun.py` reads the front- and rear-wing CSV files, plots `CpMean` against `x` for every available y plane, and writes separate plots to that case's `postProcessing/wingPressure` directory:

```text
frontWing_CpMean_vs_x.png
rearWing_CpMean_vs_x.png
```

The Cp axis is inverted following the conventional aerodynamic pressure-coefficient presentation. Cases without enabled wing extraction or without matching CSV files are reported and skipped.

---

## Internal Flow (internalSetup)

`internalSetup.py` sets up closed internal-flow cases (built for Stirling engines) the same way `caseSetup.py` does aero: an INI file in the case directory, merged with the template defaults, geometry prefixes that add their own sections, then the dicts, BCs and Slurm scripts. it is a separate tool with its own config file (`internalSetup`) and template set (`setupTemplates/internal`). full details are in the "Internal Flow (internalSetup)" section of `documentation/source/caseSetupTUG.pdf`.

### Quick start
same job layout as aero: geometry in `<job>/02_reference/MSH`, cases in `<job>/CASES/<case>`. run the setup on the machine where the case will run (the scripts hold absolute paths to this repo).

```bash
cd <job>/CASES/001
python3 /path/to/caseSetup/internalSetup.py --new   # fresh internalSetup file
# edit it, then
python3 /path/to/caseSetup/internalSetup.py         # stops once if it adds default keys, check them and rerun
./runScript && ./postScript                          # local: mesh + solve + export, then summary/images/videos
./submitScript                                       # cluster: the same as two chained Slurm jobs
```

options: `--new`, `--modules`, `-d` (controlDict only), `-s` (template set, default `internal`).

### Geometry
the file prefix says what the body is, the PIDs (STL solid names / OBJ groups) are its faces. snappy keeps each PID as the patch `<file>_<pid>`, and the setup picks PIDs by case-insensitive keyword.

- `WALL-<name>` - static walls: BC groups per PID keyword, mesh groups (surface level / wall layers per PID keyword), anchor faces for the mesh motion, wall side of the displacer gap.
- `MOVE-<name>` - rigid moving body (displacer). `FROM = <file>` makes a body out of PIDs in another file (e.g. the piston crown in the chamber file). a PID named `MOVE-<name>` in a WALL file creates the section `[MOVE-<name>]` for you (FROM = that file, ZONE_PIDS = the PID, MOTION_COLUMN = `<name>`, one body per PID), and the section is dropped again when the PID is gone. a FROM body's faces are their own BC group: its `T_DEFAULT` / `U_DEFAULT` set them (blank = the defaults of the file they are in), it has no `BC_GROUPS`, and the setup stops if a group in the WALL section also matches them.
- `POR-<name>` - porous zone (regenerator, heater/cooler core, steel wool), see fans and porous zones below.
- `SMP-<name>` - sample surface or closed volume (never meshed). Each `[SMP-<name>]` section configures `TYPE = surface | faceZone | volume` (`surface` uses `sampledTriSurfaceMesh`; `faceZone` uses `topoSet` `searchableSurfaceToFaceZone` and supports `phi`; `volume` uses `topoSet` `searchableSurfaceToCell` -> `cellZone` with `volFieldValue`), `FIELDS = auto` (`p T U rho` compressible, `p U` incompressible) or a space-separated field list, `OPERATIONS = auto` (`areaAverage` / `volAverage`) or space-separated operations (`areaIntegrate`, `areaNormalIntegrate`, `sum`, `volIntegrate`, `weightedAreaAverage`, etc.), `WEIGHT_FIELD`, `WRITE_FIELDS = no | yes` (writes VTK surface fields when `yes`), `WRITE_CONTROL = timeStep | writeTime`, and `WRITE_INTERVAL`. `postInternal.py` adds `SMP_<name>_<FIELD>[_<COMP>]_<OP>` time-averages to `summary.csv`.
- `PROBES` / `PROBES-<name>` and `LINES` / `LINES-<name>` - non-geometry sampling sections driven by a CSV `FILE` (coordinates in `UNITS = m | mm`). `[PROBES*]` accepts point rows (`x,y,z` with optional `name`/`group`) or line-rake rows (`x0,y0,z0,x1,y1,z1` with `N_POINTS`), `FIXED_LOCATIONS = yes | no`, `FIELDS = auto` or list, `WRITE_CONTROL`, `WRITE_INTERVAL`. `[LINES*]` writes OpenFOAM `sets` (`TYPE = lineUniform | lineCell`, `INTERPOLATION = cellPoint | cell | ...`, `AXIS = auto | x | y | z | xyz | distance`, `N_POINTS`) in CSV format.
- `REF-<name>` - volume refinement region (`mode inside` at the geometry's `refinement` level, excluded from `blockMesh` bounds and patches). Each `[REF-<name>]` section sets `MOVES_WITH = none | <body> | mesh` (`none` = static; `<body>` translates rigidly with that `MOVE` body at every meshing/remeshing angle; `mesh` deforms in z with the mesh).
- `REGN` is reserved, not available yet.

Meshing backend is selected in `[MESH]` (hidden in `DEFAULT_MODULES` until `defaultMesh` is removed). `internalSetup.py` only shows and writes the `[MESH]` keys used by the active backend:

- `MESHER = snappy` (default): `blockMesh` + `snappyHexMesh`. Only `MESHER` is written.
- `MESHER = cfmesh`: `surfaceFeatureEdges -angle <FEATURE_ANGLE>` on a combined multi-solid STL (`combined.stl` -> `combined.fms`), then `cartesianMesh` using `system/meshDict` (`FEATURE_ANGLE`, `ALLOW_DISCONTINUITY`, `CFMESH_PARALLEL`, `CFMESH_THREADS`, `edgeMeshRefinement` from `EDGE_LEVEL` groups, `REF-*` `objectRefinements` / `surfaceMeshRefinement`, 0-face patch stripping during remeshing, and `reconstructParMesh` when parallel).
- `MESHER = stokesmesh`: reuses the `cfmesh` `system/meshDict` pipeline in single-process threaded mode (`CFMESH_PARALLEL` is hidden) with optional `SURFACE_CLEAN_MERGE` (`stokesmesh surface-clean --merge` before feature extraction, e.g. `1e-4` for non-watertight CAD seams), `STOKESMESH_IMPROVE` (`stokesmesh improve` with `STOKESMESH_NON_ORTHO` and `STOKESMESH_SKEWNESS`), and `VOLUME_CHECK_TOL` (checks `checkMesh` `Total volume` against `stokesmesh surface-check combined.stl`). Binaries (`cartesianMesh`, `surfaceFeatureEdges`, `stokesmesh`) are auto-discovered from `$STOKESMESH_BIN`, `<caseSetup>/thirdParty/stokesmesh/bin`, `$FOAM_USER_APPBIN`, or `PATH` (no `[MESH]` path key needed). Build once per ESI/OpenCFD OpenFOAM version (`v2112`–`v2606`, including Alliance Canada `v2412` modules) with:
  ```bash
  STOKESMESH_SRC=/path/to/StokesMesh ./meshUtilities/buildStokesMesh.sh
  ```
  (Links against `libstokesMeshLibrary.so` with `-Wl,-rpath` so it never collides with OpenFOAM's built-in `libmeshLibrary.so`.)

`meshUtilities/abMorphBenchmark.py` runs an automated A/B mesh + `moveDynamicMesh` quality benchmark comparing `snappy` vs `cfmesh`.

```ini
[GEOMETRY]
GEOM = WALL-chamber.stl,1,1,3,1.2,low
  MOVE-displacer.stl,1,2,3,1.2,low

[GLOBAL_REFINEMENT]
LOC_IN_MESH = 0.0 0.05 0.06

[WALL-chamber]
U_DEFAULT = noSlip
T_DEFAULT = adiabatic
BC_GROUPS = hotEnd coldEnd liner
hotEnd = PIDS hot T fixed 600
coldEnd = PIDS cold T fixed 300
liner = PIDS liner T convective 15 300
ANCHOR_PIDS = hot cold
GAP_PIDS = side

[MOVE-displacer]
FROM = self
MOTION_FILE = ../../02_reference/engineMotion.csv
MOTION_COLUMN = displacer
REF_ANGLE = 0
TDC_CLEARANCE = 0.002
ZONE_PIDS = top bottom
GAP_PIDS = side
GAP_CELLS = 6

[MOVE-piston]
FROM = WALL-chamber
MOTION_FILE = ../../02_reference/engineMotion.csv
MOTION_COLUMN = piston
REF_ANGLE = 0
TDC_CLEARANCE = 0.002
ZONE_PIDS = crown
T_DEFAULT = adiabatic
```

`LOC_IN_MESH` is required and must be inside the gas, and off the cell faces of the background mesh: those sit at multiples of `BASE_CELL/2^level` from 0, so a point on an axis through the origin (x = 0) fails. the setup stops on that and suggests a point. T modes: `adiabatic`, `fixed <T>`, `convective <h> <Ta>`, `flux <q>` (W/m²), `power <Q>` (total heat rate in W; split by area across multi-PID groups), and transient-only time-varying CSV tables `flux file <path> [column] [clamp|repeat]` and `power file <path> [column] [clamp|repeat]` (default `clamp`, rejected on steady solvers). `MESH_GROUPS` (WALL and MOVE sections) override the GEOM line per PID: `<group> = PIDS <kw..> [LEVEL min [max]] [EDGE_LEVEL n] [GAP_LEVEL nCells start max] [GAP_MODE inside|outside|mixed] [LAYERS n|auto|0|-1] [SIZES relative|absolute|mixed] [FIRST x] [FINAL x] [TOTAL x] [EXPANSION r] [MIN x]`. Gap refinement mode is chosen in `[GLOBAL_REFINEMENT]` via `GAP_REFINEMENT = distance | snappy | none`: `distance` (default) uses `GAP_PIDS`/`GAP_CELLS` distance-STL bands, while `snappy` uses OpenFOAM's native `refinementSurfaces` `gapLevel (nCells startLevel maxLevel)` + `gapMode inside|outside|mixed` (configured globally via `GAP_LEVEL`/`GAP_MODE` in `[GLOBAL_REFINEMENT]`, overridden per part in `[WALL-*]`/`[MOVE-*]` with `GAP_LEVEL = n start max` or `none`, and per PID via `MESH_GROUPS`). `EDGE_LEVEL` refines only the edges of those PIDs (outline + sharp edges, from `EDGE-<file>-<group>.stl`, moved with the body): set it one above the gap refinement on displacer faces whose rims open into the gap or the holes, otherwise the flat end-gap cells at the rims stay highly skewed. any two sizes set the stack; relative = x the local cell, absolute = m, mixed (default with FIRST) = FIRST in m growing to FINAL (default `FINAL_LAYER_THICKNESS`) x the local cell. `LAYERS -1` = no layers, wall points slide; `GLOBAL_REFINEMENT ZERO_LAYERS = slip` (default) writes -1 for every wall without layers when a mesh group adds layers, so the layers reach the corners (`fixed` = 0, points held: the stack is cut back from the edges); `LAYERS auto` sizes them for the thermal penetration depth sqrt(2 alpha/omega) at FREQ (first layer = depth/10, growth <= 1.3, stack at most 2 depths thick, cyclic runs). runScript stops the meshing on negative cell volumes (case mesh and every remesh segment): snappy writes its mesh even with illegal faces left after the layer iterations. runScript prints the layer coverage of these patches after every snappy run (`meshUtilities/layerReport.py`, also each remesh segment). moving faces always get `movingWallVelocity`; static walls of a moving-mesh case get `slidingWallVelocity` (noSlip, points slide along the wall without gas leaking through it). `slip` walls still leak, use `noSlip` with moving meshes.

### Run control, solver, gas
- `[GLOBAL_CONTROL]`: `FREQ`, `N_CYCLES` (endTime), `WRITE_PER_CYCLE`, `PURGE_WRITE`, `MAX_CO`, `MAX_DT`, `INIT_DT`, `INIT_STEADY_ITER`. `PURGE_WRITE` (default `auto`) sets `controlDict` `purgeWrite`: `auto` (or `cycle`) keeps one full cycle (`ceil(WRITE_PER_CYCLE) + 1`) on cyclic runs and `2` checkpoints on steady or `END_TIME` runs; set an integer `N > 0` to keep the latest `N` writes, or `0`/blank to keep all writes. `MAX_CO = 0` or blank gives a fixed time step of `MAX_DT` (`adjustTimeStep no`); the setup warns if the write interval is not a whole number of steps. `INIT_STEADY_ITER > 0` runs a steady initialization (`buoyantSimpleFoam` / `rhoSimpleFoam` / `simpleFoam`) before a transient solve (error on steady solvers).
- `[GLOBAL_SIM_CONTROL]`: `SOLVER = rhoPimpleFoam` (default: absolute p, energy equation, wall heat flux) or `pimpleFoam` (incompressible, kinematic p, no T: only for the flow through the displacer). `TURB_MODEL = laminar` (default), `kOmegaSST`, `kEpsilon`, `kOmega` (URANS; the GEOM wall column picks `low` = resolved y+ ~ 1 or `high` = wall functions), or `kOmegaSSTIDDES` (`kosstiddes`, transient-only hybrid RANS-LES). `N_OUTER_CORR = 1` is PISO (keep the Courant number around 1); for larger time steps use 3+ outer correctors. `RELAX_P/U/E = auto` writes no under-relaxation for transient runs: relaxing the transient compressible loop loses energy (half the compression work in a closed-cylinder test), the setup warns if you set them. `P_MAX_ITER` (default 1000) caps the GAMG iterations of p: a near-static gas (very slow piston) or a fine mesh stalls just above the 1e-8 tolerance and runs every solve to the cap, 50-100 is fine there.
- `[GLOBAL_MATERIAL]`: `GAS = air | nitrogen | helium | hydrogen | custom`, `CHARGE_PRESSURE`, `INIT_T` (both at the start angle, the gas mass follows from them), `TRANSPORT = const | sutherland`; `MOL_WEIGHT`, `CP`, `MU`, `PR` override the preset. `INIT_T_FIELD = matrix` (or a POR zone name) warm-starts the gas on the matrix temperature profile along z, same gas mass.

### Mesh motion
- `displacementInterpolation` along z between flat face zones: anchors (`ANCHOR_PIDS`) stay put, each body's `ZONE_PIDS` follow its motion table, points between two zones of one body move rigidly, end spaces stretch. bodies must be in line along z (gamma/beta engines, not alpha).
- one CSV for the whole engine: `theta` (deg, 0 to 360) plus one position column (m) per body, so the phase between bodies is fixed by the file.
- the setup moves each body from `REF_ANGLE` to the start angle before meshing (`START_ANGLE = auto` picks the angle with the least squash/stretch, so the bodies are usually shifted from where the STL has them; set `START_ANGLE` to mesh and start at a given angle), keeps `TDC_CLEARANCE` (`CLEARANCE_MODE = soft`: only the end of the stroke that comes too close is eased back with a smooth floor, the rest of the CSV profile is kept, a dwell stays flat; `scale` shrinks the whole stroke; `shift` offsets the whole path as before), checks zone order, flatness and deformation over the whole cycle, and prints stroke, peak velocity and acceleration per body. a body made of PIDs in a WALL file (piston crown, `FROM`) must seal at the meshing angle: inside its liner along z and covering the bore, else the setup stops before meshing. `MAX_DEFORMATION` blank or 0 = no limit.
- dry run before the flow run: `./runScript --meshOnly`, `./motionCheckScript`, then `./postScript --mesh` (cluster: `./submitScript --check` chains all three). it moves the mesh over one cycle, runs checkMesh every 45 deg, exports the moved meshes (`MESH_MOTION MOTION_FRAMES`, default 24 per cycle = every 15 deg) to `EnSightMotion`, and draws the `pvPostInternalSetup` slices and body surfaces as grey surface-with-edges in `postProcessing/meshImages`, one video per panel in `postProcessing/meshMovies`. `EnSightMotion` holds the whole mesh for every frame: delete it once you have looked at the videos.
- v2412 zone-order bug: the scripts reorder the face zones after topoSet (`meshUtilities/reorderFaceZones.py`).
- remeshing for strokes the deformed mesh can't take (piston TDC): `REMESH = auto` splits the cycle into segments (`meshes/segNN`), and a new segment starts wherever a gap has been squashed or stretched `REMESH_DEFORMATION` times (2-3; lower = more meshes) relative to its meshing angle. `REMESH_ANCHOR` selects where each segment is meshed: `startpoint` (default, meshed at the segment start angle) or `midpoint` (meshed at the optimal mid-stroke angle that minimizes worst squash/stretch over the segment — cutting max deformation to ~√R or allowing fewer segments for the same limit; `runScript` saves `points0` at the midpoint and runs a 1-step `moveDynamicMesh` via `system/controlDictPreDeform` to pre-deform `points` to the segment start angle before `checkMesh` and `mapFieldsPar`). at each segment end the run maps onto the next mesh (`mapFieldsPar`, loop in `meshUtilities/remeshRun.py`) and `foamLibs/remeshMassFix` puts the gas mass back (scale of p and rho, about 1e-4 per map). the run restarts at `REMESH_DT` (1e-6 s) after each map and ramps up again, only with an adjustable time step (`MAX_CO > 0`): a fixed step restarts at the full `MAX_DT`. `GAP_CELLS_Z` (6) refines thin end gaps in z at each meshing angle. each map adds a little heat in the restart steps (~0.2-0.4 K mean gas T), so use as few segments as the cells allow. a map that didn't finish (job ended between the new mesh and the mass fix) is finished first when `runScript` is resubmitted: `remeshMassFix -combine` removes `remeshCover` only as its very last step, and `remeshRun.py` treats a remeshed time that still has it as unfinished.
- chamber zones: `HOT_CHAMBER_ZONES` and `COLD_CHAMBER_ZONES` in `[MESH_MOTION]` (`auto`, `none`, or two motion zone PIDs) define `hotChamber` / `coldChamber` `cellZone`s along z and `chamber_hot` / `chamber_cold` `volFieldValue` function objects.

### Crank drive
`[MESH_MOTION] DRIVE = crank`: the gas pressure forces turn a flywheel instead of a prescribed speed. the custom motion solver is in `foamLibs/stirlingMotion` and is compiled by the run scripts (`wmake libso`). each step: `I dω/dt = Σ F_body·dz/dθ − load − friction`.

```ini
[MESH_MOTION]
DRIVE = crank
INERTIA = 0.05          # kg m2
LOAD = generator        # speed | torque | damper | generator
GEN_K = 1               # V s/rad
GEN_R_LOAD = 10         # ohm
GEN_R_INT = 0           # ohm
LOAD_TORQUE = 0         # N m (LOAD torque)
LOAD_DAMPING = 0        # N m s (LOAD damper)
FRICTION_TORQUE = 0     # N m
FRICTION_COEFF = 0      # N m s
P_BUFFER = charge       # pressure behind the bodies
```

`FREQ` is the start speed. the crank state is saved at the write times (restarts continue from it), log in `postProcessing/crank/<start>/crank.dat`. endTime is still `N_CYCLES/FREQ`, so a run whose speed changes covers about `N_CYCLES` cycles.

### Through-flow: inlets, outlets, steady solvers
for pipes, ducts and exhaust stacks. `SOLVER = rhoSimpleFoam` (steady compressible), `buoyantSimpleFoam` (steady, gravity `GRAVITY = 0 0 -9.81`, for hot stacks), `simpleFoam` (steady incompressible), or the transient `rhoPimpleFoam` / `buoyantPimpleFoam` (transient compressible with gravity) / `pimpleFoam`. steady runs use `N_ITER` / `WRITE_ITER` in `[GLOBAL_CONTROL]` and stop early on residuals. transient runs that are not cyclic set `END_TIME` (s) and `WRITE_INTERVAL` (blank = `END_TIME`/20) instead of the cycle keys; post averages over the last 10 % of the run (`--avgTime` to change). inlets and outlets are BC groups on PIDs:

```ini
[WALL-stack]
BC_GROUPS = stackIn stackOut stackWall
stackIn = PIDS inlet U massFlow 0.5 T fixed 600     # kg/s into the domain, inlet T
stackOut = PIDS outlet P fixed 1e5                   # static pressure (Pa), T fixed <T> = backflow T
stackWall = PIDS wall T convective 10 300
```

`U massFlow <kg/s>`, `U velocity <m/s>` (normal, into the domain), `U velocity <ux> <uy> <uz>`, `P total <Pa>` (inlet), `P totalAtm <Pa>` / `P hydrostatic <Pa>` (hydrostatic total-pressure inlet), `P fixed <Pa>` (outlet), `P atmosphere <Pa>` / `P atm <Pa>` (open hydrostatic outlet for buoyant solvers). pressures are absolute; for incompressible runs they are converted to kinematic gauge p. inlet turbulence from `TURB_INTENSITY` (0.05) and `TURB_LENGTH` (auto = 0.07 x hydraulic diameter). heat flux / convective / fixed T walls as before. `postInternal.py` adds per group `MDOT_<group>` (+ into the domain), `P_<group>`, `T_<group>`, `MDOT_IMBALANCE` and `P_DROP`, and for steady runs `flowConvergence.png` (residuals, flow, p, T vs iteration).

### Fans and porous zones
- `FAN-<name>.stl`: planar disk across the duct, `[FAN-<name>] FAN_PRESSURE_RISE = <Pa>` in the direction of the disk normal. snappy makes an internal faceZone, `createBaffles` turns it into a cyclic `fan` jump after the zero directory is made.
- `POR-<name>.stl`: closed solid, its inside becomes a cellZone with a Darcy-Forchheimer pressure drop: `RESISTANCE = coeffs` (`D`, `F` along `E1` `E2`), `wireMesh` (Gedeon-Wood screens from `POROSITY`, `WIRE_DIA`) or `fit` (`DP_DATA = v1 dp1 v2 dp2 ...` over `DP_LENGTH`). for `wireMesh`, `COEFFS = local` (default) works out the drag and h·a in every cell and step from the local flow (the flow through a regenerator swings from 0 to ~20 m/s, one fixed velocity got h·a half of the cycle mean and 1/7 at peak flow); `COEFFS = ref` takes constants at `REF_VELOCITY`, which is otherwise only used for the table the setup prints. `HEAT = none | fixed | solved` exchanges h·a·(Ts − T) with the matrix (`HA` W/m3/K or `auto` from the wire-mesh correlation): `fixed` holds the matrix at `SOLID_T` (heater, cooler, heat exchanger core), `solved` evolves it from (1−ε)·`SOLID_RHO`·`SOLID_CP` (regenerator, transient only, heat into the gas = heat out of the matrix exactly). For non-`randomFiber` zones with `HEAT = solved`, `CONDUCTION = yes` (default `no`) adds anisotropic solid conduction (`OUT_OF_PLANE_DIR`, `IN_PLANE_K`, `OUT_OF_PLANE_K`, `WALL_CONTACT_PIDS`, `WALL_CONTACT`). `SOLID_T = <T at -z> <T at +z>` starts the matrix linear along z. `MOVES_WITH = <body>` for a regenerator inside the displacer. the sources are compiled at run time (needs a compiler where the solver runs). post: `HEAT_POR-<name>` (W into the gas), `TS_MEAN_POR-<name>`.
- steel wool in an end space: `RESISTANCE = randomFiber` with `WIRE_DIA` (fibre), `SOLID_MASS` (kg), `SOLID_RHO`, `SOLID_CP`, `SOLID_K`, `MOVES_WITH = mesh`, `HEAT = solved`. the POR box fills the end space and is squashed with the mesh, the fibres stay in their cells (mass kept exactly, also across remeshing). drag and h·a blend metal-felt data (Gedeon-Wood) into single fibres in cross flow for very loose wool, heat also conducts through the wool (`SOLID_K`·φ/3, best case) and radiates (`RADIATION = yes`), and `WALL_CONTACT_PIDS` / `WALL_CONTACT` (0-1, a guess, run it lower and higher) let the hot plate heat the wool directly. no measured data at 95-99 % porosity, so treat the results as an estimate.

### Decomposition and cluster
two modules: `[GLOBAL_COMPUTE_SETUP]` is per run, `[CLUSTER_ENVIRONMENT]` is per cluster (hidden in `DEFAULT_MODULES` until you take `defaultClusterEnvironment` out of that line).

- `[GLOBAL_COMPUTE_SETUP]`: `NUM_PROCS`, `LOCAL_PROCS`, `NODES`, `NODELIST`, `JOB_NAME` (auto = case dir), `RUN_TIME`, `MOTION_TIME`, `EXPORT`, `POST_CPUS`, `POST_TIME` and the decomposition. `EXCLUSIVE = True` takes whole nodes with all their memory; `False` shares the node (small meshes on a few cores) and asks for `MEM_PER_CPU` per core (blank = the cluster default, which can be small). `CPUS_PER_TASK` (blank = 1) gives each MPI rank that many cores, so fewer ranks spread over the node (e.g. 48 x 4 on a 192-core node puts two ranks per 8-core L3 group; OpenFOAM is memory-bandwidth bound). aim for about 5-15k cells per rank and time ~100 steps of two layouts before a long run.
- `[CLUSTER_ENVIRONMENT]`: `ACCOUNT`, `MODULES`, `MPI_RUN` (parallel launcher inside a Slurm job, default `srun`; e.g. `/usr/bin/mpirun` where Open MPI can't start under srun), `PARTITION`, `POST_MODULES`, `POST_MEM`, `POST_ENV`, `POST_CONFIG`, `PVBATCH`, `GSHEET`, `COPY_BACK`, `LOCAL_SCRATCH` (default `True`: single-node Slurm jobs stage into `$SLURM_TMPDIR` and archive `processor*` + `meshes` into a single `restart.tar` on exit/`SIGTERM` to avoid Lustre file-quota limits; set `False` to run directly in the case directory). blank `ACCOUNT` / `MODULES` / `POST_MEM` drop those lines (in-house clusters).

`DECOMP_METHOD = scotch` by default; on clusters without scotch use `hierarchical` (or `simple`) with `DECOMP = auto` (split chosen for the task count of each run, subdomains close to cubes) or `DECOMP = nx ny nz` (the product must equal `NUM_PROCS`). avoid thin slabs along the stroke, GAMG stalls on them near TDC. the scripts set numberOfSubdomains on every run, so the same case runs on the cluster and locally. inside Slurm jobs the scripts set `UCX_VFS_ENABLE=n`: UCX's file-system thread segfaulted in random MPI launches on some HPC clusters (the remesh loop starts dozens per cycle).

`runScript` keeps the mesh (`.meshDone`): running it again continues the solve from the latest time. remove `processor*` and `.meshDone` to remesh. the setup writes `system/meshSignature` (meshing dicts, motion zones, geometry as meshed); if a rerun of the setup changes it, `runScript` and `motionCheckScript` stop and ask for a remesh instead of using a mesh that no longer matches (e.g. a new MOVE body without its motion zone).

`submitScript` submits `runScript` and then `postScript` (afterok). `--noPost` skips the post job, `--post` submits only `postScript`, `--check` does the mesh motion dry run. the post job uses `POST_MODULES` (needs python3 + numpy, pvbatch and ffmpeg), `POST_CPUS`, `POST_MEM`, `POST_TIME`, `PVBATCH`. run the setup again on whichever cluster the case runs on: the scripts hold absolute paths to this repo, and a different `NUM_PROCS` needs a remesh.

### Post-processing
`postScript` (Slurm job or `./postScript`) runs the summary, the gsheet push (`GSHEET = True`), the images, the videos and the Drive copy-back (`COPY_BACK = True`); a failed step is logged and the rest still run. by hand:

```bash
python3 /path/to/caseSetup/postUtilities/postInternal.py [cases ...] [--avgCycles N] [--gsheet]
python3 /path/to/caseSetup/postUtilities/gsheetInternal.py [cases ...] [--comment "text"] [--dryRun]
pvbatch --force-offscreen-rendering /path/to/caseSetup/postUtilities/pvPostInternal.py [--every N] [--lastCycles N] [--panels slice,surface,volume,clip]
python3 /path/to/caseSetup/postUtilities/imagesToMovies.py [--fps N]
```

images are set up like pvPost: `pvPostInternalSetup` in the case (copied there by the setup, kept if it exists) lists the slices (`NAMES`, `NORMALS`, `ORIGINS` = center | loc | x,y,z, `FOLLOW` = a body so a z slice moves with the displacer, `ZONE_OUTLINE` = draw the porous zones on the slices, default True), the surface patches and views, the variables and `[MOVIES] FPS`. `[VOLUME]` draws volume renderings (the gas resampled to a regular grid of `RESAMPLE` points along the longest side, opacity from `OPACITY` / `OPACITY_RAMP`, moving bodies as translucent context, box outline only with `OUTLINE True`) and `[CLIP]` clipped half volumes (`NORMALS` like `-Y` point at the removed half and the camera); `VOLUME_IMG` / `CLIP_IMG` switch them. variables (equation, label, range auto | symmetric | [min, max], colour map) are in `postUtilities/default/defaultInternalVariables`; ranges are fixed over the run. output: `postProcessing/images/<panel>/` (one png per written time) and `postProcessing/movies/<case>_<panel>.mp4`. the porous zones (regenerator, steel wool) are part of the gas in every slice, volume and clip: foamToEnsight writes each cellZone as its own part and only the unzoned cells as `internalMesh`, pvPostInternal merges them back. pvbatch renders on one core, a fine mesh with every panel type can take hours: use `--panels` or `--every` if `POST_TIME` is tight.

`summary.csv`, `pV.png` (last cycles overlaid, compressible) and `cycleConvergence.png` (work per body, mean gas T, mass drift, heat per BC group and crank speed per cycle) in the case folder: run info (`STATUS`, `CPU_INFO`, `CELL_COUNT`, `MESH_TIME`, `DECOMPOSE_TIME`, `TOPOSET_TIME`, `CHECKMESH_TIME`, `MAPPING_TIME`, `SOLVE_TIME`, `POST_TIME`, plus `*_AVG`/`*_STD`/`*_MEDIAN` across remesh segments), cycles done (allowing up to 2 steps / 0.1% of a cycle for OpenFOAM's `Time::end()` stopping slightly before `endTime`), work per body and `AVG_ENERGY`/`AVG_POWER` over the last N cycles, gas p/T/rho, chamber averages (`T_MEAN_HOT_CHAMBER`, `P_MEAN_HOT_CHAMBER`, etc.), face pressures, and for compressible runs mass drift, p-V work and heat per BC group; for the crank drive also speed, load and generator power. solver checks over the same cycles, from the solver logs: `COURANT_MAX`, `COURANT_ABOVE_1` (share of steps above 1, with `N_OUTER_CORR 1` keep it near 0) and `P_CAP_FRACTION` (share of steps whose final p solve stopped at `P_MAX_ITER`); both print a warning when they matter. `gsheetInternal.py` pushes the summary to the database sheet, one row per run found by JOB + NAME (the folder above `CASES/` and the case folder; `CASENAME` is not used; `--status TEXT` pushes stage status updates such as `Meshing` / `Solving` / `Post-processing`). settings: `~/.config/caseSetup/gsheet.ini`

```ini
[gsheet]
sheetID = <sheet id, or the sheet URL>
worksheet =
credentials = ~/.config/caseSetup/internal_cfd_credentials.json
```

or `INTERNAL_GSHEET_*`. keep the service account key out of git. the gsheet and Drive steps run in their own shell with `POST_ENV` activated (a venv with `gspread`, `google-auth`, `google-api-python-client`, e.g. `~/gdrive_env`) and `POST_CONFIG` as the settings folder (blank = `~/.config/caseSetup`; it has to be on a disk the compute nodes see). clusters whose compute nodes have no internet: set `GSHEET = False` and `COPY_BACK = False` and push from the login node, both scripts take several cases at once.

### Copy back to Google Drive
`postUtilities/copyBackInternal.py [cases ...] [--dryRun] [--noImages]` uploads the run data to `<folder>/<JOB>/<case>/` on Google Drive, keeping the case's sub-paths: logs and Slurm `.out` files, `internalSetup`, `fullCaseSetupDict`, `pvPostInternalSetup`, `summary.csv` and plots, `system/**`, every `postProcessing/**/*.dat`, `postProcessing/probes*`, `postProcessing/lines*/*.csv`, the images and the videos. only new or changed files are uploaded (md5 against Drive), so rerunning it is cheap. it is the last step of `postScript` (`COPY_BACK = True` in `[CLUSTER_ENVIRONMENT]`). settings: `~/.config/caseSetup/drive.ini`

```ini
[drive]
folderID = <folder id, or the folder URL>
credentials = ~/.config/caseSetup/internal_cfd_credentials.json
```

or `INTERNAL_DRIVE_FOLDER` / `INTERNAL_DRIVE_CREDENTIALS`, or `--config` / `--folderId`. the folder has to be on a Shared Drive (service accounts have no storage of their own) and shared with the service account as Content manager. needs `google-api-python-client` and `google-auth`.

### Demo cases
`internalDemoCase/CASES/staticDemo` (heated/cooled box, no motion) and `internalDemoCase/CASES/motionDemo` (displacer with a dwell profile and side gap, plus a piston crown). run `internalSetup.py` in either, then `./runScript`.

### Not available yet
dedicated regenerator outlets (`REGN`; the regenerator itself works as a `POR` zone), conjugate heat transfer in the heater/cooler walls, `--continue` (extend a finished run by N cycles), motion along axes other than z, alpha engines (cylinders side by side with different motions).

---

## Thermo-Mechanical FEA (`feaSetup`) and GUI (`src/`)

- **`feaSetup.py`** sets up 3D thermo-mechanical CalculiX (`ccx`) FEA cases from a `feaSetup` INI file (`-s fea` or a cluster-specific template, `--new`, `--modules`, `-m`/`--meshOnly`, `-r`/`--remesh`). It meshes CAD parts into CalculiX tetrahedral meshes (`meshUtilities/ccxMesh.py`), maps CFD thermal/pressure loads (`cfdToCcx.py`), computes kinematic loads (`kinematics.py`), and writes `.inp` decks and cluster submission scripts (`writeCcx.py`).
- **FEA post-processing** (`postUtilities/postFea.py`, `pvPostFea.py`, `gsheetFea.py`, `copyBackFea.py`) extracts stress/temperature/displacement summaries, renders ParaView images, pushes rows to Google Sheets, and syncs results to Drive.
- **Desktop GUI (`src/`)** provides a graphical interface for analyzing, comparing, and monitoring `internalSetup` CFD cases, importing CSV data, browsing Google Drive, and tailing remote SSH/Slurm cluster runs. Install GUI dependencies with `pip install -r requirements-gui.txt` and launch with `python3 -m src` (or `python3 -m src.ui.main_window`).
- **AWS Burst Orchestration (`awsUtilities/` & `setupTemplates/internal-aws`)** provides ephemeral AWS ParallelCluster lifecycle, preflight, cost-guarded submission, Secrets Manager credential unpacking, divergence monitoring, and Apptainer container build/shim tooling (`awsPreflight.py`, `awsClusterUp.py`, `awsSubmit.py`, `awsClusterDown.py`, `awsKillAll.py`).

---

## Directory Structure

```
caseSetup/
├── caseSetup.py                    # Main entry point (command-line interface)
├── utilities.py                    # Core geometry/suspension utilities
├── writeSystem.py                  # OpenFOAM system/ directory generators
├── writeConstant.py                # OpenFOAM constant/ directory generators
├── writeScripts.py                 # Solver and cluster script generators
├── internalSetup.py                # Internal flow (Stirling) entry point
├── feaSetup.py                     # Thermo-mechanical FEA (CalculiX) entry point
├── writeCcx.py                     # CalculiX .inp deck and cluster script writer
├── cfdToCcx.py                     # CFD-to-FEA thermal/pressure load mapping
├── kinematics.py                   # Rigid-body kinematics for FEA loads
├── setupCore.py                    # Shared config/geometry plumbing (both tools), __version__
├── writeInternal.py                # Internal flow dict, BC, motion and script writers
├── motionUtilities.py              # Motion tables, zone checks, clearance, gap refinement
├── geometryIO.py                   # STL/OBJ PID reader and writers
├── testing.py                      # Development/testing utilities
├── compileFiles.sh                 # PyInstaller compilation script
├── README.md                       # This file
│
├── setupTemplates/                 # Case setup templates
│   ├── default/                    # Standard automotive aerodynamics setup (plain bash scripts)
│   │   ├── defaultANSA/            # ANSA mesh configuration
│   │   ├── defaultBCTemplates/     # Boundary condition templates
│   │   ├── defaultCluster/         # Cluster/HPC submission configs
│   │   ├── defaultDicts/           # OpenFOAM dict templates
│   │   ├── defaultPost/            # Post-processing setup
│   │   ├── defaultRefinements/     # Mesh refinement definitions
│   │   └── defaultSetup/           # Ride-height & general config
│   ├── default-fast/               # quick-test variants of default
│   ├── default-fast-linear/
│   ├── default-local/              # plain bash example with local paths (demo case)
│   ├── f1-2026/                    # F1 2026 setup
│   ├── fea/                        # CalculiX FEA setup (local/generic)
│   ├── fea-alliance/               # CalculiX FEA setup (Alliance HPC)
│   ├── internal/                   # internalSetup templates (defaultSetup, defaultBCTemplates, defaultDicts, defaultCluster)
│   ├── internal-aws/               # internalSetup templates for AWS ParallelCluster burst
│   ├── internal-otr/               # internalSetup templates for OTR cluster
│   ├── internal-relaxed/           # same with looser p/U/e tolerances (tests only, mass drifts ~1 % over 20 cycles)
│   ├── local/                      # Slurm scripts, of2206
│   ├── local2606/                  # Slurm scripts, of2606
│   ├── otr2606/                    # Ontario Tech Racing setup, of2606
│   └── otr/                        # Ontario Tech Racing setup, of2206
│       ├── defaultANSA/
│       ├── defaultBCTemplates/
│       ├── defaultCluster/
│       ├── defaultDicts/
│       ├── defaultPost/
│       ├── defaultRefinements/
│       ├── defaultFidelity/        # Fidelity-specific settings
│       └── defaultSetup/
│
├── zeroTemplates/                  # OpenFOAM time-zero (initial condition) templates
│   ├── boundaryConditions/         # BC definitions for walls, inlets, outlets
│   ├── models/                     # Turbulence model templates
│   └── solvers/                    # Solver-specific templates (simpleFoam, pimpleFoam, etc.)
│
├── foamLibs/                       # OpenFOAM code compiled by the run scripts (wmake)
│   ├── stirlingMotion/             # crank drive motion solver, slidingWallVelocity BC
│   └── remeshMassFix/              # gas mass after a remesh map, cover fill, warm start
├── internalDemoCase/               # staticDemo and motionDemo internal cases
│
├── meshUtilities/                  # Mesh generation & analysis tools
│   ├── reorderFaceZones.py         # puts the motion zones first (v2412 zone-order bug)
│   ├── decompCoeffs.py             # hierarchical/simple split for the run's task count
│   ├── remeshRun.py                # remesh loop: next segment, map, graft the new mesh
│   ├── abMorphBenchmark.py         # A/B snappy vs cfMesh mesh + morph quality benchmark
│   ├── ccxMesh.py                  # CalculiX tetrahedral meshing utilities
│   ├── ansaMesh.py                 # ANSA mesh import/export utilities
│   ├── fidelityMesh.py             # Fidelity mesh integration
│   ├── getStats.py                 # mesh quality metrics
│   └── _obsolete/                  # Legacy mesh scripts
│
├── postUtilities/                  # Post-processing & results analysis
│   ├── pvPost.py                   # ParaView automation & field extraction
│   ├── postInternal.py             # internal case summary (work, power, heat, crank speed)
│   ├── gsheetInternal.py           # pushes internal summaries to the database sheet
│   ├── copyBackInternal.py         # copies internal run data back to Google Drive
│   ├── pvPostInternal.py           # internal case images (pvbatch, pvPostInternalSetup)
│   ├── imagesToMovies.py           # one mp4 per image panel (ffmpeg)
│   ├── postFea.py                  # FEA summary and metrics
│   ├── pvPostFea.py                # FEA ParaView rendering
│   ├── gsheetFea.py                # pushes FEA summaries to Google Sheets
│   ├── copyBackFea.py              # copies FEA run data back to Google Drive
│   ├── postRun.py                  # Post-run analysis orchestration
│   ├── summary.py                  # Results summary generation
│   ├── plotForces.py               # Force coefficient visualization
│   ├── forceConvergencePlot.py     # Convergence analysis
│   ├── createMovies.py             # Animation generation
│   ├── pptGeneration.py            # PowerPoint report generation
│   ├── resultLogWriter.py          # Results logging
│   ├── gsheetExport.py             # Google Sheets export
│   ├── estimateStatisticalError.py # Uncertainty quantification
│   ├── changeCoeff.py              # Force coefficient post-processing
│   ├── forceBinPlot.py             # Force bin plots
│   ├── binPlotForces_v2_0.py       # Force bin plots (v2)
│   ├── archiveData.py              # Archives finished cases
│   ├── removePostPro.py            # Removes post-processing output
│   ├── postProReportGen.py         # Report generation orchestrator
│   ├── postProReportTemplate/      # LaTeX report templates
│   ├── pptGeneration/              # PowerPoint templates
│   ├── default/                    # Default config & setup files
│   └── _obsolete*.py               # Legacy post-processing scripts
│
├── preUtilities/                   # Pre-processing utilities
│   ├── archiveCase.py              # Case archival/backup utilities
│   ├── copyTrial.py                # Trial case copying/cloning
│   └── rideHeightPointGenerator.py # picks the ride-height runs from a vehicle-dynamics export, builds the maps
│
├── rideHeightUtils/                # **Suspension Kinematics System**
│   ├── doubleWishbonePushrodKinematics.py  # Core kinematic solver
│   ├── suspensionHardpoints_template.cfg   # Hardpoint geometry template
│   ├── suspensionHardpoints_template.json  # JSON format alternative
│   ├── rideHeightConfig                    # Ride-height configuration
│   └── suspensionAnimator.py               # suspension motion GIF (--animateSuspension)
│
├── awsUtilities/                   # AWS ParallelCluster burst orchestration & Apptainer shims
├── src/                            # Desktop telemetry GUI (`python3 -m src`)
└── documentation/                  # Project documentation
    └── source/                     # LaTeX/technical documentation
```

---

## Core Modules

### caseSetup.py - main entry point

the command-line entry point. it links the geometry, sets up the mesh, solver and BCs, and runs the ride-height study if it's turned on.

**Usage**:
```bash
# Standard case setup
python caseSetup.py 

# Create new caseSetup template
python caseSetup.py --new

# Ride-height study: set RUN_RIDE_HEIGHT = True in caseSetup, then run normally.
# caseSetup builds the child cases and re-runs itself in each one with --rideHeightMode.
# --rideHeightMode on its own is for debugging a child case: it skips the ride height
# mapping module and doesn't relink the geometries (which also stops it looping).
python caseSetup.py

# Suspension motion GIF over the ride-height map (links the geometry, skips the rest)
python caseSetup.py --animateSuspension

# Options:
#  -s, --setup            Setup template type (default: 'default')
#  -d, --controlDict      Write controlDict only
#  --new                  Create new caseSetup file
#  --modules              Show available modules
#  --postProDict          Copy post-processing config
#  --rideHeightMode       ride-height tool and debugging only (sets up one child case)
#  --animateSuspension    suspension motion GIF (needs USE_KINEMATIC_SOLVER = True)
```

### Creating a custom setup template from an existing template

Use `--setup` to select a directory under `setupTemplates`. To create a custom setup based on an existing one, copy the complete setup directory rather than only its `defaultSetup` subdirectory. The other directories contain the matching boundary-condition, OpenFOAM dictionary, post-processing, refinement, and cluster templates used by `caseSetup`.

For example, create a local setup called `mySetup` from the repository's `default` setup:

```bash
cd /path/to/caseSetup
cp -R setupTemplates/default setupTemplates/mySetup
```

Then edit the copied default settings:

```text
setupTemplates/mySetup/defaultSetup/
```

Typical files to customise include:

- `defaultModules` and `defaultOrder` — which setup modules are available and their order.
- `defaultGlobalControl`, `defaultGlobalSimControl`, and `defaultTitles` — general run and case defaults.
- `defaultGlobalRefinement` and `defaultGeometry` — mesh and geometry defaults.
- `defaultPVPost` and `defaultPost` — post-processing defaults.
- `defaultRideHeight` and `defaultCornering` — optional motion and cornering defaults.

Run the case using the copied template:

```bash
python caseSetup.py --setup mySetup
```

The value passed to `--setup` must match the directory name exactly. Keep the complete directory layout from the source template, including `defaultBCTemplates`, `defaultDicts`, `defaultPost`, `defaultRefinements`, and `defaultCluster`. If the custom template is intended for a cluster, update its `defaultCluster/slurm/clusterDict` paths and commands for that machine. Existing generated cases are not changed when the template is edited; regenerate or rerun `caseSetup` as appropriate.

### utilities.py - core geometry & kinematics engine

does most of the heavy lifting:
- loads and parses the suspension hardpoints (CFG/INI)
- drives the kinematic solver (DoubleWishbonePushrodSolver)
- works out the per-component transforms (WHEEL, UCA, LCA, ROCKER, PUSHROD, DAMPER, TIE)
- transforms the OBJ/STL geometry
- builds the ride-height child cases

main functions:
- `calculateRideHeights()` - pitch, roll, heave and wheel motion from the ride-height file
- `_load_suspension_kinematics_setup()` - load hardpoints and sanity-check the kinematic setup
- `_compute_component_transforms()` - per-component translation/rotation/pivot from the solver state
- `transformGeom()` - apply the per-component transforms to the geometry files
- `transformGeometryByPIDRegex()` - PID-aware geometry transform with regex matching

### writeSystem.py - OpenFOAM system directory

writes the `system/` dir:
- `blockMeshDict` - background mesh
- `snappyHexMeshDict` - refinement & snapping
- `decomposeParDict` - parallel decomposition
- `controlDict` - time stepping & output
- `fvSchemes`, `fvSolution` - discretisation & solver schemes

### writeConstant.py - OpenFOAM constant directory

writes the `constant/` dir:
- turbulence model
- material properties
- geometry BC patches
- transport properties

### writeScripts.py - job submission & run scripts

writes the cluster/run scripts:
- Slurm job scripts or plain bash, from the template's clusterDict
- mesh, solve, export, post pipelines
- job monitoring and result export
- needs a couple of tweaks in clusterDict (see below)

### meshUtilities/ - mesh tools

- **ansaMesh.py**: ANSA mesh import/export
- **fidelityMesh.py**: meshing in Cadence Fidelity (WIP)
- **getStats.py**: mesh quality metrics (aspect ratio, orthogonal quality, etc.)

### postUtilities/ - results processing

- **pvPost.py**: automated ParaView field images (pressure, velocity, etc.)
- **plotForces.py**: force coefficient time history and convergence plots
- **summary.py**: compact summary with the aero coefficients
- **pptGeneration.py**: auto powerpoint report
- **postProReportGen.py**: LaTeX technical report

### rideHeightUtils/ - suspension kinematics

#### doubleWishbonePushrodKinematics.py
the kinematic solver for a double-wishbone + pushrod corner:
- solves the 3D linkage constraints
- outputs per ride-height: wheel center, rotation (camber/toe), rocker angle, damper stroke
- feeds `utilities.py` for the geometry transform

#### suspensionHardpoints_template.cfg
the suspension geometry for each corner (FL, FR, RL, RR).

per-corner sections `[SUSP_FL]`, `[SUSP_FR]`, `[SUSP_RL]`, `[SUSP_RR]`:
- kinematic points:
  - `WHEEL_CENTER_STATIC` - static wheel position
  - `UCA_F_INNER`, `UCA_R_INNER`, `UCA_OUTER_STATIC` - upper control arm chassis/wheel mounts
  - `LCA_F_INNER`, `LCA_R_INNER`, `LCA_OUTER_STATIC` - lower control arm chassis/wheel mounts
  - `TIE_INNER`, `TIE_OUTER_STATIC` - tie rod mounts
  - `PUSHROD_OUTER_STATIC` - pushrod-to-rocker joint
  - `ROCKER_PIVOT`, `ROCKER_AXIS` - rocker rotation center and axis
  - `ROCKER_PUSHROD_JOINT_REF`, `ROCKER_DAMPER_JOINT_REF`, `ROCKER_DAMPER_CHASSIS` - rocker joint refs
  - `WHEEL_AXIS_LOCAL`, `WHEEL_FORWARD_LOCAL` - wheel orientation vectors
  - `RACK_AXIS` - direction the tie-rod inner joint slides for steering (optional, default `0 1 0`, only the steered front corners use it)

- part keywords: `<CORNER>_<COMPONENT>_PID = <keyword>`, e.g. `FL_PUSHROD_PID = flprod`
  - the key decides the transform: the corner (`FL`, `FR`, `RL`, `RR`, must match the section) and the component, one of `UCA`, `LCA`, `ROCKER`, `PUSHROD`, `DAMPER`, `TIE`, `WHEEL`, `UPRIGHT` (the upright and anything bolted to it, e.g. brake ducts, takes the wheel's pose). a key with another component stops with an error.
  - the value is matched as a plain substring of the PID names (OBJ groups / STL solids), case-sensitive. the keyword itself can be anything, `flprod` is just a name.
  - each keyword belongs to one key, using it twice is an error. a part matched by two keywords is fine as long as they're the same corner and component.
  - more than one part for a component (e.g. two halves of a wishbone, brake duct on the upright): add an extra section with a `CORNER` line, its `PID` keys go to that corner:

    ```ini
    [FL_EXTRA]
    CORNER = fl
    UPRIGHT_PID = flbrakeduct
    UCA_PID = flucarear
    ```

  - parts no keyword matches keep their place with a warning, `SUSP_REQUIRE_ALL_PIDS_MATCHED = True` makes that an error. the per-part log next to each output geometry (`*.susp_pid_transform.json` / `.csv`) shows what moved.

---

## Compilation

PyInstaller builds a standalone executable (handy for deployment):

```bash
bash compileFiles.sh
```

you get `dist/caseSetup` with all the templates and utilities bundled in.

---

## Troubleshooting

### Kinematic Solver Fails
- check the hardpoint CFG syntax (INI format, exact key names)
- make sure all the required keys are there (see the template)
- check the suspension geometry is actually feasible (no links crossing)

### Geometry Misaligned After Transform
- check the PID keywords match the geometry group names
- check the ride-height input (corner displacements too big?)
- check the pivot points in the hardpoint CFG

### "PID scan skipped" / Unmatched PID
- "PID scan skipped" means a geometry couldn't go through the PID-aware path (unsupported or binary), so it falls back to simple wheel translation. use ASCII OBJ/STL for the suspension parts.
- "Unmatched PID" means a hardpoint keyword doesn't show up in any part/group name. check the keyword is a substring of the real part name (case-sensitive), or add an extra section with another keyword (see the hardpoint template docs).
- check the per-part transform log next to each output geometry (`*.susp_pid_transform.json` / `.csv`) to see what actually moved.
- check `HARDPOINT_SCALE` matches the unit of your hardpoint coordinates (`0.001` for mm).

### Cornering (SRF) Errors
- **"CORNER_RADIUS must be a positive number"**: set `CORNER_RADIUS` in `[CORNERING_SETUP]`, or give a per-point `corner_radius` column in the ride-height CSV.
- **"CORNER_RADIUS is too small for this domain"**: the radius breaks `CORNER_RADIUS >= CORNER_CLEARANCE_FACTOR * (DOMAIN_SIZE_y / 2)`. bump `CORNER_RADIUS`, shrink `DOMAIN_SIZE` in y, or drop `CORNER_CLEARANCE_FACTOR`.
- **`SIM_SYM = half` warning**: cornering isn't laterally symmetric so it's forced to `full`. set `SIM_SYM = full` to quiet it.
- **no velocity field in post**: cornering averages `UrelMean` not `UMean`. the post tools catch this on their own, just make sure the case was actually solved with cornering on.

### Memory Issues with Large Meshes
- turn on parallel decomposition in `system/decomposeParDict`
- back off the refinement in `snappyHexMeshDict`
- split the case into smaller domains

---

## Performance & Scalability

- mesh generation: ~minutes (depends on refinement)
- kinematic solve: ~ms per ride-height point
- geometry transform: ~seconds per component (depends on OBJ/STL size)
- CFD solve: hours to days (use the HPC for production runs)

---

## Version History

| Version | Date | Changes |
|---------|------|---------|
| **5.0.0** | 2026 | `internalSetup` for internal flows / Stirling engines (moving mesh, remeshing with mass fix, cfMesh backend + A/B morph benchmark, crank drive + generator load, porous regenerator and steel wool with solid heat, through-flow and fans, `postInternal` summary/images/volume renders/videos, gsheet and Drive copy-back), `feaSetup` thermo-mechanical CalculiX FEA pipeline, `awsUtilities` AWS ParallelCluster burst tooling, and `src/` desktop telemetry GUI |
| 4.2.3 | 2026 | PolyForm Noncommercial license, SRF cornering dict/meshing fixes, ride-height fixes, ride-height point selector (`preUtilities/rideHeightPointGenerator.py`), gsheet push by header name with ride height and yaw, IDDES delta update, suspension animation (`--animateSuspension`) |
| 4.2.2 | 2026 | cornering (SRF): rotating-frame solver/BC/field setup, kinematic ride height solver, ride height mapping|
| 4.1.1 | 2025 | updates to postProcessing and ANSA mesh integration |
| 4.0 | 2024 | complete re-write with multi-setup template framework |
| 3.* | 2024 | more functionality |
| 2.* | 2023 | added functionality for porous media and wheel MRF |
| 1.* | 2022 | Birth of this concept |

---

## License & Attribution

built on OpenFOAM and community work. see the individual module headers for specific acknowledgments.

---

## Support & Contact

for issues, questions or contributions, check the docs or ping the maintainers.
