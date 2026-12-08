# dsmcInitialise+ time-step output

Date: 2026-06-26

## Goal

Port the dsmcInitialise+ diagnostic time-step calculation from
`/home/superxcx/code/DSMC/refcode/hyStrath` into this OF-v1706 branch so that
`log.dsmcInitialise+` prints the control-file replacement values needed by the
text-control workflow:

- `deltaT`
- `steadyStateTime`
- `totalTime`

## Changes

- Added `dsmcCloud::printInitialiseTimeStepCalculation(...)`.
- Called it only in the `dsmcInitialise+` clear-fields constructor path, after
  existing parcels are cleared and before constant properties are constructed.
- Kept the reference formula:
  - mixture average molecular mass from `dsmcInitialiseDict` number densities
    and `constant/dsmcProperties` molecular masses;
  - thermal speed from `maxwellianMostProbableSpeed`;
  - characteristic speed as `flowSpeed + thermalSpeed`;
  - characteristic length from global mean cell volume;
  - `deltaT = characteristicLength/characteristicSpeed*CTC`;
  - `naver = CAC*maxDomainLength/thermalSpeed/deltaT + 1`;
  - `steadyStateTime = naver*deltaT`;
  - `totalTime = steadyStateTime + sampleSteps*deltaT`.

## Implementation notes

- The implementation is not a direct master-only copy of the reference code.
  All ranks participate in mesh-stat reductions, while only master prints the
  diagnostic block. This avoids invalid collective behavior for future
  parallel initialisation use.
- The diagnostic function prints warnings and skips calculation if required
  dictionary entries or mesh statistics are missing, instead of aborting
  initialisation.
- It only prints suggested control-file replacement values; it does not write
  `controlDict` or `fieldPropertiesDict`.

## Verification

Command:

```bash
source doc/scripts/build-dsmcFoam.sh
```

Result:

- `libdsmcFoam+` rebuilt successfully.
- `dsmcFoam+` rebuilt successfully.
- `dsmcInitialise+` rebuilt successfully.
- New binary:
  `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/platforms/linux64IccDPInt32Opt/bin/dsmcInitialise+`

The build emitted existing OpenFOAM template instantiation warnings from the
v1706 headers, but no compilation or link errors.

## Case test

Case:

```bash
run/hyStrath/dsmcFoam+/test_inputma/zb-cylinder-react-omp8
```

Command:

```bash
source /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/doc/scripts/env.sh
cd /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/run/hyStrath/dsmcFoam+/test_inputma/zb-cylinder-react-omp8
bash initialise.sh
```

Result:

- Workflow completed with exit status 0.
- The local rebuilt binary was used:
  `/home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/platforms/linux64IccDPInt32Opt/bin/dsmcInitialise+`.
- `log.dsmcInitialise+` contains the new `DSMC Time Step Calculation` block.
- The text-control post step parsed `deltaT`, `steadyStateTime` and `totalTime`
  from the log and updated the run dictionaries.

Final values:

- `constant/dsmcProperties`: `nEquivalentParticles 2.537273e+9`
- `system/controlDict`: `deltaT 1.000000e-7`, `endTime 4.000000e-4`,
  `writeControl timeStep`, `writeInterval 1000`, `naver 2000`
- `system/fieldPropertiesDict`: `resetAtOutputUntilTime 2.001000e-4`
- `system/paraControl.txt`: updated to the same derived values

Final initialisation log:

- `Total number of cells: 60000`
- `Initial no. of parcels: 0 added parcels: 600103, total no. of parcels: 600103`
- Final parcels/cell: `600103/60000 = 10.0017`

Follow-up fix during the test:

- The old `nEquivalentParticles` correction used parcel-count feedback from the
  first initialise log. With an initial value of `1e15`, the first run can
  create only a few parcels, so stochastic rounding makes the correction
  inaccurate.
- `gui/dsmc_text_control.py` now prefers the deterministic calculation
  `nEquivalentParticles = totalNumberDensity*meanCellVolume/targetParcelsPerCell`
  when the new log fields are available. It falls back to the old parcel-count
  method only for older logs.

## Text-control particle count output

`gui/dsmc_text_control.py --show` and `show | true` in `system/paraControl.txt`
now print a separate `Initialise particle counts` block using
`log.dsmcInitialise+`:

- actual parcels from `Initial no. of parcels ... total no. of parcels`
- cell count from `Total number of cells`, with mesh-header fallback
- actual parcels/cell
- expected parcels/cell and expected parcels from
  `totalNumberDensity*meanCellVolume/nEquivalentParticles`, when the new
  time-step diagnostic block is available

Verified on `zb-cylinder-react-omp8`:

```text
Initialise particle counts:
  actual parcels         600103
  cells                  60000
  actual parcels/cell    10.00171667
  expected parcels/cell  9.99999946
  expected parcels       6.000000e+5
```
