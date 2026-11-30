# CABLE first-run handoff — 9 October 2026

The supplied Tumbarumba example has run successfully in WSL. Open `09_cable_first_run_inspection.ipynb` first: it already contains executed tables and plots, with explanations of the files and units. This is an Australian forest installation check; it does not validate Saudi crops or irrigation inference.

## What is where

| Location | Purpose |
|---|---|
| `/home/jnorville/projects/CABLE/src/offline` | Supplied example forcing, parameter files and namelist |
| `/home/jnorville/projects/CABLE/bin/cable` | Compiled model executable |
| `/home/jnorville/projects/CABLE/runs/tumba_first_20261009_01` | Initial example run |
| `/home/jnorville/projects/CABLE/runs/tumba_repeat_20261009_01` | Independent repeat |
| `/home/jnorville/projects/CABLE/runs/baseline_checks_20261009/continuous_with_soil` | Full example with soil outputs enabled; notebook default |
| `/home/jnorville/venvs/cable-analysis` | Isolated Python analysis environment and registered kernel |
| `outputs/cable_baseline` beside this document | Exported CSVs, plots and numerical check reports |

In a run folder, `cable.nml` chooses input files, output files and model options. The parameter namelists supply vegetation and soil parameters. The meteorological NetCDF supplies the time-varying weather. `out_cable.nc` contains model results; the restart NetCDF stores state for continuation. `console.log` and the model log record execution diagnostics. Keep separate run folders for each experiment.

## Inspect the results

1. In VS Code connected to WSL, open `/mnt/c/Users/jeffn/Toolsets/setecsandbox/eastern/09_cable_first_run_inspection.ipynb`.
2. Select the **CABLE analysis (WSL)** kernel. If it is not listed, choose `/home/jnorville/venvs/cable-analysis/bin/python` as the interpreter.
3. Read the saved outputs first. Run All regenerates the analysis from the default WSL run. When WSL output is inaccessible, the notebook uses the exported CSV snapshots.

The example contains 70,128 half-hourly records covering 2002–2005. Flux rates are converted to millimetres per interval before aggregation. Daily and annual totals use interval start dates, avoiding a spurious final day in 2006. Negative evaporation values are retained as signed fluxes.

## Completed checks and limits

- Independent full runs: all 94 numerical output variables matched exactly.
- Enabling soil output: all 11 common variables matched exactly.
- First year alone: all 13 common variables matched the corresponding continuous run exactly.
- Core flux and soil outputs contain no nonfinite values. ET components agree with total ET to floating-point precision.
- CABLE's final internal cumulative water imbalance is approximately −0.000643 mm over four years.
- A budget reconstructed from exported states and fluxes has approximately −3.07 mm residual. It is retained as an unresolved diagnostic, not certified as closure. The source uses additional snow/sublimation corrections in its internal balance, whereas exported evaporation uses vaporization latent heat.
- A naive forcing-file slice produced incorrect output dates and LAI at month boundaries. Rebasing its time origin restored matching dates and LAI. Small state and flux differences remain after restart: maximum ET difference is about 0.00432 mm per half hour, and maximum soil-moisture difference is 0.000169 m³/m³. Exact restart equivalence is not established. Both experiments and comparison reports are retained.

The CABLE source was not modified. The comparison run folders contain their own inputs/configuration. `outputs/cable_baseline/checks.json` and `summary.json` preserve detailed results and provenance.

## Next work for Qaryat

`08_qaryat_cds_hourly_cable_tseb.ipynb` is the prepared ERA5-Land acquisition notebook. Its default is a short offline smoke-test plan, with downloads disabled. Six offline checks passed, including synthetic NetCDF/ZIP input and accumulation conversions. No CDS data have been downloaded; WSL has not been given CDS credentials.

The next concrete step is a short Qaryat weather download and a CABLE forcing adapter, then a rainfed crop baseline. The intermediate CSV is not yet a CABLE-ready forcing file. The current input reader supports separate wind and temperature/humidity measurement heights (`za_uv`, `za_tq`), allowing the ERA5 10 m wind and 2 m temperature/humidity distinction to be preserved.

Before irrigation inference, establish crop/LAI inputs, soil properties, spin-up and the satellite ET target and uncertainty. The installed current CABLE version also differs from the version used by Lopez et al.; reproducing their results requires reconciling those settings and irrigation changes.
