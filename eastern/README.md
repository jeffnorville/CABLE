# Eastern CABLE workflow (WSL/Linux)

These notebooks and helpers were copied from the Eastern Windows repository.
Work here for CABLE modelling; the original Windows files remain unchanged.

## Open and run

In a WSL terminal:

```bash
cd ~/projects/CABLE
code .
```

Open `eastern/09_cable_first_run_inspection.ipynb` for the tested forest baseline,
or `eastern/08_qaryat_cds_hourly_cable_tseb.ipynb` for Qaryat weather preparation.
Select `/home/jnorville/venvs/cable-analysis/bin/python` as the notebook kernel.
The notebooks accept either the repository root or this folder as the working directory.

Notebook 08 retains the production period/site settings and has downloads disabled.
The completed downloads have been copied to `eastern/outputs/cds_cable_pilot`;
processing uses these files without another CDS request. Tiny precipitation
packing artefacts are corrected with an audit; larger inconsistencies stop processing.

No credentials were copied. Future CDS requests need your WSL CDS configuration.
The existing analysis environment can process the downloaded data without credentials.
For a new environment, install `requirements.txt` in a Python virtual environment,
or use `cds_cable_environment.yml` with conda. Both are analysis environments;
the Fortran executable is built separately using the upstream build instructions.

## Layout and scope

- `../src/`: upstream Fortran source; `../bin/cable`: compiled executable.
- `../runs/`: existing local baseline/restart experiments, ignored by Git.
- `outputs/`: downloaded and derived data, ignored by Git.
- `cds_hourly_forcing.py`: CDS planning, point extraction and hourly conversion.
- `cable_result_analysis.py`: single-site model output analysis.
- `cable_baseline_checks.py`: historical baseline experiment driver. It refuses
  to overwrite the existing experiment directory; inspect before rerunning.
- `tmp/`: regression checks and historical restart diagnostics. Restart diagnostic
  scripts create run folders and should not be run over existing experiments.
- `CABLE_BASELINE_HANDOFF.md`: historical results and scientific limitations.

This is preparation for a Lopez-style experiment, not a completed irrigation
inversion. The supplied forest case is an installation check. Crop/LAI, soil,
spin-up, satellite ET targets and a CABLE-ready Qaryat forcing adapter remain.
Small restart differences and the reconstructed external budget residual remain
documented limitations.

Do not commit credentials, downloads or model outputs. Commit reusable code and
configurations explicitly on `codex/eastern`.
