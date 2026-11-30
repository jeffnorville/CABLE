"""Run isolated CABLE baseline/restart checks inside the user's WSL checkout.

Run with the cable-analysis virtualenv. The supplied example is a forest site,
not a validation of Saudi pivot irrigation. No model source is edited.
"""
from pathlib import Path
import json
import re
import shutil
import subprocess

import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'runs'
EXPERIMENT = RUNS / 'baseline_checks_20261009'
REFERENCE = RUNS / 'tumba_first_20261009_01'
REPEAT = RUNS / 'tumba_repeat_20261009_01'
CORE = ['Evap', 'TVeg', 'ESoil', 'ECanop', 'Qle', 'Qs', 'Qsb',
        'SoilMoist', 'SoilTemp', 'CanopInt', 'SWE', 'Fwsoil', 'LAI']


def subset_netcdf(source, target, selection):
    with Dataset(source) as src, Dataset(target, 'w', format='NETCDF4_CLASSIC') as dst:
        for name, dim in src.dimensions.items():
            count = len(range(*selection.indices(len(dim)))) if name == 'time' else len(dim)
            dst.createDimension(name, None if dim.isunlimited() else count)
        dst.setncatts({k: src.getncattr(k) for k in src.ncattrs()})
        for name, var in src.variables.items():
            attrs = {k: var.getncattr(k) for k in var.ncattrs()}
            fill = attrs.pop('_FillValue', None)
            kwargs = {'fill_value': fill} if fill is not None else {}
            out = dst.createVariable(name, var.dtype, var.dimensions, **kwargs)
            out.setncatts(attrs)
            index = tuple(selection if d == 'time' else slice(None) for d in var.dimensions)
            out[:] = var[index] if index else var[...]


def setup_run(name, forcing, restart=None):
    folder = EXPERIMENT / name
    folder.mkdir(exist_ok=False)
    for name in ['pft_params.nml', 'cable_soilparm.nml']:
        shutil.copy2(ROOT/'src/offline'/name, folder/name)
    (folder/'gridinfo_CSIRO_1x1.nc').symlink_to(ROOT/'src/offline/gridinfo_CSIRO_1x1.nc')
    (folder/'met.nc').symlink_to(forcing)
    text = (REFERENCE/'cable.nml').read_text()
    text = re.sub(r"filename%met\s*=\s*'[^']*'", "filename%met = 'met.nc'", text)
    text = re.sub(r'output%soil\s*=\s*\.FALSE\.', 'output%soil = .TRUE.', text, flags=re.I)
    if restart:
        text = re.sub(r"filename%restart_in\s*=\s*'[^']*'",
                      "filename%restart_in = '" + str(restart) + "'", text)
    (folder/'cable.nml').write_text(text)
    return folder


def run_model(folder):
    with (folder/'console.log').open('w') as log:
        result = subprocess.run([str(ROOT/'bin/cable')], cwd=folder,
                                stdout=log, stderr=subprocess.STDOUT, timeout=180)
    text = (folder/'console.log').read_text()
    if result.returncode or 'Finished.' not in text or not (folder/'out_cable.nc').exists():
        raise RuntimeError(f'CABLE failed in {folder}:\n{text[-5000:]}')
    print('Completed', folder.name, flush=True)


def compare(left, right, variables=None, left_slice=None):
    checks = []
    with Dataset(left) as a, Dataset(right) as b:
        variables = variables or sorted(set(a.variables) & set(b.variables))
        for name in variables:
            if name not in a.variables or name not in b.variables:
                continue
            x, y = a[name][:], b[name][:]
            if left_slice is not None and 'time' in a[name].dimensions:
                idx = tuple(left_slice if d == 'time' else slice(None) for d in a[name].dimensions)
                x = a[name][idx]
            if x.shape != y.shape:
                checks.append({'variable': name, 'shape_match': False})
                continue
            x, y = np.ma.filled(x, np.nan), np.ma.filled(y, np.nan)
            diff = np.abs(x.astype(float) - y.astype(float))
            checks.append({'variable': name, 'shape_match': True,
                           'exact_equal': bool(np.array_equal(x, y, equal_nan=True)),
                           'max_abs_difference': float(np.nanmax(diff)) if diff.size else 0,
                           'units': getattr(a[name], 'units', '')})
    return checks


def main():
    EXPERIMENT.mkdir(exist_ok=False)
    forcing = ROOT/'src/offline/TumbaFluxnet.1.3_met.nc'
    with Dataset(forcing) as ds:
        n = len(ds.dimensions['time'])
        dt = float(ds['time'][1] - ds['time'][0])
    split = 365 * 24 * 2  # first calendar year, 30-minute forcing
    assert n == 70128 and dt == 1800
    first_met, second_met = EXPERIMENT/'met_first_year.nc', EXPERIMENT/'met_remaining_years.nc'
    subset_netcdf(forcing, first_met, slice(0, split))
    subset_netcdf(forcing, second_met, slice(split, n))
    full = setup_run('continuous_with_soil', forcing)
    first = setup_run('split_first_year', first_met)
    run_model(full)
    run_model(first)
    second = setup_run('split_remaining_years', second_met, first/'restart_out.nc')
    run_model(second)
    report = {
        'scope': 'supplied Tumbarumba forest example; installation/numerical checks only',
        'input_records': n, 'step_seconds': dt, 'split_after_records': split,
        'repeatability': compare(REFERENCE/'out_cable.nc', REPEAT/'out_cable.nc'),
        'soil_output_toggle': compare(REFERENCE/'out_cable.nc', full/'out_cable.nc', CORE),
        'split_first_year': compare(full/'out_cable.nc', first/'out_cable.nc', CORE, slice(0, split)),
        'restart_continuation': compare(full/'out_cable.nc', second/'out_cable.nc', CORE, slice(split, n)),
        'restart_loaded': 'Overwriting initialisations' in (second/'console.log').read_text(),
        'model_commit': subprocess.check_output(['git','rev-parse','HEAD'], cwd=ROOT, text=True).strip(),
    }
    (EXPERIMENT/'checks.json').write_text(json.dumps(report, indent=2))
    for name in ['repeatability', 'soil_output_toggle', 'split_first_year', 'restart_continuation']:
        rows = report[name]
        print(name, 'exact:', sum(r.get('exact_equal',False) for r in rows), '/', len(rows), flush=True)
        if name == 'restart_continuation':
            print(json.dumps(rows, indent=2), flush=True)
    print(EXPERIMENT/'checks.json', flush=True)


if __name__ == '__main__':
    main()
