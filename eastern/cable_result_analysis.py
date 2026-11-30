"""Inspect the supplied single-site CABLE baseline and export auditable tables."""
from pathlib import Path
import json
import shutil

import numpy as np
import pandas as pd
import xarray as xr

FLUXES = {'Rainf':'precipitation_mm', 'Evap':'ET_mm', 'TVeg':'transpiration_mm',
          'ESoil':'soil_evaporation_mm', 'ECanop':'canopy_evaporation_mm',
          'Qs':'surface_runoff_mm', 'Qsb':'drainage_mm'}


def analyze(output_nc, export_dir):
    output_nc, export_dir = Path(output_nc), Path(export_dir)
    export_dir.mkdir(parents=True, exist_ok=True)
    with xr.open_dataset(output_nc) as source:
        ds = source.load()
    if any(ds.sizes.get(d, 1) != 1 for d in ['x','y','patch']):
        raise ValueError('This reader is for the supplied single-site/patch example only.')
    ds = ds.squeeze(['x','y','patch'], drop=True)
    time = pd.DatetimeIndex(ds.time.values)
    steps = np.diff(time.asi8) / 1e9
    if not len(steps) or not np.all(steps == steps[0]):
        raise ValueError('Forcing output is not regular in time.')
    dt = float(steps[0])
    # Output is interval-ending. Group flux amounts by interval START date.
    start = time - pd.Timedelta(seconds=dt)
    frame = pd.DataFrame(index=start)
    frame.index.name = 'interval_start'
    inventory = []
    for name,var in ds.data_vars.items():
        if 'time' not in var.dims:
            continue
        a = np.asarray(var.values, dtype=float)
        inventory.append({'variable':name,'units':var.attrs.get('units',''),
                          'dimensions':str(var.dims), 'nonfinite_values':int((~np.isfinite(a)).sum()),
                          'minimum':float(np.nanmin(a)), 'maximum':float(np.nanmax(a))})
    for name,col in FLUXES.items():
        unit = ds[name].attrs.get('units','')
        if unit not in ['kg/m^2/s','mm/s']:
            raise ValueError(f'Unexpected {name} units: {unit}')
        frame[col] = ds[name].values * dt
    for name in ['Qle','Qh','Rnet','Tair','Fwsoil','LAI','Wbal','Ebal','CanopInt','SWE']:
        frame[name] = ds[name].values
    if ds.SoilMoist.attrs.get('units') != 'm^3/m^3':
        raise ValueError('Inspect soil moisture units before converting to storage.')
    # In this implementation wb includes liquid+ice volume; wbliq=wb-wbice.
    # Match cbl_soilsnow_main.F90: liquid density 1000, ice density 921 kg/m3.
    layer_mm = (ds.SoilMoist - ds.SoilMoistIce) * ds.zse * 1000
    frame['soil_liquid_storage_mm'] = layer_mm.sum('soil').values
    frame['soil_frozen_storage_mm'] = (ds.SoilMoistIce * ds.zse * 921).sum('soil').values
    frame['total_storage_mm'] = (frame.soil_liquid_storage_mm + frame.soil_frozen_storage_mm
                                 + frame.CanopInt + frame.SWE)
    for i in range(ds.sizes['soil']):
        frame[f'layer_{i+1}_theta'] = ds.SoilMoist.isel(soil=i).values
    daily = frame[list(FLUXES.values())].resample('D').sum()
    mean_cols = ['Qle','Qh','Rnet','Tair','Fwsoil','LAI']
    daily = daily.join(frame[mean_cols].resample('D').mean())
    stock_cols = ['soil_liquid_storage_mm','soil_frozen_storage_mm','total_storage_mm',
                  'Wbal','Ebal'] + [f'layer_{i+1}_theta' for i in range(ds.sizes['soil'])]
    daily = daily.join(frame[stock_cols].resample('D').last())
    daily.index.name = 'date'
    daily.to_csv(export_dir/'baseline_daily.csv')
    annual = daily[list(FLUXES.values())].groupby(daily.index.year).sum()
    annual.index.name = 'year'
    annual.to_csv(export_dir/'baseline_annual_fluxes.csv')
    pd.DataFrame(inventory).to_csv(export_dir/'variable_inventory.csv',index=False)
    # Stocks are end-of-step values. Omit the first flux when closing between
    # the first recorded state and the final recorded state.
    net = (frame.precipitation_mm-frame.ET_mm-frame.surface_runoff_mm-frame.drainage_mm)
    independent_residual = net.iloc[1:].sum() - (frame.total_storage_mm.iloc[-1]-frame.total_storage_mm.iloc[0])
    # cable_checks.F90 excludes its first ten steps from Wbal accumulation.
    post_startup_residual = net.iloc[10:].sum() - (frame.total_storage_mm.iloc[-1]-frame.total_storage_mm.iloc[9])
    component_residual = (frame.ET_mm - frame.transpiration_mm
                          - frame.soil_evaporation_mm - frame.canopy_evaporation_mm)
    summary = {'scope':'Tumbarumba supplied forest example; not Qaryat irrigation validation',
               'source_file':str(output_nc), 'steps':len(time), 'step_seconds':dt,
               'first_output_timestamp':str(time[0]),'last_output_timestamp':str(time[-1]),
               'flux_date_convention':'sum interval amounts grouped by interval-start date',
               'final_model_cumulative_water_imbalance_mm':float(frame.Wbal.iloc[-1]),
               'independent_stock_flux_residual_mm':float(independent_residual),
               'independent_residual_after_first_10_steps_mm':float(post_startup_residual),
               'model_balance_window':'cable_checks.F90 excludes ktau<=10 from Wbal accumulation',
               'external_budget_status':'Exported Evap uses vaporization latent heat; internal balance additionally corrects soil/snow sublimation. External residual retained, not certified as closure.',
               'maximum_ET_component_residual_mm_per_step':float(component_residual.abs().max()),
               'core_nonfinite_values':int((~np.isfinite(frame.select_dtypes('number').values)).sum()),
               'negative_ET_steps':int((frame.ET_mm<0).sum()),
               'negative_ET_interpretation':'signed condensation retained; not automatically an error',
               'soil_layer_thickness_m':ds.zse.values.tolist(),
               'parameter_vegetation_type':int(ds.iveg.values),
               'annual_flux_totals_mm':annual.reset_index().to_dict('records')}
    (export_dir/'summary.json').write_text(json.dumps(summary,indent=2))
    checks = output_nc.parent.parent/'checks.json'
    if checks.exists():
        shutil.copy2(checks,export_dir/'checks.json')
    return daily, annual, summary
