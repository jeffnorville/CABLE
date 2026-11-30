from pathlib import Path
import sys, json, shutil
from netCDF4 import Dataset,num2date
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import cable_baseline_checks as checks
root=checks.EXPERIMENT
source=root/'met_remaining_years.nc'
target=root/'met_remaining_years_rebased.nc'
shutil.copy2(source,target)
with Dataset(target,'r+') as ds:
    v=ds['time']
    offset=float(v[0])
    first=num2date(offset,v.units,calendar=getattr(v,'calendar','standard'))
    v[:]=v[:]-offset
    v.units='seconds since '+first.strftime('%Y-%m-%d %H:%M:%S')
folder=checks.setup_run('split_remaining_years_rebased',target,
                        root/'split_first_year/restart_out.nc')
checks.run_model(folder)
rows=checks.compare(root/'continuous_with_soil/out_cable.nc',folder/'out_cable.nc',
                    checks.CORE,slice(17520,70128))
with Dataset(root/'continuous_with_soil/out_cable.nc') as a, Dataset(folder/'out_cable.nc') as b:
    ta=num2date(a['time'][17520:],a['time'].units)
    tb=num2date(b['time'][:],b['time'].units)
    time_match=all(x==y for x,y in zip(ta,tb))
report=json.loads((root/'checks.json').read_text())
report['restart_continuation_rebased']=rows
report['rebased_restart_time_match']=time_match
report['restart_note']='Original slices retained nonzero time offsets; rebased continuation uses its own origin and time starting at zero. Both experiments retained.'
(root/'checks.json').write_text(json.dumps(report,indent=2))
print('rebased timestamp match',time_match)
print(json.dumps(rows,indent=2))
