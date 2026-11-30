from pathlib import Path
from netCDF4 import Dataset,num2date
import numpy as np
root=Path('/home/jnorville/projects/CABLE/runs/baseline_checks_20261009')
with Dataset(root/'continuous_with_soil/out_cable.nc') as a, Dataset(root/'split_remaining_years/out_cable.nc') as b:
    split=17520
    print('TIME',num2date(a['time'][split],a['time'].units),num2date(b['time'][0],b['time'].units))
    for name in ['Tair','Rainf','SWdown','LAI','Evap','SoilMoist']:
        x=np.asarray(a[name][split:]).reshape(len(b.dimensions['time']),-1)
        y=np.asarray(b[name][:]).reshape(len(b.dimensions['time']),-1)
        diff=np.max(np.abs(x-y),axis=1)
        where=np.where(diff>0)[0]
        print(name,'changed records',len(where),'first',where[:5].tolist(),
              'max',float(diff.max()),'last',float(diff[-1]))
        if name=='LAI':
            for i in where[:8]:
                print(num2date(b['time'][i],b['time'].units),x[i],y[i])
    print('ET signed change mm',float((b['Evap'][:]-a['Evap'][split:]).sum()*1800))
    print('soil at join full previous',a['SoilMoist'][split-1].flatten())
with Dataset(root/'split_first_year/restart_out.nc') as r:
    print('soil restart',r['wb'][:].flatten())
