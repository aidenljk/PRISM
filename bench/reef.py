"""Reduce matched raw ReefBench runs. See README.md for the four folder names. Requires NumPy."""
from pathlib import Path
import numpy as np
import csv
import sys
data=Path(sys.argv[1])
rows=[]
for label in ['control','beam','control-disp','beam-disp']:
    path=data/label
    if not path.is_dir(): continue
    disp=label.endswith('disp')
    for pair in ([(7,1009)] if disp else [(7,1009),(42,4093)]):
        if not all((path/(str(seed)+'.exr')).is_file() for seed in pair):continue
        def read(seed):
            p=path/(str(seed)+'.exr')
            a=np.fromfile(p,offset=p.stat().st_size-270*(480*12+8),dtype='<f4').reshape(270,-1)
            assert (a.view('<i4')[:,0]==np.arange(270)).all()
            assert (a.view('<i4')[:,1]==5760).all()
            return a[:,2:].reshape(270,3,480)[:,::-1,:].transpose(0,2,1).astype(float)
        a,b=[read(s) for s in pair]
        assert np.isfinite(a).all() and np.isfinite(b).all()
        y1,y2=[ar@np.array([.2126,.7152,.0722]) for ar in [a,b]]
        y=(y1+y2)*.5
        reg=y.reshape(3,90,4,120).mean(axis=(1,3)).ravel()
        mse=.5*((a-b)**2@np.array([.2126,.7152,.0722]))/(y*y+(.02*y.mean())**2)
        r=[label,*pair]
        for seed in pair:
            metrics=dict(x.split('=',1) for x in (path/f'spectralgi/renders/reef-{seed}/render.txt').read_text().splitlines() if '=' in x)
            assert metrics['denoiser']=='NONE' and metrics['gpu_used']=='true'
            r.extend([metrics['gpu_iterations'],metrics['seconds']])
        r.extend([f'{mse.mean():.6f}',f'{np.median(mse):.6f}',f'{np.percentile(mse,99):.6f}',f'{y.mean():.6f}'])
        r.extend(f'{v:.6f}' for v in reg)
        rows.append(r)
        print(*r[:11])
    if 'beam' in label and any(x[0]==label for x in rows):
        def avg(name):return np.mean([np.array(row[7:],float) for row in rows if row[0]==name],axis=0)
        if any(x[0]==label.replace('beam','control') for x in rows):
            rr=avg(label)/avg(label.replace('beam','control'))
            print('relative changes: mse, median, p99, mean, 12 regions', ((rr-1)*100).round(2))
if len(rows)==6:
    with (Path(__file__).parent/'results/reef.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['technique','seed_a','seed_b','passes_a','seconds_a','passes_b','seconds_b','twin_relmse','median','p99','mean_Y']+['region_'+str(i) for i in range(12)])
        writer.writerows(rows)