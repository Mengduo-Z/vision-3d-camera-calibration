"""Read raw DICe fields in pixels and compare with the project's custom DIC on common points."""
import argparse, csv, re, subprocess, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as s:
        return list(csv.DictReader(s))

def save(name, table):
    with (ROOT/name).open("w", encoding="utf-8-sig", newline="") as s:
        w=csv.DictWriter(s,fieldnames=table[0].keys())
        w.writeheader()
        w.writerows(table)

def load_dic(path, xy):
    names=['COORDINATE_X','COORDINATE_Y','DISPLACEMENT_X','DISPLACEMENT_Y','SIGMA']
    order={tuple(p):i for i,p in enumerate(xy)}
    seen=set()
    field=np.full((len(xy),2),np.nan)
    header=None
    for line in path.read_text(encoding="utf-8-sig",errors="replace").splitlines():
        row=re.split(r'[\s,;]+',line.lstrip('# ').strip().upper())
        if set(names).issubset(row):
            header=[row.index(n) for n in names]
            continue
        if not header or not row[0] or line.strip().startswith('#'):
            continue
        try:
            x,y,u,v,sigma=[float(row[i]) for i in header]
        except (ValueError,IndexError):
            raise ValueError(f"{path}: unexpected row {line[:80]}")
        point=(x,y)
        if point not in order or point in seen:
            raise ValueError(f"{path}: unknown or repeated pixel coordinates {point}. Check input pair, subset grid and units.")
        seen.add(point)
        if np.all(np.isfinite([u,v,sigma])) and sigma>=0:
            field[order[point]]=[u,v]
    if not seen:
        raise ValueError(f"{path}: no data. Expected fields {names}")
    return field

def rms(values):
    return float(np.sqrt(np.mean(values**2))) if len(values) else np.nan

def metrics(mm,xy,f,layer,ok):
    u,v=mm.T
    valid=ok.reshape(-1,3).sum(1)>=2
    pos=f[::3]
    height=np.full(len(pos),np.nan)
    height[valid]=np.nanmedian(np.where(ok,v,np.nan).reshape(-1,3)[valid],axis=1)
    left,center,right=[valid & (pos>=a) & (pos<=b) for a,b in ((.05,.15),(.45,.55),(.85,.95))]
    if min(left.sum(),center.sum(),right.sum())<2:
        raise ValueError("Too few common points at one end or center. Inspect DICe matching before drawing conclusions.")
    xl,xr=np.median(pos[left]),np.median(pos[right])
    vl,vr=np.median(height[left]),np.median(height[right])
    bend=height-(vl+(vr-vl)*(pos-xl)/(xr-xl))
    e=np.full(len(ok),np.nan)
    for i in np.flatnonzero(ok):
        dx=xy[:,0]-xy[i,0]
        used=ok & (layer==layer[i]) & (abs(dx)<=80)
        span=dx[used]
        if len(span)>=5 and span.min()<0<span.max() and np.ptp(span)>=120:
            e[i]=100*np.polyfit(span*PITCH,u[used],1)[0]
    out=dict(down_mm=np.median(height[center]),bend_mm=np.median(bend[center]),
             vector_rms_mm=rms(np.hypot(u[ok],v[ok])),exx_rms_pct=rms(e[np.isfinite(e)]))
    for k,label in enumerate(['top','mid','bottom'],1):
        m=(layer==k) & (f>=.45) & (f<=.55) & np.isfinite(e)
        out[label+'_exx_pct']=np.median(e[m]) if m.any() else np.nan
    return out, bend, e

PITCH=28.7/30*.125

def compare(job, raw=None):
    key=job['case']
    data=read(ROOT/'custom'/(key+'.csv'))
    xy=np.array([(int(r['x']),int(r['y'])) for r in data])
    f=np.array([float(r['fraction']) for r in data])
    layer=np.array([int(r['layer']) for r in data])
    ref=np.array([(float(r['u_mm']),float(r['v_mm'])) for r in data])
    assert np.isclose(float(job['pitch_mm_px']),PITCH) and len(data)==255
    assert np.array_equal(layer,np.tile([1,2,3],85))
    if raw is None:
        return metrics(ref,xy,f,layer,np.ones(len(f),bool))[0]
    candidate=load_dic(raw,xy)*PITCH
    ok=np.isfinite(candidate).all(1)&np.isfinite(ref).all(1)
    a,pa,ea=metrics(ref,xy,f,layer,ok)
    b,pb,eb=metrics(candidate,xy,f,layer,ok)
    use=np.isfinite(pa)&np.isfinite(pb)
    mask=np.isfinite(ea)&np.isfinite(eb)
    dif=candidate[ok]-ref[ok]
    record=dict(case=key,n_common=int(ok.sum()),n_columns=int(use.sum()),n_strain=int(mask.sum()),
                u_rmse_mm=rms(dif[:,0]),v_rmse_mm=rms(dif[:,1]),bend_profile_rmse_mm=rms(pb[use]-pa[use]),
                exx_rmse_pp=rms(eb[mask]-ea[mask]))
    for k in a:
        record['custom_'+k]=a[k]
        record['dice_'+k]=b[k]
        record['delta_'+k.replace('_pct','_pp')]=b[k]-a[k]
    profiles=[dict(case=key,position_pct=100*p,custom_bend_mm=y,dice_bend_mm=z,delta_mm=z-y)
              for p,y,z in zip(f[::3],pa,pb)]
    return record,profiles

def find_result(folder):
    if not folder.exists():
        return None
    paths=[]
    for p in folder.iterdir():
        if p.suffix.lower() not in ('.csv','.txt') or not p.is_file():
            continue
        if 'COORDINATE_X' in p.read_text(encoding='utf-8-sig',errors='replace').upper():
            paths.append(p)
    if len(paths)>1:
        raise ValueError(f"Leave only one field export in {folder}")
    return paths[0] if paths else None

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dice',help='Path to a local DICe command-line executable')
    parser.add_argument('--water-only',action='store_true',help='Process only the three water-loading cases')
    args=parser.parse_args()
    jobs=read(ROOT/'pairs.csv')
    summary,curves,missing=[],[],[]
    for job in jobs:
        case=job['case']
        if args.water_only and not case.startswith('water_'):
            continue
        dest=ROOT/'results'/case
        dest.mkdir(parents=True,exist_ok=True)
        raw=find_result(dest)
        if raw is None and args.dice:
            subprocess.run([args.dice,'-i','jobs/'+case+'.xml'],cwd=ROOT,check=True)
            raw=find_result(dest)
            if raw is None:
                raise RuntimeError(f"No DICe field found in {dest}. Check output format.")
        if raw is None:
            missing.append(case)
            continue
        item,curve=compare(job,raw)
        summary.append(item)
        curves.extend(curve)
        print(case,'common points',item['n_common'],'bend difference (mm)',round(item['delta_bend_mm'],4))
    if missing:
        print('Missing DICe exports:',', '.join(missing))
    if summary:
        save('comparison.csv',summary)
        save('profiles.csv',curves)
        print('Wrote comparison.csv and profiles.csv for the available cases.')
    else:
        sys.exit('No DICe result found. See README.md. No comparison was produced.')

if __name__=='__main__':
    main()
