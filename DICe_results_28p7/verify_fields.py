"""Verify the DICe input headers and build common-point tables and pooled drift diagnostics."""
from pathlib import Path
import csv, json
from collections import Counter
import numpy as np
from compare import read as read_file,save,metrics,load_dic,PITCH,ROOT

def read(name):
    return read_file(ROOT/name)

def rms(a):
    a=np.asarray(a)
    return float(np.sqrt(np.mean(a*a)))

def main():
    report=ROOT/'analysis'
    report.mkdir(exist_ok=True)
    stats=[]
    points=[]
    pool=[]
    refs={r['case']:r for r in read('custom_summary.csv')}
    comparisons={r['case']:r for r in read('comparison.csv')}
    for job in read('pairs.csv'):
        key=job['case']
        raw=ROOT/'results'/key/'DICe_solution_0.txt'
        lines=raw.read_text(errors='replace').splitlines()
        hdr=next(i for i,line in enumerate(lines) if 'COORDINATE_X' in line)
        meta='\n'.join(lines[:hdr])
        for check in [job['reference'],job['target'],'Subset size: 53','Incremental correlation: false','USE_FEATURE_MATCHING']:
            if check not in meta:
                raise ValueError(f"{key}: check image pair or configuration: {check}")
        arr=np.loadtxt(lines[hdr+1:])
        assert np.all(np.isfinite(arr[:,1:3]))
        assert arr.shape[1]==8
        values={(x,y):(sigma,gamma,int(flag)) for _,x,y,u,v,sigma,gamma,flag in arr}
        base=read('custom/'+key+'.csv')
        xy=np.array([(int(r['x']),int(r['y'])) for r in base])
        f=np.array([float(r['fraction']) for r in base])
        layer=np.array([int(r['layer']) for r in base])
        a=np.array([[float(r['u_mm']),float(r['v_mm'])] for r in base])
        b=load_dic(raw,xy)*PITCH
        ok=np.all(np.isfinite(b),axis=1)&np.all(np.isfinite(a),axis=1)
        orig=metrics(a,xy,f,layer,np.ones(255,bool))[0]
        for k in orig:
            assert abs(float(refs[key][k])-orig[k])<1e-8
        am,ap,ae=metrics(a,xy,f,layer,ok)
        bm,bp,be=metrics(b,xy,f,layer,ok)
        good_e=np.isfinite(ae)&np.isfinite(be)
        assert np.isclose(bm['bend_mm'],float(comparisons[key]['dice_bend_mm']))
        qa=np.array([values.get(tuple(pt),(np.nan,np.nan,np.nan)) for pt in xy])
        gamma=qa[:,1]
        flags=Counter(int(s) for s in qa[:,2] if np.isfinite(s))
        jumps=np.linalg.norm(np.diff(b.reshape(-1,3,2),axis=0),axis=-1)
        r=np.linalg.norm((b-a)[ok],axis=1)
        vector_a=np.linalg.norm(a[ok],axis=1)
        vector_b=np.linalg.norm(b[ok],axis=1)
        summary=dict(case=key,rows=len(arr),common_points=int(ok.sum()),n_exx=int(good_e.sum()),flags=json.dumps(dict(flags)),
            gamma_median=np.nanmedian(gamma[ok]),gamma_p95=np.nanpercentile(gamma[ok],95),gamma_max=np.nanmax(gamma[ok]),
            max_neighbor_step_mm=np.nanmax(jumps),vector_difference_rms_mm=rms(r),vector_difference_p95_mm=np.percentile(r,95),
            vector_difference_max_mm=np.max(r),max_profile_difference_mm=np.nanmax(abs(bp-ap)))
        stats.append(summary)
        print(key,summary['flags'],'n',ok.sum(),'max gamma / step mm / abs vector difference mm / profile difference mm',
              np.round([summary[k] for k in ('gamma_max','max_neighbor_step_mm','vector_difference_max_mm','max_profile_difference_mm')],5))
        if key.startswith("zero_") and key!='zero_g1':
            pool.append((vector_a,vector_b,ae[good_e],be[good_e],r))
        for i,(x,y) in enumerate(xy):
            points.append(dict(case=key,x_px=x,y_px=y,layer=layer[i],position_pct=100*f[i],common=int(ok[i]),
                custom_u_mm=a[i,0],custom_v_mm=a[i,1],dice_u_mm=b[i,0],dice_v_mm=b[i,1],
                delta_u_mm=b[i,0]-a[i,0],delta_v_mm=b[i,1]-a[i,1],custom_exx_pct=ae[i],dice_exx_pct=be[i],
                delta_exx_pp=be[i]-ae[i],sigma=qa[i,0],gamma=qa[i,1],status_flag=qa[i,2]))
    assert len(stats)==10 and len(pool)==6
    va,vb,ea,eb,d=[np.concatenate(s) for s in zip(*pool)]
    s=dict(groups='G2-G7',n_points=len(va),n_exx=len(ea),custom_vector_rms_mm=rms(va),dice_vector_rms_mm=rms(vb),
        vector_difference_rms_mm=rms(d),custom_exx_rms_pct=rms(ea),dice_exx_rms_pct=rms(eb),exx_difference_rms_pp=rms(eb-ea))
    print(s)
    save('analysis/pooled_zero.csv',[s])
    save('analysis/quality.csv',stats)
    save('analysis/paired_fields.csv',points)
if __name__=='__main__':
    main()
