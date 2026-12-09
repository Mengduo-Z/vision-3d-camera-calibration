"""Verify center deflection by tracking individual high-contrast speckle features.

Run after creating rectified/manifest.csv and rectified/roi.csv. Output units
are mm on the rectification scale from measured 30 mm tag borders. Down is positive.
Requires OpenCV and NumPy. All image processing uses OpenCV 0-based coordinates.
"""
import csv
import argparse
from pathlib import Path

import cv2 as cv
import numpy as np


HERE = Path(__file__).resolve().parent
RECT = HERE.parent / "rectified"


def mean_image(rows):
    imgs = [cv.imread(str(RECT / r["image"]), cv.IMREAD_GRAYSCALE) for r in rows]
    return np.rint(np.mean(imgs, axis=0)).astype(np.uint8)


def initial_shift(ref, dst, mask, points):
    # Independent descriptor correspondences give a coarse displacement along
    # each portion of the specimen (the middle moves farther than the ends).
    detector = cv.SIFT_create(contrastThreshold=.015)
    k1,d1=detector.detectAndCompute(ref,mask)
    k2,d2=detector.detectAndCompute(dst,None)
    matcher = cv.BFMatcher()
    reverse = {m.queryIdx:m.trainIdx for m,n in matcher.knnMatch(d2,d1,k=2)
               if m.distance < .72*n.distance}
    pairs = [m for m,n in matcher.knnMatch(d1,d2,k=2)
             if m.distance < .72*n.distance and reverse.get(m.trainIdx)==m.queryIdx]
    x = np.float32([k1[m.queryIdx].pt for m in pairs])
    d = np.float32([k2[m.trainIdx].pt for m in pairs])-x
    # Allow large physical shifts. Reciprocal descriptor matches and a robust
    # per-longitudinal-bin consensus give the seed. LK measures the final shift.
    intervals=np.linspace(points[:,0,0].min(),points[:,0,0].max(),15)
    samples=[]
    for lo,hi in zip(intervals[:-1],intervals[1:]):
        b=(x[:,0]>=lo)&(x[:,0]<=hi)
        if b.sum()>=4:
            local = d[b]
            err = np.linalg.norm(local-np.median(local,axis=0),axis=1)
            keep = err <= max(4.,4*np.median(err))
            if keep.sum()>=4:
                samples.append([np.median(x[b,0][keep]),*np.median(local[keep],axis=0)])
    if len(samples)<8:
        raise ValueError('Insufficient feature support for the displacement initialization')
    samples=np.asarray(samples)
    return np.column_stack([np.interp(points[:,0,0],samples[:,0],samples[:,j]) for j in (1,2)])


def summarize(ref, dst, roi):
    # MATLAB stores the polygon vertices in 1-based pixel coordinates.
    corners = np.float32([[roi[f"{c}x"], roi[f"{c}y"]] for c in ["tl","tr","br","bl"]]) - 1
    mask = np.zeros_like(ref)
    cv.fillConvexPoly(mask, np.rint(corners).astype(int), 255)
    mask = cv.erode(mask, np.ones((41,41),np.uint8))
    # Oblique images lose contrast at the far end. Use the same relative
    # corner threshold within each longitudinal bin to sample both ends.
    # All selected features still have to pass the same two independent gates.
    bounds = np.linspace(corners[:,0].min(),corners[:,0].max(),15).astype(int)
    features = []
    for lo,hi in zip(bounds[:-1],bounds[1:]):
        local_mask = np.zeros_like(mask)
        local_mask[:,lo:hi] = mask[:,lo:hi]
        found = cv.goodFeaturesToTrack(ref,90,.02,11,mask=local_mask,blockSize=7)
        if found is not None:
            features.append(found)
    a = np.vstack(features)
    crit = (cv.TERM_CRITERIA_EPS|cv.TERM_CRITERIA_MAX_ITER, 60, .01)
    cv.cornerSubPix(ref,a,(4,4),(-1,-1),crit)
    guess=initial_shift(ref,dst,mask,a)
    kw = dict(winSize=(31,31),maxLevel=1,criteria=crit,flags=cv.OPTFLOW_USE_INITIAL_FLOW)
    b, ok, _ = cv.calcOpticalFlowPyrLK(ref,dst,a,np.float32(a+guess[:,None,:]),**kw)
    back, ok2, _ = cv.calcOpticalFlowPyrLK(dst,ref,b,a.copy(),**kw)
    err = np.linalg.norm((back-a)[:,0],axis=1)
    use = ok.ravel().astype(bool) & ok2.ravel().astype(bool) & (err<.35)
    corr = np.zeros(len(a))
    for i in np.flatnonzero(use):
        x = cv.getRectSubPix(ref,(23,23),tuple(a[i,0])).astype(float).ravel()
        y = cv.getRectSubPix(dst,(23,23),tuple(b[i,0])).astype(float).ravel()
        corr[i] = np.corrcoef(x,y)[0,1]
    use &= corr>.90
    xlo,xhi = max(corners[0,0],corners[3,0]), min(corners[1,0],corners[2,0])
    x = (a[use,0,0] - xlo)/(xhi - xlo)
    v = (b-a)[use,0,1]*float(roi['mm_per_px'])
    bands=[(.05,.15),(.45,.55),(.85,.95)]
    centers = []
    vs = []
    counts = []
    for lo,hi in bands:
        inside=(x>=lo)&(x<=hi)
        counts.append(inside.sum())
        centers.append(float(np.median(x[inside])) if inside.sum()>=8 else np.nan)
        vs.append(float(np.median(v[inside])) if inside.sum()>=8 else np.nan)
    baseline = vs[0]+(x-centers[0])/(centers[2]-centers[0])*(vs[2]-vs[0])
    mid = (x>=.45)&(x<=.55)
    bend = np.median((v-baseline)[mid]) if min(counts)>=8 else np.nan
    return [len(a),int(use.sum()),*counts,np.median(corr[use]),np.median(err[use]),*vs,bend]


def main(output):
    cv.setNumThreads(2)
    with (RECT/'manifest.csv').open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    with ROI.open(encoding='utf-8-sig',newline='') as f:
        regions=list(csv.DictReader(f))
    with output.open('w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f)
        writer.writerow(['view','comparison','detected','valid','n_left','n_mid','n_right',
                         'median_patch_ncc','median_roundtrip_px','median_v_left_mm',
                         'median_v_mid_mm','median_v_right_mm','mid_bend_mm'])
        for roi in regions:
            avgs={}
            for state in ['loaded','unloaded']:
                block=sorted((r for r in rows if r['view']==roi['view'] and r['state']==state),
                             key=lambda r:r['filename'])
                if len(block)<2:
                    raise ValueError(f"{roi['view']}/{state} requires at least two frames")
                split=len(block)//2
                avgs[state]=[mean_image(block),mean_image(block[:split]),mean_image(block[split:])]
            u,l=avgs['unloaded'],avgs['loaded']
            for label,ref,dst in [('loaded_minus_unloaded',u[0],l[0]),('unloaded_repeat',u[1],u[2]),
                                  ('loaded_repeat',l[1],l[2]),('early_means',u[1],l[1]),('late_means',u[2],l[2])]:
                values=summarize(ref,dst,roi)
                writer.writerow([roi['view'],label,*values])
                print(roi['view'],label,round(values[-1],4),values[1:5])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rectified",type=Path,default=RECT,
                     help="Directory containing manifest.csv, roi.csv, and rectified PNGs.")
    cli.add_argument("--roi",type=Path,help="CSV of four corners per unloaded view, MATLAB one-based pixels.")
    cli.add_argument("--output",type=Path,default=HERE/'optical_flow_validation.csv')
    args=cli.parse_args()
    RECT=args.rectified
    ROI=args.roi or RECT/'roi.csv'
    main(args.output)
