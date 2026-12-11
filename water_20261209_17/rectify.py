"""Fit the fixed square tags and foam face in this water-bottle run. Pixels are zero-based."""
import argparse
import csv
import json
from pathlib import Path

import cv2 as cv
import numpy as np
from scipy.optimize import least_squares

from tag_scale import GRID_PITCH_MM, SCALE_FACTOR, TAG_EDGE_MM


HERE = Path(__file__).resolve().parent
REPO = HERE.parent
IDS = [2, 4, 6, 0]
NOMINAL_SQUARE = np.float64([[-15,-15,0],[-15,15,0],[15,15,0],[15,-15,0]])
OBS_GROUPS = [("front","unloaded"),("front","loaded"),("left","loaded"),("right","loaded")]


def table(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(columns)
        writer.writerows(rows)


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")


def matrix(p):
    return cv.Rodrigues(p[:3])[0]


def project(xyz, pose, K, dist):
    return cv.projectPoints(np.ascontiguousarray(xyz), pose[:3], pose[3:], K, dist)[0].reshape(-1,2)


def gray(path):
    return cv.imdecode(np.fromfile(path, np.uint8), cv.IMREAD_GRAYSCALE | cv.IMREAD_IGNORE_ORIENTATION)


def edge_corners(im, coarse):
    # Sample the external black-to-white transition along each edge, omitting
    # the corner junctions, and intersect robustly fitted lines at native scale.
    lines = []
    for a, b in zip(coarse, np.roll(coarse,-1,axis=0)):
        e = b-a
        normal = np.array([e[1],-e[0]]) / np.linalg.norm(e)
        q = a + np.linspace(.11,.89,80)[:,None]*e
        offsets = np.arange(-18,19, dtype=np.float32)
        xy = (q[:,None] + offsets[None,:,None]*normal).astype(np.float32)
        levels = cv.remap(im, xy[:,:,0], xy[:,:,1], cv.INTER_LINEAR).astype(float)
        levels = cv.GaussianBlur(levels,(5,1),1)
        lo = np.median(levels[:,:5],axis=1)
        hi = np.median(levels[:,-5:],axis=1)
        good = hi-lo>24
        if good.sum()<30:
            raise ValueError("Insufficient outer-edge contrast")
        val = levels[good] - .5*(lo[good]+hi[good])[:,None]
        # Select the strongest rising crossing where a band contains multiple crossings.
        slopes = np.diff(val,axis=1)
        cross = (val[:,:-1]<=0) & (val[:,1:]>=0) & (slopes>0)
        j = np.argmax(np.where(cross,slopes,-1),axis=1)
        ii = np.nonzero(cross.any(axis=1))[0]
        shift = offsets[j[ii]] - val[ii,j[ii]]/slopes[ii,j[ii]]
        pts = q[good][ii]+shift[:,None]*normal
        line = cv.fitLine(pts.astype(np.float32),cv.DIST_HUBER,0,.001,.001).ravel()
        n = np.float64([-line[1],line[0]])
        lines.append((n, n @ line[2:]))
    out = []
    for i in range(4):
        l, r = lines[i-1], lines[i]
        out.append(np.linalg.solve(np.stack([l[0],r[0]]), [l[1],r[1]]))
    return np.array(out)


def detect(files):
    detector = cv.aruco.ArucoDetector(cv.aruco.getPredefinedDictionary(cv.aruco.DICT_APRILTAG_36h11))
    points = []
    for file in files:
        raw = np.fromfile(file,np.uint8)
        hits = {}
        for scale, flag in [(4,cv.IMREAD_REDUCED_GRAYSCALE_4),(2,cv.IMREAD_REDUCED_GRAYSCALE_2)]:
            small=cv.imdecode(raw,flag|cv.IMREAD_IGNORE_ORIENTATION)
            cs,ids,_=detector.detectMarkers(small)
            for cs_i,id_i in zip(cs, [] if ids is None else ids.ravel()):
                if id_i in IDS and id_i not in hits:
                    hits[id_i]=(cs_i.reshape(4,2)+.5)*scale-.5
            if len(hits)==4:
                break
        if set(hits)!=set(IDS):
            raise ValueError(f"{file.name}: missing {set(IDS)-set(hits)}")
        im=cv.imdecode(raw,cv.IMREAD_GRAYSCALE|cv.IMREAD_IGNORE_ORIENTATION)
        if im.shape != (6144,8192):
            raise ValueError(f"{file.name}: unexpected resolution {im.shape}")
        # OpenCV corners [1,0,3,2] match the project's MATLAB readAprilTag corner ordering.
        points.append(np.concatenate([edge_corners(im,hits[i])[[1,0,3,2]] for i in IDS]))
    return np.array(points)


def fit_bundle(obs, K, dist):
    # Initialize only using the prior map. Each tag other than the fixed
    # datum is fitted in the historical 30-unit frame. The final similarity
    # conversion preserves all fitted projections and assigns measured millimetres.
    historic=REPO/"water_analysis/reference/tag_map_mm.csv"
    with historic.open() as file:
        rows=list(csv.DictReader(file))
    initial_tags=[]
    world=[]
    for i in IDS:
        xyz=np.array([[float(r[a]) for a in ("X","Y","Z")] for r in rows if int(r["id"])==i])
        U,_,Vt=np.linalg.svd(NOMINAL_SQUARE.T@(xyz-xyz.mean(axis=0)))
        R=Vt.T@np.diag([1,1,np.linalg.det(Vt.T@U.T)])@U.T
        if i!=2:
            initial_tags.append(np.r_[cv.Rodrigues(R)[0].ravel(),xyz.mean(axis=0)])
        world.extend(xyz)
    init=[]
    for uv in obs:
        ok,r,t=cv.solvePnP(np.array(world),uv,K,dist)
        if not ok:
            raise ValueError("Unable to initialize camera pose")
        init.append(np.r_[r.ravel(),t.ravel()])
    def unpack(x):
        tags=x[:18].reshape(3,6)
        xyz=np.concatenate([NOMINAL_SQUARE, *[NOMINAL_SQUARE@matrix(p).T+p[3:] for p in tags]])
        return xyz, x[18:].reshape(-1,6)
    def residual(x):
        xyz,poses=unpack(x)
        return np.concatenate([(project(xyz,p,K,dist)-uv).ravel() for p,uv in zip(poses,obs)])
    result=least_squares(residual,np.vstack(initial_tags+init).ravel(),method="lm",max_nfev=5000,
                         ftol=1e-10,xtol=1e-10,gtol=1e-9)
    if not result.success:
        raise ValueError(result.message)
    xyz, poses = unpack(result.x)
    poses = poses.copy()
    poses[:, 3:] *= SCALE_FACTOR
    return xyz * SCALE_FACTOR, poses


def validation_rows(obs, files, K, dist):
    """Re-estimate the map without the held-out group; score one inactive tag at a time."""
    data = []
    for group, (view, state) in enumerate(OBS_GROUPS):
        test = np.arange(group * 4, group * 4 + 4)
        train = np.ones(len(files), dtype=bool)
        train[test] = False
        xyz, _ = fit_bundle(obs[train], K, dist)
        for i in test:
            for j, tag in enumerate(IDS):
                inactive = np.arange(16) // 4 == j
                ok, r, t = cv.solvePnP(xyz[~inactive], obs[i, ~inactive], K, dist)
                if not ok:
                    raise ValueError(f"{files[i].name}: cross-validation pose failed")
                error = project(xyz[inactive], np.r_[r.ravel(), t.ravel()], K, dist) - obs[i, inactive]
                data.append([files[i].name, view, state, tag, np.sqrt(np.mean(np.sum(error**2, axis=1)))])
    return data


def compare_intrinsics(obs, files, current, other_json):
    """Same observations, square constraints and group/tag holdouts for both calibrations."""
    earlier = json.loads(other_json.read_text(encoding="utf-8"))
    if earlier["image_size_wh"] != [4096, 3072]:
        raise ValueError("Unexpected earlier JPEG geometry")
    K = np.array(earlier["K"])
    # Hypothesis for reusing the older calibration: identical crop, exactly 2x
    # resampling about pixel centers. Distortion stays in normalized coordinates.
    K[:2, :2] *= 2
    K[:2, 2] = 2 * (K[:2, 2] + .5) - .5
    dist = np.array(earlier["distortion"])
    xyz, poses = fit_bundle(obs, K, dist)
    old_error = np.stack([project(xyz, p, K, dist) - uv for p, uv in zip(poses, obs)])
    old_validation = validation_rows(obs, files, K, dist)
    comparison = []
    for label, (error, validation) in [("new_native_8192", current),
                                       ("old_4096_scaled_2x", (old_error, old_validation))]:
        holdout = np.array([r[-1] for r in validation]).reshape(len(files), 4)
        for g, (view, state) in enumerate(OBS_GROUPS + [("all", "all")]):
            subset = slice(4*g, 4*g+4) if g < len(OBS_GROUPS) else slice(None)
            e = error[subset]
            rms = np.sqrt(np.mean(np.sum(e**2, axis=2)))
            comparison.append([label, view, state, e.shape[0]*e.shape[1], rms,
                               np.sqrt(np.mean(holdout[subset]**2))])
    return comparison


def remap(im, xyz, p, K, dist, shape):
    # Evaluate in strips to avoid allocating the large OpenCV Jacobian for the whole grid.
    # Match the original floating-point interpolation coordinates. Rounding
    # the measured millimetres first can move a source pixel across a lookup bin.
    raster_points = np.float32(xyz / SCALE_FACTOR)
    raster_pose = np.r_[p[:3], p[3:] / SCALE_FACTOR]
    uv=np.vstack([project(chunk,raster_pose,K,dist) for chunk in np.array_split(raster_points,64)]).astype(np.float32).reshape(*shape,2)
    return cv.remap(im,uv,None,cv.INTER_LINEAR)


def plane_grid(ax, ay, pixel=GRID_PITCH_MM, intercept=0.0):
    x = 40 * SCALE_FACTOR + pixel * np.arange(round(295 * SCALE_FACTOR / pixel) + 1)
    y = -12 * SCALE_FACTOR + pixel * np.arange(round(75 * SCALE_FACTOR / pixel) + 1)
    X,Y=np.meshgrid(x,y)
    depth = np.float32((ax * X + ay * Y) / SCALE_FACTOR)
    depth += intercept / SCALE_FACTOR
    return X, Y, np.stack((X, Y, depth.astype(float) * SCALE_FACTOR), axis=-1).reshape(-1, 3)


def estimate_plane(files,poses,K,dist,out):
    # One common load state across three distinct perspectives. Match speckles
    # inside a manually identified front-face polygon on the first frontal loaded view.
    inds=[5,9,13]
    X,Y,base=plane_grid(0,0)
    bitmaps=[remap(gray(files[i]),base,poses[i],K,dist,X.shape) for i in inds]
    p=poses[inds[0]]
    # Polygon vertices measured on the 1/8-scale 172506 preview, then mapped to z=0.
    if files[inds[0]].stem!="IMG_20261209_172506":
        raise ValueError("Expected the indexed frontal loaded reference")
    poly=np.float64([[205,461],[350,463],[495,466],[660,463],[801,457],
                     [801,493],[650,499],[495,503],[345,501],[205,495]])
    uv=(poly+.5)*8-.5
    rays=np.column_stack([cv.undistortPoints(uv.reshape(-1,1,2),K,dist).reshape(-1,2),np.ones(len(uv))])
    R=matrix(p); C=-R.T@p[3:]; rays=rays@R
    ground=C-rays*(C[2]/rays[:,2])[:,None]
    region=np.zeros(X.shape,np.uint8)
    cv.fillPoly(region,[np.int32(np.round((ground[:,:2]-[X.min(),Y.min()])/GRID_PITCH_MM))],255)
    sift=cv.SIFT_create(nfeatures=12000,contrastThreshold=.025)
    keys,desc=sift.detectAndCompute(bitmaps[0],region)
    pairs=[]
    for j in (1,2):
        search=cv.dilate(region,np.ones((41,111),np.uint8))
        other,odesc=sift.detectAndCompute(bitmaps[j],search)
        matches=cv.BFMatcher().knnMatch(desc,odesc,k=2)
        matches=[a for a,b in matches if a.distance<.72*b.distance]
        a=np.float32([keys[m.queryIdx].pt for m in matches]);b=np.float32([other[m.trainIdx].pt for m in matches])
        _,use=cv.findHomography(a,b,cv.RANSAC,2.2); keep=use.ravel().astype(bool)
        a,b=a[keep],b[keep]
        uv=[]
        for idx,c in [(inds[0],a),(inds[j],b)]:
            v=np.column_stack((c.astype(float)*GRID_PITCH_MM + [X.min(),Y.min()], np.zeros(len(c))))
            imgpts=project(v,poses[idx],K,dist)
            uv.append(cv.undistortPoints(imgpts[:,None],K,dist).reshape(-1,2).T)
        projections=[np.column_stack((matrix(poses[idx]),poses[idx][3:])) for idx in (inds[0],inds[j])]
        h=cv.triangulatePoints(*projections,*uv)
        cloud=(h[:3]/h[3]).T
        # SIFT can emit multiple descriptors at one floating-point feature position.
        _,unique=np.unique(np.round(a,1),axis=0,return_index=True)
        pairs.extend((files[inds[j]].name,*v) for v in cloud[unique])
    xyz=np.float64([r[1:] for r in pairs])
    if len(xyz)<45:
        raise ValueError("Insufficient triangulated points")
    A=np.column_stack((xyz[:,:2],np.ones(len(xyz))))
    fit=least_squares(lambda c:A@c-xyz[:,2],np.zeros(3),loss="soft_l1",f_scale=.25*SCALE_FACTOR)
    errors=A@fit.x-xyz[:,2]
    table(out/"plane_tracks.csv",["second_view","X_mm","Y_mm","Z_mm","plane_predicted_minus_observed_Z_mm"],
          [[*r,e] for r,e in zip(pairs,errors)])
    return fit.x, {"reference_files":[files[i].name for i in inds],"unique_pair_matches":len(xyz),
                   "front_left_tracks":sum(r[0]==files[inds[1]].name for r in pairs),
                   "front_right_tracks":sum(r[0]==files[inds[2]].name for r in pairs),
                   "sample_span_XY_mm":np.ptp(xyz,axis=0)[:2].tolist(),
                   "depth_residual_rms_mm":float(np.sqrt(np.mean(errors**2))),
                   "depth_residual_p95_abs_mm":float(np.percentile(abs(errors),95))}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--photos",type=Path,default=REPO/"photo_water")
    parser.add_argument("--calibration",type=Path,default=REPO/"calibration_20261209_1710/calibration.json")
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    files=sorted(args.photos.glob("*.jpg"))
    if len(files)!=16:
        raise ValueError("Expected 16 water-bottle frames")
    poseout=args.out/"pose"; rect=args.out/"rectified"
    poseout.mkdir(parents=True,exist_ok=True);rect.mkdir(parents=True,exist_ok=True)
    cal=json.loads(args.calibration.read_text(encoding="utf-8"))
    if cal["image_size_wh"]!=[8192,6144]:
        raise ValueError("Incorrect calibration for this JPEG mode")
    K=np.array(cal["K"]);dist=np.array(cal["distortion"])
    obs=detect(files)
    print("Detected all tags",flush=True)
    xyz,poses=fit_bundle(obs,K,dist)
    tagrows=[];poserows=[]
    for k,(f,p,points) in enumerate(zip(files,poses,obs)):
        grp=OBS_GROUPS[k//4]
        delta=project(xyz,p,K,dist)-points
        R=matrix(p);C=-R.T@p[3:]
        yaw=np.degrees(np.arctan2(R[2,0],R[2,2]))
        for j,(uv,e) in enumerate(zip(points,delta)):
            tagrows.append([f.name,IDS[j//4],j%4+1,*uv,*e])
        poserows.append([f.name,*grp,k//4+1,*R.ravel(),*p[3:],*C,yaw,np.sqrt(np.mean((delta**2).sum(axis=1)))])
    table(poseout/"tag_corners.csv",["filename","id","corner","u_px_0","v_px_0","projected_minus_observed_u_px","projected_minus_observed_v_px"],tagrows)
    table(poseout/"tag_map_mm.csv",["id","corner","X","Y","Z"],[[IDS[j//4],j%4+1,*v] for j,v in enumerate(xyz)])
    table(poseout/"camera_poses.csv",["filename","view","state","group",*[f"R{r}{c}" for r in range(1,4) for c in range(1,4)],
                                     "tx","ty","tz","Cx","Cy","Cz","yaw_right_deg","reprojection_rms_px"],poserows)
    heldout = validation_rows(obs, files, K, dist)
    table(poseout/"heldout_tag_rms.csv", ["filename", "view", "state", "withheld_tag", "rms_px"], heldout)
    fitted_error = np.array([project(xyz, p, K, dist) - uv for p, uv in zip(poses, obs)])
    comparison = compare_intrinsics(obs, files, (fitted_error, heldout),
                                    REPO/"calibration_MF052_results/calibration.json")
    table(poseout/"intrinsics_comparison.csv",
          ["calibration", "view", "state", "n_corners", "fit_rms_px", "heldout_group_tag_rms_px"], comparison)
    print("Poses fitted; group yaw / RMS",[(r[-2],r[-1]) for r in poserows[::4]],flush=True)
    coeffs,stats=estimate_plane(files,poses,K,dist,poseout)
    X,Y,points=plane_grid(*coeffs[:2], intercept=coeffs[2])
    save_json(poseout/"plane.json",{"equation":"Z = a X + b Y + c in tag 2 world coordinates (mm)",
              "a_b_c":coeffs.tolist(),**stats})
    print("Surface estimated",coeffs,stats,flush=True)
    # Match the package's rectification convention. Grid coords are projected
    # world X/Y on the fitted face; the tiny tilt-induced metric factor is reported.
    save_json(rect/"grid.json",{"tag_edge_mm":TAG_EDGE_MM,"mm_per_pixel":GRID_PITCH_MM,"x_at_col1_mm":X.min(),"y_at_row1_mm":Y.min(),
                                "width_px":X.shape[1],"height_px":X.shape[0],"world_axes":"X right, Y down; orthographic grid projected onto fitted face"})
    manifest=[]
    for k,(f,p) in enumerate(zip(files,poses)):
        target=rect/f.with_suffix(".png").name
        im=remap(gray(f),points,p,K,dist,X.shape)
        if not cv.imwrite(str(target),im):
            raise IOError(target)
        manifest.append([f.name,*OBS_GROUPS[k//4],target.name,f.name])
    table(rect/"manifest.csv",["filename","view","state","image","pose_file"],manifest)
    print("Wrote 16 rectified frames.",flush=True)


if __name__=="__main__":
    cv.setNumThreads(3)
    main()
