"""Local 2D analysis of annotated, stacked, single-channel tissue sections."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import re
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from scipy.interpolate import CubicSpline
import tifffile
from matched import summarize
from vsi_audit import read_one

def require(test, message):
    if not test:
        raise ValueError(message)

def planes(source, pixel_um):
    files = sorted(f for f in source.iterdir() if f.suffix.lower() in {".vsi",".tif",".tiff"})
    require(files and len({f.stem.casefold() for f in files})==len(files),"Need unique VSI or TIFF stems")
    vsi = files[0].suffix.lower()==".vsi"
    require(all((f.suffix.lower()==".vsi")==vsi for f in files),"Separate TIFF and VSI batches")
    for f in files:
        if vsi:
            meta = read_one(f)
            require(np.isclose(meta["X_um_px"],meta["Y_um_px"],rtol=1e-7),"Need square pixels")
            img = tifffile.imread(f,key=1)
        else:
            require(pixel_um and np.isfinite(pixel_um) and pixel_um>0,"TIFF requires --pixel-um")
            with tifffile.TiffFile(f) as tif:
                require(len(tif.pages)==1 and len(tif.series)==1,"Isolate one TIFF plane first")
                img=tif.asarray()
            meta=dict(file=f.name,X_um_px=pixel_um,Y_um_px=pixel_um)
        require(img.ndim==2 and img.dtype.kind=="u" and img.dtype.itemsize<=2,"Use unsigned 8/16-bit XY")
        meta.update(dtype=str(img.dtype),maximum=int(img.max()),height_px=img.shape[0],width_px=img.shape[1],
                    sha256=hashlib.sha256(img.tobytes()).hexdigest())
        yield f,meta,img

def endpoint(curve, dist, cutoff):
    """Last passing bin before the first sustained post-peak drop."""
    if len(curve)<3:
        return np.nan,"insufficient_support",np.nan
    peak=int(np.argmax(curve[dist<=500]))
    if curve[peak]<cutoff:
        return np.nan,"below_threshold",np.nan
    for i in range(peak+1,len(curve)-2):
        if np.all(curve[i:i+3]<cutoff):
            return dist[i-1],"ok",np.nan
    if curve[-1]>=cutoff:
        return np.nan,"lower_bound",dist[-1]
    return np.nan,"short_tail",np.nan

def sample(img,xy,norm,dist,px):
    points = xy[:,None,:]+norm[:,None,:]*dist[...,None]/px
    return ndi.map_coordinates(img,[points[...,1],points[...,0]],order=1,output="f",mode="constant",cval=np.nan)

def measure(img,strip,side,px,bg,args):
    p=np.asarray(strip["xy_px"],float)
    limit=strip["limit_um"]
    require(isinstance(limit,int) and 300<=limit<=2000 and limit%10==0,"Invalid observation window")
    require(p.ndim==2 and len(p)>=2 and p.shape[1]==2 and np.all(p>=0) and
            np.all(p<img.shape[::-1]),"Trace outside XY plane")
    knots=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]*px
    require(knots[-1]>=400 and np.min(np.diff(knots))>0,"Trace needs 400 um and distinct vertices")
    xy=CubicSpline(knots,p,bc_type="natural")(np.linspace(0,knots[-1],int(knots[-1]/10)+1))
    tangent=ndi.gaussian_filter1d(np.gradient(xy,axis=0),22,axis=0,mode="nearest")
    tangent/=np.linalg.norm(tangent,axis=1)[:,None]
    n=side*np.c_[-tangent[:,1],tangent[:,0]]
    shift=np.zeros(len(xy))
    if args.refine:
        lead=np.arange(-120,122,2)
        scout=sample(img,xy,n,lead,px)
        require(np.isfinite(scout).all(),"Refinement crosses frame. Use manual traces.")
        grad=ndi.gaussian_filter(scout,(2,5),order=(0,1))
        sel=abs(lead)<=70
        shift=lead[sel][np.argmax(grad[:,sel],axis=1)].astype(float)
        shift=ndi.gaussian_filter1d(ndi.median_filter(shift,7),2)
    d=np.arange(0,limit+1,10)
    depth=d[None,:]+shift[:,None]
    a=sample(img,xy,n,depth,px)-bg
    dp=np.gradient(xy,axis=0)
    factor=(dp*np.gradient(n,axis=0)).sum(1)/(dp*dp).sum(1)
    valid=np.isfinite(a)&(1+depth/px*factor[:,None]>.1)
    valid=np.logical_and.accumulate(valid,axis=1)
    a[~valid]=np.nan
    support=valid.mean(0)
    keep=np.logical_and.accumulate(support>=.60)
    d,a,support=d[keep],a[:,keep],support[keep]
    require(len(d)>0,"No supported bins. Review the surface.")
    q1,med,q3=np.nanpercentile(a,[25,50,75],axis=0)
    curve=ndi.uniform_filter1d(med,3,mode="nearest")
    band=a[:,d<300]
    profile=pd.DataFrame(dict(distance_um=d,median_DN=med,smooth_DN=curve,q25=q1,q75=q3,support=support))
    info=dict(intensity_DN=np.nanmean(band) if len(d)>=30 else np.nan,
              median_DN=np.nanmedian(band) if len(d)>=30 else np.nan,
              peak_DN=curve[d<=500].max(),window_um=d[-1],min_support=support.min(),
              shift_um=np.median(shift),n_paths=len(xy))
    rows=[]
    for th in [args.threshold,*args.sensitivity]:
        value,state,lower=endpoint(curve,d,th)
        rows.append(dict(**info,threshold=th,depth_um=value,status=state,lower_um=lower,
                         fraction_above=np.nanmean(np.where(np.isfinite(band),band>=th,np.nan))
                         if len(d)>=30 else np.nan))
    return rows,profile,(xy+n*shift[:,None]/px,n)

def background(img, boxes):
    samples=[]
    for box in boxes:
        x,y,u,v=box
        require(all(type(k) is int for k in box) and 0<=x<u<=img.shape[1] and 0<=y<v<=img.shape[0],
                "Invalid background rectangle")
        samples.append(img[y:v,x:u].ravel())
    require(samples,"Missing background")
    return float(np.median(np.concatenate(samples)))

def mapped(img,args):
    return np.rint(255*np.arcsinh(np.clip(img.astype("f")-args.black,0,args.white-args.black)/args.soft)/
                   np.arcsinh((args.white-args.black)/args.soft)).astype("u1")

def render(img, tracks, m, px, args, index):
    # Rotate only the display. Use the same physical field for every crop.
    v=np.mean([n.mean(0) for _,n in tracks.values()],0)
    require(np.linalg.norm(v)>.2,"Check inward directions")
    v/=np.linalg.norm(v)
    rotation=np.array([[v[1],-v[0]],v])
    sampled=np.concatenate([a for p,n in tracks.values() for a in (p,p+n*300/px)])@rotation.T
    mid=(sampled.max(0)+sampled.min(0))/2
    center=np.asarray(m.get("crop_center_xy",mid@rotation))
    size=np.array(args.crop)
    offset=(size-1)/2
    def proj(points):
        return (points-center)@rotation.T+offset
    levels=[]
    for s,(p,n) in sorted(tracks.items()):
        levels.append(np.median(proj(p)[:,1]))
        require(np.all(n@v>0),"Check inward vectors")
        for a in [proj(p),proj(p+n*300/px)]:
            require(np.all(a>=0) and np.all(a<size),"Increase --crop or adjust crop_center_xy")
    require(np.all(np.diff(levels)>0),"Top-to-bottom slot order disagrees with traces")
    output=args.out
    crop=ndi.affine_transform(img,rotation.T[::-1,::-1],offset=(center-rotation.T@offset)[::-1],
                              output_shape=tuple(size[::-1]),order=1,cval=args.black)
    gray=Image.fromarray(mapped(crop,args))
    gray.save(output/f"{index}_gray.png")
    green=gray.copy()
    green.putpalette([x for k in range(256) for x in (0,k,0)])
    green.save(output/f"{index}_green.png")
    qc=Image.fromarray(mapped(img,args)).convert("RGB")
    draw=ImageDraw.Draw(qc)
    width=max(1,max(img.shape)//800)
    for x,y,u,w in m["background_px"]:
        draw.rectangle((x,y,u-1,w-1),outline="#448aff",width=width)
    for s,(p,n) in tracks.items():
        b=p+n*300/px
        for line,color in [(p,"#ffd94a"),(b,"#27edcf")]:
            draw.line(list(map(tuple,line)),fill=color,width=width)
        for k in np.linspace(0,len(p)-1,6,dtype=int):
            draw.line([tuple(p[k]),tuple(b[k])],fill="white",width=width)
    qc.thumbnail((1600,1600))
    qc.save(output/f"{index}_qc.png")
    return dict(center_x=center[0],center_y=center[1],clockwise_deg=np.degrees(np.arctan2(v[0],v[1])))

def process(a):
    config=None
    if a.action=="run":
        require(a.manifest and a.threshold and a.threshold>0 and a.confirm_comparable,
                "run needs --manifest, --threshold and reviewed --confirm-comparable")
        cuts=[a.threshold,*a.sensitivity]
        require(len(set(cuts))==len(cuts) and all(0<x<np.inf for x in cuts),"Require unique positive thresholds")
        config=json.loads(a.manifest.read_text(encoding="utf-8-sig"))
        byname={m["file"]:m for m in config}
        require(len(byname)==len(config),"Duplicate manifest entries")
        require(set(byname)=={p.name for p in a.source.iterdir() if p.suffix.lower() in {".vsi",".tif",".tiff"}},
                "Input list changed. Prepare new annotations.")
    require(0<=a.black<a.white<=65535 and a.soft>0 and a.slots>=1 and min(a.crop)>0,"Invalid display or slots")
    a.out.mkdir(exist_ok=True,parents=True)
    require(not any(a.out.iterdir()),"Choose a fresh output directory")
    records=[]; annotations=[]; profiles=[]; inventory=[]; signature=None; frames=[]
    for i,(file,meta,img) in enumerate(planes(a.source,a.pixel_um),1):
        inventory.append(meta)
        if config is None:
            Image.fromarray(mapped(img,a)).save(a.out/(file.stem+"_gray.png"))
            annotations.append(dict(file=file.name,sha256=meta["sha256"],width_px=img.shape[1],height_px=img.shape[0],
                pixel_um=meta["X_um_px"],include=True,group=0,section_um=0,side=1,background_px=[],
                strips=[dict(sample=j,donor="",xy_px=[],limit_um=700) for j in range(1,a.slots+1)]))
            continue
        m=byname[file.name]
        require(m["sha256"]==meta["sha256"] and img.shape==(m["height_px"],m["width_px"]),"Image changed")
        if m["include"] is False:
            continue
        px=float(meta["X_um_px"])
        require(np.isclose(m["pixel_um"],px) and px>0,"Calibration changed")
        sig={k:meta.get(k) for k in ["dtype","channel","X_um_px","Y_um_px","exposure_us","gain",
             "magnification","detector_bits","camera","objective","binning_X","binning_Y"] if k in meta}
        sig.update({k:v for k,v in meta.items() if k.startswith("OBIS_")})
        require(signature is None or sig==signature,"Inconsistent acquisition settings or calibration")
        signature=sig
        require(m["include"] is True and m["side"] in [-1,1] and all(type(m[k]) is int and m[k]>0 for k in
                ["group","section_um"]),"Check group, thickness, inclusion and direction")
        strips=m["strips"]
        require([s["sample"] for s in strips]==list(range(1,len(strips)+1)),"Require ordered slots")
        bg=background(img,m["background_px"])
        tracks={}; ids=set()
        label=dict(frame=i,group=m["group"],section_um=m["section_um"])
        for st in strips:
            slot=st["sample"]
            donor=st.get("donor","").strip()
            if a.paired or donor:
                require(re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*",donor) and donor not in ids,"Enter unique donor codes for every slot")
                ids.add(donor)
            base=dict(**label,slot=slot,donor=donor,bg_DN=bg)
            if not st["xy_px"]:
                require(st.get("flag","").strip(),"Give a reason for each missing trace")
                for th in [a.threshold,*a.sensitivity]:
                    records.append(dict(**base,threshold=th,status="missing_surface"))
                continue
            rows,prof,tracks[slot]=measure(img,st,m["side"],px,bg,a)
            records.extend(dict(**base,**r) for r in rows)
            profiles.append(prof.assign(**base))
        require(tracks,"Mark at least one usable segment or exclude this scan")
        frames.append(dict(**label,pixel_um=px,**render(img,tracks,m,px,a,i)))
    def write(name,table):
        table.to_csv(a.out/(name+".csv"),encoding="utf-8-sig",index=False,na_rep="NA",float_format="%.8f")
    require(len(inventory)>0,"No input planes")
    write("acquisition",pd.DataFrame(inventory))
    settings={k:v for k,v in vars(a).items() if k not in ("source","out","manifest")}
    (a.out/"settings.json").write_text(json.dumps(settings,indent=2),encoding="utf-8")
    if config is None:
        (a.out/"template.json").write_text(json.dumps(annotations,ensure_ascii=False,indent=2),encoding="utf-8")
        shutil.copyfile(Path(__file__).resolve().parents[1]/"assets"/"annotate.html",a.out/"annotate.html")
        return
    require(frames and len(config)==len(inventory),"Missing inputs or no eligible images")
    shutil.copyfile(a.manifest,a.out/"manifest.json")
    df=pd.DataFrame(records)
    write("scans",df)
    prof=pd.concat(profiles)
    write("profiles",prof)
    write("orientation",pd.DataFrame(frames))
    tables={}
    if a.paired:
        for j,th in enumerate([a.threshold,*a.sensitivity]):
            summary=summarize(df.loc[df.threshold==th])
            for name,tab in summary.items():
                write((f"alt{j}_" if j else "")+name,tab.assign(threshold=th))
            if not j:
                tables=summary
    from section_report import report
    report(a,frames,df.loc[df.threshold==a.threshold],prof,tables,inventory)

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action",choices=("prepare","run"))
    cli.add_argument("source",type=Path)
    cli.add_argument("out",type=Path)
    cli.add_argument("--manifest",type=Path)
    cli.add_argument("--slots",type=int,default=3)
    cli.add_argument("--pixel-um",type=float)
    cli.add_argument("--threshold",type=float)
    cli.add_argument("--sensitivity",nargs="*",type=float,default=[])
    cli.add_argument("--black",type=float,default=0)
    cli.add_argument("--white",type=float,required=True)
    cli.add_argument("--soft",type=float,default=20)
    cli.add_argument("--crop",type=int,nargs=2,default=(3200,3600))
    cli.add_argument("--refine",action="store_true")
    cli.add_argument("--paired",action="store_true")
    cli.add_argument("--confirm-comparable",action="store_true")
    process(cli.parse_args())
if __name__=="__main__":
    main()
