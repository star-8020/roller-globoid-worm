"""Optional independent obstacle audit. No manufactured guide or tolerance stack assumed."""
from pathlib import Path
import csv
import numpy as np

from .bodies import mesh_check, wheel_check
from .model import N, LOAD, Roller, read_rows, Path3D
from .solve import save_json


def screen(items,meshes,out,per_index=4,steps=72):
    r = Roller()
    # Include extra samples in both turns and near the bore-to-race seam.
    x = np.unique(np.r_[np.arange(N*per_index)/per_index,
                       np.arange(LOAD, N, 1/16),183.96875,183.99])
    result = dict(method="sampled triangle projection bounds; negatives require classification",
                  status="SCREEN_ONLY", assembly_release=False,
                  stations=len(x), wheel_angles=steps, circuits={})
    with (Path(out)/'body_screen.csv').open("w",encoding="utf-8-sig",newline="") as f:
        w = csv.writer(f)
        w.writerow("loop index zone worm_mm fixed_mm wheel_mm worst_worm_deg".split())
        for k,m in items.items():
            print(f"Screening {k} against STEP surfaces",flush=True)
            p,u = m.path(x)
            worm = mesh_check(meshes[0],p,u,r)
            fixed = mesh_check(meshes[2],p,u,r)
            wheel,angle = wheel_check(meshes[1],p,u,r,steps)
            zone = np.where(x<=LOAD,"race",np.where(x<140,"release",np.where((x<140.25)|(x>183.8),"blend","return")))
            loop = {}
            for name,g in zip(("worm","fixed","wheel"),(worm,fixed,wheel)):
                for reg in np.unique(zone):
                    ids = np.flatnonzero(zone==reg)
                    i = ids[np.argmin(g[ids])]
                    loop[f"{name}_{reg}"] = dict(min_bound_mm=float(g[i]),index=float(x[i]),
                                                 nonpositive=int((g[ids]<=0).sum()))
            result["circuits"][k] = loop
            w.writerows(zip([k]*len(x),x,zone,worm,fixed,wheel,np.degrees(angle)))
            save_json(Path(out)/'body_screen.json',result)
    return result


def spot_result(k,i,a,b):
    # A near-tangent Boolean can incorrectly return the entire needle.
    # Report this as indeterminate and keep the raw value for diagnosis.
    record = dict(loop=k,index=i,original_mm3=a,optimized_mm3=b)
    for field in ("original_mm3","optimized_mm3"):
        if record[field] > 147.79:
            record[field+"_raw"] = record[field]
            record[field] = None
            record["warning"] = "suspect full-roller Boolean, result unresolved"
    return record


def audit(items,parts,out,per_index=4,steps=72):
    from .cad import mesh, placement, explore, intersection
    from .bodies import wheel_frame
    meshes = [mesh(parts[0],.006),mesh(parts[1],.025),
              np.vstack([mesh(s,.025) for s in parts[6:]])]
    result = screen(items,meshes,out,per_index,steps)
    place = placement(next(explore(parts[2])))
    rows = read_rows()
    cases = []
    for k in ("A1","B1"):
        paths = (Path3D(rows[k]),items[k].path)
        for i in (153.5,170.5,183.5,183.9,183.96875,183.99):
            print(f"Solid intersection at {k}, station {i}",flush=True)
            a,b = [intersection(place(*path(i)),parts[0]) for path in paths]
            cases.append(spot_result(k,i,a,b))
    result["exact_worm_spots"] = cases
    result["exact_wheel_spots"] = []
    for k,ang in (("A1",280.),("B1",80.),("A2",100.),("B2",260.)):
        for x in (140.0625,):
            volumes = []
            for path in (Path3D(rows[k]),items[k].path):
                p,u = wheel_frame(*path([x]),np.radians(ang))
                volumes.append(intersection(place(p[0],u[0]),parts[1]))
            result["exact_wheel_spots"].append(dict(spot_result(k,x,*volumes),angle_deg=ang))
    contacts = []
    for k,x,t in [("A1",139.5,630.),("B1",83.75,700.),("A1",139.5625,630.),("B1",139.5625,450.)]:
        p,u = wheel_frame(*items[k].path([x]),np.radians(t))
        mass = intersection(place(p[0],u[0]),parts[1])
        contacts.append(dict(loop=k,index=x,angle_deg=t,volume_mm3=mass))
    result["working_contact_spots"] = contacts
    save_json(Path(out)/'body_screen.json',result)
    return result
