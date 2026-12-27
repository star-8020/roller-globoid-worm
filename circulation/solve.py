"""Solve, package the actual phase law, and recheck without a CAD dependency."""
import csv
from itertools import combinations
import json
import hashlib
from pathlib import Path

import numpy as np
from .model import DATA, N, LOAD, NAMES, Roller, Path3D, Motion, read_rows, norm
from .guide import CACHE, controls
from .clearance import certify, at_stations, separation
from .optimize import search, stats


def digest(path):
    return hashlib.sha256(Path(path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def solve(gap=.1, count=None, shift=.025, tilt=.5, data=DATA, cache=CACHE):
    if not (.001 <= gap <= .60 and 0 <= shift <= .08 and 0 <= tilt <= 2):
        raise ValueError("require gap .001.. .60 mm, shift 0.. .08 mm, tilt 0..2 deg")
    if count is not None and not (90 <= count <= 184):
        raise ValueError("count must be in 90..184")
    rows = read_rows(data)
    r = Roller()
    report = dict(schema=1, design="RGW320", roller_mm=[4.,11.8,.2],
                  required_gap_mm=gap, source=digest(data),
                  baseline=at_stations(rows,r), loops={}, between={},
                  scope="rigid rollers only, prescribed periodic phase law",
                  assembly_release=False)
    motions = {}
    with np.load(cache,allow_pickle=False) as z:
        if str(z['source']) != report['source']:
            raise ValueError("guide cache does not match input stations")
        for name,row in rows.items():
            print(f"{name}: optimizing turns, orientation and phase density",flush=True)
            m,cert,trials = search(row,r,gap,shift,tilt,z[name],count)
            locked = np.linspace(0,LOAD,3001)
            defect = np.max(np.abs(m.path.s(locked)-Path3D(row).s(locked)))
            if defect > 1e-9:
                raise ArithmeticError("working race changed")
            info = stats(m,r,64)
            ref = Path3D(row)
            v = ref.speed(np.arange(N*64)/64)
            mean136 = 136*v[:int(LOAD*64)].sum()/v.sum()
            shift0 = m.path.shift
            info.update(baseline136_mean_load=float(mean136),
                        gain_vs_136_percent=float((m.phase(LOAD)/mean136-1)*100),
                        load_locked_error=float(defect), shift=shift0, tilt=m.path.tilt,
                        certificate=cert, trials=trials)
            report['loops'][name] = info
            motions[name] = m
    for a,b in combinations(motions,2):
        cert = certify(motions[a],r,gap,motions[b])
        report['between'][a+'-'+b] = cert
        if not cert['ok']:
            raise ValueError(f"uncertified circuits {a}, {b}: {cert}")
    report['roller_intervals_pass'] = True
    return report,motions


def save_json(file,data):
    Path(file).write_text(json.dumps(data,indent=2,allow_nan=False,ensure_ascii=False)+'\n',
                          encoding="utf-8")


def restore(folder,data=DATA):
    law = json.loads((Path(folder)/'motion.json').read_text(encoding="utf-8"))
    if law['schema']!=1 or law['source']!=digest(data):
        raise ValueError("input or format mismatch")
    rows = read_rows(data)
    result = {}
    for k in NAMES:
        d = law['loops'][k]
        c = np.asarray(d['correction'],float)
        if c.shape != (len(controls()),3) or not np.isfinite(c).all():
            raise ValueError("invalid guide spline")
        result[k] = Motion(Path3D(rows[k],d['shift'],d['tilt'],c), d['density'])
    return result


def verify(folder, gap, data=DATA):
    if not np.isfinite(gap) or gap < 0:
        raise ValueError("invalid clearance")
    items = restore(folder,data)
    r = Roller()
    checks = {k:certify(m,r,gap) for k,m in items.items()}
    for a,b in combinations(items,2):
        checks[a+'-'+b] = certify(items[a],r,gap,items[b])
    return checks


def write(folder,report,items,phase=0.):
    folder = Path(folder)
    if not np.isfinite(phase):
        raise ValueError("invalid phase")
    folder.mkdir(parents=True,exist_ok=True)
    law = dict(schema=1, source=report['source'], phase=phase, loops={})
    for k,m in items.items():
        law['loops'][k] = dict(shift=m.path.shift,tilt=m.path.tilt,
                               correction=m.path.correction.tolist(), density=m.w.tolist())
    save_json(folder/'motion.json',law)
    save_json(folder/'report.json',report)
    r = Roller()
    with (folder/'snapshot.csv').open('w',newline='',encoding='utf-8-sig') as f, \
         (folder/'tracks.csv').open('w',newline='',encoding='utf-8-sig') as t:
        a,b = csv.writer(f),csv.writer(t)
        a.writerow("loop number index x_mm y_mm z_mm ux uy uz".split())
        b.writerow("loop index region slot x_mm y_mm z_mm ux uy uz next_chord_mm next_arc_mm speed_mm_per_slot separation_bound_mm".split())
        for name,m in items.items():
            ph = np.arange(m.count)+phase
            for j,row in enumerate(np.column_stack((m.index(ph),*m(ph)))):
                a.writerow([name,j+1,*row])
            x = np.arange(N*16+1)/16
            q = m.phase(x)
            p,u = m.path(x)
            p1,u1 = m(q+1)
            xx = np.arange((N+4)*128+1)/128
            vs = m.path.speed(xx)
            arc = np.r_[0.,np.cumsum((vs[1:]+vs[:-1])/256)]
            y = m.index(q+1)
            dz = np.interp(y+N*(y<x),xx,arc)-np.interp(x,xx,arc)
            speed = m.path.speed(x)/np.interp(x,np.arange(N+1),np.r_[m.w,m.w[0]])
            values = np.column_stack((q,p,u,norm(p1-p),dz,speed,separation(p,u,p1,u1,r)))
            for j,s in enumerate(x):
                region = "race" if s<LOAD else ("bore" if 154<=s<=170 else "turn")
                b.writerow([name,s,region,*values[j]])
