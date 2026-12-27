"""Build a local HTML inspector. Display-only interpolation, never used for solver checks."""
from pathlib import Path
import json
import numpy as np
from .solve import restore
from .model import N, LOAD, Roller, norm
from .clearance import separation


def render(folder):
    folder = Path(folder)
    items = restore(folder)
    report = json.loads((folder/'report.json').read_text(encoding='utf8'))
    scene = {}
    for k,m in items.items():
        ph = np.arange(m.count*16)/16
        x = m.index(ph)
        p,u = m(ph)
        q,v = m(ph+1)
        s = np.arange(N*128+1)/128
        speed = m.path.speed(s)
        arc = np.r_[0.,np.cumsum((speed[1:]+speed[:-1])/256)]
        z = np.interp(x,s,arc)
        pitch = np.roll(z,-16)-z
        pitch[pitch<0] += arc[-1]
        values = np.c_[p,u,x,pitch,separation(p,u,q,v,Roller())]
        scene[k] = dict(count=m.count,track=values.round(5).tolist(),
                        slots=round(float(m.phase(LOAD)),2))
    data = json.dumps(dict(loops=scene,load=LOAD,gap=float(report["required_gap_mm"])),
                      separators=(',',':'),allow_nan=False)
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (folder/'RGW320_viewer.html').write_text(template.replace('/*TRACKS*/null',data), encoding='utf8')
