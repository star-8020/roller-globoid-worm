"""Run from the repository root with python -m circulation."""
import argparse
import json
from pathlib import Path
import sys

from .model import NAMES
from .guide import CACHE
from .solve import solve, write, verify, restore, save_json

DEFAULT_STEP = Path(__file__).resolve().parents[1]/'step'/'assembly-320_pure-motion.zip'


def main(argv=None):
    p = argparse.ArgumentParser(description="RGW320 3-D recirculating roller solver (mm)")
    cmds = p.add_subparsers(dest='action',required=True)
    for k in ("solve","verify","step","audit","prepare","view"):
        q = cmds.add_parser(k)
        q.add_argument("--out",type=Path,default=Path("run"),help="result directory")
        if k in ("step","audit","prepare"):
            q.add_argument("--assembly",type=Path,default=DEFAULT_STEP)
        if k=="solve":
            q.add_argument("--gap",type=float,default=.1,help="minimum roller-to-roller clearance (mm)")
            q.add_argument("--count",type=int,help="force a feasible common number per loop")
            q.add_argument("--shift",type=float,default=.025,help="optional initial bend smoothing (mm)")
            q.add_argument("--tilt",type=float,default=.5,help="trial axis rotation (deg)")
            q.add_argument("--cache",type=Path,default=CACHE)
            q.add_argument("--phase",type=float,default=0.,help="snapshot offset in roller slots")
        if k=="verify":
            q.add_argument("--gap",type=float)
        if k=="step":
            q.add_argument("--full",action="store_true",help="include wheel and worm")
            q.add_argument("--phase",type=float)
        if k=="audit":
            q.add_argument("--per-index",type=int,default=4)
            q.add_argument("--angles",type=int,default=72)
    a = p.parse_args(argv)
    out = a.out
    if a.action=="solve":
        if out.exists() and any(out.iterdir()):
            raise ValueError("choose an empty output directory to avoid mixing results")
        report,items = solve(a.gap,a.count,a.shift,a.tilt,cache=a.cache)
        write(out,report,items,a.phase)
        for k in NAMES:
            v = report['loops'][k]
            print(f"{k}  {v['count']} rollers, mean race occupancy {v['mean_load_slots']:.3f}")
        print(f"All roller intervals passed {a.gap:.4f} mm. Body clearances need separate audit.")
    elif a.action=="verify":
        gap = a.gap
        if gap is None:
            gap = json.loads((out/'report.json').read_text(encoding='utf8'))['required_gap_mm']
        checks = verify(out,gap)
        save_json(out/'verification.json',checks)
        if not all(v['ok'] for v in checks.values()):
            raise ValueError("clearance not established, see verification.json")
        print(f"{len(checks)} interval checks passed at {gap:.4f} mm")
    elif a.action=="view":
        from .viewer import render
        render(out)
    else:
        from .cad import assembly,export,prepare
        parts = assembly(a.assembly)
        if a.action=="prepare":
            out.mkdir(parents=True,exist_ok=True)
            prepare(parts,out/'guide.npz')
        elif a.action=="step":
            phase = a.phase
            if phase is None:
                phase = json.loads((out/'motion.json').read_text(encoding='utf8'))['phase']
            export(parts,restore(out),out,phase,a.full)
        else:
            from .audit import audit
            if a.per_index<1 or a.angles<1:
                raise ValueError("sampling counts must be positive")
            result = audit(restore(out),parts,out,a.per_index,a.angles)
            print("Sampled screen only. Inspect body_screen.json for contact flags.")
            if any(i["optimized_mm3"] is None or i["optimized_mm3"]>1e-8 for i in result["exact_worm_spots"]+result["exact_wheel_spots"]):
                raise ValueError("unresolved or intersecting B-rep return spot")
            if any(v['nonpositive'] for c in result['circuits'].values()
                   for field,v in c.items() if field.endswith('_return')):
                raise ValueError("uncleared free-return surface sample")
            print("Working contact and release need elastic analysis. No assembly approval.")
    return 0


if __name__=="__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, ArithmeticError, ImportError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(2)
