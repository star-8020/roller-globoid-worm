"""Search results as JSON in ../data. load('c7') and dump(obj,'c7'); numpy arrays are kept as {"array": [...]}."""
import json,os,numpy as np
DATA=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data')
OUT=os.environ.get('RGW_OUT',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','out'))      # large intermediate files (solids, meshes)
os.makedirs(OUT,exist_ok=True)
def name(n):
    n=os.path.splitext(n)[0]+'.json'; return n if os.path.dirname(n) else os.path.join(DATA,n)
def enc(o):
    if isinstance(o,np.ndarray): return {'array':o.tolist()}
    if isinstance(o,np.generic): return o.item()
    if isinstance(o,dict): return {str(k):enc(v) for k,v in o.items()}
    if isinstance(o,(list,tuple)): return [enc(v) for v in o]
    return o
def dec(o):
    if isinstance(o,dict): return np.array(o['array']) if set(o)=={'array'} else {k:dec(v) for k,v in o.items()}
    return [dec(v) for v in o] if isinstance(o,list) else o
def load(n): return dec(json.load(open(name(n))))
def dump(o,n): json.dump(enc(o),open(name(n),'w'),indent=1)
