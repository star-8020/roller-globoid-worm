"""The few constants of the 320 mm prototype that the load table needs (from step-320/src/surf.py, unchanged)."""
import os, sys
S = os.environ.get('MODEL', './step-320/src'); os.environ.setdefault('VARIANT', 'pure')
sys.path.append(S)
from surf import P, p, T, NF, ZM, RM
from race import GAM
