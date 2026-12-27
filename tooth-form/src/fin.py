"""Forces, stiffness, back-driving of a finalist, from the second calculation's rollers."""
import numpy as np
from verify import run
def loads(r,T=None):
    """axial force on the worm along its axis, radial loads on two bearings; scaled to wheel torque T (N m)"""
