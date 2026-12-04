"""Bit-for-bit comparison of two CISM output files.

    nccmp.py a.nc b.nc              every variable the two files share
    nccmp.py a.nc b.nc --by-time    the time slices of b against those of a at the same time
    nccmp.py a.nc b.nc --common-times   the time slices at the times both files hold

Exits 1 if any value differs (NaN equals NaN).
"""
import sys
import numpy as np
from netCDF4 import Dataset

a, b = Dataset(sys.argv[1]), Dataset(sys.argv[2])
common = "--common-times" in sys.argv[3:]
by_time = common or "--by-time" in sys.argv[3:]
if by_time:
    ta, tb = a["time"][:], b["time"][:]
    if common:
        tb = np.intersect1d(ta, tb)
        if tb.size == 0:
            print("no common times"); sys.exit(1)
    ia = [int(np.flatnonzero(ta == t)[0]) for t in tb]      # every time of b must be in a
    ib = [int(np.flatnonzero(b["time"][:] == t)[0]) for t in tb]
nd = n = 0
for v in sorted(set(a.variables) & set(b.variables)):
    va, vb = a.variables[v], b.variables[v]
    if by_time and va.dimensions[:1] == ("time",):
        x, y = va[ia], vb[ib]
    else:
        x, y = va[:], vb[:]
    n += 1
    if x.shape != y.shape:
        print(f"{v}: shape {x.shape} vs {y.shape}"); nd += 1; continue
    x, y = np.ma.filled(x, np.nan), np.ma.filled(y, np.nan)
    same = np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y)
    if not same:
        d = np.nanmax(np.abs(x.astype(float) - y.astype(float)))
        print(f"{v}: differs, max |diff| = {d:.3e}"); nd += 1
only = sorted(set(a.variables) ^ set(b.variables))
print(f"{n} common variables, {nd} differ" + (f" (times {list(tb)})" if by_time else "")
      + (f"; only in one file: {only}" if only else ""))
sys.exit(1 if nd else 0)
