"""Example 3: modify an existing D-Flow FM net file (made by a script, RGFGRID or the GUI): refine it inside a
polygon and point the MDU at the new file.

    python examples/03_refine_existing_net.py [path/to/existing_net.nc] [path/to/model.mdu]

Without arguments it refines the mesh of example 1 (run that first) in a 100 m band behind the floater.
"""
import sys
from pathlib import Path

import numpy as np

from dfm_meshbuilder import mesh_report, meshkernel_to_ugrid, read_net, write_net
from dfm_meshbuilder import unstructured as us
from dfm_meshbuilder.mdu import set_netfile

HERE = Path(__file__).resolve().parent
src = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "output" / "fpv_channel_m1" / "domain_net.nc"
mdu = Path(sys.argv[2]) if len(sys.argv) > 2 else None

print(f"original: {src}")
mesh_report(read_net(src))

wake = np.array([[560, -25], [700, -25], [700, 25], [560, 25]], float)
mk = us.mesh_from_net(src)
us.refine_in_polygon(mk, wake, levels=1)
new = src.with_name(src.stem.replace("_net", "") + "_wake_refined_net.nc")
grid = meshkernel_to_ugrid(mk)
write_net(grid, new)
print(f"\nrefined: {new}")
mesh_report(grid)
if mdu:
    set_netfile(mdu, new.name)                    # keeps a .bak copy of the MDU
    print(f"NetFile in {mdu} set to {new.name}")
