"""ratmap: regional heatmaps on rat brain atlases.

Quick start::

    import ratmap
    hm = ratmap.Heatmap.from_csv("values.csv", atlas="sigma", groups=("control", "treated"))
    hm.slices("fig")          # 2D sections
    hm.views("fig_3d")        # 3D renders (pip install "ratmap[3d]")
    hm.html("viewer.html")    # interactive 3D page
"""

__version__ = "0.1.0"

from .atlas import Atlas, Structure, atlas_from_files  # noqa: E402
from .colors import list_palettes, make_scale  # noqa: E402
from .heatmap import Heatmap  # noqa: E402
from .regions import list_presets, load_region_set, select  # noqa: E402
from .registry import fetch_atlas, list_atlases, load_atlas  # noqa: E402
from .values import read_values  # noqa: E402

__all__ = ["Atlas", "Structure", "Heatmap", "atlas_from_files", "fetch_atlas", "list_atlases", "list_palettes",
           "list_presets", "load_atlas", "load_region_set", "make_scale", "read_values", "select", "__version__"]
