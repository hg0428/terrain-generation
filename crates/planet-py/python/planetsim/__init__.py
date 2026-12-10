"""planetsim: Python interface to the universal planetary simulation engine.

Quick start::

    import planetsim as ps
    cfg = ps.PlanetConfig.preset("earth-like")
    world = ps.World.generate(cfg)
    elevation = world.field("elevation")       # numpy float64 [cells]
    lat, lon = world.lat_lon()                 # cell centres, degrees
    world.save("worlds/earth", overwrite=True) # Zarr v3 directory

Coordinate convention: planet-centred Cartesian, +z = north rotation axis,
+x through (lat 0, lon 0), +y through (lat 0, lon 90 E). Units are SI.
"""

from ._core import (
    PlanetConfig,
    PlanetError,
    World,
    __version__,
    grid_stats,
    presets,
    processes,
)

__all__ = [
    "PlanetConfig",
    "PlanetError",
    "World",
    "__version__",
    "grid_stats",
    "presets",
    "processes",
]
