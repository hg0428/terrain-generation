#!/usr/bin/env python3
"""Build the Earth terrain reference files used by `planet validate --reference earth`.

Output: crates/planet-core/data/reference/earth_etopo2022_level{L}.json for
grid levels 5, 6, 7 and 8. Each file holds the terrain metrics of Earth's
topography and bathymetry on that geodesic grid, computed by the same Rust code
(`planetsim.terrain_metrics`) that measures generated worlds.

Data (not stored in the repository):
  Dataset   ETOPO 2022 v1, 60 arc-second bedrock elevation (NOAA NCEI, public domain)
  URL       https://www.ngdc.noaa.gov/thredds/dodsC/global/ETOPO2022/60s/60s_bed_elev_netcdf/ETOPO_2022_v1_60s_N90W180_bed.nc.dods?z[0:6:10799][0:6:21599],lat[0:6:10799],lon[0:6:21599]
  sha256    e594e53007db20ade1e116112938d873dbd1aac8c41cee8c761e52f7c751d5b3
  Sampling  every 6th sample in both directions: 6 arc-minute POINT samples
            of the 1 arc-minute grid, not block averages (1800 x 3600 values).
  Land      ETOPO bedrock elevation > 0 m; sea level is 0 m. Ice-sheet surfaces
            are not used (bedrock product).

Resampling onto a grid: each ETOPO sample goes to the grid cell containing it
(`locate`), and a cell's elevation is the mean of its samples weighted by
cos(latitude), which approximates sample area. It is an error if a cell gets no
sample (this does not happen at levels 5 to 8: cells are larger than 6 arc
minutes).

Usage (the .dods file is downloaded separately; this script never downloads):
  .venv/bin/python -I tools/reference/build_earth_reference.py ETOPO.dods [--levels 5 6 7 8] [--out DIR]
"""
import argparse
import hashlib
import json
import pathlib
import sys

import numpy as np
import planetsim as ps

URL = (
    "https://www.ngdc.noaa.gov/thredds/dodsC/global/ETOPO2022/60s/60s_bed_elev_netcdf/"
    "ETOPO_2022_v1_60s_N90W180_bed.nc.dods?z[0:6:10799][0:6:21599],lat[0:6:10799],lon[0:6:21599]"
)
SHA256 = "e594e53007db20ade1e116112938d873dbd1aac8c41cee8c761e52f7c751d5b3"
EARTH_RADIUS_M = 6.371e6  # the `earth-like` preset's radius

SOURCE = {
    "dataset": "ETOPO 2022 v1, 60 arc-second bedrock elevation, NOAA NCEI (every 6th sample)",
    "licence": "public domain (US government work)",
    "url": URL,
    "sha256": SHA256,
    "sampling": (
        "6 arc-minute point samples (every 6th value of the 1 arc-minute grid in latitude and "
        "longitude, not block averages), 1800 x 3600 values; each sample assigned to the grid cell "
        "containing it, cell elevation = cos(latitude)-weighted mean of its samples"
    ),
    "land_definition": "ETOPO bedrock elevation > 0 m; sea level is 0 m",
}


def parse_dods(path):
    """Read the OPeNDAP binary response: lat[1800], lon[3600], z[1800][3600] (big-endian)."""
    raw = pathlib.Path(path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != SHA256:
        sys.exit(f"sha256 mismatch for {path}: got {digest}, expected {SHA256}")
    i = raw.index(b"\nData:\n") + len(b"\nData:\n")

    def arr(i, dtype, n):
        c1, c2 = np.frombuffer(raw[i : i + 8], ">u4")
        assert c1 == c2 == n, (c1, c2, n)
        size = np.dtype(dtype).itemsize * n
        return np.frombuffer(raw[i + 8 : i + 8 + size], dtype).astype(np.float64), i + 8 + size

    lat, i = arr(i, ">f8", 1800)
    lon, i = arr(i, ">f8", 3600)
    z, i = arr(i, ">f4", 1800 * 3600)
    return lat, lon, z.reshape(1800, 3600)


def on_grid(grid, lat, lon, z):
    """Cos-latitude weighted mean of the samples in each cell."""
    LON, LAT = np.meshgrid(lon, lat)
    cells = np.fromiter(
        (grid.locate(float(a), float(b)) for a, b in zip(LAT.ravel(), LON.ravel())),
        dtype=np.int64,
        count=LAT.size,
    )
    wt = np.cos(np.radians(LAT.ravel()))
    n = grid.cell_count
    s = np.bincount(cells, z.ravel() * wt, n)
    w = np.bincount(cells, wt, n)
    empty = int((w == 0).sum())
    if empty:
        sys.exit(f"{empty} cells of level {grid.level} contain no ETOPO sample")
    return s / w


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dods", help="path to the ETOPO .dods file")
    ap.add_argument("--levels", type=int, nargs="+", default=[5, 6, 7, 8])
    root = pathlib.Path(__file__).resolve().parents[2]
    ap.add_argument("--out", default=str(root / "crates/planet-core/data/reference"))
    args = ap.parse_args()

    lat, lon, z = parse_dods(args.dods)
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for level in args.levels:
        grid = ps.Grid(level, EARTH_RADIUS_M)
        e = on_grid(grid, lat, lon, z)
        metrics = ps.terrain_metrics(grid, e, e > 0)
        ref = {
            "name": "earth",
            "level": level,
            "radius_m": EARTH_RADIUS_M,
            "source": SOURCE,
            "metrics": metrics,
        }
        path = out / f"earth_etopo2022_level{level}.json"
        path.write_text(json.dumps(ref, indent=1) + "\n")
        print(f"level {level}: {grid.cell_count} cells, land fraction {metrics['land_fraction']:.4f} -> {path}")


if __name__ == "__main__":
    main()
