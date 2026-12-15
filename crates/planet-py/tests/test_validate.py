"""Tests of the terrain validation bindings (planetsim.terrain_metrics, World.validation_report)."""

import numpy as np
import pytest

import planetsim as ps


@pytest.fixture(scope="module")
def world5():
    cfg = ps.PlanetConfig.preset("small-test")
    cfg.grid_level = 5
    return ps.World.generate(cfg)


def test_terrain_metrics_hemisphere_on_a_bare_grid():
    grid = ps.Grid(5, 6.371e6)
    assert grid.cell_count == 10 * 4**5 + 2
    n = grid.cell_count
    north = np.zeros(n, dtype=bool)
    for la in range(1, 90):
        for lo in range(0, 360):
            north[grid.locate(float(la), float(lo))] = True
    elevation = np.where(north, 1000.0, -2500.0)
    m = ps.terrain_metrics(grid, elevation, north)
    assert 0.45 < m["land_fraction"] < 0.55
    assert m["landmasses"] == 1
    assert abs(sum(m["hypsometry_500m"]) - 1.0) < 1e-9
    assert m["land_mode_bin_m"] == 1000.0 and m["ocean_mode_bin_m"] == -2500.0
    assert m["land_slope_p50_p90_p99"] == [0.0, 0.0, 0.0]


def test_terrain_metrics_rejects_wrong_sizes():
    grid = ps.Grid(3)
    with pytest.raises(ps.PlanetError):
        ps.terrain_metrics(grid, np.zeros(5), np.zeros(5, dtype=bool))
    with pytest.raises(ValueError):
        ps.terrain_metrics("not a grid", np.zeros(5), np.zeros(5, dtype=bool))


def test_validation_report(world5):
    r = world5.validation_report()
    assert r["world"]["grid_level"] == 5
    assert r["terrain"]["cells"] == world5.cell_count
    assert r["reference"] is None
    assert r["invariants"] and all(i["passed"] for i in r["invariants"])
    # The same numbers come from terrain_metrics on the world's own fields.
    elevation = np.asarray(world5.field("elevation"))
    land = np.asarray(world5.field("water_depth")) <= 0
    m = ps.terrain_metrics(world5, elevation, land)
    assert m == r["terrain"]


def test_validation_report_with_reference(world5):
    r = world5.validation_report("earth")
    assert r["reference"]["name"] == "earth" and r["reference"]["level"] == 5
    assert 0.25 < r["reference"]["metrics"]["land_fraction"] < 0.32


def test_reference_errors(world5):
    with pytest.raises(ps.PlanetError, match="unknown reference"):
        world5.validation_report("venus")
    cfg = ps.PlanetConfig.preset("small-test")
    cfg.grid_level = 4
    with pytest.raises(ps.PlanetError, match="level"):
        ps.World.generate(cfg).validation_report("earth")
