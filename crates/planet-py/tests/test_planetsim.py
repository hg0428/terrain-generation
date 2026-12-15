"""Tests of the Python bindings, including that saved worlds are readable by
an independent Zarr v3 implementation (zarr-python).

Run: .venv/bin/python -m pytest crates/planet-py/tests
"""

import json
import math

import numpy as np
import pytest

import planetsim as ps


@pytest.fixture(scope="module")
def world():
    cfg = ps.PlanetConfig.preset("small-test")
    cfg.grid_level = 4
    return ps.World.generate(cfg)


def test_presets_and_config():
    assert "earth-like" in ps.presets()
    cfg = ps.PlanetConfig.preset("earth-like")
    assert cfg.grid_level == 8
    assert abs(cfg.surface_gravity_m_s2 - 9.82) < 0.01
    again = ps.PlanetConfig.from_toml(cfg.to_toml())
    assert again.to_dict() == cfg.to_dict()
    with pytest.raises(ps.PlanetError):
        ps.PlanetConfig.preset("no-such-planet")


def test_fields_and_grid(world):
    n = world.cell_count
    assert n == 10 * 4**4 + 2
    names = world.field_names()
    assert names == sorted(names)
    for f in ["elevation", "elevation_dry", "crust_thickness", "surface_material", "surface_minerals", "bedrock_minerals", "craters"]:
        assert f in names
    elev = world.field("elevation")
    assert elev.dtype == np.float64 and elev.shape == (n,)
    pos = world.positions()
    assert pos.shape == (n, 3)
    assert np.allclose(np.linalg.norm(pos, axis=1), 1.0)
    areas = world.areas_m2()
    assert math.isclose(areas.sum(), 4 * math.pi * world.radius_m**2, rel_tol=1e-12)
    offsets, idx = world.neighbors()
    assert offsets[-1] == len(idx) and offsets.dtype == np.uint32
    lat, lon = world.lat_lon()
    assert lat.max() <= 90 and lon.min() >= -180

    mat = world.field("surface_material")
    labels = world.field_info("surface_material")["labels"]
    assert mat.dtype == np.uint32 and mat.max() < len(labels)
    with pytest.raises(ValueError):
        world.field("surface_minerals")
    with pytest.raises(KeyError):
        world.field("nope")


def test_composition_and_elements(world):
    ids, fr, legend = world.composition("surface_minerals")
    assert ids.shape == fr.shape and ids.dtype == np.uint16
    used = ids != 65535
    assert np.allclose(np.where(used, fr, 0).sum(axis=1), 1.0)
    si = world.element_fraction("surface_minerals", "Si")
    o = world.element_fraction("surface_minerals", "O")
    assert ((si > 0.1) & (si < 0.35)).all()  # silicate rocks
    # Bedrock (before impact mixing) is one material per cell, so each cell's
    # element fractions equal that material's (no slot truncation).
    db = world.materials()
    mat = world.field("bedrock_material")
    labels = world.field_info("bedrock_material")["labels"]
    bedrock_si = world.element_fraction("bedrock_minerals", "Si")
    expected_si = np.array([db["materials"][labels[k]]["element_mass_fractions"].get("Si", 0.0) for k in mat])
    assert np.allclose(bedrock_si, expected_si, rtol=1e-12, atol=1e-15)
    assert (o > 0.35).all()  # every starter rock is oxygen-dominated
    cell = world.cell_elements("surface_minerals", 0)
    assert math.isclose(sum(cell.values()), 1.0, rel_tol=1e-9)
    assert db["minerals"]["quartz"]["element_mass_fractions"]["Si"] == pytest.approx(0.46744, abs=1e-4)


def test_locate_and_sample(world):
    c = world.locate(0.0, 0.0)
    pos = world.positions()[c]
    assert pos[0] > 0.9
    elev = world.field("elevation")
    lat, lon = world.lat_lon()
    # Sampling exactly at cell centres reproduces cell values.
    s = world.sample("elevation", lat[:50].tolist(), lon[:50].tolist())
    assert np.allclose(s, elev[:50], atol=1e-6)
    near = world.sample("elevation", [10.0], [20.0], nearest=True)
    assert near[0] == elev[world.locate(10.0, 20.0)]


def test_threads_do_not_change_output():
    cfg = ps.PlanetConfig.preset("small-test")
    cfg.grid_level = 4
    a = ps.World.generate(cfg, threads=1).checksums()
    b = ps.World.generate(cfg, threads=6).checksums()
    assert a == b


def test_save_open_and_zarr_python_reads_it(world, tmp_path):
    zarr = pytest.importorskip("zarr")
    path = tmp_path / "w"
    world.save(str(path))
    back = ps.World.open(str(path))
    assert back.checksums() == world.checksums()

    root = zarr.open_group(str(path), mode="r")
    manifest = root.attrs["planet_engine"]
    assert manifest["grid"]["cell_count"] == world.cell_count
    assert np.array_equal(root["fields/elevation"][:], world.field("elevation"))
    assert np.array_equal(root["grid/positions"][:], world.positions())
    off, idx = world.neighbors()
    assert np.array_equal(root["grid/neighbor_offsets"][:], off)
    assert np.array_equal(root["grid/neighbor_indices"][:], idx)
    ids, fr, legend = world.composition("surface_minerals")
    assert np.array_equal(root["fields/surface_minerals/ids"][:], ids)
    assert np.array_equal(root["fields/surface_minerals/fractions"][:], fr)
    assert root["fields/surface_minerals"].attrs["legend"] == legend
    assert root["fields/surface_material"].attrs["labels"] == world.field_info("surface_material")["labels"]


def test_zarr_python_reads_multichunk_arrays(tmp_path):
    zarr = pytest.importorskip("zarr")
    cfg = ps.PlanetConfig.preset("small-test")
    cfg.grid_level = 7  # 163842 cells: 3 chunks, last one partial
    w = ps.World.generate(cfg)
    w.save(str(tmp_path / "w"))
    root = zarr.open_group(str(tmp_path / "w"), mode="r")
    assert np.array_equal(root["fields/elevation"][:], w.field("elevation"))
    assert np.array_equal(root["grid/positions"][-5:], w.positions()[-5:])


def test_export_image(world, tmp_path):
    out = tmp_path / "m.png"
    world.export_image("elevation", str(out), width=256, colormap="terrain")
    assert out.stat().st_size > 1000
    legend = json.loads(out.with_suffix(".json").read_text())
    assert legend["field"] == "elevation"
    world.export_image("surface_minerals", str(tmp_path / "fe.png"), element="Fe", projection="globe", width=128)


def test_layered_column(world):
    """The layered column reads as CSR arrays and agrees with crust thickness."""
    n = world.cell_count
    with pytest.raises(ValueError):
        world.field("column")
    col = world.layers("column")
    off = np.asarray(col["offsets"])
    th = np.asarray(col["thickness"])
    fr = np.asarray(col["fractions"])
    assert off.shape == (n + 1,) and off[0] == 0 and off[-1] == th.size
    assert np.all(np.diff(off) >= 0) and np.all(th > 0)
    assert fr.shape == (th.size, len(col["members"]))
    assert np.allclose(fr.sum(axis=1), 1.0, atol=1e-5)
    assert np.asarray(col["origin"]).max() < len(col["origins"])
    # The column the surface history builds spans the crust.
    before = world.layers("column_resurfaced")
    cs = np.concatenate([[0.0], np.cumsum(before["thickness"])])
    o = np.asarray(before["offsets"])
    total = cs[o[1:]] - cs[o[:-1]]
    assert np.allclose(total, np.asarray(world.field("crust_thickness_resurfaced")), atol=1e-3)
