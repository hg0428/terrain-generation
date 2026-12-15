//! Python bindings (`planetsim._core`). The public Python API lives in
//! `python/planetsim/__init__.py`, which re-exports these classes.
//!
//! Arrays are returned as NumPy copies (the world stays immutable and owned by
//! Rust). Long-running calls release the GIL.

use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1};
use planet_core::config::PlanetConfig;
use planet_core::export::{self, Colormap, Projection, RenderOptions, Sampling};
use planet_core::field::{Field, FieldData, FieldSpec, GlobalValue};
use planet_core::grid::{GeodesicGrid, SphereGrid};
use planet_core::math::LatLon;
use planet_core::units::Unit;
use planet_core::validate::{self, Reference};
use planet_core::world::{GenerateOptions, World};
use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyKeyError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::path::PathBuf;
use std::sync::Arc;

/// `(ids [N, K], fractions [N, K], legend)` of a composition field.
type CompositionArrays<'py> = (
    Bound<'py, PyArray2<u16>>,
    Bound<'py, PyArray2<f64>>,
    Vec<String>,
);

create_exception!(
    _core,
    PlanetError,
    PyException,
    "Error raised by the planet engine."
);

fn err(e: impl std::fmt::Display) -> PyErr {
    PlanetError::new_err(e.to_string())
}

/// Convert a serde-serializable value to Python objects via JSON.
fn to_py<'py>(py: Python<'py>, v: &impl serde::Serialize) -> PyResult<Bound<'py, PyAny>> {
    let text = serde_json::to_string(v).map_err(err)?;
    py.import("json")?.call_method1("loads", (text,))
}

// ---------------------------------------------------------------------------
// PlanetConfig
// ---------------------------------------------------------------------------

/// Planet description: physical parameters, grid resolution, seed and pipeline.
#[pyclass(name = "PlanetConfig", module = "planetsim")]
#[derive(Clone)]
struct PyPlanetConfig {
    inner: PlanetConfig,
}

#[pymethods]
impl PyPlanetConfig {
    /// A built-in preset (see `presets()`).
    #[staticmethod]
    fn preset(name: &str) -> PyResult<Self> {
        Ok(Self {
            inner: PlanetConfig::preset(name).map_err(err)?,
        })
    }
    /// Parse a TOML planet config.
    #[staticmethod]
    fn from_toml(text: &str) -> PyResult<Self> {
        Ok(Self {
            inner: PlanetConfig::from_toml(text).map_err(err)?,
        })
    }
    /// Load a TOML planet config file (relative overlay paths resolve against it).
    #[staticmethod]
    fn load(path: PathBuf) -> PyResult<Self> {
        Ok(Self {
            inner: PlanetConfig::load(&path).map_err(err)?,
        })
    }
    fn to_toml(&self) -> String {
        self.inner.to_toml()
    }
    /// The config as plain Python dicts/lists.
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        to_py(py, &self.inner)
    }
    fn validate(&self) -> PyResult<()> {
        self.inner.validate().map_err(err)
    }
    #[getter]
    fn name(&self) -> String {
        self.inner.name.clone()
    }
    #[setter]
    fn set_name(&mut self, v: String) {
        self.inner.name = v;
    }
    #[getter]
    fn seed(&self) -> u64 {
        self.inner.seed
    }
    #[setter]
    fn set_seed(&mut self, v: u64) {
        self.inner.seed = v;
    }
    /// Grid subdivision level (cells = 10·4^level + 2).
    #[getter]
    fn grid_level(&self) -> u32 {
        self.inner.grid_level()
    }
    #[setter]
    fn set_grid_level(&mut self, v: u32) {
        self.inner.grid.level = Some(v);
        self.inner.grid.target_spacing_m = None;
    }
    #[getter]
    fn radius_m(&self) -> f64 {
        self.inner.body.radius_m
    }
    #[setter]
    fn set_radius_m(&mut self, v: f64) {
        self.inner.body.radius_m = v;
    }
    #[getter]
    fn mass_kg(&self) -> f64 {
        self.inner.body.mass_kg
    }
    #[setter]
    fn set_mass_kg(&mut self, v: f64) {
        self.inner.body.mass_kg = v;
    }
    #[getter]
    fn surface_gravity_m_s2(&self) -> f64 {
        self.inner.surface_gravity_m_s2()
    }
    fn __repr__(&self) -> String {
        format!(
            "PlanetConfig(name={:?}, seed={}, radius_m={}, grid_level={})",
            self.inner.name,
            self.inner.seed,
            self.inner.body.radius_m,
            self.inner.grid_level()
        )
    }
}

// ---------------------------------------------------------------------------
// World
// ---------------------------------------------------------------------------

/// A generated planet: grid, material database and named fields.
#[pyclass(name = "World", module = "planetsim", frozen)]
struct PyWorld {
    inner: Arc<World>,
}

impl PyWorld {
    fn get_field(&self, name: &str) -> PyResult<&Field> {
        self.inner.field(name).ok_or_else(|| {
            PyKeyError::new_err(format!(
                "no field '{name}' (have: {})",
                self.inner.field_names().join(", ")
            ))
        })
    }
    fn grid(&self) -> &dyn SphereGrid {
        &*self.inner.grid
    }
}

#[pymethods]
impl PyWorld {
    /// Run the planet's pipeline. `threads` sets the worker count (output is
    /// identical for any value); `reuse_from` is a saved world whose unchanged
    /// stages are loaded instead of recomputed. The GIL is released meanwhile.
    #[staticmethod]
    #[pyo3(signature = (config, threads=None, reuse_from=None, verbose=false))]
    fn generate(
        py: Python<'_>,
        config: &PyPlanetConfig,
        threads: Option<usize>,
        reuse_from: Option<PathBuf>,
        verbose: bool,
    ) -> PyResult<Self> {
        let cfg = config.inner.clone();
        let world = py.detach(move || -> Result<World, String> {
            let log = |s: &str| eprintln!("{s}");
            let opts = GenerateOptions {
                reuse_from,
                log: if verbose { Some(&log) } else { None },
                ..Default::default()
            };
            match threads {
                Some(n) => {
                    let pool = rayon::ThreadPoolBuilder::new()
                        .num_threads(n)
                        .build()
                        .map_err(|e| e.to_string())?;
                    pool.install(|| World::generate(cfg, opts))
                        .map_err(|e| e.to_string())
                }
                None => World::generate(cfg, opts).map_err(|e| e.to_string()),
            }
        });
        Ok(Self {
            inner: Arc::new(world.map_err(err)?),
        })
    }

    /// Open a saved world directory.
    #[staticmethod]
    fn open(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let w = py
            .detach(move || World::open(&path).map_err(|e| e.to_string()))
            .map_err(err)?;
        Ok(Self { inner: Arc::new(w) })
    }

    /// Save as a Zarr v3 world directory (atomic).
    #[pyo3(signature = (path, overwrite=false))]
    fn save(&self, py: Python<'_>, path: PathBuf, overwrite: bool) -> PyResult<()> {
        let w = self.inner.clone();
        py.detach(move || w.save(&path, overwrite).map_err(|e| e.to_string()))
            .map_err(err)
    }

    #[getter]
    fn config(&self) -> PyPlanetConfig {
        PyPlanetConfig {
            inner: self.inner.config.clone(),
        }
    }
    #[getter]
    fn radius_m(&self) -> f64 {
        self.inner.radius_m()
    }
    #[getter]
    fn cell_count(&self) -> usize {
        self.grid().cell_count()
    }
    #[getter]
    fn grid_level(&self) -> u32 {
        self.grid().descriptor().level
    }
    fn field_names(&self) -> Vec<String> {
        self.inner
            .field_names()
            .into_iter()
            .map(String::from)
            .collect()
    }
    fn __contains__(&self, name: &str) -> bool {
        self.inner.field(name).is_some()
    }

    /// Field metadata: kind, unit, description, producer, hashes, plus labels
    /// (categorical) or legend/slots (composition).
    fn field_info<'py>(&self, py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyDict>> {
        let f = self.get_field(name)?;
        let rec = &self.inner.fields[name];
        let d = PyDict::new(py);
        d.set_item("name", &f.spec.name)?;
        d.set_item("kind", format!("{:?}", f.spec.kind).to_lowercase())?;
        d.set_item("unit", &f.spec.unit.symbol)?;
        d.set_item("description", &f.spec.description)?;
        d.set_item("producer", &rec.producer)?;
        d.set_item("field_hash", &rec.field_hash)?;
        d.set_item("data_checksum", &rec.data_checksum)?;
        match &f.data {
            FieldData::Categorical(c) => d.set_item("labels", c.labels.clone())?,
            FieldData::Composition(c) => {
                d.set_item("legend", c.legend.clone())?;
                d.set_item("slots", c.slots)?;
            }
            FieldData::Layered(l) => {
                d.set_item(
                    "members",
                    l.members
                        .iter()
                        .map(|m| m.label.clone())
                        .collect::<Vec<_>>(),
                )?;
                d.set_item("origins", l.origins.clone())?;
            }
            FieldData::Global(g) => {
                d.set_item("summary", g.summary(&f.spec.unit))?;
                if let GlobalValue::Table(t) = g {
                    let cols = t
                        .columns
                        .iter()
                        .map(|c| (c.name.clone(), c.unit.symbol.clone(), c.description.clone()))
                        .collect::<Vec<_>>();
                    d.set_item("columns", cols)?;
                }
            }
            _ => {}
        }
        Ok(d)
    }

    /// Field values as a NumPy array: scalar → float64 [N]; vector → float64
    /// [N, 3]; categorical → uint32 [N] (see `field_info(name)["labels"]`).
    /// For composition fields use `composition()`.
    fn field<'py>(&self, py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyAny>> {
        let f = self.get_field(name)?;
        Ok(match &f.data {
            FieldData::Scalar(v) => PyArray1::from_slice(py, v).into_any(),
            FieldData::Vector(v) => {
                let flat: Vec<f64> = v.iter().flat_map(|p| p.to_array()).collect();
                Array2::from_shape_vec((v.len(), 3), flat)
                    .expect("shape")
                    .into_pyarray(py)
                    .into_any()
            }
            FieldData::Categorical(c) => PyArray1::from_slice(py, &c.values).into_any(),
            FieldData::Composition(_) => {
                return Err(PyValueError::new_err(format!(
                    "'{name}' is a composition field; use composition('{name}')"
                )));
            }
            FieldData::Global(_) => {
                return Err(PyValueError::new_err(format!(
                    "'{name}' is a planet-wide value; use value('{name}')"
                )));
            }
            FieldData::Layered(_) => {
                return Err(PyValueError::new_err(format!(
                    "'{name}' is a layered field; use layers('{name}')"
                )));
            }
        })
    }

    /// A layered field as a dict of NumPy arrays and lists: `offsets`
    /// (uint32 [N + 1]; the layers of cell c are offsets[c]:offsets[c+1],
    /// bottom first), `thickness` (m), `formed_youngest_s` and
    /// `formed_oldest_s` (seconds before present, NaN where not recorded),
    /// `origin` (uint16, indexing `origins`), `fractions` (float32
    /// [layers, members], volume fractions), `members` (list of (label,
    /// material id)) and `origins` (list of labels).
    fn layers<'py>(&self, py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyDict>> {
        let f = self.get_field(name)?;
        let l = f
            .as_layered()
            .ok_or_else(|| PyValueError::new_err(format!("'{name}' is not a layered field")))?;
        let d = PyDict::new(py);
        d.set_item("offsets", PyArray1::from_slice(py, &l.offsets))?;
        d.set_item("thickness", PyArray1::from_slice(py, &l.thickness))?;
        d.set_item(
            "formed_youngest_s",
            PyArray1::from_slice(py, &l.formed_youngest_s),
        )?;
        d.set_item(
            "formed_oldest_s",
            PyArray1::from_slice(py, &l.formed_oldest_s),
        )?;
        d.set_item("origin", PyArray1::from_slice(py, &l.origin))?;
        let e = l.members.len();
        d.set_item(
            "fractions",
            Array2::from_shape_vec((l.layer_count(), e), l.fractions.clone())
                .expect("shape")
                .into_pyarray(py),
        )?;
        d.set_item(
            "members",
            l.members
                .iter()
                .map(|m| (m.label.clone(), m.material.clone()))
                .collect::<Vec<_>>(),
        )?;
        d.set_item("origins", l.origins.clone())?;
        Ok(d)
    }

    /// A planet-wide value as Python objects: a float (number), str (text),
    /// dict (map or record), or for tables a dict of column name → NumPy array
    /// (units under `field_info(name)["columns"]`).
    fn value<'py>(&self, py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyAny>> {
        let f = self.get_field(name)?;
        let g = f.as_global().ok_or_else(|| {
            PyValueError::new_err(format!("'{name}' is a per-cell field; use field('{name}')"))
        })?;
        Ok(match g {
            GlobalValue::Number(x) => x.into_pyobject(py)?.into_any(),
            GlobalValue::Text(t) => t.into_pyobject(py)?.into_any(),
            GlobalValue::Map(m) => m.clone().into_pyobject(py)?.into_any(),
            GlobalValue::Record(r) => to_py(py, r)?,
            GlobalValue::Table(t) => {
                let d = PyDict::new(py);
                for c in &t.columns {
                    d.set_item(&c.name, PyArray1::from_slice(py, &c.values))?;
                }
                d.into_any()
            }
        })
    }

    /// A composition field as `(ids, fractions, legend)`: ids uint16 [N, K]
    /// indexing `legend` (65535 = empty slot), fractions float64 [N, K].
    fn composition<'py>(&self, py: Python<'py>, name: &str) -> PyResult<CompositionArrays<'py>> {
        let f = self.get_field(name)?;
        let c = f
            .as_composition()
            .ok_or_else(|| PyValueError::new_err(format!("'{name}' is not a composition field")))?;
        let n = c.cell_count();
        let ids = Array2::from_shape_vec((n, c.slots), c.ids.clone())
            .expect("shape")
            .into_pyarray(py);
        let fr = Array2::from_shape_vec((n, c.slots), c.fractions.clone())
            .expect("shape")
            .into_pyarray(py);
        Ok((ids, fr, c.legend.clone()))
    }

    /// Mass fraction of an element in every cell of a mineral composition field.
    fn element_fraction<'py>(
        &self,
        py: Python<'py>,
        field: &str,
        symbol: &str,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let f = self.get_field(field)?;
        let c = f.as_composition().ok_or_else(|| {
            PyValueError::new_err(format!("'{field}' is not a composition field"))
        })?;
        Ok(PyArray1::from_vec(
            py,
            self.inner
                .materials
                .element_fraction_field(c, symbol)
                .map_err(err)?,
        ))
    }

    /// Element mass fractions of one cell of a mineral composition field.
    fn cell_elements(
        &self,
        field: &str,
        cell: usize,
    ) -> PyResult<std::collections::BTreeMap<String, f64>> {
        let f = self.get_field(field)?;
        let c = f.as_composition().ok_or_else(|| {
            PyValueError::new_err(format!("'{field}' is not a composition field"))
        })?;
        if cell >= c.cell_count() {
            return Err(PyValueError::new_err("cell out of range"));
        }
        self.inner
            .materials
            .cell_element_fractions(c, cell)
            .map_err(err)
    }

    // --- grid -------------------------------------------------------------

    /// Cell centres as unit vectors, float64 [N, 3] (+z north, +x lon 0).
    fn positions<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray2<f64>> {
        let p = self.grid().positions();
        let flat: Vec<f64> = p.iter().flat_map(|v| v.to_array()).collect();
        Array2::from_shape_vec((p.len(), 3), flat)
            .expect("shape")
            .into_pyarray(py)
    }
    /// Cell centres as (lat, lon) in degrees, two float64 [N] arrays.
    fn lat_lon<'py>(
        &self,
        py: Python<'py>,
    ) -> (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>) {
        let (lat, lon): (Vec<f64>, Vec<f64>) = self
            .grid()
            .positions()
            .iter()
            .map(|p| {
                let ll = p.to_lat_lon();
                (ll.lat.to_degrees(), ll.lon.to_degrees())
            })
            .unzip();
        (PyArray1::from_vec(py, lat), PyArray1::from_vec(py, lon))
    }
    /// Cell areas in m².
    fn areas_m2<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        let r2 = self.inner.radius_m().powi(2);
        PyArray1::from_vec(py, self.grid().areas().iter().map(|a| a * r2).collect())
    }
    /// CSR neighbour lists: (offsets uint32 [N+1], indices uint32 [M]).
    fn neighbors<'py>(
        &self,
        py: Python<'py>,
    ) -> (Bound<'py, PyArray1<u32>>, Bound<'py, PyArray1<u32>>) {
        (
            PyArray1::from_slice(py, self.grid().neighbor_offsets()),
            PyArray1::from_slice(py, self.grid().neighbor_indices()),
        )
    }
    /// Index of the cell containing (lat, lon) in degrees.
    fn locate(&self, lat_deg: f64, lon_deg: f64) -> u32 {
        self.grid()
            .locate(LatLon::from_degrees(lat_deg, lon_deg).to_unit_vector())
    }
    /// Sample a scalar field at points (degrees), with linear interpolation
    /// (or nearest cell). Accepts sequences; returns float64 [len].
    #[pyo3(signature = (field, lat_deg, lon_deg, nearest=false))]
    fn sample<'py>(
        &self,
        py: Python<'py>,
        field: &str,
        lat_deg: Vec<f64>,
        lon_deg: Vec<f64>,
        nearest: bool,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        if lat_deg.len() != lon_deg.len() {
            return Err(PyValueError::new_err(
                "lat and lon must have the same length",
            ));
        }
        let f = self.get_field(field)?;
        let v = f
            .as_scalar()
            .ok_or_else(|| PyValueError::new_err(format!("'{field}' is not a scalar field")))?;
        let g = self.grid();
        let mut hint = 0u32;
        let out = lat_deg
            .iter()
            .zip(&lon_deg)
            .map(|(&la, &lo)| {
                let p = LatLon::from_degrees(la, lo).to_unit_vector();
                if nearest {
                    hint = g.locate_from(p, hint);
                    v[hint as usize]
                } else {
                    g.interpolation_stencil(p).apply(v)
                }
            })
            .collect();
        Ok(PyArray1::from_vec(py, out))
    }

    // --- metadata ---------------------------------------------------------

    /// Per-stage records: id, process type/version, hashes, timing, cache hits, conservation.
    /// Terrain metrics, world-only measurements and invariants as a dict (see
    /// `planet_core::validate`). `reference` names a stored reference
    /// (`"earth"`) on this world's grid level; it is attached to the report.
    #[pyo3(signature = (reference=None))]
    fn validation_report<'py>(
        &self,
        py: Python<'py>,
        reference: Option<&str>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let reference = match reference {
            Some(name) => Some(Reference::lookup(name, self.grid_level()).map_err(err)?),
            None => None,
        };
        let w = self.inner.clone();
        let report = py
            .detach(move || {
                validate::validate_world(&w, reference.as_ref()).map_err(|e| e.to_string())
            })
            .map_err(err)?;
        to_py(py, &report)
    }

    fn stages<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        to_py(py, &self.inner.stages)
    }
    /// `{field name: data checksum}`.
    fn checksums(&self) -> std::collections::BTreeMap<String, String> {
        self.inner.checksums().into_iter().collect()
    }
    /// Grid geometry statistics as text.
    fn grid_stats(&self) -> String {
        self.grid().stats().describe(self.inner.radius_m())
    }
    /// The world's material database (elements, minerals, materials) as dicts.
    fn materials<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let db = &self.inner.materials;
        let d = PyDict::new(py);
        d.set_item("content_hash", db.content_hash())?;
        d.set_item("elements", to_py(py, &db.elements())?)?;
        let minerals = PyDict::new(py);
        for m in db.minerals() {
            let md = PyDict::new(py);
            md.set_item("def", to_py(py, &m.def)?)?;
            md.set_item("molar_mass_kg_mol", m.molar_mass_kg_per_mol)?;
            md.set_item("element_mass_fractions", m.element_mass_fractions.clone())?;
            minerals.set_item(&m.def.id, md)?;
        }
        d.set_item("minerals", minerals)?;
        let materials = PyDict::new(py);
        for m in db.materials() {
            let md = PyDict::new(py);
            md.set_item("def", to_py(py, &m.def)?)?;
            md.set_item("grain_density_kg_m3", m.grain_density_kg_m3)?;
            md.set_item("bulk_density_kg_m3", m.bulk_density_kg_m3)?;
            md.set_item("element_mass_fractions", m.element_mass_fractions.clone())?;
            materials.set_item(&m.def.id, md)?;
        }
        d.set_item("materials", materials)?;
        Ok(d.into_any())
    }

    /// Render a field to PNG (plus a JSON legend next to it).
    /// `projection` is "map" (equirectangular) or "globe" (orthographic, centred on lat/lon).
    /// `element` renders that element's fraction from a composition field.
    /// `relief` names an elevation field to multiply the render by shaded
    /// relief, lit from `sun_azimuth` (degrees clockwise from north) at
    /// `sun_altitude` degrees, with slopes exaggerated by `exaggeration`.
    #[pyo3(signature = (field, path, projection="map", width=2048, colormap="viridis", lat=20.0, lon=0.0, element=None, nearest=false, value_range=None, shade=true, relief=None, sun_azimuth=270.0, sun_altitude=20.0, exaggeration=1.0))]
    #[allow(clippy::too_many_arguments)]
    fn export_image(
        &self,
        py: Python<'_>,
        field: &str,
        path: PathBuf,
        projection: &str,
        width: usize,
        colormap: &str,
        lat: f64,
        lon: f64,
        element: Option<String>,
        nearest: bool,
        value_range: Option<(f64, f64)>,
        shade: bool,
        relief: Option<String>,
        sun_azimuth: f64,
        sun_altitude: f64,
        exaggeration: f64,
    ) -> PyResult<()> {
        let src = self.get_field(field)?;
        let f: Field = match &element {
            Some(sym) => {
                let c = src
                    .as_composition()
                    .ok_or_else(|| PyValueError::new_err("element= needs a composition field"))?;
                let v = self
                    .inner
                    .materials
                    .element_fraction_field(c, sym)
                    .map_err(err)?;
                Field::new(
                    FieldSpec::scalar(
                        format!("{field}:{sym}"),
                        Unit::mass_fraction(),
                        format!("{sym} mass fraction"),
                    ),
                    FieldData::Scalar(v),
                )
            }
            None => src.clone(),
        };
        let cmap = Colormap::parse(colormap)
            .ok_or_else(|| PyValueError::new_err("colormap must be viridis, terrain or gray"))?;
        let (proj, h) = match projection {
            "map" => (Projection::Equirectangular, width / 2),
            "globe" => (
                Projection::Orthographic {
                    center_lat_deg: lat,
                    center_lon_deg: lon,
                },
                width,
            ),
            _ => return Err(PyValueError::new_err("projection must be 'map' or 'globe'")),
        };
        let opts = RenderOptions {
            projection: proj,
            width,
            height: h,
            sampling: if nearest {
                Sampling::Nearest
            } else {
                Sampling::Linear
            },
            colormap: cmap,
            range: value_range.map(|(min, max)| export::Range { min, max }),
            shade,
        };
        let w = self.inner.clone();
        let sun = export::Sun {
            azimuth_deg: sun_azimuth,
            altitude_deg: sun_altitude,
            exaggeration,
        };
        if let Some(name) = &relief {
            self.get_field(name)?.as_scalar().ok_or_else(|| {
                PyValueError::new_err(format!("relief needs a scalar field, '{name}' is not"))
            })?;
        }
        py.detach(move || -> Result<(), String> {
            let (mut img, legend) = export::render_field(&*w.grid, &f, &opts)?;
            let mut meta = serde_json::to_value(&legend).map_err(|e| e.to_string())?;
            if let Some(name) = &relief {
                let elev = w.field(name).and_then(|f| f.as_scalar()).expect("checked");
                let shade = export::hillshade(&*w.grid, elev, w.radius_m(), sun);
                export::apply_relief(&*w.grid, &mut img, opts.projection, &shade);
                meta["relief"] = serde_json::json!({ "field": name, "sun": sun });
            }
            export::write_png_rgba(&path, &img).map_err(|e| e.to_string())?;
            export::write_text(
                &path.with_extension("json"),
                &serde_json::to_string_pretty(&meta).map_err(|e| e.to_string())?,
            )
            .map_err(|e| e.to_string())
        })
        .map_err(err)
    }

    fn __repr__(&self) -> String {
        format!(
            "World(name={:?}, cells={}, fields={:?})",
            self.inner.config.name,
            self.grid().cell_count(),
            self.inner.field_names()
        )
    }
}

/// Names of built-in planet presets.
#[pyfunction]
fn presets() -> Vec<&'static str> {
    PlanetConfig::preset_names()
}

/// Geometry statistics of a geodesic grid level, as text.
#[pyfunction]
#[pyo3(signature = (level, radius_m=6.371e6))]
fn grid_stats(level: u32, radius_m: f64) -> PyResult<String> {
    Ok(GeodesicGrid::new(level)
        .map_err(err)?
        .stats()
        .describe(radius_m))
}

/// Registered process types: list of (name, description).
#[pyfunction]
fn processes() -> Vec<(String, String)> {
    planet_core::process::ProcessRegistry::with_builtin()
        .list()
        .into_iter()
        .map(|(a, b)| (a.to_string(), b.to_string()))
        .collect()
}

/// A bare geodesic grid, without a generated world: enough to resample a
/// dataset onto the grid and measure it with `terrain_metrics`.
#[pyclass(name = "Grid", module = "planetsim", frozen)]
struct PyGrid {
    inner: Arc<GeodesicGrid>,
    radius_m: f64,
}

#[pymethods]
impl PyGrid {
    #[new]
    #[pyo3(signature = (level, radius_m=6.371e6))]
    fn new(py: Python<'_>, level: u32, radius_m: f64) -> PyResult<Self> {
        let g = py
            .detach(move || GeodesicGrid::new(level).map_err(|e| e.to_string()))
            .map_err(err)?;
        Ok(Self {
            inner: Arc::new(g),
            radius_m,
        })
    }
    #[getter]
    fn level(&self) -> u32 {
        self.inner.descriptor().level
    }
    #[getter]
    fn radius_m(&self) -> f64 {
        self.radius_m
    }
    #[getter]
    fn cell_count(&self) -> usize {
        self.inner.cell_count()
    }
    /// Cell areas in m².
    fn areas_m2<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        let r2 = self.radius_m.powi(2);
        PyArray1::from_vec(py, self.inner.areas().iter().map(|a| a * r2).collect())
    }
    /// Index of the cell containing (lat, lon) in degrees.
    fn locate(&self, lat_deg: f64, lon_deg: f64) -> u32 {
        self.inner
            .locate(LatLon::from_degrees(lat_deg, lon_deg).to_unit_vector())
    }
}

/// Terrain metrics of `elevation` (m, relative to sea level; float64 [cells])
/// and `land` (bool [cells]) on the grid of `world` (a `World` or a `Grid`),
/// as a dict. `radius_m` defaults to the world's or grid's radius.
#[pyfunction]
#[pyo3(signature = (world, elevation, land, radius_m=None))]
fn terrain_metrics<'py>(
    py: Python<'py>,
    world: &Bound<'py, PyAny>,
    elevation: PyReadonlyArray1<'py, f64>,
    land: PyReadonlyArray1<'py, bool>,
    radius_m: Option<f64>,
) -> PyResult<Bound<'py, PyAny>> {
    let e = elevation.as_slice().map_err(err)?.to_vec();
    let l = land.as_slice().map_err(err)?.to_vec();
    let (grid, default_radius): (Arc<dyn SphereGrid>, f64) =
        if let Ok(w) = world.extract::<PyRef<PyWorld>>() {
            (w.inner.grid.clone(), w.inner.radius_m())
        } else if let Ok(g) = world.extract::<PyRef<PyGrid>>() {
            (g.inner.clone(), g.radius_m)
        } else {
            return Err(PyValueError::new_err("expected a World or a Grid"));
        };
    let radius = radius_m.unwrap_or(default_radius);
    let m = py
        .detach(move || {
            validate::terrain_metrics(&*grid, radius, &e, &l).map_err(|e| e.to_string())
        })
        .map_err(err)?;
    to_py(py, &m)
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyPlanetConfig>()?;
    m.add_class::<PyWorld>()?;
    m.add_class::<PyGrid>()?;
    m.add_function(wrap_pyfunction!(presets, m)?)?;
    m.add_function(wrap_pyfunction!(grid_stats, m)?)?;
    m.add_function(wrap_pyfunction!(processes, m)?)?;
    m.add_function(wrap_pyfunction!(terrain_metrics, m)?)?;
    m.add("PlanetError", m.py().get_type::<PlanetError>())?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
