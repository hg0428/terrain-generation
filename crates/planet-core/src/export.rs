//! Rendering fields to images for inspection.
//!
//! Two projections:
//! - **Equirectangular map**: longitude −180°…180° left to right, latitude
//!   90°…−90° top to bottom (north up), sampled at pixel centres.
//! - **Orthographic globe**: the sphere seen from far away above a chosen
//!   latitude/longitude, with optional simple shading for depth.
//!
//! Scalars can be sampled with linear interpolation or nearest cell.
//! Categorical and composition fields are **always** nearest-cell: labels must
//! never be interpolated.
//!
//! Output is 8-bit RGBA PNG with a colormap, or 16-bit grayscale PNG with a
//! JSON sidecar recording the value range (for quantitative use).
//!
//! Any render can be multiplied by shaded relief ([`hillshade`]) computed
//! from an elevation field, the way geologic maps are shown: field colour
//! for what is there, shading for the shape of the ground.

use crate::field::{Field, FieldData};
use crate::grid::SphereGrid;
use crate::math::{LatLon, PI, Vec3, det};
use rayon::prelude::*;
use serde::Serialize;
use std::io::BufWriter;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sampling {
    Nearest,
    Linear,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Colormap {
    /// Perceptually ordered dark-blue → green → yellow (a 9-stop approximation
    /// of matplotlib's viridis, not the exact table).
    Viridis,
    /// Hypsometric tint: blues below zero, greens/browns/white above. Zero is
    /// the colour boundary, so use it for elevation relative to sea level.
    Terrain,
    Gray,
}

impl Colormap {
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "viridis" => Colormap::Viridis,
            "terrain" => Colormap::Terrain,
            "gray" | "grey" => Colormap::Gray,
            _ => return None,
        })
    }
}

/// How the pixels of a view map to points on the sphere.
#[derive(Debug, Clone, Copy)]
pub enum Projection {
    Equirectangular,
    /// Orthographic view centred on a point (degrees).
    Orthographic {
        center_lat_deg: f64,
        center_lon_deg: f64,
    },
}

/// Pixel → unit vector (or `None` outside the globe).
fn pixel_direction(
    proj: Projection,
    width: usize,
    height: usize,
    x: usize,
    y: usize,
) -> Option<Vec3> {
    match proj {
        Projection::Equirectangular => {
            let lon = -PI + (x as f64 + 0.5) * (2.0 * PI / width as f64);
            let lat = PI / 2.0 - (y as f64 + 0.5) * (PI / height as f64);
            Some(LatLon { lat, lon }.to_unit_vector())
        }
        Projection::Orthographic {
            center_lat_deg,
            center_lon_deg,
        } => {
            let size = width.min(height) as f64;
            let u = ((x as f64 + 0.5) - width as f64 / 2.0) / (size / 2.0);
            let v = (height as f64 / 2.0 - (y as f64 + 0.5)) / (size / 2.0);
            let r2 = u * u + v * v;
            if r2 > 1.0 {
                return None;
            }
            let w = (1.0 - r2).sqrt();
            // View frame: forward = centre direction, east and north tangent vectors.
            let c = LatLon::from_degrees(center_lat_deg, center_lon_deg);
            let forward = c.to_unit_vector();
            let east = Vec3::new(-det::sin(c.lon), det::cos(c.lon), 0.0);
            let north = forward.cross(east);
            Some((east * u + north * v + forward * w).normalize())
        }
    }
}

/// A rendered RGBA image.
pub struct Image {
    pub width: usize,
    pub height: usize,
    pub rgba: Vec<u8>,
}

/// Value range used to normalize a scalar field.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct Range {
    pub min: f64,
    pub max: f64,
}

/// Scalar values sampled at every pixel of a view (`None` = off-globe).
pub fn sample_scalar(
    grid: &dyn SphereGrid,
    values: &[f64],
    proj: Projection,
    width: usize,
    height: usize,
    sampling: Sampling,
) -> Vec<Option<f64>> {
    (0..height)
        .into_par_iter()
        .flat_map_iter(|y| {
            let mut hint = 0u32;
            let mut row = Vec::with_capacity(width);
            for x in 0..width {
                row.push(
                    pixel_direction(proj, width, height, x, y).map(|p| match sampling {
                        Sampling::Nearest => {
                            hint = grid.locate_from(p, hint);
                            values[hint as usize]
                        }
                        Sampling::Linear => grid.interpolation_stencil(p).apply(values),
                    }),
                );
            }
            row
        })
        .collect()
}

/// Nearest-cell index at every pixel (`None` = off-globe).
pub fn sample_cells(
    grid: &dyn SphereGrid,
    proj: Projection,
    width: usize,
    height: usize,
) -> Vec<Option<u32>> {
    (0..height)
        .into_par_iter()
        .flat_map_iter(|y| {
            let mut hint = 0u32;
            (0..width)
                .map(|x| {
                    pixel_direction(proj, width, height, x, y).map(|p| {
                        hint = grid.locate_from(p, hint);
                        hint
                    })
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

/// Min and max of a scalar field.
pub fn value_range(values: &[f64]) -> Range {
    let mut r = Range {
        min: f64::INFINITY,
        max: f64::NEG_INFINITY,
    };
    for &v in values {
        r.min = r.min.min(v);
        r.max = r.max.max(v);
    }
    r
}

fn lerp_color(stops: &[(f64, [u8; 3])], t: f64) -> [u8; 3] {
    let t = t.clamp(0.0, 1.0);
    for w in stops.windows(2) {
        let ((t0, c0), (t1, c1)) = (w[0], w[1]);
        if t <= t1 {
            let f = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 };
            return std::array::from_fn(|i| {
                (c0[i] as f64 + f * (c1[i] as f64 - c0[i] as f64)).round() as u8
            });
        }
    }
    stops.last().expect("stops").1
}

const VIRIDIS: [(f64, [u8; 3]); 9] = [
    (0.0, [68, 1, 84]),
    (0.125, [71, 44, 122]),
    (0.25, [59, 81, 139]),
    (0.375, [44, 113, 142]),
    (0.5, [33, 144, 141]),
    (0.625, [39, 173, 129]),
    (0.75, [92, 200, 99]),
    (0.875, [170, 220, 50]),
    (1.0, [253, 231, 37]),
];

const OCEAN: [(f64, [u8; 3]); 3] = [
    (0.0, [8, 29, 88]),
    (0.7, [34, 94, 168]),
    (1.0, [120, 180, 220]),
];
const LAND: [(f64, [u8; 3]); 5] = [
    (0.0, [60, 140, 70]),
    (0.25, [150, 180, 90]),
    (0.5, [190, 160, 100]),
    (0.8, [130, 100, 80]),
    (1.0, [250, 250, 250]),
];

/// Colour for a value.
pub fn colorize(cmap: Colormap, range: Range, v: f64) -> [u8; 3] {
    let span = range.max - range.min;
    let t = if span > 0.0 {
        (v - range.min) / span
    } else {
        0.5
    };
    match cmap {
        Colormap::Viridis => lerp_color(&VIRIDIS, t),
        Colormap::Gray => {
            let g = (t.clamp(0.0, 1.0) * 255.0).round() as u8;
            [g, g, g]
        }
        Colormap::Terrain => {
            if v < 0.0 {
                let lo = range.min.min(-1e-9);
                lerp_color(&OCEAN, 1.0 - v / lo)
            } else {
                let hi = range.max.max(1e-9);
                lerp_color(&LAND, v / hi)
            }
        }
    }
}

/// A distinct colour for category `i` (golden-ratio hue spacing; no trig).
pub fn category_color(i: u32) -> [u8; 3] {
    let h = (i as f64 * 0.618_033_988_749_895).fract() * 6.0;
    let (s, v) = (0.65, if i % 2 == 0 { 0.92 } else { 0.75 });
    let c = v * s;
    let x = c * (1.0 - ((h % 2.0) - 1.0).abs());
    let (r, g, b) = match h as u32 {
        0 => (c, x, 0.0),
        1 => (x, c, 0.0),
        2 => (0.0, c, x),
        3 => (0.0, x, c),
        4 => (x, 0.0, c),
        _ => (c, 0.0, x),
    };
    let m = v - c;
    [
        ((r + m) * 255.0) as u8,
        ((g + m) * 255.0) as u8,
        ((b + m) * 255.0) as u8,
    ]
}

/// Options for [`render_field`].
#[derive(Debug, Clone, Copy)]
pub struct RenderOptions {
    pub projection: Projection,
    pub width: usize,
    pub height: usize,
    pub sampling: Sampling,
    pub colormap: Colormap,
    /// Fixed value range; `None` = the field's own min/max.
    pub range: Option<Range>,
    /// Shade the globe by a fixed light direction (orthographic only).
    pub shade: bool,
}

/// What a rendered image shows (written as a JSON sidecar).
#[derive(Debug, Clone, Serialize)]
pub struct Legend {
    pub field: String,
    pub unit: String,
    pub projection: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub colormap: Option<Colormap>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub range: Option<Range>,
    /// For categorical/composition renders: label → RGB.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub categories: Vec<(String, [u8; 3])>,
    pub coordinate_convention: &'static str,
}

const CONVENTION: &str = "equirectangular: lon -180..180 left to right, lat 90..-90 top to bottom; frame +z north, +x lon 0";

/// Render a field to an RGBA image plus its legend.
///
/// Scalar fields use the colormap; categorical fields colour each category;
/// composition fields colour the dominant component of each cell. To view one
/// element of a composition field, first convert it with
/// [`MaterialDatabase::element_fraction_field`](crate::material::MaterialDatabase::element_fraction_field)
/// and render that scalar.
pub fn render_field(
    grid: &dyn SphereGrid,
    field: &Field,
    opts: &RenderOptions,
) -> Result<(Image, Legend), String> {
    if field.is_global() {
        return Err(format!(
            "'{}' is a planet-wide value, not a map",
            field.spec.name
        ));
    }
    let (w, h) = (opts.width, opts.height);
    let mut rgba = vec![0u8; w * h * 4];
    let proj_name = match opts.projection {
        Projection::Equirectangular => "equirectangular".to_string(),
        Projection::Orthographic {
            center_lat_deg,
            center_lon_deg,
        } => {
            format!("orthographic(lat {center_lat_deg}, lon {center_lon_deg})")
        }
    };
    let mut legend = Legend {
        field: field.spec.name.clone(),
        unit: field.spec.unit.symbol.clone(),
        projection: proj_name,
        colormap: None,
        range: None,
        categories: Vec::new(),
        coordinate_convention: CONVENTION,
    };
    let colors: Vec<Option<[u8; 3]>> = match &field.data {
        FieldData::Scalar(values) => {
            let range = opts.range.unwrap_or_else(|| value_range(values));
            legend.colormap = Some(opts.colormap);
            legend.range = Some(range);
            sample_scalar(grid, values, opts.projection, w, h, opts.sampling)
                .into_iter()
                .map(|v| v.map(|v| colorize(opts.colormap, range, v)))
                .collect()
        }
        FieldData::Categorical(c) => {
            legend.categories = c
                .labels
                .iter()
                .enumerate()
                .map(|(i, l)| (l.clone(), category_color(i as u32)))
                .collect();
            sample_cells(grid, opts.projection, w, h)
                .into_iter()
                .map(|cell| cell.map(|cell| category_color(c.values[cell as usize])))
                .collect()
        }
        FieldData::Composition(c) => {
            legend.categories = c
                .legend
                .iter()
                .enumerate()
                .map(|(i, l)| (l.clone(), category_color(i as u32)))
                .collect();
            sample_cells(grid, opts.projection, w, h)
                .into_iter()
                .map(|cell| {
                    cell.map(|cell| {
                        c.dominant(cell as usize)
                            .map(|d| category_color(d as u32))
                            .unwrap_or([0, 0, 0])
                    })
                })
                .collect()
        }
        FieldData::Global(_) => unreachable!("checked above"),
        FieldData::Layered(l) => {
            // The member with the largest share of each cell's top layer.
            legend.categories = l
                .members
                .iter()
                .enumerate()
                .map(|(i, m)| (m.label.clone(), category_color(i as u32)))
                .collect();
            sample_cells(grid, opts.projection, w, h)
                .into_iter()
                .map(|cell| {
                    cell.map(|cell| {
                        l.layers(cell as usize)
                            .next_back()
                            .and_then(|top| {
                                (0..top.fractions.len()).max_by(|&a, &b| {
                                    top.fractions[a]
                                        .total_cmp(&top.fractions[b])
                                        .then(b.cmp(&a))
                                })
                            })
                            .map(|d| category_color(d as u32))
                            .unwrap_or([0, 0, 0])
                    })
                })
                .collect()
        }
        FieldData::Vector(v) => {
            // Magnitude, as a scalar.
            let mags: Vec<f64> = v.iter().map(|x| x.length()).collect();
            let range = opts.range.unwrap_or_else(|| value_range(&mags));
            legend.colormap = Some(opts.colormap);
            legend.range = Some(range);
            sample_scalar(grid, &mags, opts.projection, w, h, opts.sampling)
                .into_iter()
                .map(|v| v.map(|v| colorize(opts.colormap, range, v)))
                .collect()
        }
    };
    let light = Vec3::new(-0.4, 0.5, 0.77).normalize();
    for (i, c) in colors.iter().enumerate() {
        if let Some(c) = c {
            let mut c = *c;
            if opts.shade && matches!(opts.projection, Projection::Orthographic { .. }) {
                if let Some(p) = pixel_direction(opts.projection, w, h, i % w, i / w) {
                    // Shade by the angle between surface normal and light, in the view frame.
                    let Projection::Orthographic {
                        center_lat_deg,
                        center_lon_deg,
                    } = opts.projection
                    else {
                        unreachable!()
                    };
                    let cc = LatLon::from_degrees(center_lat_deg, center_lon_deg);
                    let forward = cc.to_unit_vector();
                    let east = Vec3::new(-det::sin(cc.lon), det::cos(cc.lon), 0.0);
                    let north = forward.cross(east);
                    let view = Vec3::new(p.dot(east), p.dot(north), p.dot(forward));
                    let k = 0.35 + 0.65 * view.dot(light).max(0.0);
                    c = c.map(|x| (x as f64 * k).round().min(255.0) as u8);
                }
            }
            rgba[i * 4..i * 4 + 3].copy_from_slice(&c);
            rgba[i * 4 + 3] = 255;
        }
    }
    Ok((
        Image {
            width: w,
            height: h,
            rgba,
        },
        legend,
    ))
}

/// How to light the ground for [`hillshade`].
#[derive(Debug, Clone, Copy, Serialize)]
pub struct Sun {
    /// Direction the light comes from, degrees clockwise from local north.
    pub azimuth_deg: f64,
    /// Height of the light above the local horizon, degrees.
    pub altitude_deg: f64,
    /// Vertical exaggeration applied to slopes.
    pub exaggeration: f64,
}

impl Default for Sun {
    /// Light from the west, low (as near the lunar morning terminator), no exaggeration.
    fn default() -> Self {
        Sun {
            azimuth_deg: 270.0,
            altitude_deg: 20.0,
            exaggeration: 1.0,
        }
    }
}

/// Shaded relief per cell: brightness of a Lambertian surface lit from a sun
/// fixed in each cell's local frame (map convention, so every region is lit
/// alike), divided by that of flat ground. Flat ground is 1; slopes facing
/// the sun are brighter (up to 1 / sin(altitude)); slopes facing away are
/// darker, down to 0 in self-shadow. Cast shadows are not traced.
pub fn hillshade(grid: &dyn SphereGrid, elevation: &[f64], radius_m: f64, sun: Sun) -> Vec<f64> {
    let grad = crate::grid::ops::surface_gradient(grid, elevation, radius_m);
    let (az, alt) = (
        sun.azimuth_deg.to_radians(),
        sun.altitude_deg.to_radians().clamp(1e-3, PI / 2.0),
    );
    let flat = det::sin(alt);
    grid.positions()
        .par_iter()
        .zip(&grad)
        .map(|(&p, &g)| {
            // Geographic east and north; at the exact poles any frame will do.
            let east = Vec3::new(0.0, 0.0, 1.0)
                .cross(p)
                .try_normalize()
                .unwrap_or(Vec3::new(0.0, 1.0, 0.0));
            let north = p.cross(east);
            let s = (east * det::sin(az) + north * det::cos(az)) * det::cos(alt) + p * flat;
            let n = (p - g * sun.exaggeration).normalize();
            (n.dot(s).max(0.0)) / flat
        })
        .collect()
}

/// Multiply an image by shaded relief (per-cell factors from [`hillshade`]).
pub fn apply_relief(
    grid: &dyn SphereGrid,
    image: &mut Image,
    projection: Projection,
    relief: &[f64],
) {
    let factors = sample_scalar(
        grid,
        relief,
        projection,
        image.width,
        image.height,
        Sampling::Linear,
    );
    for (i, f) in factors.iter().enumerate() {
        if let Some(f) = f {
            for k in 0..3 {
                let v = image.rgba[i * 4 + k] as f64 * f;
                image.rgba[i * 4 + k] = v.round().clamp(0.0, 255.0) as u8;
            }
        }
    }
}

/// Create the parent directory of `path` and the file itself, with the path in any error.
fn create_output(path: &Path) -> std::io::Result<std::fs::File> {
    let with_path =
        |e: std::io::Error| std::io::Error::new(e.kind(), format!("{}: {e}", path.display()));
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent).map_err(with_path)?;
    }
    std::fs::File::create(path).map_err(with_path)
}

/// Write a text file (e.g. a JSON legend), creating parent directories.
pub fn write_text(path: &Path, text: &str) -> std::io::Result<()> {
    use std::io::Write;
    create_output(path)?
        .write_all(text.as_bytes())
        .map_err(|e| std::io::Error::new(e.kind(), format!("{}: {e}", path.display())))
}

/// Write an RGBA image as PNG (creating parent directories).
pub fn write_png_rgba(path: &Path, img: &Image) -> std::io::Result<()> {
    let file = create_output(path)?;
    let mut enc = png::Encoder::new(BufWriter::new(file), img.width as u32, img.height as u32);
    enc.set_color(png::ColorType::Rgba);
    enc.set_depth(png::BitDepth::Eight);
    let mut writer = enc.write_header().map_err(std::io::Error::other)?;
    writer
        .write_image_data(&img.rgba)
        .map_err(std::io::Error::other)?;
    Ok(())
}

/// Write a scalar field as a 16-bit grayscale equirectangular PNG. Value
/// `range.min` maps to 0 and `range.max` to 65535; the range is returned so it
/// can be recorded in a sidecar.
pub fn write_png_gray16(
    path: &Path,
    grid: &dyn SphereGrid,
    values: &[f64],
    width: usize,
    height: usize,
    sampling: Sampling,
    range: Option<Range>,
) -> std::io::Result<Range> {
    let range = range.unwrap_or_else(|| value_range(values));
    let span = range.max - range.min;
    let samples = sample_scalar(
        grid,
        values,
        Projection::Equirectangular,
        width,
        height,
        sampling,
    );
    let mut data = Vec::with_capacity(width * height * 2);
    for v in samples {
        let v = v.unwrap_or(range.min);
        let t = if span > 0.0 {
            ((v - range.min) / span).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let q = (t * 65535.0).round() as u16;
        data.extend_from_slice(&q.to_be_bytes()); // PNG stores 16-bit samples big-endian
    }
    let file = create_output(path)?;
    let mut enc = png::Encoder::new(BufWriter::new(file), width as u32, height as u32);
    enc.set_color(png::ColorType::Grayscale);
    enc.set_depth(png::BitDepth::Sixteen);
    let mut writer = enc.write_header().map_err(std::io::Error::other)?;
    writer
        .write_image_data(&data)
        .map_err(std::io::Error::other)?;
    Ok(range)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::FieldSpec;
    use crate::grid::GeodesicGrid;

    #[test]
    fn hillshade_flat_lit_and_shadowed() {
        let g = GeodesicGrid::new(5).unwrap();
        let r = 1.0e6;
        let sun = Sun {
            azimuth_deg: 90.0,
            altitude_deg: 20.0,
            exaggeration: 1.0,
        };
        let flat = hillshade(&g, &vec![0.0; g.cell_count()], r, sun);
        assert!(flat.iter().all(|&f| (f - 1.0).abs() < 1e-9));
        // Elevation rising to the west: near (0°, 0°) the ground faces east, toward the sun.
        let pos = g.positions();
        let eastward: Vec<f64> = pos.iter().map(|p| -0.2 * r * p.y).collect();
        let c = g.locate(Vec3::new(1.0, 0.0, 0.0)) as usize;
        assert!(hillshade(&g, &eastward, r, sun)[c] > 1.0);
        // Steeper than the sun is high, facing away: self-shadowed.
        let away: Vec<f64> = pos.iter().map(|p| 1.0 * r * p.y).collect();
        assert_eq!(hillshade(&g, &away, r, sun)[c], 0.0);
    }
    use crate::units::Unit;

    #[test]
    fn equirectangular_pixel_mapping() {
        // Top-left pixel is near (lat 90, lon -180); centre column is lon ≈ 0.
        let p = pixel_direction(Projection::Equirectangular, 360, 180, 180, 90).unwrap();
        let ll = p.to_lat_lon();
        assert!(ll.lat.to_degrees().abs() < 1.0 && ll.lon.to_degrees().abs() < 1.0);
        let tl = pixel_direction(Projection::Equirectangular, 360, 180, 0, 0)
            .unwrap()
            .to_lat_lon();
        assert!(tl.lat.to_degrees() > 89.0 && tl.lon.to_degrees() < -179.0);
    }

    #[test]
    fn orthographic_centre_and_outside() {
        let proj = Projection::Orthographic {
            center_lat_deg: 30.0,
            center_lon_deg: 45.0,
        };
        let c = pixel_direction(proj, 101, 101, 50, 50).unwrap();
        assert!(c.angle_to(LatLon::from_degrees(30.0, 45.0).to_unit_vector()) < 1e-9);
        assert!(pixel_direction(proj, 101, 101, 0, 0).is_none());
    }

    #[test]
    fn render_scalar_and_categorical() {
        let g = GeodesicGrid::new(3).unwrap();
        let vals: Vec<f64> = g.positions().iter().map(|p| p.z * 1000.0).collect();
        let f = Field::new(
            FieldSpec::scalar("z", Unit::meter(), ""),
            FieldData::Scalar(vals),
        );
        let opts = RenderOptions {
            projection: Projection::Equirectangular,
            width: 64,
            height: 32,
            sampling: Sampling::Linear,
            colormap: Colormap::Terrain,
            range: None,
            shade: false,
        };
        let (img, legend) = render_field(&g, &f, &opts).unwrap();
        assert_eq!(img.rgba.len(), 64 * 32 * 4);
        assert!(img.rgba.chunks(4).all(|p| p[3] == 255));
        assert!(legend.range.is_some());
        // North (top) is land-coloured, south (bottom) ocean-coloured (blue dominant).
        let bottom = &img.rgba[(31 * 64 + 10) * 4..(31 * 64 + 10) * 4 + 3];
        assert!(bottom[2] > bottom[0]);
    }

    #[test]
    fn category_colors_are_distinct() {
        let cs: Vec<_> = (0..12).map(category_color).collect();
        for i in 0..cs.len() {
            for j in i + 1..cs.len() {
                assert_ne!(cs[i], cs[j]);
            }
        }
    }
}
