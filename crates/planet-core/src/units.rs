//! Physical units.
//!
//! The engine stores every quantity in **coherent SI** (m, kg, s, K, mol, ...).
//! A [`Unit`] therefore carries only dimension exponents plus a display symbol:
//! there are no scale factors, so no conversion can be silently forgotten.
//! The pipeline rejects connecting a producer and a consumer whose units differ.

use serde::{Deserialize, Serialize};
use std::fmt;

/// Exponents of the SI base dimensions: length, mass, time, temperature,
/// amount of substance, electric current, luminous intensity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub struct Dimensions {
    pub length: i8,
    pub mass: i8,
    pub time: i8,
    pub temperature: i8,
    pub amount: i8,
    pub current: i8,
    pub luminosity: i8,
}

impl Dimensions {
    pub const NONE: Dimensions =
        Dimensions { length: 0, mass: 0, time: 0, temperature: 0, amount: 0, current: 0, luminosity: 0 };

    pub const fn lmt(length: i8, mass: i8, time: i8) -> Self {
        Dimensions { length, mass, time, ..Self::NONE }
    }

}

impl std::ops::Mul for Dimensions {
    type Output = Self;
    /// Dimensions of a product (exponents add).
    fn mul(self, o: Self) -> Self {
        Dimensions {
            length: self.length + o.length,
            mass: self.mass + o.mass,
            time: self.time + o.time,
            temperature: self.temperature + o.temperature,
            amount: self.amount + o.amount,
            current: self.current + o.current,
            luminosity: self.luminosity + o.luminosity,
        }
    }
}

impl std::ops::Div for Dimensions {
    type Output = Self;
    /// Dimensions of a quotient (exponents subtract).
    fn div(self, o: Self) -> Self {
        Dimensions {
            length: self.length - o.length,
            mass: self.mass - o.mass,
            time: self.time - o.time,
            temperature: self.temperature - o.temperature,
            amount: self.amount - o.amount,
            current: self.current - o.current,
            luminosity: self.luminosity - o.luminosity,
        }
    }
}

/// A coherent SI unit: dimensions plus a symbol for display.
///
/// Equality compares **dimensions only**: `kg/kg` (mass fraction) and `1`
/// are the same unit, as are `J` and `N·m`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Unit {
    pub dimensions: Dimensions,
    pub symbol: String,
}

impl PartialEq for Unit {
    fn eq(&self, other: &Self) -> bool {
        self.dimensions == other.dimensions
    }
}
impl Eq for Unit {}

impl fmt::Display for Unit {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.symbol)
    }
}

impl Unit {
    pub fn new(symbol: &str, dimensions: Dimensions) -> Self {
        Self { dimensions, symbol: symbol.to_string() }
    }
    pub fn dimensionless() -> Self {
        Self::new("1", Dimensions::NONE)
    }
    pub fn meter() -> Self {
        Self::new("m", Dimensions::lmt(1, 0, 0))
    }
    pub fn square_meter() -> Self {
        Self::new("m²", Dimensions::lmt(2, 0, 0))
    }
    pub fn second() -> Self {
        Self::new("s", Dimensions::lmt(0, 0, 1))
    }
    pub fn kilogram() -> Self {
        Self::new("kg", Dimensions::lmt(0, 1, 0))
    }
    pub fn kelvin() -> Self {
        Self::new("K", Dimensions { temperature: 1, ..Dimensions::NONE })
    }
    pub fn density() -> Self {
        Self::new("kg/m³", Dimensions::lmt(-3, 1, 0))
    }
    pub fn velocity() -> Self {
        Self::new("m/s", Dimensions::lmt(1, 0, -1))
    }
    pub fn diffusivity() -> Self {
        Self::new("m²/s", Dimensions::lmt(2, 0, -1))
    }
    pub fn mass_fraction() -> Self {
        Self::new("kg/kg", Dimensions::NONE)
    }
    pub fn molar_mass() -> Self {
        Self::new("kg/mol", Dimensions { mass: 1, amount: -1, ..Dimensions::NONE })
    }

    /// Product of two units (symbols joined with `·`).
    pub fn times(&self, o: &Unit) -> Unit {
        Unit::new(&format!("{}·{}", self.symbol, o.symbol), self.dimensions * o.dimensions)
    }

    /// Parse a small set of common symbols. Unknown symbols are an error rather
    /// than a guess.
    pub fn parse(symbol: &str) -> Option<Unit> {
        Some(match symbol {
            "1" | "" => Self::dimensionless(),
            "m" => Self::meter(),
            "m²" | "m2" => Self::square_meter(),
            "s" => Self::second(),
            "kg" => Self::kilogram(),
            "K" => Self::kelvin(),
            "kg/m³" | "kg/m3" => Self::density(),
            "m/s" => Self::velocity(),
            "m²/s" | "m2/s" => Self::diffusivity(),
            "kg/kg" => Self::mass_fraction(),
            "kg/mol" => Self::molar_mass(),
            _ => return None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equality_by_dimension() {
        assert_eq!(Unit::mass_fraction(), Unit::dimensionless());
        assert_ne!(Unit::meter(), Unit::second());
        assert_eq!(Unit::meter().times(&Unit::meter()), Unit::square_meter());
    }

    #[test]
    fn parse_roundtrip() {
        for s in ["m", "kg/m³", "m²/s", "K", "1"] {
            let u = Unit::parse(s).unwrap();
            assert_eq!(Unit::parse(&u.symbol).unwrap(), u);
        }
        assert!(Unit::parse("furlong").is_none());
    }
}
