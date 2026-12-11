//! Chemical formula parsing.
//!
//! Grammar (whitespace ignored):
//!
//! ```text
//! formula := unit (SEP coefficient? unit)*        SEP is '·' or '*' (hydrates)
//! unit    := group+
//! group   := (ELEMENT | '(' unit ')' | '[' unit ']') count?
//! count   := decimal number, e.g. 2 or 0.5
//! ```
//!
//! Examples: `SiO2`, `KAl2(AlSi3O10)(OH)2`, `CaSO4·2H2O`.
//!
//! Site-mixing notation such as `(Mg,Fe)2SiO4` is rejected on purpose: the
//! engine represents solid solutions as mixtures of end-members instead.

use std::collections::BTreeMap;

/// Element symbol → number of atoms per formula unit, in symbol order.
pub type Stoichiometry = BTreeMap<String, f64>;

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[error("cannot parse formula '{formula}' at position {position}: {reason}")]
pub struct FormulaError {
    pub formula: String,
    pub position: usize,
    pub reason: String,
}

/// Parse a formula into its stoichiometry. Element symbols are checked for
/// syntax only; the caller checks they exist in the element table.
pub fn parse_formula(formula: &str) -> Result<Stoichiometry, FormulaError> {
    let chars: Vec<char> = formula.chars().filter(|c| !c.is_whitespace()).collect();
    let mut p = Parser {
        chars: &chars,
        pos: 0,
        formula,
    };
    if chars.is_empty() {
        return Err(p.err("empty formula"));
    }
    let mut total = Stoichiometry::new();
    let first = p.unit(None)?;
    merge(&mut total, &first, 1.0);
    while p.pos < chars.len() {
        match chars[p.pos] {
            '·' | '*' | '•' => {
                p.pos += 1;
                let coeff = p.number()?.unwrap_or(1.0);
                let part = p.unit(None)?;
                merge(&mut total, &part, coeff);
            }
            ',' => {
                return Err(p.err(
                    "site-mixing notation (commas) is not supported; use end-member minerals",
                ));
            }
            c => return Err(p.err(&format!("unexpected character '{c}'"))),
        }
    }
    if total.is_empty() {
        return Err(p.err("formula contains no elements"));
    }
    Ok(total)
}

struct Parser<'a> {
    chars: &'a [char],
    pos: usize,
    formula: &'a str,
}

impl Parser<'_> {
    fn err(&self, reason: &str) -> FormulaError {
        FormulaError {
            formula: self.formula.to_string(),
            position: self.pos,
            reason: reason.to_string(),
        }
    }

    fn peek(&self) -> Option<char> {
        self.chars.get(self.pos).copied()
    }

    fn unit(&mut self, closing: Option<char>) -> Result<Stoichiometry, FormulaError> {
        let mut out = Stoichiometry::new();
        let start = self.pos;
        loop {
            match self.peek() {
                Some(c) if c.is_ascii_uppercase() => {
                    let sym = self.symbol();
                    let n = self.number()?.unwrap_or(1.0);
                    *out.entry(sym).or_insert(0.0) += n;
                }
                Some(open @ ('(' | '[')) => {
                    self.pos += 1;
                    let close = if open == '(' { ')' } else { ']' };
                    let inner = self.unit(Some(close))?;
                    if self.peek() != Some(close) {
                        return Err(self.err(&format!("expected '{close}'")));
                    }
                    self.pos += 1;
                    let n = self.number()?.unwrap_or(1.0);
                    merge(&mut out, &inner, n);
                }
                Some(c) if Some(c) == closing => break,
                Some(',') => {
                    return Err(self.err(
                        "site-mixing notation (commas) is not supported; use end-member minerals",
                    ));
                }
                _ => break,
            }
        }
        if self.pos == start {
            return Err(self.err("expected an element or a group"));
        }
        Ok(out)
    }

    fn symbol(&mut self) -> String {
        let mut s = String::new();
        s.push(self.chars[self.pos]);
        self.pos += 1;
        while let Some(c) = self.peek() {
            if c.is_ascii_lowercase() {
                s.push(c);
                self.pos += 1;
            } else {
                break;
            }
        }
        s
    }

    fn number(&mut self) -> Result<Option<f64>, FormulaError> {
        let start = self.pos;
        while let Some(c) = self.peek() {
            if c.is_ascii_digit() || c == '.' {
                self.pos += 1;
            } else {
                break;
            }
        }
        if self.pos == start {
            return Ok(None);
        }
        let s: String = self.chars[start..self.pos].iter().collect();
        match s.parse::<f64>() {
            Ok(v) if v > 0.0 && v.is_finite() => Ok(Some(v)),
            _ => Err(FormulaError {
                formula: self.formula.to_string(),
                position: start,
                reason: format!("invalid count '{s}'"),
            }),
        }
    }
}

fn merge(into: &mut Stoichiometry, part: &Stoichiometry, factor: f64) {
    for (k, v) in part {
        *into.entry(k.clone()).or_insert(0.0) += v * factor;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn st(pairs: &[(&str, f64)]) -> Stoichiometry {
        pairs.iter().map(|(k, v)| (k.to_string(), *v)).collect()
    }

    #[test]
    fn simple_and_grouped() {
        assert_eq!(
            parse_formula("SiO2").unwrap(),
            st(&[("Si", 1.0), ("O", 2.0)])
        );
        assert_eq!(
            parse_formula("CaMg(CO3)2").unwrap(),
            st(&[("Ca", 1.0), ("Mg", 1.0), ("C", 2.0), ("O", 6.0)])
        );
        assert_eq!(
            parse_formula("KAl2(AlSi3O10)(OH)2").unwrap(),
            st(&[
                ("K", 1.0),
                ("Al", 3.0),
                ("Si", 3.0),
                ("O", 12.0),
                ("H", 2.0)
            ])
        );
        assert_eq!(
            parse_formula("Ca5(PO4)3F").unwrap(),
            st(&[("Ca", 5.0), ("P", 3.0), ("O", 12.0), ("F", 1.0)])
        );
    }

    #[test]
    fn hydrates() {
        let want = st(&[("Ca", 1.0), ("S", 1.0), ("O", 6.0), ("H", 4.0)]);
        assert_eq!(parse_formula("CaSO4·2H2O").unwrap(), want);
        assert_eq!(parse_formula("CaSO4*2H2O").unwrap(), want);
    }

    #[test]
    fn rejects_bad_input() {
        assert!(parse_formula("").is_err());
        assert!(
            parse_formula("(Mg,Fe)2SiO4")
                .unwrap_err()
                .reason
                .contains("site-mixing")
        );
        assert!(parse_formula("SiO2)").is_err());
        assert!(parse_formula("(SiO2").is_err());
        assert!(parse_formula("sio2").is_err());
        assert!(parse_formula("Si0O2").is_err());
    }
}
