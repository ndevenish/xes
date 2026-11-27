//! Reference emission line energies and analyser crystal d-spacings.

/// hc in eV·Å
pub const HC_EV_A: f64 = 12398.419_843;

/// Wavelength (Å) of a photon of energy `e_ev`.
pub fn wavelength_a(e_ev: f64) -> f64 {
    HC_EV_A / e_ev
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Emission {
    #[serde(rename = "Ka")]
    Ka,
    #[serde(rename = "Kb")]
    Kb,
}

impl Emission {
    pub fn name(self) -> &'static str {
        match self {
            Emission::Ka => "Kα",
            Emission::Kb => "Kβ",
        }
    }
}

/// One reference line.
#[derive(Debug, Clone, Copy)]
pub struct Line {
    pub label: &'static str,
    pub energy_ev: f64,
}

/// Element K-line table (eV; Bearden 1967 / Deslattes et al. 2003, rounded).
struct ElementLines {
    symbol: &'static str,
    ka1: f64,
    ka2: f64,
    kb13: f64,
    kb25: f64,
}

const TABLE: &[ElementLines] = &[
    ElementLines { symbol: "Mn", ka1: 5898.75, ka2: 5887.65, kb13: 6490.45, kb25: 6535.2 },
    ElementLines { symbol: "Fe", ka1: 6403.84, ka2: 6390.84, kb13: 7057.98, kb25: 7108.1 },
    ElementLines { symbol: "Co", ka1: 6930.32, ka2: 6915.30, kb13: 7649.43, kb25: 7706.0 },
    ElementLines { symbol: "Ni", ka1: 7478.15, ka2: 7460.89, kb13: 8264.66, kb25: 8329.0 },
    ElementLines { symbol: "Cu", ka1: 8047.78, ka2: 8027.83, kb13: 8905.29, kb25: 8977.0 },
    ElementLines { symbol: "Zn", ka1: 8638.86, ka2: 8615.78, kb13: 9572.0, kb25: 9658.0 },
];

pub fn known_elements() -> Vec<&'static str> {
    TABLE.iter().map(|e| e.symbol).collect()
}

/// Reference lines for an element/emission, strongest (main calibrant) first.
pub fn lines(element: &str, emission: Emission) -> Option<Vec<Line>> {
    let e = TABLE.iter().find(|e| e.symbol.eq_ignore_ascii_case(element))?;
    Some(match emission {
        Emission::Ka => vec![
            Line { label: "Kα1", energy_ev: e.ka1 },
            Line { label: "Kα2", energy_ev: e.ka2 },
        ],
        Emission::Kb => vec![
            Line { label: "Kβ1,3", energy_ev: e.kb13 },
            Line { label: "Kβ2,5", energy_ev: e.kb25 },
        ],
    })
}

/// Energy window (eV) worth recording for an emission: Kα2−30 … Kα1+30, or
/// Kβ1,3−70 (Kβ′ and below) … Kβ2,5+20 (valence-to-core).
pub fn energy_window(element: &str, emission: Emission) -> Option<(f64, f64)> {
    let l = lines(element, emission)?;
    Some(match emission {
        Emission::Ka => (l[1].energy_ev - 30.0, l[0].energy_ev + 30.0),
        Emission::Kb => (l[0].energy_ev - 70.0, l[1].energy_ev + 20.0),
    })
}

/// An analyser reflection.
#[derive(Debug, Clone)]
pub struct Reflection {
    pub name: String,
    pub d_a: f64,
}

const SI_A: f64 = 5.431_020;
const GE_A: f64 = 5.657_8;

/// Parse e.g. "Si(531)" or "Ge(440)" into a reflection.
pub fn parse_reflection(s: &str) -> Option<Reflection> {
    let s = s.trim();
    let (mat, rest) = s.split_once('(')?;
    let hkl = rest.strip_suffix(')')?;
    let a = match mat.trim() {
        "Si" => SI_A,
        "Ge" => GE_A,
        _ => return None,
    };
    let digits: Vec<f64> = if hkl.contains(',') {
        hkl.split(',').map(|x| x.trim().parse().ok()).collect::<Option<_>>()?
    } else {
        hkl.chars().map(|c| c.to_digit(10).map(|d| d as f64)).collect::<Option<_>>()?
    };
    if digits.len() != 3 {
        return None;
    }
    let n2: f64 = digits.iter().map(|x| x * x).sum();
    Some(Reflection { name: s.to_string(), d_a: a / n2.sqrt() })
}

/// All allowed diamond-lattice Si/Ge reflections (h≥k≥l, indices ≤ 9).
pub fn all_reflections() -> Vec<Reflection> {
    let mut v = Vec::new();
    for (mat, a) in [("Si", SI_A), ("Ge", GE_A)] {
        for h in 1..=9i32 {
            for k in 0..=h {
                for l in 0..=k {
                    let all_odd = h % 2 == 1 && k % 2 == 1 && l % 2 == 1;
                    let all_even = h % 2 == 0 && k % 2 == 0 && l % 2 == 0;
                    if !(all_odd || (all_even && (h + k + l) % 4 == 0)) {
                        continue;
                    }
                    let n2 = (h * h + k * k + l * l) as f64;
                    v.push(Reflection { name: format!("{mat}({h}{k}{l})"), d_a: a / n2.sqrt() });
                }
            }
        }
    }
    v
}

/// Bragg angle (radians) for energy `e_ev` on reflection with spacing `d_a`.
pub fn bragg(e_ev: f64, d_a: f64) -> Option<f64> {
    let s = wavelength_a(e_ev) / (2.0 * d_a);
    (s < 1.0).then(|| s.asin())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ge440_fe_ka() {
        let r = parse_reflection("Ge(440)").unwrap();
        let th = bragg(6403.84, r.d_a).unwrap().to_degrees();
        assert!((th - 75.3).abs() < 0.3, "{th}");
    }
}
