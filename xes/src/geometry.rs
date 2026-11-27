//! JUNGFRAU module pixel geometry.
//!
//! A module is 2 × 4 chips of 256 × 256 pixels. Pixels at internal chip edges are
//! double size (they also cover the inter-chip gap), so along x the 1024 columns map
//! to 1030 physical 75 µm pixel pitches. Columns 255, 256, 511, 512, 767, 768 are 2
//! pitches wide; rows 255, 256 are 2 pitches tall.

/// Width (in pixel pitches) of a detector column.
pub fn column_width(c: usize) -> usize {
    let l = c % 256;
    let chip = c / 256;
    if (l == 255 && chip < 3) || (l == 0 && chip > 0) {
        2
    } else {
        1
    }
}

/// True if row `r` is a double-height row (chip edge).
pub fn is_large_row(r: usize) -> bool {
    r == 255 || r == 256
}

pub fn is_large_col(c: usize) -> bool {
    column_width(c) == 2
}

/// Physical start position (in pitches) of each column, for `nx` columns.
pub fn column_starts(nx: usize) -> Vec<usize> {
    let mut v = Vec::with_capacity(nx);
    let mut acc = 0;
    for c in 0..nx {
        v.push(acc);
        acc += column_width(c);
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn widths() {
        let s = column_starts(1024);
        assert_eq!(s[255], 255);
        assert_eq!(s[256], 257);
        assert_eq!(s[257], 259);
        assert_eq!(s[1023] + column_width(1023), 1030);
    }
}
