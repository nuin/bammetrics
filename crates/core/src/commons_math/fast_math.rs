//! commons-math 3.6.1 `FastMath.exp` and `FastMath.log` (FastMath.java lines
//! 874 to 992 and 1165 to 1385), line by line, over the literal tables of
//! `FastMathLiteralArrays` (`fast_math_tables.rs`, generated from the JVM's
//! raw bits). Java never fuses a multiply and an add, and neither does this
//! port: every product and sum is written in Java's order.
//! `tests::fast_math_table` holds both to the JVM on 12,021 inputs.

use super::fast_math_tables::{EXP_FRAC_A, EXP_FRAC_B, EXP_INT_A, EXP_INT_B, LN_MANT};

/// `EXP_INT_TABLE_MAX_INDEX`.
const EXP_INT_TABLE_MAX_INDEX: i32 = 750;
/// `LN_2_A`: log(2), high bits.
const LN_2_A: f64 = 0.693147063255310059;
/// `LN_2_B`: log(2), low bits.
const LN_2_B: f64 = 1.17304635250823482e-7;
/// `HEX_40000000`, a long promoted to a double where it is used.
const HEX_40000000: f64 = 1_073_741_824.0;
/// `TWO_POWER_52`.
const TWO_POWER_52: f64 = 4_503_599_627_370_496.0;
/// `LN_QUICK_COEF`: log for `0.99 < x < 1.01`.
const LN_QUICK_COEF: [[f64; 2]; 9] = [
    [1.0, 5.669184079525E-24],
    [-0.25, -0.25],
    [0.3333333134651184, 1.986821492305628E-8],
    [-0.25, -6.663542893624021E-14],
    [0.19999998807907104, 1.1921056801463227E-8],
    [-0.1666666567325592, -7.800414592973399E-9],
    [0.1428571343421936, 5.650007086920087E-9],
    [-0.12502530217170715, -7.44321345601866E-11],
    [0.11113807559013367, 9.219544613762692E-9],
];

/// `FastMath.exp(x)`: `exp(x, 0.0, null)`.
pub fn exp(x: f64) -> f64 {
    // Java's `(int) x` saturates and maps NaN to 0, as `as` does.
    let mut int_val = x as i32;
    if x < 0.0 {
        if x < -746.0 {
            return 0.0;
        }
        if int_val < -709 {
            // A subnormal result.
            return exp(x + 40.19140625) / 285_040_095_144_011_776.0;
        }
        if int_val == -709 {
            return exp(x + 1.494140625) / 4.455505956692756620;
        }
        int_val -= 1;
    } else if int_val > 709 {
        return f64::INFINITY;
    }

    let index = (EXP_INT_TABLE_MAX_INDEX + int_val) as usize;
    let int_part_a = f64::from_bits(EXP_INT_A[index]);
    let int_part_b = f64::from_bits(EXP_INT_B[index]);

    let int_frac = ((x - f64::from(int_val)) * 1024.0) as i32;
    let frac_part_a = f64::from_bits(EXP_FRAC_A[int_frac as usize]);
    let frac_part_b = f64::from_bits(EXP_FRAC_B[int_frac as usize]);

    let epsilon = x - (f64::from(int_val) + f64::from(int_frac) / 1024.0);

    let mut z = 0.04168701738764507;
    z = z * epsilon + 0.1666666505023083;
    z = z * epsilon + 0.5000000000042687;
    z = z * epsilon + 1.0;
    z = z * epsilon + -3.940510424527919E-20;

    let temp_a = int_part_a * frac_part_a;
    let temp_b = int_part_a * frac_part_b + int_part_b * frac_part_a + int_part_b * frac_part_b;
    let temp_c = temp_b + temp_a;
    if temp_c == f64::INFINITY {
        return f64::INFINITY;
    }
    temp_c * z + temp_b + temp_a
}

/// `a` split as `FastMath` splits it: the high part with the low 30 bits of
/// the mantissa cleared by `a + a * 2^30 - a * 2^30`.
fn split_high(a: f64) -> f64 {
    let tmp = a * HEX_40000000;
    a + tmp - tmp
}

/// `FastMath.log(x)`: `log(x, null)`.
pub fn log(x: f64) -> f64 {
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    let mut bits = x.to_bits() as i64;
    if ((bits as u64 & 0x8000_0000_0000_0000) != 0 || x.is_nan()) && x != 0.0 {
        return f64::NAN;
    }
    if x == f64::INFINITY {
        return f64::INFINITY;
    }
    let mut exp = (bits >> 52) as i32 - 1023;
    if (bits & 0x7ff0_0000_0000_0000) == 0 {
        // A subnormal: normalize the bits. Zero returned above.
        bits <<= 1;
        while (bits & 0x0010_0000_0000_0000) == 0 {
            exp -= 1;
            bits <<= 1;
        }
    }

    if (exp == -1 || exp == 0) && x < 1.01 && x > 0.99 {
        // Java also computes `xb = xa - x + 1.0` here and overwrites it
        // before use.
        let xa_full = x - 1.0;
        let xa = split_high(xa_full);
        let xb = xa_full - xa;

        let last = LN_QUICK_COEF[LN_QUICK_COEF.len() - 1];
        let mut ya = last[0];
        let mut yb = last[1];
        for coef in LN_QUICK_COEF[..LN_QUICK_COEF.len() - 1].iter().rev() {
            let aa = ya * xa;
            let ab = ya * xb + yb * xa + yb * xb;
            ya = split_high(aa);
            yb = aa - ya + ab;

            let aa = ya + coef[0];
            let ab = yb + coef[1];
            ya = split_high(aa);
            yb = aa - ya + ab;
        }
        let aa = ya * xa;
        let ab = ya * xb + yb * xa + yb * xb;
        ya = split_high(aa);
        yb = aa - ya + ab;
        return ya + yb;
    }

    let lnm = LN_MANT[((bits & 0x000f_fc00_0000_0000) >> 42) as usize];
    let lnm0 = f64::from_bits(lnm[0]);
    let lnm1 = f64::from_bits(lnm[1]);
    let epsilon =
        (bits & 0x3ff_ffff_ffff) as f64 / (TWO_POWER_52 + (bits & 0x000f_fc00_0000_0000) as f64);

    let mut lnza = -0.16624882440418567;
    lnza = lnza * epsilon + 0.19999954120254515;
    lnza = lnza * epsilon + -0.2499999997677497;
    lnza = lnza * epsilon + 0.3333333333332802;
    lnza = lnza * epsilon + -0.5;
    lnza = lnza * epsilon + 1.0;
    lnza *= epsilon;
    let lnzb = 0.0;

    let exp = f64::from(exp);
    let mut a = LN_2_A * exp;
    let mut b = 0.0;
    for term in [lnm0, lnza, LN_2_B * exp, lnm1, lnzb] {
        let c = a + term;
        let d = -(c - a - term);
        a = c;
        b += d;
    }
    a + b
}
