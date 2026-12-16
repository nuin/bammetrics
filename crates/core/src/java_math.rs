//! `StrictMath.log10`, `StrictMath.log` and `StrictMath.pow` as JDK 27's
//! `java.lang.FdLibm` computes them (`Log10.compute`, `Log.compute`,
//! `Pow.compute`), bit for bit.
//!
//! Picard's fingerprint code calls `Math.log10` and `Math.pow` and sums the
//! results, so a last-unit difference can move the 6th printed digit of a LOD.
//! On HotSpot for aarch64 neither method has a compiled stub: the interpreter
//! and compiled code both reach fdlibm, which these ports follow line by line,
//! the fast paths of `Pow.compute` included. `java_math/jvm.tsv` holds the
//! JVM's bits for 20,000 inputs (`tests/data/JavaMath.java`), and
//! `tests::jvm_table` and `tests::log_table` hold the three functions to it.
//!
//! Rust's `f64::log10` and `f64::powf` call the platform libm, which differs
//! from fdlibm in the last unit for some inputs.

// fdlibm makes NaN as `(x - x) / 0.0` and writes its decimal constants with
// more digits than a double holds; the port keeps both as written.
#![allow(clippy::eq_op, clippy::excessive_precision)]

const TWO54: f64 = 18_014_398_509_481_984.0; // 0x1.0p54
const EXP_BITS: i32 = 0x7ff0_0000;
const EXP_SIGNIF_BITS: i32 = 0x7fff_ffff;

/// The high 32 bits of `x`, as fdlibm's `__HI`.
fn hi(x: f64) -> i32 {
    (x.to_bits() >> 32) as i32
}

/// The low 32 bits of `x`, as fdlibm's `__LO`.
fn lo(x: f64) -> i32 {
    x.to_bits() as i32
}

/// `x` with its high 32 bits replaced by `high`.
fn with_hi(x: f64, high: i32) -> f64 {
    f64::from_bits((x.to_bits() & 0x0000_0000_ffff_ffff) | ((high as u32 as u64) << 32))
}

/// `x` with its low 32 bits replaced by `low`.
fn with_lo(x: f64, low: i32) -> f64 {
    f64::from_bits((x.to_bits() & 0xffff_ffff_0000_0000) | (low as u32 as u64))
}

/// `Math.scalb(z, n)` for an `n` that gives a subnormal or zero result from a
/// `z` near one: the product of a normal power of two first, so the one
/// rounding happens in the last multiplication, as Java's `scalb` rounds once.
fn scalb_down(z: f64, n: i32) -> f64 {
    if n >= -1022 {
        return z * f64::from_bits(((n + 1023) as u64) << 52);
    }
    let first = f64::from_bits(((n + 1022 + 1023) as u64) << 52);
    let min_normal = f64::from_bits(1u64 << 52);
    z * first * min_normal
}

/// `StrictMath.log` (fdlibm `__ieee754_log`), which `log10` calls. On
/// HotSpot for aarch64 `Math.log` gives the same bits, interpreted and
/// compiled (`tests::log_table`): `MathUtil.klDivergance` calls it.
pub fn log(mut x: f64) -> f64 {
    const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
    const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);
    const LG1: f64 = f64::from_bits(0x3fe5_5555_5555_5593);
    const LG2: f64 = f64::from_bits(0x3fd9_9999_9997_fa04);
    const LG3: f64 = f64::from_bits(0x3fd2_4924_9422_9359);
    const LG4: f64 = f64::from_bits(0x3fcc_71c5_1d8e_78af);
    const LG5: f64 = f64::from_bits(0x3fc7_4664_96cb_03de);
    const LG6: f64 = f64::from_bits(0x3fc3_9a09_d078_c69f);
    const LG7: f64 = f64::from_bits(0x3fc2_f112_df3e_5244);

    let mut hx = hi(x);
    let lx = lo(x);
    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        if ((hx & EXP_SIGNIF_BITS) | lx) == 0 {
            return -TWO54 / 0.0;
        }
        if hx < 0 {
            return (x - x) / 0.0;
        }
        k -= 54;
        x *= TWO54;
        hx = hi(x);
    }
    if hx >= EXP_BITS {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    hx &= 0x000f_ffff;
    let i = (hx + 0x9_5f64) & 0x10_0000;
    x = with_hi(x, hx | (i ^ 0x3ff0_0000));
    k += i >> 20;
    let f = x - 1.0;
    if (0x000f_ffff & (2 + hx)) < 3 {
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            let dk = k as f64;
            return dk * LN2_HI + dk * LN2_LO;
        }
        let r = f * f * (0.5 - 0.333_333_333_333_333_33 * f);
        if k == 0 {
            return f - r;
        }
        let dk = k as f64;
        return dk * LN2_HI - ((r - dk * LN2_LO) - f);
    }
    let s = f / (2.0 + f);
    let dk = k as f64;
    let z = s * s;
    let mut i = hx - 0x6_147a;
    let w = z * z;
    let j = 0x6b851 - hx;
    let t1 = w * (LG2 + w * (LG4 + w * LG6));
    let t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    i |= j;
    let r = t2 + t1;
    if i > 0 {
        let hfsq = 0.5 * f * f;
        if k == 0 {
            f - (hfsq - s * (hfsq + r))
        } else {
            dk * LN2_HI - ((hfsq - (s * (hfsq + r) + dk * LN2_LO)) - f)
        }
    } else if k == 0 {
        f - s * (f - r)
    } else {
        dk * LN2_HI - ((s * (f - r) - dk * LN2_LO) - f)
    }
}

/// `StrictMath.log10` (`FdLibm.Log10.compute`), which `Math.log10` equals.
pub fn log10(mut x: f64) -> f64 {
    const IVLN10: f64 = f64::from_bits(0x3fdb_cb7b_1526_e50e);
    const LOG10_2HI: f64 = f64::from_bits(0x3fd3_4413_509f_6000);
    const LOG10_2LO: f64 = f64::from_bits(0x3d59_fef3_11f1_2b36);

    let mut hx = hi(x);
    let lx = lo(x);
    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        if ((hx & EXP_SIGNIF_BITS) | lx) == 0 {
            return -TWO54 / 0.0;
        }
        if hx < 0 {
            return (x - x) / 0.0;
        }
        k -= 54;
        x *= TWO54;
        hx = hi(x);
    }
    if hx >= EXP_BITS {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    let i = ((k as u32) & 0x8000_0000) >> 31;
    let i = i as i32;
    hx = (hx & 0x000f_ffff) | ((0x3ff - i) << 20);
    let y = (k + i) as f64;
    x = with_hi(x, hx);
    let z = y * LOG10_2LO + IVLN10 * log(x);
    z + y * LOG10_2HI
}

/// `StrictMath.pow` (`FdLibm.Pow.compute`), which `Math.pow` equals, with its
/// fast paths for `y` of 0, 2, 0.5, plus or minus 1 and infinity.
pub fn pow(x: f64, y: f64) -> f64 {
    if y == 0.0 {
        return 1.0;
    }
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    let y_abs = y.abs();
    let mut x_abs = x.abs();
    if y == 2.0 {
        return x * x;
    } else if y == 0.5 {
        if x >= -f64::MAX {
            return (x + 0.0).sqrt();
        }
    } else if y_abs == 1.0 {
        return if y == 1.0 { x } else { 1.0 / x };
    } else if y_abs == f64::INFINITY {
        return if x_abs == 1.0 {
            y - y
        } else if x_abs > 1.0 {
            if y >= 0.0 { y } else { 0.0 }
        } else if y < 0.0 {
            -y
        } else {
            0.0
        };
    }

    let hx = hi(x);
    let mut ix = hx & EXP_SIGNIF_BITS;

    // 0: y is no integer; 1: an odd integer; 2: an even integer (x < 0 only).
    let mut y_is_int: i32 = 0;
    if hx < 0 {
        if y_abs >= 9_007_199_254_740_992.0 {
            y_is_int = 2;
        } else if y_abs >= 1.0 {
            let as_long = y_abs as i64;
            if as_long as f64 == y_abs {
                y_is_int = 2 - (as_long & 1) as i32;
            }
        }
    }

    if x_abs == 0.0 || x_abs == f64::INFINITY || x_abs == 1.0 {
        let mut z = x_abs;
        if y < 0.0 {
            z = 1.0 / z;
        }
        if hx < 0 {
            if ((ix - 0x3ff0_0000) | y_is_int) == 0 {
                z = (z - z) / (z - z);
            } else if y_is_int == 1 {
                z *= -1.0;
            }
        }
        return z;
    }

    let mut n: i32 = (hx >> 31) + 1;
    if (n | y_is_int) == 0 {
        return (x - x) / (x - x);
    }
    let mut s = 1.0;
    if (n | (y_is_int - 1)) == 0 {
        s = -1.0;
    }

    let (t1, t2);
    if y_abs > f64::from_bits(0x41e0_0000_ffff_ffff) {
        // |y| above about 2^31.
        const INV_LN2: f64 = f64::from_bits(0x3ff7_1547_652b_82fe);
        const INV_LN2_H: f64 = f64::from_bits(0x3ff7_1547_0000_0000);
        const INV_LN2_L: f64 = f64::from_bits(0x3e99_4ae0_bf85_ddf4);
        if x_abs < f64::from_bits(0x3fef_ffff_0000_0000) {
            return if y < 0.0 { s * f64::INFINITY } else { s * 0.0 };
        }
        if x_abs > f64::from_bits(0x3ff0_0000_ffff_ffff) {
            return if y > 0.0 { s * f64::INFINITY } else { s * 0.0 };
        }
        let t = x_abs - 1.0;
        let w = (t * t) * (0.5 - t * (0.333_333_333_333_333_333_333_3 - t * 0.25));
        let u = INV_LN2_H * t;
        let v = t * INV_LN2_L - w * INV_LN2;
        let first = with_lo(u + v, 0);
        t1 = first;
        t2 = v - (first - u);
    } else {
        const CP: f64 = f64::from_bits(0x3fee_c709_dc3a_03fd);
        const CP_H: f64 = f64::from_bits(0x3fee_c709_e000_0000);
        const CP_L: f64 = f64::from_bits(0xbe3e_2fe0_145b_01f5);
        const DP_H: f64 = f64::from_bits(0x3fe2_b803_4000_0000);
        const DP_L: f64 = f64::from_bits(0x3e4c_fdeb_43cf_d006);
        const L1: f64 = f64::from_bits(0x3fe3_3333_3333_3303);
        const L2: f64 = f64::from_bits(0x3fdb_6db6_db6f_abff);
        const L3: f64 = f64::from_bits(0x3fd5_5555_518f_264d);
        const L4: f64 = f64::from_bits(0x3fd1_7460_a91d_4101);
        const L5: f64 = f64::from_bits(0x3fcd_864a_93c9_db65);
        const L6: f64 = f64::from_bits(0x3fca_7e28_4a45_4eef);

        n = 0;
        if ix < 0x0010_0000 {
            x_abs *= 9_007_199_254_740_992.0;
            n -= 53;
            ix = hi(x_abs);
        }
        n += (ix >> 20) - 0x3ff;
        let j = ix & 0x000f_ffff;
        ix = j | 0x3ff0_0000;
        let k: i32;
        if j <= 0x3988E {
            k = 0;
        } else if j < 0xBB67A {
            k = 1;
        } else {
            k = 0;
            n += 1;
            ix -= 0x0010_0000;
        }
        x_abs = with_hi(x_abs, ix);

        let kf = k as f64;
        let bp_k = 1.0 + 0.5 * kf;
        let u = x_abs - bp_k;
        let v = 1.0 / (x_abs + bp_k);
        let ss = u * v;
        let s_h = with_lo(ss, 0);
        let t_h = with_hi(0.0, ((ix >> 1) | 0x2000_0000) + 0x0008_0000 + (k << 18));
        let t_l = x_abs - (t_h - bp_k);
        let s_l = v * ((u - s_h * t_h) - s_h * t_l);
        let mut s2 = ss * ss;
        let mut r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))));
        r += s_l * (s_h + ss);
        s2 = s_h * s_h;
        let t_h = with_lo(3.0 + s2 + r, 0);
        let t_l = r - ((t_h - 3.0) - s2);
        let u = s_h * t_h;
        let v = s_l * t_h + t_l * ss;
        let p_h = with_lo(u + v, 0);
        let p_l = v - (p_h - u);
        let z_h = CP_H * p_h;
        let z_l = CP_L * p_h + p_l * CP + DP_L * kf;
        let t = n as f64;
        let first = with_lo(((z_h + z_l) + DP_H * kf) + t, 0);
        t1 = first;
        t2 = z_l - (((first - t) - DP_H * kf) - z_h);
    }

    let y1 = with_lo(y, 0);
    let p_l = (y - y1) * t1 + y * t2;
    let mut p_h = y1 * t1;
    let z = p_l + p_h;
    let j = hi(z);
    let i = lo(z);
    if j >= 0x4090_0000 {
        if ((j - 0x4090_0000) | i) != 0 {
            return s * f64::INFINITY;
        }
        const OVT: f64 = 8.008_566_259_537_294_437_2e-17;
        if p_l + OVT > z - p_h {
            return s * f64::INFINITY;
        }
    } else if (j & EXP_SIGNIF_BITS) >= 0x4090_cc00 {
        if ((j.wrapping_sub(0xc090_cc00_u32 as i32)) | i) != 0 {
            return s * 0.0;
        }
        if p_l <= z - p_h {
            return s * 0.0;
        }
    }

    const P1: f64 = f64::from_bits(0x3fc5_5555_5555_553e);
    const P2: f64 = f64::from_bits(0xbf66_c16c_16be_bd93);
    const P3: f64 = f64::from_bits(0x3f11_566a_af25_de2c);
    const P4: f64 = f64::from_bits(0xbebb_bd41_c5d2_6bf1);
    const P5: f64 = f64::from_bits(0x3e66_3769_72be_a4d0);
    const LG2: f64 = f64::from_bits(0x3fe6_2e42_fefa_39ef);
    const LG2_H: f64 = f64::from_bits(0x3fe6_2e43_0000_0000);
    const LG2_L: f64 = f64::from_bits(0xbe20_5c61_0ca8_6c39);

    let i = j & EXP_SIGNIF_BITS;
    let mut k = (i >> 20) - 0x3ff;
    let mut n: i32 = 0;
    if i > 0x3fe0_0000 {
        n = j + (0x0010_0000 >> (k + 1));
        k = ((n & EXP_SIGNIF_BITS) >> 20) - 0x3ff;
        let t = with_hi(0.0, n & !(0x000f_ffff >> k));
        n = ((n & 0x000f_ffff) | 0x0010_0000) >> (20 - k);
        if j < 0 {
            n = -n;
        }
        p_h -= t;
    }
    let t = with_lo(p_l + p_h, 0);
    let u = t * LG2_H;
    let v = (p_l - (t - p_h)) * LG2 + t * LG2_L;
    let mut z = u + v;
    let w = v - (z - u);
    let t = z * z;
    let t1 = z - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))));
    let r = (z * t1) / (t1 - 2.0) - (w + z * w);
    z = 1.0 - (r - z);
    let j = hi(z).wrapping_add(n << 20);
    if (j >> 20) <= 0 {
        z = scalb_down(z, n);
    } else {
        z = with_hi(z, hi(z).wrapping_add(n << 20));
    }
    s * z
}

#[cfg(test)]
mod tests;
