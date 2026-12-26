//! Fixed-size real FFT matching the factorization used by NumPy's pocketfft.
//! Adapted from pocketfft's forward real transform. See THIRD_PARTY.md.

use std::{
    f64::consts::{FRAC_1_SQRT_2, PI, TAU},
    sync::LazyLock,
};

pub(super) const N: usize = 512;
type Frame = [f64; N];
type Pair = (f64, f64);

// np.hanning(N + 2)[1:-1] evaluates cosine from the window midpoint.
// The equivalent expression based at the left edge rounds differently.
pub(super) static WINDOW: LazyLock<Frame> = LazyLock::new(|| {
    std::array::from_fn(|i| {
        let offset = (2 * i + 1) as f64 - N as f64;
        0.5 + 0.5 * (PI * offset / (N + 1) as f64).cos()
    })
});

// Pocketfft combines coarse and fine rotations of the 512th roots of
// unity. Only angles in the first three eighths of a turn occur in this transform.
static ROOTS: LazyLock<[Pair; 3 * N / 8]> = LazyLock::new(|| {
    std::array::from_fn(|k| {
        let coarse = k / 32 * 32;
        let fine = k - coarse;
        let (s, c) = (TAU * fine as f64 / N as f64).sin_cos();
        let (a, b) = if coarse < N / 8 {
            let (sin, cos) = (TAU * coarse as f64 / N as f64).sin_cos();
            (cos, sin)
        } else {
            (TAU * ((N / 4) as f64 - coarse as f64) / N as f64).sin_cos()
        };
        (c * a - s * b, c * b + s * a)
    })
});

#[inline]
fn rotate((c, s): Pair, re: f64, im: f64) -> Pair {
    (c * re + s * im, c * im - s * re)
}

// Packed real spectra have DC first, then (real, imaginary) pairs,
// then a single real Nyquist value. Each pass combines four spectra.
fn radix4<const WIDTH: usize>(src: &Frame, dst: &mut Frame, roots: &[Pair]) {
    let quarter = N / 4;
    let stride = quarter / WIDTH;
    for (k, group) in dst.chunks_exact_mut(4 * WIDTH).enumerate() {
        let a = k * WIDTH;
        let b = a + quarter;
        let c = b + quarter;
        let d = c + quarter;
        let even = src[a] + src[c];
        let odd = src[d] + src[b];
        group[0] = even + odd;
        group[2 * WIDTH - 1] = src[a] - src[c];
        group[2 * WIDTH] = src[d] - src[b];
        group[4 * WIDTH - 1] = even - odd;
        if WIDTH == 1 {
            continue;
        }
        let last = WIDTH - 1;
        let tr = FRAC_1_SQRT_2 * (src[b + last] - src[d + last]);
        let ti = -FRAC_1_SQRT_2 * (src[b + last] + src[d + last]);
        group[last] = src[a + last] + tr;
        group[WIDTH] = ti - src[c + last];
        group[3 * WIDTH - 1] = src[a + last] - tr;
        group[3 * WIDTH] = ti + src[c + last];
        for i in (2..WIDTH).step_by(2) {
            let j = i / 2 * stride;
            let (br, bi) = rotate(roots[j], src[b + i - 1], src[b + i]);
            let (cr, ci) = rotate(roots[2 * j], src[c + i - 1], src[c + i]);
            let (dr, di) = rotate(roots[3 * j], src[d + i - 1], src[d + i]);
            let (ar, ai) = (src[a + i - 1], src[a + i]);
            let near = 2 * WIDTH - i;
            let far = 4 * WIDTH - i;
            group[i - 1] = (ar + cr) + (dr + br);
            group[i] = (bi + di) + (ai + ci);
            group[far - 1] = (ar + cr) - (dr + br);
            group[far] = (bi + di) - (ai + ci);
            group[2 * WIDTH + i - 1] = (ar - cr) + (bi - di);
            group[2 * WIDTH + i] = (dr - br) + (ai - ci);
            group[near - 1] = (ar - cr) - (bi - di);
            group[near] = (dr - br) - (ai - ci);
        }
    }
}

// NumPy's vectorized complex absolute value scales by the larger part
// before taking the square root. Keep the fused multiply-add for ties.
fn magnitude(re: f64, im: f64) -> f64 {
    let scale = re.abs().max(im.abs());
    if scale == 0.0 {
        return 0.0;
    }
    let ratio = re.abs().min(im.abs()) / scale;
    scale * ratio.mul_add(ratio, 1.0).sqrt()
}

pub(super) fn magnitudes(mut frame: Frame) -> [f64; N / 2 + 1] {
    let mut buf = [0.; N];
    let roots = &*ROOTS;
    radix4::<1>(&frame, &mut buf, roots);
    radix4::<4>(&buf, &mut frame, roots);
    radix4::<16>(&frame, &mut buf, roots);
    radix4::<64>(&buf, &mut frame, roots);

    // Last radix-2 pass. Compute magnitudes directly from the two
    // packed half-length spectra, preserving the Nyquist endpoint.
    let mut out = [0.; N / 2 + 1];
    let (a, b) = frame.split_at(N / 2);
    out[0] = (a[0] + b[0]).abs();
    out[N / 2] = (a[0] - b[0]).abs();
    out[N / 4] = magnitude(a[N / 2 - 1], -b[N / 2 - 1]);
    for k in 1..N / 4 {
        let i = 2 * k;
        let (tr, ti) = rotate(roots[k], b[i - 1], b[i]);
        out[k] = magnitude(a[i - 1] + tr, ti + a[i]);
        out[N / 2 - k] = magnitude(a[i - 1] - tr, ti - a[i]);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn separates_dc_nyquist_and_quarter_rate() {
        let samples = std::array::from_fn(|i| [2.0, 2.0, 0.0, 4.0][i % 4]);
        let mut bins = magnitudes(samples);
        assert_eq!(bins[0], 1024.0);
        assert_eq!(bins[N / 2], 512.0);
        assert!((bins[N / 4] - 2.0_f64.sqrt() * 256.0).abs() < 1e-12);
        bins[0] = 0.0;
        bins[N / 4] = 0.0;
        bins[N / 2] = 0.0;
        assert!(bins.iter().all(|x| *x == 0.0));
    }
}
