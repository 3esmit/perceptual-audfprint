//! Reproduce the reference Hann window and pocketfft rotations. See README.md.
use std::{
    f64::consts::{PI, TAU},
    io::{self, Write},
};

const N: usize = 512;

fn main() -> io::Result<()> {
    let mut out = io::stdout().lock();

    // np.hanning(N + 2)[1:-1] evaluates cosine from the window midpoint.
    // The equivalent expression based at the left edge rounds differently.
    for i in 0..N {
        let offset = (2 * i + 1) as f64 - N as f64;
        let value = 0.5 + 0.5 * (PI * offset / (N + 1) as f64).cos();
        out.write_all(&value.to_le_bytes())?;
    }

    // Pocketfft combines coarse and fine rotations of the 512th roots of
    // unity. Only angles in the first three eighths of a turn occur here.
    for k in 0..3 * N / 8 {
        let coarse = k / 32 * 32;
        let fine = k - coarse;
        let (s, c) = (TAU * fine as f64 / N as f64).sin_cos();
        let (a, b) = if coarse < N / 8 {
            let (sin, cos) = (TAU * coarse as f64 / N as f64).sin_cos();
            (cos, sin)
        } else {
            (TAU * ((N / 4) as f64 - coarse as f64) / N as f64).sin_cos()
        };
        out.write_all(&(c * a - s * b).to_le_bytes())?;
        out.write_all(&(c * b + s * a).to_le_bytes())?;
    }
    out.flush()
}
