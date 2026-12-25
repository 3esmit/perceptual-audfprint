//! Spectral landmarks compatible with Dan Ellis's audfprint Analyzer defaults.
//! Each hash encodes the first frequency, signed frequency change and frame lag.

use rustfft::{num_complex::Complex, FftPlanner};
use std::f64::consts::TAU;

const FFT: usize = 512;
const HOP: usize = 256;
const BINS: usize = FFT / 2;
type Spectrum = [f64; BINS];

/// Return sorted, unique [frame, 20-bit landmark] pairs from mono 11,025 Hz PCM.
pub fn hash(pcm: &[i16]) -> Vec<[u32; 2]> {
    // Two peaks must be separated by at least two hops.
    if pcm.len() < 2 * HOP || pcm.iter().all(|&sample| sample == 0) {
        return Vec::new();
    }
    landmarks(&peaks(&spectrogram(pcm)))
}

fn spectrogram(pcm: &[i16]) -> Vec<Spectrum> {
    let fft = FftPlanner::<f64>::new().plan_fft_forward(FFT);
    let mut scratch = vec![Complex::default(); fft.get_inplace_scratch_len()];
    let mut frame = [Complex::default(); FFT];
    // The reference uses the interior of a symmetric 514-sample Hann window.
    let window: [f64; FFT] =
        std::array::from_fn(|i| 0.5 - 0.5 * (TAU * (i + 1) as f64 / (FFT + 1) as f64).cos());
    let mut spectra = Vec::with_capacity(pcm.len() / HOP + 1);
    let mut nyquist = Vec::with_capacity(spectra.capacity());
    let mut max = 0.0_f64;
    for center in (0..=pcm.len()).step_by(HOP) {
        // Reflect at either end without duplicating the boundary samples.
        for i in 0..FFT {
            let index = (center + i).abs_diff(FFT / 2);
            let index = if index < pcm.len() {
                index
            } else {
                2 * (pcm.len() - 1) - index
            };
            frame[i] = Complex::new(pcm[index] as f64 / 32768.0 * window[i], 0.0);
        }
        fft.process_with_scratch(&mut frame, &mut scratch);
        let spectrum: Spectrum = std::array::from_fn(|i| frame[i].norm());
        let last = frame[BINS].norm();
        max = spectrum.iter().copied().fold(max.max(last), f64::max);
        spectra.push(spectrum);
        nyquist.push(last);
    }

    // Nyquist contributes to the global floor and mean, but cannot fit an
    // eight-bit bin. Drop it before filtering each bin along the time axis.
    let floor = max / 1e6;
    let mut sum = 0.0;
    for (spectrum, last) in spectra.iter_mut().zip(nyquist) {
        for value in spectrum {
            *value = value.max(floor).ln();
            sum += *value;
        }
        sum += last.max(floor).ln();
    }
    let mean = sum / (spectra.len() * (BINS + 1)) as f64;
    let mut state = [0.0; BINS];
    for spectrum in &mut spectra {
        for (value, delay) in spectrum.iter_mut().zip(&mut state) {
            let input = *value - mean;
            *value = input + *delay;
            *delay = 0.98 * *value - input;
        }
    }
    spectra
}

// On a plateau take the rightmost bin, including the end of the spectrum.
fn maxima(s: &Spectrum) -> impl Iterator<Item = usize> + '_ {
    (0..BINS).filter(|&i| (i == 0 || s[i] >= s[i - 1]) && (i + 1 == BINS || s[i] > s[i + 1]))
}

fn spread(mask: &mut Spectrum, gaussian: &Spectrum, bin: usize, level: f64) {
    for (i, threshold) in mask.iter_mut().enumerate() {
        *threshold = threshold.max(level * gaussian[i.abs_diff(bin)]);
    }
}

fn initial_mask(s: &Spectrum, gaussian: &Spectrum) -> Spectrum {
    let mut mask = [0.0; BINS];
    for bin in maxima(s) {
        spread(&mut mask, gaussian, bin, s[bin]);
    }
    mask
}

fn peaks(spectra: &[Spectrum]) -> Vec<Vec<usize>> {
    let decay = 1.0 - 0.01 * (20.0 * (HOP as f64 / 352.8).sqrt() / 35.0);
    let gaussian = std::array::from_fn(|i| (-0.5 * (i as f64 / 30.0).powi(2)).exp());
    let mut initial = spectra[0];
    for spectrum in spectra.iter().take(10).skip(1) {
        for (value, &sample) in initial.iter_mut().zip(spectrum) {
            *value = value.max(sample);
        }
    }

    let mut mask = initial_mask(&initial, &gaussian);
    let mut candidates = Vec::with_capacity(spectra.len());
    for s in spectra {
        // Select up to five peaks against the same threshold before updating it.
        let mut bins: Vec<_> = maxima(s).filter(|&bin| s[bin] > mask[bin]).collect();
        bins.sort_unstable_by(|&a, &b| s[b].total_cmp(&s[a]).then(b.cmp(&a)));
        bins.truncate(5);
        for &bin in &bins {
            spread(&mut mask, &gaussian, bin, s[bin]);
        }
        mask.iter_mut().for_each(|v| *v *= decay);
        candidates.push(bins);
    }

    // The reverse pass updates its threshold after every surviving peak.
    // When successive frames retain the same bin, only the earlier one wins.
    mask = initial_mask(&spectra[spectra.len() - 1], &gaussian);
    for t in (0..spectra.len()).rev() {
        let s = &spectra[t];
        let (current, later) = candidates.split_at_mut(t + 1);
        current[t].retain(|&bin| {
            if s[bin] < mask[bin] {
                return false;
            }
            spread(&mut mask, &gaussian, bin, s[bin]);
            if let Some(next) = later.first_mut() {
                next.retain(|&other| other != bin);
            }
            true
        });
        current[t].sort_unstable();
        mask.iter_mut().for_each(|v| *v *= decay);
    }
    candidates
}

fn landmarks(peaks: &[Vec<usize>]) -> Vec<[u32; 2]> {
    let mut hashes = Vec::new();
    for (t, bins) in peaks.iter().enumerate() {
        for &first in bins {
            let mut pairs = 0;
            'targets: for (lag, targets) in peaks[t..].iter().enumerate().take(63).skip(2) {
                for &second in targets {
                    if first.abs_diff(second) < 31 {
                        let delta = second.wrapping_sub(first) & 63;
                        let code = (first << 12) | (delta << 6) | lag;
                        hashes.push([t as u32, code as u32]);
                        pairs += 1;
                        if pairs == 3 {
                            break 'targets;
                        }
                    }
                }
            }
        }
    }
    hashes.sort_unstable();
    hashes.dedup();
    hashes
}

#[cfg(test)]
mod tests {
    use super::hash;

    #[test]
    fn short_or_silent_pcm_has_no_pairs() {
        assert!(hash(&[]).is_empty());
        assert!(hash(&[123; 511]).is_empty());
        assert!(hash(&[0; 11025]).is_empty());
    }

    #[test]
    fn matches_audfprint_analyzer() {
        let pcm: Vec<_> = (0_i64..8192)
            .map(|i| ((i * 1453 + i * i * 117 % 7919) % 65536 - 32768) as i16)
            .collect();
        // Analyzer.wavfile2hashes on the same signed 16-bit waveform.
        assert_eq!(
            hash(&pcm),
            [
                [7, 745944],
                [7, 746760],
                [7, 748568],
                [15, 830672],
                [15, 873739],
                [15, 875024],
                [15, 922123],
                [15, 923214],
                [15, 967566],
                [15, 970571],
                [22, 371658],
                [26, 955459],
            ]
        );
    }
}
