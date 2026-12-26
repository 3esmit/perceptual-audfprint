//! Spectral landmarks compatible with Dan Ellis's audfprint Analyzer defaults.
//! Each hash encodes the first frequency, signed frequency change and frame lag.

use crate::fft::{magnitudes, N as FFT, WINDOW};

const HOP: usize = 256;
const BINS: usize = FFT / 2;
type Spectrum = [f64; BINS];
type FullSpectrum = [f64; BINS + 1];

/// Return sorted, unique [frame, 20-bit landmark] pairs from mono 11,025 Hz PCM.
pub fn hash(pcm: &[i16]) -> Vec<[u32; 2]> {
    // Two peaks must be separated by at least two hops.
    if pcm.len() < 2 * HOP || pcm.iter().all(|&sample| sample == 0) {
        return Vec::new();
    }
    landmarks(&peaks(&spectrogram(pcm)))
}

// NumPy computes pairwise sums in blocks of 128 with eight independent
// accumulators. This order matters for spectra with nearly equal bins.
fn pairwise(values: &[f64]) -> f64 {
    if values.len() > 128 {
        let (left, right) = values.split_at(values.len() / 16 * 8);
        return pairwise(left) + pairwise(right);
    }
    let mut lanes = [0.0; 8];
    let mut chunks = values.chunks_exact(8);
    for block in &mut chunks {
        for (sum, x) in lanes.iter_mut().zip(block) {
            *sum += x;
        }
    }
    let [a, b, c, d, e, f, g, h] = lanes;
    let total = ((a + b) + (c + d)) + ((e + f) + (g + h));
    chunks.remainder().iter().fold(total, |sum, x| sum + x)
}

fn spectrogram(pcm: &[i16]) -> Vec<FullSpectrum> {
    let mut spectra = Vec::with_capacity(pcm.len() / HOP + 1);
    let window = &*WINDOW;
    for center in (0..=pcm.len()).step_by(HOP) {
        // Reflect at either end without duplicating the boundary samples.
        let frame = std::array::from_fn(|i| {
            let index = (center + i).abs_diff(FFT / 2);
            let index = if index < pcm.len() {
                index
            } else {
                2 * (pcm.len() - 1) - index
            };
            f64::from(pcm[index]) / 32768.0 * window[i]
        });
        spectra.push(magnitudes(frame));
    }

    // Nyquist contributes to the global floor and mean, but cannot fit an
    // eight-bit bin. Keep it as padding instead of allocating a second copy.
    let levels = spectra.as_flattened_mut();
    let floor = levels.iter().copied().fold(0.0_f64, f64::max) / 1e6;
    for value in levels.iter_mut() {
        *value = value.max(floor).ln();
    }
    let mean = pairwise(levels) / levels.len() as f64;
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
fn maxima(s: &FullSpectrum) -> impl Iterator<Item = usize> + '_ {
    (0..BINS).filter(|&i| (i == 0 || s[i] >= s[i - 1]) && (i + 1 == BINS || s[i] > s[i + 1]))
}

fn spread(mask: &mut Spectrum, gaussian: &Spectrum, bin: usize, level: f64) {
    for (i, threshold) in mask.iter_mut().enumerate() {
        *threshold = threshold.max(level * gaussian[i.abs_diff(bin)]);
    }
}

fn initial_mask(s: &FullSpectrum, gaussian: &Spectrum) -> Spectrum {
    let mut mask = [0.0; BINS];
    for bin in maxima(s) {
        spread(&mut mask, gaussian, bin, s[bin]);
    }
    mask
}

fn peaks(spectra: &[FullSpectrum]) -> Vec<Vec<usize>> {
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
    fn matches_analyzer_on_isolated_impulses() {
        // Analyzer.wavfile2hashes with NumPy 2.3.5 and SciPy 1.17.0.
        // The FFT magnitudes of a single impulse are mathematically flat.
        let mut pcm = [0; 10500];
        for index in (256..pcm.len()).step_by(4511) {
            pcm[index] = 24576;
        }
        assert_eq!(
            hash(&pcm),
            [
                [1, 1044498],
                [1, 1047331],
                [1, 1047523],
                [19, 1047313],
                [19, 1047505],
                [19, 1047633],
            ]
        );
    }

    #[test]
    fn keeps_peak_ties_across_a_long_train_of_impulses() {
        let mut pcm = vec![0; 8 * 11025];
        for index in (300..pcm.len()).step_by(8192) {
            pcm[index] = 24576;
        }
        let pairs = hash(&pcm);
        assert_eq!(pairs.len(), 222);
        assert_eq!(pairs[0], [1, 901152]);
        assert_eq!(pairs[221], [290, 667296]);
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
