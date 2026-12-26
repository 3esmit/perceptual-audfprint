#![doc = include_str!("../README.md")]
//! Spectral landmarks compatible with Dan Ellis's audfprint Analyzer.
#![forbid(unsafe_code)]

mod algorithm;
mod fft;

/// Return sorted, unique pairs of frame index and 20-bit landmark.
///
/// Supply headerless mono PCM at 11,025 Hz as signed little-endian 16-bit
/// samples. Empty data and partial samples are errors. A short or silent
/// waveform can yield an empty vector.
pub fn hash(data: &[u8]) -> Result<Vec<[u32; 2]>, &'static str> {
    if data.is_empty() || !data.len().is_multiple_of(2) {
        return Err("expected whole PCM samples");
    }
    let pcm: Vec<_> = data
        .chunks_exact(2)
        .map(|s| i16::from_le_bytes([s[0], s[1]]))
        .collect();
    Ok(algorithm::hash(&pcm))
}

#[cfg(test)]
mod tests {
    use super::hash;

    #[test]
    fn rejects_empty_or_partial_samples() {
        assert_eq!(hash(&[]), Err("expected whole PCM samples"));
        assert_eq!(hash(&[0]), Err("expected whole PCM samples"));
        assert_eq!(hash(&[0, 0]), Ok(Vec::new()));
    }

    #[test]
    fn reads_signed_little_endian_audio() {
        let data: Vec<_> = (0_i64..8192)
            .flat_map(|i| (((i * 1453 + i * i * 117 % 7919) % 65536 - 32768) as i16).to_le_bytes())
            .collect();
        let pairs = hash(&data).unwrap();
        assert_eq!(pairs.len(), 12);
        assert_eq!(pairs[0], [7, 745944]);
        assert_eq!(pairs[11], [26, 955459]);
    }
}
