# perceptual-audfprint

Rust audio landmark extraction using the default audfprint spectral peak settings.

## Usage

Add the library to a Rust project with Cargo.

```sh
cargo add --git https://github.com/3esmit/perceptual-audfprint.git perceptual-audfprint
```

```rust
let silence = vec![0u8; 11025 * 2 * 8];
let signature = perceptual_audfprint::hash(&silence).unwrap();
```

Pass nonempty, headerless mono PCM at 11,025 Hz as signed little-endian 16-bit samples. The byte count must be even.

The `Vec<[u32; 2]>` contains sorted, unique pairs of frame index and 20-bit landmark code. Match identical codes and count how often they share the same frame offset.

Each 512-sample analysis window advances by 256 samples. A code combines the initial frequency bin, signed bin change and frame lag. Silence and inputs shorter than 512 samples yield no pairs.

## Numerical compatibility

The implementation uses only the Rust standard library. It reproduces the centered Hann window, the real 512-point FFT, the scaled magnitude calculation and the pairwise sum used by audfprint with NumPy 2.3.5. These choices affect the selected bins when an isolated impulse has a nearly flat spectrum.

Regression tests use audfprint `cb03ba99` with NumPy 2.3.5 and SciPy 1.17.0 on Linux x86-64. Different math libraries or NumPy builds can change rounding at tied peaks. See the [pocketfft notice](THIRD_PARTY.md) for the fixed-size FFT adaptation.

## Implementation notes

The real FFT alternates between two fixed buffers and computes magnitudes in its final pass. Rust applies the onset filter in place across 256 bins, keeping one delay value per bin. The Nyquist bin still affects the global noise floor and mean, as in audfprint, but skipping its filter step saves work because it can never become a landmark.

### Lossless index storage

The 20-bit landmark fits in three bytes. Keeping the full four-byte frame index gives seven bytes per pair instead of eight. Restore the code to 32 bits before matching. Round-trip checks recovered every tested value. This is an optional storage format. The public API and hashing cost are unchanged.

## Performance and resource use

The v7 run checked all 4 cases below against freshly executed references and the v6 outputs. The v6 column gives the earlier Rust median for the same input. The two runs were independent, so changes between releases also reflect machine load.

Tests used Rust 1.90.0 in release mode on Linux x86-64 with an Intel Xeon Platinum 8370C. Each process ran on one logical CPU. Different cases could run concurrently. Times are per call. The inputs are mono PCM at 11,025 Hz in signed 16-bit samples.

CPU is mean process time per call. Peak RSS includes the input, libraries and runtime. PSS counts a proportional share of resident pages. VM includes virtual reservations. Rust used one thread.

### `hash` and audfprint cb03ba99

All 4 outputs matched. Rust had a lower median in 4 of 4 cases. Each row uses 51 warm Rust calls and 21 reference calls. A ratio above 1 favors Rust.

| Input | v6 µs | v7 µs | v7 p95 µs | Ref µs | Ref p95 µs | Ref / Rust | Calls/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 1295.4 | 2929.9 | 4257.5 | 33,499 | 55,724 | 11.433× | 341.3 |
| 8 s filtered noise | 2597.2 | 5285.1 | 6503.6 | 67,546 | 106,635 | 12.781× | 189.2 |
| 8 s gated noise | 2332.3 | 4891.6 | 5928.7 | 62,468 | 70,996 | 12.770× | 204.4 |
| 16 s mixed noise | 5062.7 | 10,579 | 12,891 | 97,641 | 226,573 | 9.230× | 94.53 |

| Input | CPU µs | Ref CPU µs | Peak RSS MiB | Ref RSS MiB | End PSS MiB | Peak VM MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 2792.6 | 33,015 | 2.46 | 83.29 | 1.71 | 7.77 |
| 8 s filtered noise | 5270.9 | 50,142 | 3.06 | 85.62 | 2.30 | 8.33 |
| 8 s gated noise | 5323.1 | 45,176 | 3.07 | 85.70 | 2.32 | 8.34 |
| 16 s mixed noise | 12,567 | 90,529 | 4.09 | 89.09 | 3.33 | 9.43 |

<details>
<summary>Rust allocations, throughput and operating system counters</summary>

Each heap column is in bytes. The allocation counts separate new allocations and reallocations. Growth sums requests plus positive resize increments. Output is live heap held by the returned value.

| Input | Input B | First peak | Warm peak | Alloc / realloc | Growth | Output |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 88,200 | 453,480 | 453,480 | 110 / 6 | 453,480 | 2,048 |
| 8 s filtered noise | 176,400 | 900,208 | 900,208 | 106 / 46 | 900,208 | 1,024 |
| 8 s gated noise | 176,400 | 910,960 | 910,960 | 58 / 119 | 910,960 | 4,096 |
| 16 s mixed noise | 352,800 | 1,798,944 | 1,798,944 | 166 / 76 | 1,798,944 | 2,048 |

The first call includes lazy initialization. The last two columns count minor page faults and involuntary context switches across the CPU batch. The rate uses the supplied input bytes.

| Input | First µs | MiB/s | User µs | System µs | CPU use | Batch calls | Faults | Switches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 3439.1 | 28.71 | 2792.6 | 0 | 100.01% | 17 | 0 | 0 |
| 8 s filtered noise | 5323.4 | 31.83 | 5270.9 | 0 | 100.01% | 9 | 0 | 0 |
| 8 s gated noise | 5703.1 | 34.39 | 5323.1 | 0 | 100.01% | 10 | 0 | 0 |
| 16 s mixed noise | 10,099 | 31.80 | 12,545 | 22.00 | 99.71% | 7 | 0 | 1 |

Initial RSS includes the input. Private memory and the mapped stack are end-of-batch values. Retained bytes count live heap after dropping the first result, including any lazy tables.

| Input | Initial RSS MiB | End RSS MiB | Private MiB | Mapped stack KiB | Retained B |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 1.89 | 2.46 | 1.65 | 132 | 0 |
| 8 s filtered noise | 2.03 | 3.06 | 2.25 | 132 | 0 |
| 8 s gated noise | 2.03 | 3.07 | 2.26 | 132 | 0 |
| 16 s mixed noise | 2.20 | 4.09 | 3.27 | 132 | 0 |

Disk traffic, block I/O operations and scheduling counters below cover the full CPU batch. Swap is measured at the end.

| Input | Read B | Write B | Blocks in / out | Major faults | Voluntary switches | Swap KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |
| 8 s filtered noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |
| 8 s gated noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |
| 16 s mixed noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |

</details>

<details>
<summary>Measurement method</summary>

The Rust timer covers the public call on in-memory input after five warm-ups. It excludes startup, input loading, result checks and destruction. First call reports one cold measurement. A separate CPU batch includes result destruction. Calls/s is the reciprocal of the median. The p95 column uses nearest rank.

A separate Rust executable records live heap bytes above the pre-call baseline. The input, stack space and allocator overhead are excluded. All 11 warm allocation checks agreed. Exact agreement applies to the cases and reference versions shown.

</details>

<details>
<summary>Other implementations in the earlier benchmark</summary>

The following timings come from the previous comparison on its standard input. They are kept separate because the measurement sessions and some output formats differ.

| Earlier input | Implementation | Median µs | p95 µs | Output or scope |
| --- | --- | ---: | ---: | ---: |
| Filtered noise (8s, 11025 Hz) | audfprint fbc5baaa + librosa 0.11.0 | 12,234 | 13,977 | 101 of 126 pairs in common |

</details>

## Development

Run `cargo test --all-features` with Rust 1.90 or later.

## References

- <https://github.com/dpwe/audfprint>

## Origin and license

Original Rust implementation at revision `cf2593cf24a7f5633393ce2afda87690086749eb`. See [AGPL-3.0-or-later](https://github.com/3esmit/perceptual-audfprint/blob/b8ff41796552b7505b3bb58a06a411e819568579/LICENSE).
