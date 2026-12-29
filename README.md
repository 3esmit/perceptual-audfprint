# audfprint

Version 0.1.0

Rust audio landmark extraction using the default audfprint spectral peak settings.

| Reference | Median time saved | Speedup range | Rust faster | Exact matches |
| --- | ---: | ---: | ---: | ---: |
| audfprint | **91.71%** | 9.23×–12.78× | 4/4 | 4/4 |

Each case counts equally in the median. [See per-input timings and resource use](#performance).

## Usage

Add the library to a Rust project with Cargo.

```sh
cargo add --git https://github.com/3esmit/rust-audfprint.git --branch main audfprint
```

```rust
let silence = vec![0u8; 11025 * 2 * 8];
let signature = audfprint::hash(&silence).unwrap();
```

Pass nonempty, headerless mono PCM at 11,025 Hz as signed little-endian 16-bit samples. The byte count must be even.

The `Vec<[u32; 2]>` contains sorted, unique pairs of frame index and 20-bit landmark code. Match identical codes and count how often they share the same frame offset.

Each 512-sample analysis window advances by 256 samples. A code combines the initial frequency bin, signed bin change and frame lag. Silence and inputs shorter than 512 samples yield no pairs.

## Numerical compatibility

The implementation uses only the Rust standard library. It reproduces the centered Hann window, the real 512-point FFT, the scaled magnitude calculation and the pairwise sum used by audfprint with NumPy 2.3.5. These choices affect the selected bins when an isolated impulse has a nearly flat spectrum.

The reference uses audfprint with NumPy 2.3.5 and SciPy 1.17.0 on Linux x86-64. Different math libraries or NumPy builds can change rounding at tied peaks. See the [pocketfft notice](THIRD_PARTY.md) for the fixed-size FFT adaptation.

## Release builds

The [release workflow](.github/workflows/release.yml) builds and tests this package with Rust 1.90.0 on Linux and macOS (x86-64 and ARM64) and Windows (x86-64 MSVC). Pull requests and manual runs produce one archive per target in GitHub Actions.

Every target uses the same generated `Cargo.lock` for a given run. Each archive contains the source tree and lockfile in `source/`, the library and its Rust dependencies in `lib/`, and the compiler details in `rustc.txt`. Prebuilt `.rlib` files require the matching target and Rust toolchain. To rebuild from source, run `cargo build --release --locked --all-features` in `source/`.

Pushing a new tag matching the package version (for example, `v1.2.3` for version `1.2.3`) creates a draft GitHub release with all five archives and `SHA256SUMS` after all builds pass. Review the draft before publishing.

## Performance

Times are medians per call. Time saved is the difference between the reference and Rust times divided by the reference time. Speedup is the reference time divided by the Rust time. Values above 1× favor Rust.

### `hash` vs. audfprint

| Input | Time vs. reference | Speedup | Rust (µs) | Reference (µs) |
| --- | ---: | ---: | ---: | ---: |
| 4 s noise | **91.25% less** | 11.43× | 2,929.885 | 33,498.592 |
| 8 s filtered noise | **92.18% less** | 12.78× | 5,285.103 | 67,546.442 |
| 8 s gated noise | **92.17% less** | 12.77× | 4,891.643 | 62,467.851 |
| 16 s mixed noise | **89.17% less** | 9.23× | 10,579.128 | 97,640.576 |

<details>
<summary>hash — latency, throughput, CPU, memory, allocations and I/O</summary>

Each row uses 51 warm Rust calls and 21 reference calls. CPU is mean process time per call. Peak RSS includes the input, libraries and runtime. PSS counts a proportional share of resident pages. VM includes virtual reservations.

| Input | Rust p95 µs | Ref p95 µs | Rust calls/s |
| --- | ---: | ---: | ---: |
| 4 s noise | 4257.5 | 55,724 | 341.3 |
| 8 s filtered noise | 6503.6 | 106,635 | 189.2 |
| 8 s gated noise | 5928.7 | 70,996 | 204.4 |
| 16 s mixed noise | 12,891 | 226,573 | 94.53 |

| Input | CPU µs | Ref CPU µs | Peak RSS MiB | Ref RSS MiB | End PSS MiB | Peak VM MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 2792.6 | 33,015 | 2.46 | 83.29 | 1.71 | 7.77 |
| 8 s filtered noise | 5270.9 | 50,142 | 3.06 | 85.62 | 2.30 | 8.33 |
| 8 s gated noise | 5323.1 | 45,176 | 3.07 | 85.70 | 2.32 | 8.34 |
| 16 s mixed noise | 12,567 | 90,529 | 4.09 | 89.09 | 3.33 | 9.43 |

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

Tests used Rust 1.90.0 in release mode on Linux x86-64 with an Intel Xeon Platinum 8370C. Each process used one logical CPU. Different inputs could run concurrently.

The inputs are mono PCM at 11,025 Hz in signed 16-bit samples.

The Rust timer covers the public call on in-memory input after five warm-ups. It excludes startup, input loading, result checks and destruction. The CPU batch includes result destruction. Calls/s is the reciprocal of the median. The p95 column uses nearest rank.

A separate Rust executable measures live heap bytes above the pre-call baseline. Input, stack space and allocator overhead are excluded. All 11 warm allocation checks agreed. Exact agreement applies to the inputs and reference profiles shown.

</details>

## Implementation notes

The real FFT alternates between two fixed buffers and computes magnitudes in its final pass. Rust applies the onset filter in place across 256 bins, keeping one delay value per bin. The Nyquist bin affects the global noise floor and mean, as in audfprint, but skipping its filter step saves work because it can never become a landmark.

### Lossless index storage

The 20-bit landmark fits in three bytes. Keeping the full four-byte frame index gives seven bytes per pair instead of eight. Restore the code to 32 bits before matching.

## Development

Run `cargo test --all-features` with Rust 1.90 or later.

The 512 Hann samples and 192 pairs of FFT rotation coefficients in `src/fft.bin` are little-endian `f64` values. Using one table prevents platform differences in trigonometric rounding from changing the ordering of nearly tied peaks. Building the crate uses the checked-in file.

To regenerate and verify the table, run these commands on the reference host (Linux x86-64, glibc 2.41, Rust 1.90.0). Other math libraries can produce different coefficients.

```sh
mkdir -p target
rustc --edition=2021 -O tools/generate_fft.rs -o target/generate_fft
target/generate_fft > target/fft.bin
cmp src/fft.bin target/fft.bin
```

## References

- <https://github.com/dpwe/audfprint>

## Origin and license

This Rust implementation is licensed under [AGPL-3.0-or-later](https://github.com/3esmit/rust-audfprint/blob/main/LICENSE).
