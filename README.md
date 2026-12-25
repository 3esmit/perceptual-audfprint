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

## Development

Run `cargo test --all-features` with Rust 1.90 or later. This library can be built and used independently of PhotoPrism.

## References

- <https://github.com/dpwe/audfprint>

## Origin and license

Extracted from the Rust similarity implementation in `3esmit/photoprism` at `cf2593cf24a7f5633393ce2afda87690086749eb`. See [AGPL-3.0-or-later](LICENSE).
