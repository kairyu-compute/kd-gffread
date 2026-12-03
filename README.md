# SpitzGFF speeds up GFF3/GTF sequence extraction and conversion while preserving gffread v0.12.9 parity

SpitzGFF (`0.1.0rc1`) is Kairyu Bio's `Canidae` DNA genome annotation derivative of `gpertea/gffread v0.12.9` (`05462cdb2bb6025f72a8d93c4797b24155962340`). It keeps all upstream `gffread` flags and C++ logic intact, vendors the exact unmodified `gpertea/gclib` subset (`35376c8f69889178306ce80d986a3cc09e726a22`) inside `./gclib/` for self-contained builds, and links a Rust static library (`crates/spitzgff-core`) via C-ABI FFI for high-volume extraction and conversion workflows.

## What the Rust core accelerates and when it falls back

- **Spliced transcript, CDS, and protein FASTA extraction** (`-g <ref.fa>` with `-w`, `-x`, `-y`, `-u`, `-W`, `-S`, `--w-nocds`, `--w-add`, standalone or combined): reads the annotation and reference FASTA via read-only `mmap`, slices exons directly using `.fai` byte offsets (or builds an in-memory `.fai` index without writing to disk), applies lookup-table reverse complement and 15-bit packed codon translation matching `gclib/gdna.cpp` and `gclib/codons.cpp`, and formats 70-column wrapped FASTA in parallel chunks on inputs with at least 1,024 transcripts.
- **GFF3/GTF conversion and tabular export** (`-T`/`--gtf`, `--bed`, `--table`, `-F`, `-t`, `--sort-alpha`, `-o`, and default GFF3): parses 9-column records zero-copy with SIMD `memchr`, computes exact CDS phases matching `GffObj::getCDSegs`, and streams output through a 256 KiB buffered writer.
- **Automatic upstream fallback and escape hatch**: complex clustering, filtering, and splice-validation flags (`-M`/`--merge`, `-K`, `-Q`, `-Y`, `-V`, `-J`, `-N`, `-P`, `-U`, `-C`, `-E`, `-v`, `-O`, `--keep-genes`, `--in-bed`, `--stream`, and any non-standard annotation constructs) return sentinel `-2` before opening output files, so unmodified upstream `gffread v0.12.9` C++ executes them seamlessly. Setting `SPITZGFF_FORCE_UPSTREAM=1` bypasses the Rust core on all invocations.

## Building and testing

SpitzGFF builds self-contained with zero external relative directory assumptions on macOS arm64, Linux arm64, and Linux x86_64:

```bash
# Build optimized SpitzGFF binary (-O3 + Rust release staticlib)
make -j

# Build unmodified stock gffread v0.12.9 baseline binary for comparison
make -j stock-gffread

# Run Rust unit tests and full differential byte-for-byte parity suite
cargo test --release --manifest-path crates/spitzgff-core/Cargo.toml
python3 tests/ci_spitzgff_parity.py --baseline ./stock-gffread --spitzgff ./spitzgff
```

## License and notices

SpitzGFF preserves the upstream `MIT` license in `LICENSE`. Full attribution for `gpertea/gffread v0.12.9`, the unmodified vendored `gpertea/gclib` subset (`gclib/LICENSE.txt`, Artistic-2.0), embedded headers (`khashl.hh`, `xxhash.h`, `wyhash.h`), and all `11` permissive Rust Cargo crates appears in `THIRD_PARTY_NOTICES.md`.
