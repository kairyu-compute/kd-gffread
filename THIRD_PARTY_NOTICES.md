# Third-Party Notices for SpitzGFF 0.1.0rc1

SpitzGFF is an optimized MIT-licensed derivative of `gpertea/gffread` `v0.12.9` maintained by Kairyu Bio. This file records all upstream components, vendored C++ source libraries, and Rust Cargo crates statically linked into `spitzgff`.

## Upstream C++ Base (`gpertea/gffread`)

- **Project**: `gpertea/gffread` (`https://github.com/gpertea/gffread`)
- **Pinned tag / commit**: `v0.12.9` (`05462cdb2bb6025f72a8d93c4797b24155962340`)
- **License**: MIT License (`Copyright (c) 2001 Geo Pertea`), preserved verbatim in `LICENSE`.

## Vendored Unmodified Support Library (`gpertea/gclib`)

- **Project**: `gpertea/gclib` (`https://github.com/gpertea/gclib`)
- **Pinned commit**: `35376c8f69889178306ce80d986a3cc09e726a22` (the exact 23-file subset bundled by Geo Pertea in the official `gffread-0.12.9.tar.gz` release archive, SHA-256 `3ee1a3a2db938569bcccb1e8d908503392ebf0a3f203ddaff1b967b8ade614d1`, kept 100% unmodified in `./gclib/`).
- **License**: Distributed with `gffread-0.12.9.tar.gz` under the upstream package `LICENSE` (MIT); upstream `gpertea/gclib` repository carries **The Artistic License 2.0**, preserved verbatim in `gclib/LICENSE.txt`.
- **Embedded third-party headers inside `gclib/`**:
  - `gclib/khashl.hh`: MIT License (`Copyright (c) 2008, 2009, 2011 by Attractive Chaos <attractor@live.co.uk>`).
  - `gclib/xxhash.h`: BSD-2-Clause License (`Copyright (C) 2012-2020 Yann Collet`).
  - `gclib/wyhash.h`: The Unlicense / Public Domain (`Wang Yi <godspeed_china@yeah.net>`).

## Rust Static Core (`crates/spitzgff-core`)

`crates/spitzgff-core` is licensed under the MIT License and statically links `11` external Cargo crates pinned in `crates/spitzgff-core/Cargo.lock`, with `0` GPL, AGPL, LGPL, or MPL dependencies:

| Crate | Version | License | Role |
| :--- | :--- | :--- | :--- |
| `crossbeam-deque` | `0.8.8` | `MIT OR Apache-2.0` | Work-stealing deque used by `rayon` |
| `crossbeam-epoch` | `0.9.21` | `MIT OR Apache-2.0` | Epoch-based memory reclamation used by `crossbeam-deque` |
| `crossbeam-utils` | `0.8.23` | `MIT OR Apache-2.0` | Atomic and synchronization utilities for `crossbeam` |
| `either` | `1.19.0` | `MIT OR Apache-2.0` | Sum-type utility required by `rayon` |
| `itoa` | `1.0.19` | `MIT OR Apache-2.0` | Fast integer-to-ASCII formatting for GTF, BED, table, and GFF3 output |
| `libc` | `0.2.191` | `MIT OR Apache-2.0` | POSIX FFI bindings required by `memmap2` |
| `memchr` | `2.8.3` | `Unlicense OR MIT` | SIMD byte scanning for GFF3/GTF lines, tabs, and FASTA index parsing |
| `memmap2` | `0.9.12` | `MIT OR Apache-2.0` | Read-only memory-mapped I/O for FASTA slicing and GFF3/GTF input |
| `rayon` | `1.12.0` | `MIT OR Apache-2.0` | Deterministic parallel chunked FASTA extraction and formatting on large inputs |
| `rayon-core` | `1.13.0` | `MIT OR Apache-2.0` | Thread-pool runtime for `rayon` (lazily initialized only on large inputs) |
| `rustc-hash` | `2.1.3` | `Apache-2.0 OR MIT` | Fast non-cryptographic `FxHashMap`/`FxHashSet` for transcript and gene ID indexing |
