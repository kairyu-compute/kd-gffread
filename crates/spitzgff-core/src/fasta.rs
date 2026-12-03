//! Memory-mapped FASTA reader with .fai loading and in-memory fallback indexing.

use std::fs::File;
use std::path::Path;

use memchr::{memchr, memchr2};
use memmap2::Mmap;
use rustc_hash::FxHashMap;

use crate::codon::revcomp_in_place;

#[derive(Debug, Clone, Copy)]
pub struct FaiEntry {
    pub len: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_bytes: u64,
}

pub struct MmapFasta {
    mmap: Mmap,
    entries: FxHashMap<Vec<u8>, FaiEntry>,
}

impl MmapFasta {
    /// Open a regular FASTA file via read-only mmap and load `<path>.fai` if present,
    /// otherwise build an equivalent index in memory without writing to disk.
    pub fn open(path: &Path) -> Result<Self, ()> {
        let meta = std::fs::metadata(path).map_err(|_| ())?;
        if !meta.is_file() || meta.len() == 0 {
            return Err(());
        }
        let file = File::open(path).map_err(|_| ())?;
        // Safety: read-only mapping of an immutable reference FASTA file during invocation.
        let mmap = unsafe { Mmap::map(&file) }.map_err(|_| ())?;

        let mut fai_os = path.as_os_str().to_os_string();
        fai_os.push(".fai");
        let fai_path = Path::new(&fai_os);

        let entries = if let Ok(fai_bytes) = std::fs::read(fai_path) {
            if let Ok(parsed) = parse_fai(&fai_bytes, mmap.len() as u64) {
                parsed
            } else {
                build_fai_in_memory(&mmap)?
            }
        } else {
            build_fai_in_memory(&mmap)?
        };

        if entries.is_empty() {
            return Err(());
        }
        Ok(Self { mmap, entries })
    }

    #[inline]
    pub fn get(&self, name: &[u8]) -> Option<&FaiEntry> {
        self.entries.get(name)
    }

    /// Append 1-based inclusive genomic slice `[start, end]` from `entry` into `out`.
    /// Caller guarantees `1 <= start <= end <= entry.len`.
    #[inline]
    pub fn slice_forward_into(&self, entry: &FaiEntry, start: u32, end: u32, out: &mut Vec<u8>) {
        let data = &self.mmap[..];
        let zero_start = (start - 1) as u64;
        let mut rem = (end - start + 1) as usize;
        let line_bases = entry.line_bases as usize;
        let line_bytes = entry.line_bytes as usize;
        let newline_gap = line_bytes - line_bases;

        let row = zero_start / entry.line_bases;
        let col = (zero_start % entry.line_bases) as usize;
        let mut pos = (entry.offset + row * entry.line_bytes) as usize + col;
        let mut avail = line_bases - col;

        out.reserve(rem);
        while rem > 0 {
            let take = rem.min(avail);
            out.extend_from_slice(&data[pos..pos + take]);
            pos += take;
            rem -= take;
            if rem > 0 {
                pos += newline_gap;
                avail = line_bases;
            }
        }
    }

    /// Append reverse-complemented 1-based inclusive genomic slice `[start, end]` into `out`.
    #[inline]
    pub fn slice_revcomp_into(&self, entry: &FaiEntry, start: u32, end: u32, out: &mut Vec<u8>) {
        let prev_len = out.len();
        self.slice_forward_into(entry, start, end, out);
        revcomp_in_place(&mut out[prev_len..]);
    }
}

fn parse_u64_ascii(s: &[u8]) -> Option<u64> {
    if s.is_empty() {
        return None;
    }
    let mut v: u64 = 0;
    for &b in s {
        if !b.is_ascii_digit() {
            return None;
        }
        v = v.checked_mul(10)?.checked_add((b - b'0') as u64)?;
    }
    Some(v)
}

fn parse_fai(buf: &[u8], fa_size: u64) -> Result<FxHashMap<Vec<u8>, FaiEntry>, ()> {
    let mut map = FxHashMap::default();
    let mut pos = 0usize;
    let n = buf.len();
    while pos < n {
        let nl = memchr(b'\n', &buf[pos..]).map(|i| pos + i).unwrap_or(n);
        let mut line = &buf[pos..nl];
        if line.ends_with(b"\r") {
            line = &line[..line.len() - 1];
        }
        pos = nl + 1;
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        let mut fields = line.split(|&b| b == b'\t' || b == b' ').filter(|s| !s.is_empty());
        let name = fields.next().ok_or(())?;
        let len = parse_u64_ascii(fields.next().ok_or(())?).ok_or(())?;
        let offset = parse_u64_ascii(fields.next().ok_or(())?).ok_or(())?;
        let line_bases = parse_u64_ascii(fields.next().ok_or(())?).ok_or(())?;
        let line_bytes = parse_u64_ascii(fields.next().ok_or(())?).ok_or(())?;
        if len == 0 || line_bases == 0 || line_bytes < line_bases {
            return Err(());
        }
        let full_lines = len / line_bases;
        let rem = len % line_bases;
        let needed = offset
            .checked_add(full_lines.checked_mul(line_bytes).ok_or(())?)
            .and_then(|x| x.checked_add(rem))
            .ok_or(())?;
        if needed > fa_size {
            return Err(());
        }
        map.insert(
            name.to_vec(),
            FaiEntry {
                len,
                offset,
                line_bases,
                line_bytes,
            },
        );
    }
    if map.is_empty() {
        return Err(());
    }
    Ok(map)
}

fn build_fai_in_memory(buf: &[u8]) -> Result<FxHashMap<Vec<u8>, FaiEntry>, ()> {
    let mut map = FxHashMap::default();
    let mut pos = 0usize;
    let n = buf.len();

    let mut cur_name: Option<Vec<u8>> = None;
    let mut cur_len: u64 = 0;
    let mut cur_offset: u64 = 0;
    let mut cur_line_bases: u64 = 0;
    let mut cur_line_bytes: u64 = 0;
    let mut must_be_last = false;
    let mut first_seq_line = false;

    while pos < n {
        let line_start = pos;
        let nl = memchr(b'\n', &buf[pos..]);
        let (line_end, next_pos) = match nl {
            Some(off) => (pos + off, pos + off + 1),
            None => (n, n),
        };
        let raw_blen = (next_pos - line_start) as u64;
        let mut line = &buf[line_start..line_end];
        if line.ends_with(b"\r") {
            line = &line[..line.len() - 1];
        }
        pos = next_pos;

        if line.starts_with(b">") {
            if let Some(name) = cur_name.take() {
                if cur_len == 0 {
                    return Err(());
                }
                map.insert(
                    name,
                    FaiEntry {
                        len: cur_len,
                        offset: cur_offset,
                        line_bases: cur_line_bases,
                        line_bytes: cur_line_bytes,
                    },
                );
            }
            let rest = &line[1..];
            let name_end = memchr2(b' ', b'\t', rest).unwrap_or(rest.len());
            let mut end = name_end;
            while end > 0 && rest[end - 1] <= 32 {
                end -= 1;
            }
            if end == 0 {
                return Err(());
            }
            cur_name = Some(rest[..end].to_vec());
            cur_len = 0;
            cur_offset = next_pos as u64;
            cur_line_bases = 0;
            cur_line_bytes = 0;
            must_be_last = false;
            first_seq_line = true;
        } else if cur_name.is_some() {
            let mut trimmed_len = line.len();
            while trimmed_len > 0 && line[trimmed_len - 1] <= 32 {
                trimmed_len -= 1;
            }
            if trimmed_len == 0 {
                must_be_last = true;
                continue;
            }
            if must_be_last {
                // Non-uniform FASTA line lengths; let upstream handle or error.
                return Err(());
            }
            let llen = trimmed_len as u64;
            if first_seq_line {
                // Reject lines with embedded whitespace or trailing spaces before newline.
                if trimmed_len != line.len() {
                    return Err(());
                }
                cur_line_bases = llen;
                cur_line_bytes = raw_blen;
                first_seq_line = false;
            } else {
                if llen < cur_line_bases {
                    must_be_last = true;
                } else if llen > cur_line_bases || raw_blen != cur_line_bytes {
                    return Err(());
                }
            }
            cur_len += llen;
        }
    }

    if let Some(name) = cur_name.take() {
        if cur_len == 0 {
            return Err(());
        }
        map.insert(
            name,
            FaiEntry {
                len: cur_len,
                offset: cur_offset,
                line_bases: cur_line_bases,
                line_bytes: cur_line_bytes,
            },
        );
    }

    if map.is_empty() {
        return Err(());
    }
    Ok(map)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_in_memory_fai_and_slice() {
        let fa = b">chr1 test\nACGTACGT\nTTGGCCAA\nGG\n>chr2\nAAAACCCC\nTTTT\n";
        let map = build_fai_in_memory(fa).unwrap();
        let e1 = map.get(b"chr1".as_slice()).unwrap();
        assert_eq!(e1.len, 18);
        assert_eq!(e1.offset, 11);
        assert_eq!(e1.line_bases, 8);
        assert_eq!(e1.line_bytes, 9);

        let e2 = map.get(b"chr2".as_slice()).unwrap();
        assert_eq!(e2.len, 12);
        assert_eq!(e2.line_bases, 8);
        assert_eq!(e2.line_bytes, 9);
    }
}
