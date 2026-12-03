//! High-throughput FASTA extraction (-w, -x, -y, -u) with exact gffread v0.12.9 parity.

use std::io::{self, Write};

use itoa::Buffer as ItoaBuf;
use rayon::prelude::*;

use crate::codon::translate_cds_into;
use crate::fasta::{FaiEntry, MmapFasta};
use crate::format::{write_gff3_attrs_no_leading_sep, write_table_row, TableCol};
use crate::gff::{ParsedAnnotation, Transcript};

const FASTA_WRAP: usize = 70;
const PARALLEL_THRESHOLD: usize = 1024;
const CHUNK_SIZE: usize = 256;

#[derive(Debug, Clone)]
pub struct ExtractOptions {
    pub want_w: bool,
    pub want_x: bool,
    pub want_y: bool,
    pub want_u: bool,
    pub write_exon_segs: bool,
    pub star_stop: bool,
    pub wfa_nocds: bool,
    pub w_padding: u32,
    pub table_cols: Vec<TableCol>,
    pub track_override: Option<Vec<u8>>,
}

struct ChunkOutputs {
    w_buf: Vec<u8>,
    x_buf: Vec<u8>,
    y_buf: Vec<u8>,
    u_buf: Vec<u8>,
}

/// Validate that every transcript's contig exists in FASTA and all coordinates are in bounds.
/// Returns Err(()) to trigger upstream fallback on missing contigs or out-of-range coordinates.
pub fn validate_fasta_bounds(ann: &ParsedAnnotation<'_>, fasta: &MmapFasta) -> Result<(), ()> {
    let mut gseq_lens: Vec<u64> = Vec::with_capacity(ann.gseqs.len());
    for &name in &ann.gseqs {
        let entry = fasta.get(name).ok_or(())?;
        gseq_lens.push(entry.len);
    }
    for tx in &ann.transcripts {
        let seq_len = gseq_lens[tx.gseq_id as usize];
        if (tx.end as u64) > seq_len || tx.start == 0 {
            return Err(());
        }
    }
    Ok(())
}

#[inline]
fn write_wrapped_fasta(seq: &[u8], out: &mut Vec<u8>) {
    if seq.is_empty() {
        return;
    }
    let lines = (seq.len() + FASTA_WRAP - 1) / FASTA_WRAP;
    out.reserve(seq.len() + lines);
    let mut pos = 0usize;
    while pos + FASTA_WRAP <= seq.len() {
        out.extend_from_slice(&seq[pos..pos + FASTA_WRAP]);
        out.push(b'\n');
        pos += FASTA_WRAP;
    }
    if pos < seq.len() {
        out.extend_from_slice(&seq[pos..]);
        out.push(b'\n');
    }
}

#[inline]
fn write_defline_suffix(
    tx: &Transcript<'_>,
    gseq_name: &[u8],
    opts: &ExtractOptions,
    ibuf: &mut ItoaBuf,
    out: &mut Vec<u8>,
) {
    if !opts.table_cols.is_empty() {
        write_table_row(
            tx,
            gseq_name,
            opts.track_override.as_deref(),
            &opts.table_cols,
            true,
            ibuf,
            out,
        );
    } else {
        if !tx.attrs.is_empty() {
            out.push(b' ');
            write_gff3_attrs_no_leading_sep(&tx.attrs, out);
        }
        out.push(b'\n');
    }
}

/// Extract spliced CDS sequence (and optional projected local segs for -W).
/// Matches GffObj::getSpliced(..., CDSonly=true) byte-for-byte.
fn extract_cds_spliced(
    tx: &Transcript<'_>,
    entry: &FaiEntry,
    fasta: &MmapFasta,
    record_segs: bool,
    seq_out: &mut Vec<u8>,
    segs_out: &mut Vec<(u32, u32)>,
) {
    seq_out.clear();
    if record_segs {
        segs_out.clear();
    }
    if tx.cd_start == 0 || tx.exons.is_empty() {
        return;
    }
    let cds_adj: u32 = if tx.cd_phase == b'1' || tx.cd_phase == b'2' {
        (tx.cd_phase - b'0') as u32
    } else {
        0
    };
    let mut g_start = tx.cd_start;
    let mut g_end = tx.cd_end;
    if cds_adj > 0 {
        if tx.strand == b'-' {
            g_end = g_end.saturating_sub(cds_adj);
        } else {
            g_start = g_start.saturating_add(cds_adj);
        }
    }
    if g_start > g_end {
        return;
    }

    if tx.strand == b'-' {
        for ex in tx.exons.iter().rev() {
            let mut s = ex.start;
            let mut e = ex.end;
            if g_end < s || g_start > e {
                continue;
            }
            if g_start >= s && g_start <= e {
                s = g_start;
            }
            if g_end >= s && g_end <= e {
                e = g_end;
            }
            let cur_len = seq_out.len() as u32;
            if record_segs {
                segs_out.push((cur_len + 1, cur_len + 1 + (e - s)));
            }
            fasta.slice_revcomp_into(entry, s, e, seq_out);
        }
    } else {
        for ex in &tx.exons {
            let mut s = ex.start;
            let mut e = ex.end;
            if g_end < s || g_start > e {
                continue;
            }
            if g_start >= s && g_start <= e {
                s = g_start;
            }
            if g_end >= s && g_end <= e {
                e = g_end;
            }
            let cur_len = seq_out.len() as u32;
            if record_segs {
                segs_out.push((cur_len + 1, cur_len + 1 + (e - s)));
            }
            fasta.slice_forward_into(entry, s, e, seq_out);
        }
    }
}

/// Extract spliced exon sequence (with optional --w-add padding, local CDS coords, and -W segs).
/// Matches GffObj::getSpliced(..., CDSonly=false) byte-for-byte.
fn extract_exons_spliced(
    tx: &Transcript<'_>,
    entry: &FaiEntry,
    fasta: &MmapFasta,
    pad_left: u32,
    pad_right: u32,
    record_segs: bool,
    seq_out: &mut Vec<u8>,
    segs_out: &mut Vec<(u32, u32)>,
) -> (u32, u32) {
    seq_out.clear();
    if record_segs {
        segs_out.clear();
    }
    if tx.exons.is_empty() {
        return (0, 0);
    }

    let cds_adj: u32 = if tx.cd_phase == b'1' || tx.cd_phase == b'2' {
        (tx.cd_phase - b'0') as u32
    } else {
        0
    };
    let mut cds_g_start = tx.cd_start;
    let mut cds_g_stop = tx.cd_end;
    if cds_adj > 0 && tx.cd_start > 0 {
        if tx.strand == b'-' {
            cds_g_stop = cds_g_stop.saturating_sub(cds_adj);
        } else {
            cds_g_start = cds_g_start.saturating_add(cds_adj);
        }
    }

    let mut local_cds_start = 0u32;
    let mut local_cds_end = 0u32;
    let n_exons = tx.exons.len();

    if tx.strand == b'-' {
        for rev_idx in (0..n_exons).rev() {
            let ex = tx.exons[rev_idx];
            let s = if rev_idx == 0 {
                ex.start - pad_left
            } else {
                ex.start
            };
            let e = if rev_idx + 1 == n_exons {
                ex.end + pad_right
            } else {
                ex.end
            };
            let cur_len = seq_out.len() as u32;
            if record_segs {
                segs_out.push((cur_len + 1, cur_len + 1 + (e - s)));
            }
            fasta.slice_revcomp_into(entry, s, e, seq_out);
            let new_len = seq_out.len() as u32;
            if tx.cd_start > 0 {
                if cds_g_stop >= s && cds_g_stop <= e {
                    local_cds_start = new_len - (cds_g_stop - s);
                }
                if cds_g_start >= s && cds_g_start <= e {
                    local_cds_end = new_len - (cds_g_start - s);
                }
            }
        }
    } else {
        for (idx, ex) in tx.exons.iter().enumerate() {
            let s = if idx == 0 {
                ex.start - pad_left
            } else {
                ex.start
            };
            let e = if idx + 1 == n_exons {
                ex.end + pad_right
            } else {
                ex.end
            };
            let cur_len = seq_out.len() as u32;
            if record_segs {
                segs_out.push((cur_len + 1, cur_len + 1 + (e - s)));
            }
            fasta.slice_forward_into(entry, s, e, seq_out);
            let new_len = seq_out.len() as u32;
            if tx.cd_start > 0 {
                if cds_g_start >= s && cds_g_start <= e {
                    local_cds_start = new_len - (e - cds_g_start);
                }
                if cds_g_stop >= s && cds_g_stop <= e {
                    local_cds_end = new_len - (e - cds_g_stop);
                }
            }
        }
    }
    (local_cds_start, local_cds_end)
}

fn process_chunk(
    txs: &[Transcript<'_>],
    gseqs: &[&[u8]],
    entries: &[FaiEntry],
    fasta: &MmapFasta,
    opts: &ExtractOptions,
) -> ChunkOutputs {
    let cap_w = if opts.want_w { txs.len() * 1200 } else { 0 };
    let cap_x = if opts.want_x { txs.len() * 900 } else { 0 };
    let cap_y = if opts.want_y { txs.len() * 350 } else { 0 };
    let cap_u = if opts.want_u { txs.len() * 2000 } else { 0 };

    let mut w_buf = Vec::with_capacity(cap_w);
    let mut x_buf = Vec::with_capacity(cap_x);
    let mut y_buf = Vec::with_capacity(cap_y);
    let mut u_buf = Vec::with_capacity(cap_u);

    let mut cds_nt = Vec::with_capacity(4096);
    let mut cds_aa = Vec::with_capacity(1536);
    let mut exon_nt = Vec::with_capacity(4096);
    let mut unspl_nt = Vec::with_capacity(8192);
    let mut segs: Vec<(u32, u32)> = Vec::with_capacity(32);
    let mut ibuf = ItoaBuf::new();

    for tx in txs {
        let gseq_name = gseqs[tx.gseq_id as usize];
        let entry = &entries[tx.gseq_id as usize];

        // 1. CDS (-x) and Protein (-y)
        if tx.has_cds() && (opts.want_x || opts.want_y) {
            extract_cds_spliced(tx, entry, fasta, opts.write_exon_segs, &mut cds_nt, &mut segs);
            if !cds_nt.is_empty() {
                if opts.want_y {
                    translate_cds_into(&cds_nt, opts.star_stop, &mut cds_aa);
                    if !cds_aa.is_empty() {
                        y_buf.push(b'>');
                        y_buf.extend_from_slice(tx.id);
                        if opts.write_exon_segs {
                            y_buf.extend_from_slice(b" loc:");
                            y_buf.extend_from_slice(gseq_name);
                            y_buf.push(b'(');
                            y_buf.push(tx.strand);
                            y_buf.push(b')');
                            y_buf.extend_from_slice(ibuf.format(tx.start).as_bytes());
                            y_buf.push(b'-');
                            y_buf.extend_from_slice(ibuf.format(tx.end).as_bytes());
                            y_buf.extend_from_slice(b" segs:");
                            for (si, &(s, e)) in segs.iter().enumerate() {
                                if si > 0 {
                                    y_buf.push(b',');
                                }
                                y_buf.extend_from_slice(ibuf.format(s).as_bytes());
                                y_buf.push(b'-');
                                y_buf.extend_from_slice(ibuf.format(e).as_bytes());
                            }
                        }
                        write_defline_suffix(tx, gseq_name, opts, &mut ibuf, &mut y_buf);
                        write_wrapped_fasta(&cds_aa, &mut y_buf);
                    }
                }
                if opts.want_x {
                    x_buf.push(b'>');
                    x_buf.extend_from_slice(tx.id);
                    if opts.write_exon_segs {
                        x_buf.extend_from_slice(b" loc:");
                        x_buf.extend_from_slice(gseq_name);
                        x_buf.push(b'(');
                        x_buf.push(tx.strand);
                        x_buf.push(b')');
                        x_buf.extend_from_slice(ibuf.format(tx.start).as_bytes());
                        x_buf.push(b'-');
                        x_buf.extend_from_slice(ibuf.format(tx.end).as_bytes());
                        x_buf.extend_from_slice(b" segs:");
                        for (si, &(s, e)) in segs.iter().enumerate() {
                            if si > 0 {
                                x_buf.push(b',');
                            }
                            x_buf.extend_from_slice(ibuf.format(s).as_bytes());
                            x_buf.push(b'-');
                            x_buf.extend_from_slice(ibuf.format(e).as_bytes());
                        }
                    }
                    write_defline_suffix(tx, gseq_name, opts, &mut ibuf, &mut x_buf);
                    write_wrapped_fasta(&cds_nt, &mut x_buf);
                }
            }
        }

        // 2. Spliced exons (-w)
        if opts.want_w {
            let (pad_left, pad_right) = if opts.w_padding > 0 {
                let pl = if tx.start > opts.w_padding {
                    opts.w_padding
                } else {
                    tx.start - 1
                };
                let ediff = (entry.len as u32).saturating_sub(tx.end);
                let pr = opts.w_padding.min(ediff);
                (pl, pr)
            } else {
                (0, 0)
            };
            let (local_cds_start, local_cds_end) = extract_exons_spliced(
                tx,
                entry,
                fasta,
                pad_left,
                pad_right,
                opts.write_exon_segs,
                &mut exon_nt,
                &mut segs,
            );
            if !exon_nt.is_empty() {
                w_buf.push(b'>');
                w_buf.extend_from_slice(tx.id);
                if !opts.wfa_nocds && tx.has_cds() {
                    w_buf.extend_from_slice(b" CDS=");
                    w_buf.extend_from_slice(ibuf.format(local_cds_start).as_bytes());
                    w_buf.push(b'-');
                    w_buf.extend_from_slice(ibuf.format(local_cds_end).as_bytes());
                }
                if opts.write_exon_segs {
                    w_buf.extend_from_slice(b" loc:");
                    w_buf.extend_from_slice(gseq_name);
                    w_buf.push(b'|');
                    w_buf.extend_from_slice(ibuf.format(tx.start).as_bytes());
                    w_buf.push(b'-');
                    w_buf.extend_from_slice(ibuf.format(tx.end).as_bytes());
                    w_buf.push(b'|');
                    w_buf.push(tx.strand);
                    w_buf.extend_from_slice(b" exons:");
                    for (ei, ex) in tx.exons.iter().enumerate() {
                        if ei > 0 {
                            w_buf.push(b',');
                        }
                        w_buf.extend_from_slice(ibuf.format(ex.start).as_bytes());
                        w_buf.push(b'-');
                        w_buf.extend_from_slice(ibuf.format(ex.end).as_bytes());
                    }
                    if opts.w_padding > 0 {
                        w_buf.extend_from_slice(b" padding:");
                        w_buf.extend_from_slice(ibuf.format(pad_left).as_bytes());
                        w_buf.push(b'|');
                        w_buf.extend_from_slice(ibuf.format(pad_right).as_bytes());
                    }
                    w_buf.extend_from_slice(b" segs:");
                    for (si, &(s, e)) in segs.iter().enumerate() {
                        if si > 0 {
                            w_buf.push(b',');
                        }
                        w_buf.extend_from_slice(ibuf.format(s).as_bytes());
                        w_buf.push(b'-');
                        w_buf.extend_from_slice(ibuf.format(e).as_bytes());
                    }
                }
                write_defline_suffix(tx, gseq_name, opts, &mut ibuf, &mut w_buf);
                write_wrapped_fasta(&exon_nt, &mut w_buf);
            }
        }

        // 3. Unspliced genomic span (-u)
        // Note: upstream gff_utils.cpp lines 865-880 does NOT reverse-complement -u!
        if opts.want_u {
            let (pad_left, pad_right) = if opts.w_padding > 0 {
                let pl = if tx.start > opts.w_padding {
                    opts.w_padding
                } else {
                    tx.start - 1
                };
                let ediff = (entry.len as u32).saturating_sub(tx.end);
                let pr = opts.w_padding.min(ediff);
                (pl, pr)
            } else {
                (0, 0)
            };
            unspl_nt.clear();
            fasta.slice_forward_into(entry, tx.start - pad_left, tx.end + pad_right, &mut unspl_nt);
            if !unspl_nt.is_empty() {
                u_buf.push(b'>');
                u_buf.extend_from_slice(tx.id);
                write_defline_suffix(tx, gseq_name, opts, &mut ibuf, &mut u_buf);
                write_wrapped_fasta(&unspl_nt, &mut u_buf);
            }
        }
    }

    ChunkOutputs {
        w_buf,
        x_buf,
        y_buf,
        u_buf,
    }
}

pub fn run_fasta_extraction<W1, W2, W3, W4>(
    ann: &ParsedAnnotation<'_>,
    fasta: &MmapFasta,
    opts: &ExtractOptions,
    mut w_out: Option<&mut W1>,
    mut x_out: Option<&mut W2>,
    mut y_out: Option<&mut W3>,
    mut u_out: Option<&mut W4>,
) -> io::Result<()>
where
    W1: Write,
    W2: Write,
    W3: Write,
    W4: Write,
{
    let mut entries = Vec::with_capacity(ann.gseqs.len());
    for &name in &ann.gseqs {
        // Safe: validate_fasta_bounds checked every contig exists.
        entries.push(*fasta.get(name).expect("validated contig"));
    }

    if ann.transcripts.len() < PARALLEL_THRESHOLD {
        let chunk = process_chunk(&ann.transcripts, &ann.gseqs, &entries, fasta, opts);
        if let Some(ref mut w) = w_out {
            w.write_all(&chunk.w_buf)?;
        }
        if let Some(ref mut x) = x_out {
            x.write_all(&chunk.x_buf)?;
        }
        if let Some(ref mut y) = y_out {
            y.write_all(&chunk.y_buf)?;
        }
        if let Some(ref mut u) = u_out {
            u.write_all(&chunk.u_buf)?;
        }
        return Ok(());
    }

    // Parallel chunked extraction preserving exact deterministic transcript order.
    let chunks: Vec<ChunkOutputs> = ann
        .transcripts
        .par_chunks(CHUNK_SIZE)
        .map(|slice| process_chunk(slice, &ann.gseqs, &entries, fasta, opts))
        .collect();

    for chunk in chunks {
        if let Some(ref mut w) = w_out {
            w.write_all(&chunk.w_buf)?;
        }
        if let Some(ref mut x) = x_out {
            x.write_all(&chunk.x_buf)?;
        }
        if let Some(ref mut y) = y_out {
            y.write_all(&chunk.y_buf)?;
        }
        if let Some(ref mut u) = u_out {
            u.write_all(&chunk.u_buf)?;
        }
    }
    Ok(())
}
