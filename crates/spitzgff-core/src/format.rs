//! Byte-for-byte formatters for GTF (-T), BED (--bed), table (--table), and GFF3 outputs.

use std::io::{self, Write};

use itoa::Buffer as ItoaBuf;
use rayon::prelude::*;

use crate::gff::{ParsedAnnotation, Segment, Transcript};

const PARALLEL_THRESHOLD: usize = 2048;
const CHUNK_SIZE: usize = 512;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TableCol {
    Attr(Vec<u8>),
    Id,
    GeneId,
    GeneName,
    Parent,
    Chr,
    Track,
    Feature,
    Start,
    End,
    Strand,
    NumExons,
    Exons,
    Introns,
    Cds,
    CovLen,
    CdsLen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Gff3,
    Gtf,
    Bed,
    Table,
}

/// Parse `--table` column list matching gffread.cpp `setTableFormat`.
/// Returns Err(()) if any unsupported special field (e.g. @attrs or unknown @field) is given.
pub fn parse_table_format(spec: &str) -> Result<Vec<TableCol>, ()> {
    if spec.is_empty() {
        return Err(());
    }
    let mut cols = Vec::new();
    for tok in spec.split(|c: char| matches!(c, ' ' | ',' | ';' | '.' | ':')) {
        if tok.is_empty() {
            continue;
        }
        if let Some(rest) = tok.strip_prefix('@') {
            match rest.to_ascii_lowercase().as_str() {
                "chr" => cols.push(TableCol::Chr),
                "track" => cols.push(TableCol::Track),
                "id" => cols.push(TableCol::Id),
                "geneid" => cols.push(TableCol::GeneId),
                "genename" => cols.push(TableCol::GeneName),
                "parent" => cols.push(TableCol::Parent),
                "feature" => cols.push(TableCol::Feature),
                "start" => cols.push(TableCol::Start),
                "end" => cols.push(TableCol::End),
                "strand" => cols.push(TableCol::Strand),
                "numexons" => cols.push(TableCol::NumExons),
                "exons" => cols.push(TableCol::Exons),
                "introns" => cols.push(TableCol::Introns),
                "cds" => cols.push(TableCol::Cds),
                "covlen" => cols.push(TableCol::CovLen),
                "cdslen" => cols.push(TableCol::CdsLen),
                _ => return Err(()),
            }
            continue;
        }
        match tok {
            "ID" | "transcript_id" => cols.push(TableCol::Id),
            "geneID" | "gene_id" => cols.push(TableCol::GeneId),
            "Parent" => cols.push(TableCol::Parent),
            other => cols.push(TableCol::Attr(other.as_bytes().to_vec())),
        }
    }
    if cols.is_empty() {
        return Err(());
    }
    Ok(cols)
}

#[inline]
fn get_attr<'a>(attrs: &[(&'a [u8], &'a [u8])], name: &[u8]) -> Option<&'a [u8]> {
    for &(k, v) in attrs {
        if k == name {
            return Some(v);
        }
    }
    None
}

#[inline]
fn strip_outer_quotes(mut v: &[u8]) -> &[u8] {
    if !v.is_empty() && v[v.len() - 1] == b'"' {
        v = &v[..v.len() - 1];
    }
    if !v.is_empty() && v[0] == b'"' {
        v = &v[1..];
    }
    v
}

#[inline]
pub fn write_gff3_attrs_no_leading_sep(attrs: &[(&[u8], &[u8])], out: &mut Vec<u8>) {
    let mut first = true;
    for &(k, v) in attrs {
        if v.is_empty() {
            continue;
        }
        if !first {
            out.push(b';');
        }
        out.extend_from_slice(k);
        out.push(b'=');
        out.extend_from_slice(v);
        first = false;
    }
}

pub fn write_table_row(
    tx: &Transcript<'_>,
    gseq_name: &[u8],
    track_override: Option<&[u8]>,
    cols: &[TableCol],
    in_fasta: bool,
    ibuf: &mut ItoaBuf,
    out: &mut Vec<u8>,
) {
    let mut cds_segs: Vec<Segment> = Vec::new();
    let mut cds_computed = false;

    for (i, col) in cols.iter().enumerate() {
        if i > 0 || in_fasta {
            if !in_fasta || *col != TableCol::Id {
                out.push(b'\t');
            }
        }
        match col {
            TableCol::Attr(name) => {
                if let Some(val) = get_attr(&tx.attrs, name) {
                    out.extend_from_slice(val);
                } else {
                    out.push(b'.');
                }
            }
            TableCol::Chr => out.extend_from_slice(gseq_name),
            TableCol::Track => out.extend_from_slice(track_override.unwrap_or(tx.track)),
            TableCol::Id => {
                if !in_fasta {
                    out.extend_from_slice(tx.id);
                }
            }
            TableCol::GeneId => {
                out.extend_from_slice(tx.gene_id.unwrap_or(b"."));
            }
            TableCol::GeneName => {
                out.extend_from_slice(tx.gene_name.unwrap_or(b"."));
            }
            TableCol::Parent => {
                // In transcriptsOnly mode without --keep-genes, parent genes were discarded.
                out.push(b'.');
            }
            TableCol::Feature => out.extend_from_slice(tx.ftype),
            TableCol::Start => out.extend_from_slice(ibuf.format(tx.start).as_bytes()),
            TableCol::End => out.extend_from_slice(ibuf.format(tx.end).as_bytes()),
            TableCol::Strand => out.push(tx.strand),
            TableCol::NumExons => out.extend_from_slice(ibuf.format(tx.exons.len()).as_bytes()),
            TableCol::Exons => {
                if tx.exons.is_empty() {
                    out.push(b'.');
                } else {
                    for (x, ex) in tx.exons.iter().enumerate() {
                        if x > 0 {
                            out.push(b',');
                        }
                        out.extend_from_slice(ibuf.format(ex.start).as_bytes());
                        out.push(b'-');
                        out.extend_from_slice(ibuf.format(ex.end).as_bytes());
                    }
                }
            }
            TableCol::Introns => {
                if tx.exons.len() <= 1 {
                    out.push(b'.');
                } else {
                    for (x, w) in tx.exons.windows(2).enumerate() {
                        if x > 0 {
                            out.push(b',');
                        }
                        out.extend_from_slice(ibuf.format(w[0].end + 1).as_bytes());
                        out.push(b'-');
                        out.extend_from_slice(ibuf.format(w[1].start - 1).as_bytes());
                    }
                }
            }
            TableCol::Cds => {
                if tx.has_cds() {
                    if !cds_computed {
                        tx.compute_cds_segs(&mut cds_segs);
                        cds_computed = true;
                    }
                    for (x, cs) in cds_segs.iter().enumerate() {
                        if x > 0 {
                            out.push(b',');
                        }
                        out.extend_from_slice(ibuf.format(cs.start).as_bytes());
                        out.push(b'-');
                        out.extend_from_slice(ibuf.format(cs.end).as_bytes());
                    }
                } else {
                    out.push(b'.');
                }
            }
            TableCol::CovLen => out.extend_from_slice(ibuf.format(tx.covlen).as_bytes()),
            TableCol::CdsLen => {
                if tx.has_cds() {
                    if !cds_computed {
                        tx.compute_cds_segs(&mut cds_segs);
                        cds_computed = true;
                    }
                    let mut clen = 0u32;
                    for cs in &cds_segs {
                        clen += cs.end - cs.start + 1;
                    }
                    out.extend_from_slice(ibuf.format(clen).as_bytes());
                } else {
                    out.push(b'0');
                }
            }
        }
    }
    out.push(b'\n');
}

fn write_gtf_tx(
    tx: &Transcript<'_>,
    gseq_name: &[u8],
    track_override: Option<&[u8]>,
    cds_segs: &mut Vec<Segment>,
    exon_attr: &mut Vec<u8>,
    ibuf: &mut ItoaBuf,
    out: &mut Vec<u8>,
) {
    let track = track_override.unwrap_or(tx.track);

    // 1. transcript line (matches GffObj::printGxf GTF branch)
    out.extend_from_slice(gseq_name);
    out.push(b'\t');
    out.extend_from_slice(track);
    out.extend_from_slice(b"\ttranscript\t");
    out.extend_from_slice(ibuf.format(tx.start).as_bytes());
    out.push(b'\t');
    out.extend_from_slice(ibuf.format(tx.end).as_bytes());
    out.extend_from_slice(b"\t.\t");
    out.push(tx.strand);
    out.extend_from_slice(b"\t.\ttranscript_id \"");
    out.extend_from_slice(tx.id);
    out.push(b'"');

    // printAttrs(fout, "; ", GTFstyle=true, ...)
    let gid = tx
        .gene_id
        .or_else(|| get_attr(&tx.attrs, b"gene_id"))
        .unwrap_or(tx.id);
    out.extend_from_slice(b"; gene_id \"");
    out.extend_from_slice(gid);
    out.push(b'"');

    if let Some(gname) = tx.gene_name {
        if get_attr(&tx.attrs, b"gene_name").is_none()
            && get_attr(&tx.attrs, b"GENE_NAME").is_none()
        {
            out.extend_from_slice(b"; gene_name \"");
            out.extend_from_slice(gname);
            out.push(b'"');
        }
    }

    if !tx.attrs.is_empty() {
        let mut tr_id_seen = false;
        for &(raw_k, raw_v) in &tx.attrs {
            if raw_v.is_empty() {
                continue;
            }
            let mut attrname = raw_k;
            if attrname == b"transcriptID" {
                if tr_id_seen {
                    continue;
                }
                tr_id_seen = true;
            } else if attrname == b"transcript_id" && !tr_id_seen {
                attrname = b"transcriptID";
                tr_id_seen = true;
            }
            if attrname == b"geneID" && raw_v == gid {
                continue;
            }
            if attrname == b"gene_id" {
                continue;
            }
            let av = strip_outer_quotes(raw_v);
            out.extend_from_slice(b"; ");
            out.extend_from_slice(attrname);
            out.extend_from_slice(b" \"");
            out.extend_from_slice(av);
            out.push(b'"');
        }
    }
    out.push(b'\n');

    // Prebuild exon/CDS trailing attribute block (`transcript_id "...";[ gene_id "...";][ gene_name "...";]\n`).
    exon_attr.clear();
    exon_attr.extend_from_slice(b"transcript_id \"");
    exon_attr.extend_from_slice(tx.id);
    exon_attr.extend_from_slice(b"\";");
    if let Some(g) = tx.gene_id {
        exon_attr.extend_from_slice(b" gene_id \"");
        exon_attr.extend_from_slice(g);
        exon_attr.extend_from_slice(b"\";");
    }
    if let Some(gn) = tx.gene_name {
        exon_attr.extend_from_slice(b" gene_name \"");
        exon_attr.extend_from_slice(gn);
        exon_attr.extend_from_slice(b"\";");
    }
    exon_attr.push(b'\n');

    // 2. Exon (or CDS-only) lines
    let ftype_exon: &[u8] = if tx.is_cds_only { b"CDS" } else { b"exon" };
    for ex in &tx.exons {
        let ph = if tx.is_cds_only && ex.phase != 0 {
            ex.phase
        } else {
            b'.'
        };
        out.extend_from_slice(gseq_name);
        out.push(b'\t');
        out.extend_from_slice(track);
        out.push(b'\t');
        out.extend_from_slice(ftype_exon);
        out.push(b'\t');
        out.extend_from_slice(ibuf.format(ex.start).as_bytes());
        out.push(b'\t');
        out.extend_from_slice(ibuf.format(ex.end).as_bytes());
        out.extend_from_slice(b"\t.\t");
        out.push(tx.strand);
        out.push(b'\t');
        out.push(ph);
        out.push(b'\t');
        out.extend_from_slice(&exon_attr);
    }

    // 3. CDS lines
    if !tx.is_cds_only && tx.has_cds() {
        tx.compute_cds_segs(cds_segs);
        for cs in cds_segs.iter() {
            out.extend_from_slice(gseq_name);
            out.push(b'\t');
            out.extend_from_slice(track);
            out.extend_from_slice(b"\tCDS\t");
            out.extend_from_slice(ibuf.format(cs.start).as_bytes());
            out.push(b'\t');
            out.extend_from_slice(ibuf.format(cs.end).as_bytes());
            out.extend_from_slice(b"\t.\t");
            out.push(tx.strand);
            out.push(b'\t');
            out.push(cs.phase);
            out.push(b'\t');
            out.extend_from_slice(&exon_attr);
        }
    }
}

fn write_gff3_tx(
    tx: &Transcript<'_>,
    gseq_name: &[u8],
    track_override: Option<&[u8]>,
    cds_segs: &mut Vec<Segment>,
    ibuf: &mut ItoaBuf,
    out: &mut Vec<u8>,
) {
    let track = track_override.unwrap_or(tx.track);

    // 1. Transcript feature line
    out.extend_from_slice(gseq_name);
    out.push(b'\t');
    out.extend_from_slice(track);
    out.push(b'\t');
    out.extend_from_slice(tx.ftype);
    out.push(b'\t');
    out.extend_from_slice(ibuf.format(tx.start).as_bytes());
    out.push(b'\t');
    out.extend_from_slice(ibuf.format(tx.end).as_bytes());
    out.extend_from_slice(b"\t.\t");
    out.push(tx.strand);
    out.extend_from_slice(b"\t.\tID=");
    out.extend_from_slice(tx.id);

    if let Some(gid) = tx.gene_id {
        if get_attr(&tx.attrs, b"geneID").is_none()
            && get_attr(&tx.attrs, b"gene_id") != Some(gid)
        {
            out.extend_from_slice(b";geneID=");
            out.extend_from_slice(gid);
        }
    }
    if let Some(gn) = tx.gene_name {
        if get_attr(&tx.attrs, b"gene_name").is_none()
            && get_attr(&tx.attrs, b"GENE_NAME").is_none()
        {
            out.extend_from_slice(b";gene_name=");
            out.extend_from_slice(gn);
        }
    }
    for &(k, v) in &tx.attrs {
        if v.is_empty() {
            continue;
        }
        out.push(b';');
        out.extend_from_slice(k);
        out.push(b'=');
        out.extend_from_slice(v);
    }
    out.push(b'\n');

    // 2. Exons
    let ftype_exon: &[u8] = if tx.is_cds_only { b"CDS" } else { b"exon" };
    for ex in &tx.exons {
        let ph = if tx.is_cds_only && ex.phase != 0 {
            ex.phase
        } else {
            b'.'
        };
        out.extend_from_slice(gseq_name);
        out.push(b'\t');
        out.extend_from_slice(track);
        out.push(b'\t');
        out.extend_from_slice(ftype_exon);
        out.push(b'\t');
        out.extend_from_slice(ibuf.format(ex.start).as_bytes());
        out.push(b'\t');
        out.extend_from_slice(ibuf.format(ex.end).as_bytes());
        out.extend_from_slice(b"\t.\t");
        out.push(tx.strand);
        out.push(b'\t');
        out.push(ph);
        out.extend_from_slice(b"\tParent=");
        out.extend_from_slice(tx.id);
        out.push(b'\n');
    }

    // 3. CDS
    if !tx.is_cds_only && tx.has_cds() {
        tx.compute_cds_segs(cds_segs);
        for cs in cds_segs.iter() {
            out.extend_from_slice(gseq_name);
            out.push(b'\t');
            out.extend_from_slice(track);
            out.extend_from_slice(b"\tCDS\t");
            out.extend_from_slice(ibuf.format(cs.start).as_bytes());
            out.push(b'\t');
            out.extend_from_slice(ibuf.format(cs.end).as_bytes());
            out.extend_from_slice(b"\t.\t");
            out.push(tx.strand);
            out.push(b'\t');
            out.push(cs.phase);
            out.extend_from_slice(b"\tParent=");
            out.extend_from_slice(tx.id);
            out.push(b'\n');
        }
    }
}

fn write_bed_tx(
    tx: &Transcript<'_>,
    gseq_name: &[u8],
    ibuf: &mut ItoaBuf,
    out: &mut Vec<u8>,
) {
    let cd_start = if tx.cd_start > 0 {
        tx.cd_start - 1
    } else {
        tx.start - 1
    };
    let cd_end = if tx.cd_end > 0 { tx.cd_end } else { tx.end };
    let cd_phase = if tx.cd_phase > 0 { tx.cd_phase } else { b'0' };

    out.extend_from_slice(gseq_name);
    out.push(b'\t');
    out.extend_from_slice(ibuf.format(tx.start - 1).as_bytes());
    out.push(b'\t');
    out.extend_from_slice(ibuf.format(tx.end).as_bytes());
    out.push(b'\t');
    out.extend_from_slice(tx.id);
    out.extend_from_slice(b"\t100\t");
    out.push(tx.strand);
    out.push(b'\t');
    out.extend_from_slice(ibuf.format(cd_start).as_bytes());
    out.push(b'\t');
    out.extend_from_slice(ibuf.format(cd_end).as_bytes());
    out.push(b'\t');
    out.push(cd_phase);
    out.extend_from_slice(b",0,0\t");

    if !tx.exons.is_empty() {
        out.extend_from_slice(ibuf.format(tx.exons.len()).as_bytes());
        out.push(b'\t');
        for ex in &tx.exons {
            out.extend_from_slice(ibuf.format(ex.end - ex.start + 1).as_bytes());
            out.push(b',');
        }
        out.push(b'\t');
        for ex in &tx.exons {
            out.extend_from_slice(ibuf.format(ex.start - tx.start).as_bytes());
            out.push(b',');
        }
    } else {
        out.extend_from_slice(b"1\t");
        out.extend_from_slice(ibuf.format(tx.end - tx.start + 1).as_bytes());
        out.extend_from_slice(b",\t0,");
    }

    let mut numattrs = 0usize;
    let push_sep = |numattrs: &mut usize, out: &mut Vec<u8>| {
        *numattrs += 1;
        if *numattrs == 1 {
            out.push(b'\t');
        } else {
            out.push(b';');
        }
    };

    if tx.cd_start > 0 {
        push_sep(&mut numattrs, out);
        out.extend_from_slice(b"CDS=");
        out.extend_from_slice(ibuf.format(tx.cd_start - 1).as_bytes());
        out.push(b':');
        out.extend_from_slice(ibuf.format(tx.cd_end).as_bytes());
    }
    if tx.cd_phase > 0 {
        push_sep(&mut numattrs, out);
        out.extend_from_slice(b"CDSphase=");
        out.push(tx.cd_phase);
    }
    if let Some(gid) = tx.gene_id {
        push_sep(&mut numattrs, out);
        out.extend_from_slice(b"geneID=");
        out.extend_from_slice(gid);
    }
    if let Some(gn) = tx.gene_name {
        // Matches upstream gff.cpp line 2463 verbatim.
        out.extend_from_slice(b";gene_name=");
        out.extend_from_slice(gn);
    }
    for &(k, v) in &tx.attrs {
        push_sep(&mut numattrs, out);
        out.extend_from_slice(k);
        if !v.is_empty() {
            out.push(b'=');
            out.extend_from_slice(v);
        }
    }
    out.push(b'\n');
}

fn format_chunk(
    txs: &[Transcript<'_>],
    gseqs: &[&[u8]],
    fmt: OutputFormat,
    track_override: Option<&[u8]>,
    table_cols: &[TableCol],
) -> Vec<u8> {
    let mut out = Vec::with_capacity(txs.len() * 512);
    let mut cds_segs = Vec::with_capacity(16);
    let mut exon_attr = Vec::with_capacity(128);
    let mut ibuf = ItoaBuf::new();

    match fmt {
        OutputFormat::Gtf => {
            for tx in txs {
                write_gtf_tx(tx, gseqs[tx.gseq_id as usize], track_override, &mut cds_segs, &mut exon_attr, &mut ibuf, &mut out);
            }
        }
        OutputFormat::Gff3 => {
            for tx in txs {
                write_gff3_tx(tx, gseqs[tx.gseq_id as usize], track_override, &mut cds_segs, &mut ibuf, &mut out);
            }
        }
        OutputFormat::Bed => {
            for tx in txs {
                write_bed_tx(tx, gseqs[tx.gseq_id as usize], &mut ibuf, &mut out);
            }
        }
        OutputFormat::Table => {
            for tx in txs {
                write_table_row(
                    tx,
                    gseqs[tx.gseq_id as usize],
                    track_override,
                    table_cols,
                    false,
                    &mut ibuf,
                    &mut out,
                );
            }
        }
    }
    out
}

pub fn write_main_output<W: Write>(
    ann: &ParsedAnnotation<'_>,
    fmt: OutputFormat,
    track_override: Option<&[u8]>,
    table_cols: &[TableCol],
    raw_argv: &[&[u8]],
    writer: &mut W,
) -> io::Result<()> {
    if ann.transcripts.is_empty() {
        return Ok(());
    }
    if fmt == OutputFormat::Gff3 {
        let mut hdr = Vec::with_capacity(256);
        hdr.extend_from_slice(b"##gff-version 3\n# gffread v0.12.9\n# ");
        for (i, arg) in raw_argv.iter().enumerate() {
            if i > 0 {
                hdr.push(b' ');
            }
            hdr.extend_from_slice(arg);
        }
        hdr.push(b'\n');
        writer.write_all(&hdr)?;
    }

    if ann.transcripts.len() < PARALLEL_THRESHOLD {
        let buf = format_chunk(&ann.transcripts, &ann.gseqs, fmt, track_override, table_cols);
        writer.write_all(&buf)?;
        return Ok(());
    }

    let chunks: Vec<Vec<u8>> = ann
        .transcripts
        .par_chunks(CHUNK_SIZE)
        .map(|slice| format_chunk(slice, &ann.gseqs, fmt, track_override, table_cols))
        .collect();
    for chunk in chunks {
        writer.write_all(&chunk)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_table_cols() {
        let cols = parse_table_format("@id,@chr,@start,@end,@strand,@exons,Name,gene,product").unwrap();
        assert_eq!(cols.len(), 9);
        assert_eq!(cols[0], TableCol::Id);
        assert_eq!(cols[5], TableCol::Exons);
        assert_eq!(cols[6], TableCol::Attr(b"Name".to_vec()));
        assert!(parse_table_format("@unknown").is_err());
    }
}
