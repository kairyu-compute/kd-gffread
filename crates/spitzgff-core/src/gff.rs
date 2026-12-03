//! Zero-copy GFF3/GTF parser and transcript model matching gclib/gff.cpp semantics.

use std::cmp::Ordering;

use memchr::memchr;
use rustc_hash::{FxHashMap, FxHashSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParseError {
    /// Non-standard or complex annotation construct; fall back to upstream gffread (-2).
    Fallback,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Segment {
    pub start: u32,
    pub end: u32,
    pub phase: u8,
}

#[derive(Debug, Clone)]
pub struct Transcript<'a> {
    pub id: &'a [u8],
    pub gseq_id: u32,
    pub track: &'a [u8],
    pub ftype: &'a [u8],
    pub start: u32,
    pub end: u32,
    pub strand: u8,
    pub level: u8,
    pub gene_id: Option<&'a [u8]>,
    pub gene_name: Option<&'a [u8]>,
    pub parent_id: Option<&'a [u8]>,
    pub exons: Vec<Segment>,
    pub cdss: Vec<Segment>,
    pub cd_start: u32,
    pub cd_end: u32,
    pub cd_phase: u8,
    pub covlen: u32,
    pub is_cds_only: bool,
    pub attrs: Vec<(&'a [u8], &'a [u8])>,
}

impl<'a> Transcript<'a> {
    #[inline]
    pub fn has_cds(&self) -> bool {
        self.cd_start > 0
    }

    /// Compute exon-compatible CDS segments and exact phases matching GffObj::getCDSegs.
    pub fn compute_cds_segs(&self, out: &mut Vec<Segment>) {
        out.clear();
        if self.cd_start == 0 {
            return;
        }
        let mut cdsacc: i32 = 0;
        if self.cd_phase == b'1' || self.cd_phase == b'2' {
            cdsacc += 3 - (self.cd_phase - b'0') as i32;
        }
        if self.strand == b'-' {
            for ex in self.exons.iter().rev() {
                let mut s = ex.start;
                let mut e = ex.end;
                if self.cd_end < s || self.cd_start > e {
                    continue;
                }
                if self.cd_start >= s && self.cd_start <= e {
                    s = self.cd_start;
                }
                if self.cd_end >= s && self.cd_end <= e {
                    e = self.cd_end;
                }
                let phase = b'0' + ((3 - (cdsacc % 3)) % 3) as u8;
                cdsacc += (e - s + 1) as i32;
                out.push(Segment {
                    start: s,
                    end: e,
                    phase,
                });
            }
            out.reverse();
        } else {
            for ex in &self.exons {
                let mut s = ex.start;
                let mut e = ex.end;
                if self.cd_end < s || self.cd_start > e {
                    continue;
                }
                if self.cd_start >= s && self.cd_start <= e {
                    s = self.cd_start;
                }
                if self.cd_end >= s && self.cd_end <= e {
                    e = self.cd_end;
                }
                let phase = b'0' + ((3 - (cdsacc % 3)) % 3) as u8;
                cdsacc += (e - s + 1) as i32;
                out.push(Segment {
                    start: s,
                    end: e,
                    phase,
                });
            }
        }
    }
}

#[derive(Debug, Clone)]
struct GeneMeta<'a> {
    gseq_id: u32,
    strand: u8,
    gene_id: Option<&'a [u8]>,
    gene_name: Option<&'a [u8]>,
    attrs: Vec<(&'a [u8], &'a [u8])>,
}

#[derive(Debug)]
pub struct ParsedAnnotation<'a> {
    pub gseqs: Vec<&'a [u8]>,
    pub transcripts: Vec<Transcript<'a>>,
    pub is_gtf: bool,
}

#[derive(Debug, Clone, Copy)]
pub struct ParseOptions {
    pub keep_attrs: bool,
    /// True for --table (without -F): exon attrs merged to transcript via add_if_new.
    pub gather_exon_attrs: bool,
    pub sort_alpha: bool,
    pub require_dot_score: bool,
    pub max_intron: i32,
    pub min_len: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FileKind {
    Unknown,
    Gff3,
    Gtf,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FeatureKind {
    Skip,
    Utr,
    Exon,
    Cds,
    Transcript,
    Gene,
    Other,
}

#[inline]
fn parse_u32_ascii(s: &[u8]) -> Option<u32> {
    if s.is_empty() {
        return None;
    }
    let mut v: u32 = 0;
    for &b in s {
        if !b.is_ascii_digit() {
            return None;
        }
        v = v.checked_mul(10)?.checked_add((b - b'0') as u32)?;
    }
    Some(v)
}

#[inline]
fn eq_ignore_ascii_case(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len() && a.eq_ignore_ascii_case(b)
}

#[inline]
fn ends_with_ignore_ascii_case(s: &[u8], suffix: &[u8]) -> bool {
    s.len() >= suffix.len() && s[s.len() - suffix.len()..].eq_ignore_ascii_case(suffix)
}

#[inline]
fn starts_with_ignore_ascii_case(s: &[u8], prefix: &[u8]) -> bool {
    s.len() >= prefix.len() && s[..prefix.len()].eq_ignore_ascii_case(prefix)
}

#[inline]
fn contains_ignore_ascii_case(haystack: &[u8], needle: &[u8]) -> bool {
    if needle.is_empty() {
        return true;
    }
    if haystack.len() < needle.len() {
        return false;
    }
    haystack
        .windows(needle.len())
        .any(|w| w.eq_ignore_ascii_case(needle))
}

fn classify_feature(ftype: &[u8]) -> Result<FeatureKind, ParseError> {
    if ends_with_ignore_ascii_case(ftype, b"match") {
        return Ok(FeatureKind::Skip);
    }
    if contains_ignore_ascii_case(ftype, b"utr") {
        return Ok(FeatureKind::Utr);
    }
    if ends_with_ignore_ascii_case(ftype, b"exon") {
        return Ok(FeatureKind::Exon);
    }
    if contains_ignore_ascii_case(ftype, b"stop")
        && (contains_ignore_ascii_case(ftype, b"codon")
            || contains_ignore_ascii_case(ftype, b"cds"))
        && !contains_ignore_ascii_case(ftype, b"redefined")
        && !contains_ignore_ascii_case(ftype, b"selenocysteine")
    {
        return Err(ParseError::Fallback);
    }
    if contains_ignore_ascii_case(ftype, b"start")
        && (contains_ignore_ascii_case(ftype, b"codon")
            || contains_ignore_ascii_case(ftype, b"cds"))
    {
        return Err(ParseError::Fallback);
    }
    if eq_ignore_ascii_case(ftype, b"cds") {
        return Ok(FeatureKind::Cds);
    }
    if starts_with_ignore_ascii_case(ftype, b"intron")
        || ends_with_ignore_ascii_case(ftype, b"intron")
    {
        return Ok(FeatureKind::Skip);
    }
    if ends_with_ignore_ascii_case(ftype, b"rna")
        || ends_with_ignore_ascii_case(ftype, b"transcript")
    {
        return Ok(FeatureKind::Transcript);
    }
    if ends_with_ignore_ascii_case(ftype, b"_gene_segment") {
        return Err(ParseError::Fallback);
    }
    if ends_with_ignore_ascii_case(ftype, b"gene") || starts_with_ignore_ascii_case(ftype, b"gene")
    {
        return Ok(FeatureKind::Gene);
    }
    Ok(FeatureKind::Other)
}

#[derive(Default)]
struct Gff3Attrs<'a> {
    id: Option<&'a [u8]>,
    parent: Option<&'a [u8]>,
    gene_id: Option<&'a [u8]>,
    gene_id_prio: u8,
    gene_name: Option<&'a [u8]>,
    gene_name_prio: u8,
    extra: Vec<(&'a [u8], &'a [u8])>,
}

/// Parse GFF3 column 9 attributes (`key=val;...`).
fn parse_gff3_attrs<'a>(
    info: &'a [u8],
    collect_extra: bool,
) -> Result<Gff3Attrs<'a>, ParseError> {
    let mut out = Gff3Attrs::default();
    let mut i = 0usize;
    let n = info.len();

    while i < n {
        while i < n && info[i] == b' ' {
            i += 1;
        }
        if i >= n {
            break;
        }
        // Find next ';' outside quotes.
        let start = i;
        let mut in_quotes = false;
        while i < n {
            let b = info[i];
            if b == b'"' {
                in_quotes = !in_quotes;
            } else if b == b';' && !in_quotes {
                break;
            }
            i += 1;
        }
        let item = &info[start..i];
        if i < n && info[i] == b';' {
            i += 1;
        }
        if item.is_empty() {
            continue;
        }
        let eq = match memchr(b'=', item) {
            Some(pos) => pos,
            None => continue,
        };
        let key = &item[..eq];
        let mut val = &item[eq + 1..];
        while !val.is_empty() && val[0] == b' ' {
            val = &val[1..];
        }
        if val.is_empty() {
            return Err(ParseError::Fallback);
        }
        // Check double-quoted value trimming for ID/Parent/gene_name/gene_id.
        let unquoted = if val.len() >= 2 && val[0] == b'"' && val[val.len() - 1] == b'"' {
            &val[1..val.len() - 1]
        } else {
            val
        };

        if key == b"ID" {
            out.id = Some(unquoted);
            continue;
        }
        if key == b"Parent" {
            if memchr(b',', unquoted).is_some() {
                return Err(ParseError::Fallback);
            }
            out.parent = Some(unquoted);
            continue;
        }
        if eq_ignore_ascii_case(key, b"exons") {
            return Err(ParseError::Fallback);
        }
        // Match gclib priority: gene_name > geneName > gene_sym > gene.
        let gn_prio = if eq_ignore_ascii_case(key, b"gene_name") {
            4
        } else if eq_ignore_ascii_case(key, b"geneName") {
            3
        } else if eq_ignore_ascii_case(key, b"gene_sym") {
            2
        } else if eq_ignore_ascii_case(key, b"gene") {
            1
        } else {
            0
        };
        if gn_prio > out.gene_name_prio {
            out.gene_name = Some(unquoted);
            out.gene_name_prio = gn_prio;
        }

        // Match gclib priority: geneID > gene_id.
        let gid_prio = if eq_ignore_ascii_case(key, b"geneID") {
            2
        } else if eq_ignore_ascii_case(key, b"gene_id") {
            1
        } else {
            0
        };
        if gid_prio > out.gene_id_prio {
            out.gene_id = Some(unquoted);
            out.gene_id_prio = gid_prio;
        }

        if collect_extra {
            out.extra.push((key, val));
        }
    }

    Ok(out)
}

#[derive(Default)]
struct GtfAttrs<'a> {
    transcript_id: Option<&'a [u8]>,
    gene_id: Option<&'a [u8]>,
    gene_name: Option<&'a [u8]>,
    gene_name_prio: u8,
    extra: Vec<(&'a [u8], &'a [u8])>,
}

/// Parse GTF column 9 attributes (`key "val"; ...`).
fn parse_gtf_attrs<'a>(
    info: &'a [u8],
    collect_extra: bool,
) -> Result<GtfAttrs<'a>, ParseError> {
    let mut out = GtfAttrs::default();
    let mut i = 0usize;
    let n = info.len();

    while i < n {
        while i < n && (info[i] == b' ' || info[i] == b';') {
            i += 1;
        }
        if i >= n {
            break;
        }
        let key_start = i;
        while i < n && info[i] != b' ' && info[i] != b';' && info[i] != b'=' {
            i += 1;
        }
        let key = &info[key_start..i];
        if i >= n || info[i] == b';' {
            continue;
        }
        if info[i] == b'=' {
            // Mixed GFF3 syntax inside GTF -> fallback.
            return Err(ParseError::Fallback);
        }
        while i < n && info[i] == b' ' {
            i += 1;
        }
        if i >= n || info[i] == b';' {
            return Err(ParseError::Fallback);
        }
        let (raw_val, unquoted) = if info[i] == b'"' {
            let qstart = i;
            i += 1;
            let vstart = i;
            while i < n && info[i] != b'"' && info[i] != b';' {
                i += 1;
            }
            if i >= n || info[i] != b'"' {
                return Err(ParseError::Fallback);
            }
            let vend = i;
            i += 1;
            (&info[qstart..i], &info[vstart..vend])
        } else {
            let vstart = i;
            while i < n && info[i] != b';' {
                i += 1;
            }
            let vend = i;
            if key == b"transcript_id" || key == b"gene_id" {
                // GTF2 enforces quotes on transcript_id and gene_id.
                return Err(ParseError::Fallback);
            }
            (&info[vstart..vend], &info[vstart..vend])
        };
        while i < n && (info[i] == b' ' || info[i] == b';') {
            i += 1;
        }

        if key == b"transcript_id" {
            if out.transcript_id.is_none() {
                out.transcript_id = Some(unquoted);
            }
            continue;
        }
        if key == b"gene_id" {
            if out.gene_id.is_none() {
                out.gene_id = Some(unquoted);
            }
            continue;
        }

        let gn_prio = if eq_ignore_ascii_case(key, b"gene_name") {
            4
        } else if eq_ignore_ascii_case(key, b"gene_sym") {
            3
        } else if eq_ignore_ascii_case(key, b"gene") {
            2
        } else if eq_ignore_ascii_case(key, b"genesymbol") {
            1
        } else {
            0
        };
        if gn_prio > out.gene_name_prio {
            out.gene_name = Some(unquoted);
            out.gene_name_prio = gn_prio;
        }

        if collect_extra {
            out.extra.push((key, raw_val));
        }
    }

    Ok(out)
}

#[inline]
fn add_or_update_attr<'a>(attrs: &mut Vec<(&'a [u8], &'a [u8])>, key: &'a [u8], val: &'a [u8]) {
    for (k, v) in attrs.iter_mut() {
        if *k == key {
            *v = val;
            return;
        }
    }
    attrs.push((key, val));
}

#[inline]
fn add_if_new_attr<'a>(attrs: &mut Vec<(&'a [u8], &'a [u8])>, key: &'a [u8], val: &'a [u8]) {
    if starts_with_ignore_ascii_case(key, b"exon_") || key == b"exon" {
        return;
    }
    for (k, _) in attrs.iter() {
        if *k == key {
            return;
        }
    }
    attrs.push((key, val));
}

/// Inherit missing attributes from a discarded parent gene onto its child transcript,
/// matching GffObj::copyAttrs() in gclib/gff.cpp (including RefSeq description==product skip).
fn copy_parent_gene_attrs<'a>(
    child_attrs: &mut Vec<(&'a [u8], &'a [u8])>,
    parent_attrs: &[(&'a [u8], &'a [u8])],
) {
    if parent_attrs.is_empty() {
        return;
    }
    let child_prod = child_attrs
        .iter()
        .find(|&&(k, _)| k == b"product")
        .map(|&(_, v)| v);
    for &(k, v) in parent_attrs {
        if let Some(prod) = child_prod {
            if k == b"description" && v == prod {
                continue;
            }
        }
        if !child_attrs.iter().any(|&(ck, _)| ck == k) {
            child_attrs.push((k, v));
        }
    }
}

/// Sort segments by start ascending and merge overlapping or adjacent segments
/// (matching GffObj::addExon / expandSegment).
fn sort_and_merge_exons(segs: &mut Vec<Segment>) {
    if segs.len() <= 1 {
        return;
    }
    segs.sort_unstable_by(|a, b| a.start.cmp(&b.start).then_with(|| a.end.cmp(&b.end)));
    let mut write = 0usize;
    for read in 1..segs.len() {
        let cur = segs[read];
        if cur.start <= segs[write].end.saturating_add(1) {
            if cur.end > segs[write].end {
                segs[write].end = cur.end;
            }
        } else {
            write += 1;
            segs[write] = cur;
        }
    }
    segs.truncate(write + 1);
}

/// Sort CDS segments; merge adjacent segments, but fall back on overlapping CDS
/// (programmed ribosomal frameshift).
fn sort_and_validate_cds(segs: &mut Vec<Segment>, strand: u8) -> Result<(), ParseError> {
    if segs.len() <= 1 {
        return Ok(());
    }
    segs.sort_unstable_by(|a, b| a.start.cmp(&b.start).then_with(|| a.end.cmp(&b.end)));
    let mut write = 0usize;
    for read in 1..segs.len() {
        let cur = segs[read];
        if cur.start <= segs[write].end {
            // Overlapping CDS segments (ribosomal frameshift or duplicate): fallback to upstream.
            return Err(ParseError::Fallback);
        }
        if cur.start == segs[write].end.saturating_add(1) {
            // Adjacent CDS segments merge (keeping 5'-end phase).
            segs[write].end = cur.end;
            if strand == b'-' {
                segs[write].phase = cur.phase;
            }
        } else {
            write += 1;
            segs[write] = cur;
        }
    }
    segs.truncate(write + 1);
    Ok(())
}

/// Verify CDS segments are intron-compatible with exon segments (matching GffObj::finalize).
fn check_cds_exon_compatible(exons: &[Segment], cdss: &[Segment], cd_start: u32, cd_end: u32) -> bool {
    if cdss.is_empty() {
        return true;
    }
    if cdss.len() == 1 {
        return exons
            .iter()
            .any(|ex| cd_start >= ex.start && cd_end <= ex.end);
    }
    if cdss.len() > exons.len() {
        return false;
    }
    let mut i = match exons
        .iter()
        .position(|ex| cd_start >= ex.start && cd_start <= ex.end)
    {
        Some(idx) => idx,
        None => return false,
    };
    let imax = exons.len() - 1;
    let jmax = cdss.len() - 1;
    let mut j = 0usize;
    while i < imax && j < jmax {
        if exons[i].end != cdss[j].end || exons[i + 1].start != cdss[j + 1].start {
            return false;
        }
        i += 1;
        j += 1;
    }
    j == jmax && cd_end >= exons[i].start && cd_end <= exons[i].end
}

pub fn parse_gff<'a>(buf: &'a [u8], opts: ParseOptions) -> Result<ParsedAnnotation<'a>, ParseError> {
    let mut gseqs: Vec<&'a [u8]> = Vec::with_capacity(64);
    let mut gseq_map: FxHashMap<&'a [u8], u32> = FxHashMap::default();
    let mut genes: FxHashMap<&'a [u8], GeneMeta<'a>> = FxHashMap::default();
    let mut tx_map: FxHashMap<&'a [u8], usize> = FxHashMap::default();
    let mut transcripts: Vec<Transcript<'a>> = Vec::with_capacity(1024);
    let mut discarded_ids: FxHashSet<&'a [u8]> = FxHashSet::default();

    let mut file_kind = FileKind::Unknown;

    let get_or_add_gseq = |name: &'a [u8],
                               gseqs: &mut Vec<&'a [u8]>,
                               gseq_map: &mut FxHashMap<&'a [u8], u32>|
     -> u32 {
        if let Some(&id) = gseq_map.get(name) {
            id
        } else {
            let id = gseqs.len() as u32;
            gseqs.push(name);
            gseq_map.insert(name, id);
            id
        }
    };

    let mut pos = 0usize;
    let n = buf.len();

    while pos < n {
        let nl = memchr(b'\n', &buf[pos..]).map(|o| pos + o).unwrap_or(n);
        let mut line = &buf[pos..nl];
        pos = nl + 1;
        if line.ends_with(b"\r") {
            line = &line[..line.len() - 1];
        }
        // Skip empty/comment lines.
        let mut ns = 0usize;
        while ns < line.len() && line[ns].is_ascii_whitespace() {
            ns += 1;
        }
        if ns >= line.len() || line[ns] == b'#' {
            continue;
        }

        // Fast 9-column tab split via memchr.
        let t1 = memchr(b'\t', line).ok_or(ParseError::Fallback)?;
        let rest = &line[t1 + 1..];
        let t2 = memchr(b'\t', rest).ok_or(ParseError::Fallback)?;
        let rest2 = &rest[t2 + 1..];
        let t3 = memchr(b'\t', rest2).ok_or(ParseError::Fallback)?;
        let rest3 = &rest2[t3 + 1..];
        let t4 = memchr(b'\t', rest3).ok_or(ParseError::Fallback)?;
        let rest4 = &rest3[t4 + 1..];
        let t5 = memchr(b'\t', rest4).ok_or(ParseError::Fallback)?;
        let rest5 = &rest4[t5 + 1..];
        let t6 = memchr(b'\t', rest5).ok_or(ParseError::Fallback)?;
        let rest6 = &rest5[t6 + 1..];
        let t7 = memchr(b'\t', rest6).ok_or(ParseError::Fallback)?;
        let rest7 = &rest6[t7 + 1..];
        let t8 = memchr(b'\t', rest7).ok_or(ParseError::Fallback)?;
        let info = &rest7[t8 + 1..];
        if memchr(b'\t', info).is_some() {
            return Err(ParseError::Fallback);
        }

        let gseq_name = &line[..t1];
        let track = &rest[..t2];
        let ftype = &rest2[..t3];
        let start = parse_u32_ascii(&rest3[..t4]).ok_or(ParseError::Fallback)?;
        let end = parse_u32_ascii(&rest4[..t5]).ok_or(ParseError::Fallback)?;
        let score = &rest5[..t6];
        let strand_s = &rest6[..t7];
        let phase_s = &rest7[..t8];

        if start == 0 || end < start || strand_s.len() != 1 || phase_s.is_empty() {
            return Err(ParseError::Fallback);
        }
        let strand = strand_s[0];
        if strand != b'+' && strand != b'-' && strand != b'.' {
            return Err(ParseError::Fallback);
        }
        let phase = phase_s[0];
        if phase != b'.' && phase != b'0' && phase != b'1' && phase != b'2' {
            return Err(ParseError::Fallback);
        }
        if opts.require_dot_score && score != b"." {
            return Err(ParseError::Fallback);
        }

        let fkind = classify_feature(ftype)?;
        if fkind == FeatureKind::Skip {
            continue;
        }

        // Auto-detect GFF3 vs GTF on the first valid feature line.
        if file_kind == FileKind::Unknown {
            let probe = parse_gff3_attrs(info, false)?;
            if probe.id.is_some() || probe.parent.is_some() {
                file_kind = FileKind::Gff3;
            } else {
                let gtf_probe = parse_gtf_attrs(info, false)?;
                if gtf_probe.transcript_id.is_some() || gtf_probe.gene_id.is_some() {
                    file_kind = FileKind::Gtf;
                } else {
                    return Err(ParseError::Fallback);
                }
            }
        }

        match file_kind {
            FileKind::Gff3 => {
                let collect_extra = opts.keep_attrs
                    && matches!(
                        fkind,
                        FeatureKind::Gene
                            | FeatureKind::Transcript
                            | FeatureKind::Exon
                            | FeatureKind::Cds
                            | FeatureKind::Utr
                    );
                let attrs = parse_gff3_attrs(info, collect_extra)?;
                if attrs.id.is_none() && attrs.parent.is_none() {
                    continue;
                }
                match fkind {
                    FeatureKind::Gene => {
                        let gid_key = attrs.id.ok_or(ParseError::Fallback)?;
                        if genes.contains_key(gid_key) || tx_map.contains_key(gid_key) {
                            return Err(ParseError::Fallback);
                        }
                        let gseq_id = get_or_add_gseq(gseq_name, &mut gseqs, &mut gseq_map);
                        // In gff.cpp line 1372: geneID on a gene object is NULL if gene_id == ID,
                        // except when passed to child, child already gets gene_id = Parent!
                        let effective_gid = attrs.gene_id.or(Some(gid_key));
                        let mut gene_attrs = Vec::new();
                        if opts.keep_attrs {
                            for (k, v) in attrs.extra {
                                add_or_update_attr(&mut gene_attrs, k, v);
                            }
                        }
                        genes.insert(
                            gid_key,
                            GeneMeta {
                                gseq_id,
                                strand,
                                gene_id: effective_gid,
                                gene_name: attrs.gene_name,
                                attrs: gene_attrs,
                            },
                        );
                    }
                    FeatureKind::Transcript => {
                        let tid = attrs.id.ok_or(ParseError::Fallback)?;
                        if tx_map.contains_key(tid) || genes.contains_key(tid) {
                            return Err(ParseError::Fallback);
                        }
                        let gseq_id = get_or_add_gseq(gseq_name, &mut gseqs, &mut gseq_map);
                        let mut level = 0u8;
                        let mut gene_id = attrs.gene_id.or(attrs.parent);
                        let mut gene_name = attrs.gene_name;

                        if let Some(pid) = attrs.parent {
                            if discarded_ids.contains(pid) {
                                // Parent was a discarded non-gene/non-transcript feature.
                                continue;
                            }
                            if let Some(gm) = genes.get(pid) {
                                level = 1;
                                if gene_name.is_none() {
                                    gene_name = gm.gene_name;
                                }
                                if gene_id.is_none() {
                                    gene_id = gm.gene_id;
                                }
                            } else if tx_map.contains_key(pid) {
                                // Transcript parented by another transcript (e.g. miRNA): fallback.
                                return Err(ParseError::Fallback);
                            }
                        }

                        let mut tx_attrs = Vec::new();
                        if opts.keep_attrs {
                            for (k, v) in attrs.extra {
                                add_or_update_attr(&mut tx_attrs, k, v);
                            }
                        }

                        let idx = transcripts.len();
                        transcripts.push(Transcript {
                            id: tid,
                            gseq_id,
                            track,
                            ftype,
                            start,
                            end,
                            strand,
                            level,
                            gene_id,
                            gene_name,
                            parent_id: attrs.parent,
                            exons: Vec::with_capacity(6),
                            cdss: Vec::with_capacity(6),
                            cd_start: 0,
                            cd_end: 0,
                            cd_phase: 0,
                            covlen: 0,
                            is_cds_only: false,
                            attrs: tx_attrs,
                        });
                        tx_map.insert(tid, idx);
                    }
                    FeatureKind::Exon | FeatureKind::Cds | FeatureKind::Utr => {
                        let pid = match attrs.parent {
                            Some(p) => p,
                            None => return Err(ParseError::Fallback),
                        };
                        if discarded_ids.contains(pid) {
                            continue;
                        }
                        let &idx = match tx_map.get(pid) {
                            Some(i) => i,
                            None => {
                                // Exon before transcript or parented by gene: fallback.
                                return Err(ParseError::Fallback);
                            }
                        };
                        let tx = &mut transcripts[idx];
                        let gseq_id = get_or_add_gseq(gseq_name, &mut gseqs, &mut gseq_map);
                        if gseq_id != tx.gseq_id {
                            return Err(ParseError::Fallback);
                        }
                        if tx.strand != strand {
                            if tx.strand == b'.' {
                                tx.strand = strand;
                            } else {
                                return Err(ParseError::Fallback);
                            }
                        }
                        if fkind == FeatureKind::Cds {
                            tx.cdss.push(Segment { start, end, phase });
                        } else {
                            tx.exons.push(Segment {
                                start,
                                end,
                                phase: b'.',
                            });
                        }
                        if opts.keep_attrs && !attrs.extra.is_empty() {
                            if opts.gather_exon_attrs {
                                for (k, v) in attrs.extra {
                                    add_if_new_attr(&mut tx.attrs, k, v);
                                }
                            } else {
                                // Under -F without --table, check if any non-discarded exon attrs exist.
                                for (k, _) in attrs.extra {
                                    if k != b"exon_id" && k != b"exon_number" {
                                        return Err(ParseError::Fallback);
                                    }
                                }
                            }
                        }
                    }
                    FeatureKind::Other => {
                        if let Some(oid) = attrs.id {
                            discarded_ids.insert(oid);
                        }
                    }
                    FeatureKind::Skip => {}
                }
            }
            FileKind::Gtf => {
                if fkind == FeatureKind::Other {
                    continue;
                }
                let collect_extra = opts.keep_attrs
                    && matches!(
                        fkind,
                        FeatureKind::Gene
                            | FeatureKind::Transcript
                            | FeatureKind::Exon
                            | FeatureKind::Cds
                            | FeatureKind::Utr
                    );
                let attrs = parse_gtf_attrs(info, collect_extra)?;
                match fkind {
                    FeatureKind::Gene => {
                        let gid = match attrs.gene_id.or(attrs.transcript_id) {
                            Some(g) => g,
                            None => return Err(ParseError::Fallback),
                        };
                        if genes.contains_key(gid) {
                            return Err(ParseError::Fallback);
                        }
                        let gseq_id = get_or_add_gseq(gseq_name, &mut gseqs, &mut gseq_map);
                        let mut gene_attrs = Vec::new();
                        if opts.keep_attrs {
                            for (k, v) in attrs.extra {
                                add_or_update_attr(&mut gene_attrs, k, v);
                            }
                        }
                        genes.insert(
                            gid,
                            GeneMeta {
                                gseq_id,
                                strand,
                                gene_id: Some(gid),
                                gene_name: attrs.gene_name,
                                attrs: gene_attrs,
                            },
                        );
                    }
                    FeatureKind::Transcript => {
                        let tid = attrs.transcript_id.ok_or(ParseError::Fallback)?;
                        if tx_map.contains_key(tid) {
                            return Err(ParseError::Fallback);
                        }
                        // Special GTF edge case where gene_id == transcript_id: fallback.
                        if genes.contains_key(tid) {
                            return Err(ParseError::Fallback);
                        }
                        let gseq_id = get_or_add_gseq(gseq_name, &mut gseqs, &mut gseq_map);
                        let mut level = 0u8;
                        let mut gene_name = attrs.gene_name;
                        let gene_id = attrs.gene_id;

                        if let Some(gid) = gene_id {
                            if let Some(gm) = genes.get(gid) {
                                if gm.gseq_id == gseq_id
                                    && (gm.strand == b'.' || gm.strand == strand)
                                {
                                    level = 1;
                                    if gene_name.is_none() {
                                        gene_name = gm.gene_name;
                                    }
                                }
                            }
                        }

                        let mut tx_attrs = Vec::new();
                        if opts.keep_attrs {
                            for (k, v) in attrs.extra {
                                add_or_update_attr(&mut tx_attrs, k, v);
                            }
                        }

                        let idx = transcripts.len();
                        transcripts.push(Transcript {
                            id: tid,
                            gseq_id,
                            track,
                            ftype,
                            start,
                            end,
                            strand,
                            level,
                            gene_id,
                            gene_name,
                            parent_id: gene_id,
                            exons: Vec::with_capacity(6),
                            cdss: Vec::with_capacity(6),
                            cd_start: 0,
                            cd_end: 0,
                            cd_phase: 0,
                            covlen: 0,
                            is_cds_only: false,
                            attrs: tx_attrs,
                        });
                        tx_map.insert(tid, idx);
                    }
                    FeatureKind::Exon | FeatureKind::Cds | FeatureKind::Utr => {
                        let tid = attrs.transcript_id.ok_or(ParseError::Fallback)?;
                        let gseq_id = get_or_add_gseq(gseq_name, &mut gseqs, &mut gseq_map);
                        let idx = if let Some(&i) = tx_map.get(tid) {
                            i
                        } else {
                            // GTF without explicit transcript line: create transcript directly.
                            if genes.contains_key(tid) {
                                return Err(ParseError::Fallback);
                            }
                            let i = transcripts.len();
                            transcripts.push(Transcript {
                                id: tid,
                                gseq_id,
                                track,
                                ftype: b"transcript",
                                start,
                                end,
                                strand,
                                level: 0,
                                gene_id: attrs.gene_id,
                                gene_name: attrs.gene_name,
                                parent_id: None,
                                exons: Vec::with_capacity(6),
                                cdss: Vec::with_capacity(6),
                                cd_start: 0,
                                cd_end: 0,
                                cd_phase: 0,
                                covlen: 0,
                                is_cds_only: false,
                                attrs: Vec::new(),
                            });
                            tx_map.insert(tid, i);
                            i
                        };
                        let tx = &mut transcripts[idx];
                        if tx.gseq_id != gseq_id {
                            return Err(ParseError::Fallback);
                        }
                        if tx.strand != strand {
                            if tx.strand == b'.' {
                                tx.strand = strand;
                            } else {
                                return Err(ParseError::Fallback);
                            }
                        }
                        if tx.gene_id.is_none() && attrs.gene_id.is_some() {
                            tx.gene_id = attrs.gene_id;
                        }
                        if tx.gene_name.is_none() && attrs.gene_name.is_some() {
                            tx.gene_name = attrs.gene_name;
                        }
                        if fkind == FeatureKind::Cds {
                            tx.cdss.push(Segment { start, end, phase });
                        } else {
                            tx.exons.push(Segment {
                                start,
                                end,
                                phase: b'.',
                            });
                        }
                        if opts.keep_attrs && !attrs.extra.is_empty() {
                            if opts.gather_exon_attrs {
                                for (k, v) in attrs.extra {
                                    add_if_new_attr(&mut tx.attrs, k, v);
                                }
                            } else {
                                for (k, _) in attrs.extra {
                                    if k != b"exon_id" && k != b"exon_number" {
                                        return Err(ParseError::Fallback);
                                    }
                                }
                            }
                        }
                    }
                    FeatureKind::Other | FeatureKind::Skip => {}
                }
            }
            FileKind::Unknown => unreachable!(),
        }
    }

    if transcripts.is_empty() {
        return Err(ParseError::Fallback);
    }

    // Finalize every transcript matching GffObj::finalize() and GfList::finalize().
    let mut kept: Vec<Transcript<'a>> = Vec::with_capacity(transcripts.len());
    for mut tx in transcripts {
        if opts.keep_attrs {
            if let Some(pid) = tx.parent_id {
                if let Some(gm) = genes.get(pid) {
                    copy_parent_gene_attrs(&mut tx.attrs, &gm.attrs);
                }
            }
        }
        if tx.exons.is_empty() && tx.cdss.is_empty() {
            // Exonless transcript gets a single span exon matching gff.cpp line 2165.
            tx.exons.push(Segment {
                start: tx.start,
                end: tx.end,
                phase: b'.',
            });
        }
        tx.is_cds_only = tx.exons.is_empty() && !tx.cdss.is_empty();

        if !tx.cdss.is_empty() {
            sort_and_validate_cds(&mut tx.cdss, tx.strand)?;
            tx.cd_start = tx.cdss[0].start;
            tx.cd_end = tx.cdss[tx.cdss.len() - 1].end;
            let raw_phase = if tx.strand == b'-' {
                tx.cdss[tx.cdss.len() - 1].phase
            } else {
                tx.cdss[0].phase
            };
            tx.cd_phase = if raw_phase == b'1' || raw_phase == b'2' {
                raw_phase
            } else {
                b'0'
            };
            // Ensure all CDS segments are covered by exons.
            for c in &tx.cdss {
                tx.exons.push(Segment {
                    start: c.start,
                    end: c.end,
                    phase: b'.',
                });
            }
        }

        sort_and_merge_exons(&mut tx.exons);
        if tx.is_cds_only && tx.exons.len() != tx.cdss.len() {
            tx.is_cds_only = false;
        }
        if !tx.cdss.is_empty()
            && !check_cds_exon_compatible(&tx.exons, &tx.cdss, tx.cd_start, tx.cd_end)
        {
            // Non-intron-compatible CDS (isXCDS): fallback to upstream.
            return Err(ParseError::Fallback);
        }
        if tx.is_cds_only {
            // Preserve per-segment phases for CDS-only transcripts.
            let mut csegs = Vec::with_capacity(tx.cdss.len());
            tx.compute_cds_segs(&mut csegs);
            if csegs.len() == tx.exons.len() {
                for (ex, cs) in tx.exons.iter_mut().zip(csegs.iter()) {
                    ex.phase = cs.phase;
                }
            }
        }
        // Release cdss vector once validated as exon-compatible.
        tx.cdss.clear();
        tx.cdss.shrink_to_fit();

        tx.start = tx.exons[0].start;
        tx.end = tx.exons[tx.exons.len() - 1].end;
        let mut covlen = 0u32;
        for ex in &tx.exons {
            covlen = covlen.saturating_add(ex.end - ex.start + 1);
        }
        tx.covlen = covlen;

        // Check maxintron and minLen filters matching gff_utils.cpp.
        if opts.min_len > 0 && tx.covlen < opts.min_len {
            continue;
        }
        let mut intron_ok = true;
        for w in tx.exons.windows(2) {
            let ilen = (w[1].start as i64) - (w[0].end as i64) - 1;
            if ilen > opts.max_intron as i64 {
                intron_ok = false;
                break;
            }
        }
        if !intron_ok {
            continue;
        }

        kept.push(tx);
    }

    // Sort transcripts identically to gffread:
    // - By default: (gseq_id, start, level, end, id) matching gfo_cmpRefByID + GenomicSeqData::rnas
    // - With --sort-alpha: (gseq_name, start, level, end, id) matching gfo_cmpByLoc
    if opts.sort_alpha {
        kept.sort_unstable_by(|a, b| {
            let cmp = gseqs[a.gseq_id as usize].cmp(gseqs[b.gseq_id as usize]);
            if cmp != Ordering::Equal {
                return cmp;
            }
            a.start
                .cmp(&b.start)
                .then_with(|| a.level.cmp(&b.level))
                .then_with(|| a.end.cmp(&b.end))
                .then_with(|| a.id.cmp(b.id))
        });
    } else {
        kept.sort_unstable_by(|a, b| {
            a.gseq_id
                .cmp(&b.gseq_id)
                .then_with(|| a.start.cmp(&b.start))
                .then_with(|| a.level.cmp(&b.level))
                .then_with(|| a.end.cmp(&b.end))
                .then_with(|| a.id.cmp(b.id))
        });
    }

    Ok(ParsedAnnotation {
        gseqs,
        transcripts: kept,
        is_gtf: file_kind == FileKind::Gtf,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_gff3_and_sort_order() {
        let gff = b"##gff-version 3\n\
chrA\tSim\tgene\t200\t500\t.\t-\t.\tID=G2;gene=GEN2\n\
chrA\tSim\tmRNA\t200\t500\t.\t-\t.\tID=T2;Parent=G2\n\
chrA\tSim\texon\t200\t300\t.\t-\t.\tParent=T2\n\
chrA\tSim\texon\t400\t500\t.\t-\t.\tParent=T2\n\
chrA\tSim\tCDS\t220\t300\t.\t-\t0\tParent=T2\n\
chrA\tSim\tCDS\t400\t480\t.\t-\t0\tParent=T2\n\
chrA\tSim\tgene\t10\t100\t.\t+\t.\tID=G1\n\
chrA\tSim\tmRNA\t10\t100\t.\t+\t.\tID=T1;Parent=G1\n\
chrA\tSim\texon\t10\t100\t.\t+\t.\tParent=T1\n";

        let parsed = parse_gff(
            gff,
            ParseOptions {
                keep_attrs: false,
                gather_exon_attrs: true,
                sort_alpha: false,
                require_dot_score: true,
                max_intron: 999_000_000,
                min_len: 0,
            },
        )
        .unwrap();
        assert_eq!(parsed.transcripts.len(), 2);
        assert_eq!(parsed.transcripts[0].id, b"T1");
        assert_eq!(parsed.transcripts[1].id, b"T2");
        assert_eq!(parsed.transcripts[1].gene_name, Some(b"GEN2".as_slice()));
        assert_eq!(parsed.transcripts[1].cd_start, 220);
        assert_eq!(parsed.transcripts[1].cd_end, 480);
    }

    #[test]
    fn test_parse_gtf_without_transcript_lines() {
        let gtf = b"chr1\tSim\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\tSim\tCDS\t110\t190\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";\n";
        let parsed = parse_gff(
            gtf,
            ParseOptions {
                keep_attrs: false,
                gather_exon_attrs: true,
                sort_alpha: false,
                require_dot_score: true,
                max_intron: 999_000_000,
                min_len: 0,
            },
        )
        .unwrap();
        assert!(parsed.is_gtf);
        assert_eq!(parsed.transcripts.len(), 1);
        let t = &parsed.transcripts[0];
        assert_eq!(t.id, b"T1");
        assert_eq!(t.gene_id, Some(b"G1".as_slice()));
        assert_eq!(t.cd_start, 110);
        assert_eq!(t.cd_end, 190);
    }
}
