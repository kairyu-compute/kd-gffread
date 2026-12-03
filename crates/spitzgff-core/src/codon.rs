//! Nucleotide complement LUT and 15-bit packed codon translation table
//! matching upstream gclib (gdna.cpp and codons.cpp) byte-for-byte.

const IUPAC_DEFS: &[u8] = b"AaCcTtGgUuMmRrWwSsYyKkVvHhDdBbNnXx-*";
const IUPAC_COMP: &[u8] = b"TtGgAaCcAaKkYyWwSsRrMmBbDdHhVvNnXx-*";

const fn build_comp_table() -> [u8; 256] {
    let mut tbl = [b'N'; 256];
    tbl[0] = 0;
    let mut i = 0;
    while i < IUPAC_DEFS.len() {
        tbl[IUPAC_DEFS[i] as usize] = IUPAC_COMP[i];
        i += 1;
    }
    tbl
}

pub static NT_COMP_LUT: [u8; 256] = build_comp_table();

#[inline(always)]
pub fn nt_complement(b: u8) -> u8 {
    NT_COMP_LUT[b as usize]
}

/// Reverse-complement a byte slice in place using the exact gclib IUPAC table.
#[inline]
pub fn revcomp_in_place(seq: &mut [u8]) {
    let len = seq.len();
    if len == 0 {
        return;
    }
    let mut l = 0usize;
    let mut r = len - 1;
    while l < r {
        let a = NT_COMP_LUT[seq[l] as usize];
        let b = NT_COMP_LUT[seq[r] as usize];
        seq[l] = b;
        seq[r] = a;
        l += 1;
        r -= 1;
    }
    if l == r {
        seq[l] = NT_COMP_LUT[seq[l] as usize];
    }
}

// Build clean verified array of 4-byte records directly matching gclib/codons.cpp.
const CODON_RECORDS: &[[u8; 4]] = &[
    *b"AAAK", *b"AACN", *b"AAGK", *b"AARK", *b"AATN", *b"AAYN",
    *b"ACAT", *b"ACBT", *b"ACCT", *b"ACDT", *b"ACGT", *b"ACHT",
    *b"ACKT", *b"ACMT", *b"ACNT", *b"ACRT", *b"ACST", *b"ACTT",
    *b"ACVT", *b"ACWT", *b"ACYT", *b"AGAR", *b"AGCS", *b"AGGR",
    *b"AGRR", *b"AGTS", *b"AGYS", *b"ATAI", *b"ATCI", *b"ATGM",
    *b"ATHI", *b"ATMI", *b"ATTI", *b"ATWI", *b"ATYI",
    *b"CAAQ", *b"CACH", *b"CAGQ", *b"CARQ", *b"CATH", *b"CAYH",
    *b"CCAP", *b"CCBP", *b"CCCP", *b"CCDP", *b"CCGP", *b"CCHP",
    *b"CCKP", *b"CCMP", *b"CCNP", *b"CCRP", *b"CCSP", *b"CCTP",
    *b"CCVP", *b"CCWP", *b"CCYP", *b"CGAR", *b"CGBR", *b"CGCR",
    *b"CGDR", *b"CGGR", *b"CGHR", *b"CGKR", *b"CGMR", *b"CGNR",
    *b"CGRR", *b"CGSR", *b"CGTR", *b"CGVR", *b"CGWR", *b"CGYR",
    *b"CTAL", *b"CTBL", *b"CTCL", *b"CTDL", *b"CTGL", *b"CTHL",
    *b"CTKL", *b"CTML", *b"CTNL", *b"CTRL", *b"CTSL", *b"CTTL",
    *b"CTVL", *b"CTWL", *b"CTYL",
    *b"GAAE", *b"GACD", *b"GAGE", *b"GARE", *b"GATD", *b"GAYD",
    *b"GCAA", *b"GCBA", *b"GCCA", *b"GCDA", *b"GCGA", *b"GCHA",
    *b"GCKA", *b"GCMA", *b"GCNA", *b"GCRA", *b"GCSA", *b"GCTA",
    *b"GCVA", *b"GCWA", *b"GCYA", *b"GGAG", *b"GGBG", *b"GGCG",
    *b"GGDG", *b"GGGG", *b"GGHG", *b"GGKG", *b"GGMG", *b"GGNG",
    *b"GGRG", *b"GGSG", *b"GGTG", *b"GGVG", *b"GGWG", *b"GGYG",
    *b"GTAV", *b"GTBV", *b"GTCV", *b"GTDV", *b"GTGV", *b"GTHV",
    *b"GTKV", *b"GTMV", *b"GTNV", *b"GTRV", *b"GTSV", *b"GTTV",
    *b"GTVV", *b"GTWV", *b"GTYV",
    *b"MGAR", *b"MGGR", *b"MGRR",
    *b"NNNX", *b"RAYB", *b"SARZ",
    *b"TAA.", *b"TACY", *b"TAG.", *b"TAR.", *b"TATY", *b"TAYY",
    *b"TCAS", *b"TCBS", *b"TCCS", *b"TCDS", *b"TCGS", *b"TCHS",
    *b"TCKS", *b"TCMS", *b"TCNS", *b"TCRS", *b"TCSS", *b"TCTS",
    *b"TCVS", *b"TCWS", *b"TCYS", *b"TGA.", *b"TGCC", *b"TGGW",
    *b"TGTC", *b"TGYC", *b"TRA.",
    *b"TTAL", *b"TTCF", *b"TTGL", *b"TTRL", *b"TTTF", *b"TTYF",
    *b"XXXX", *b"YTAL", *b"YTGL", *b"YTRL",
];

#[inline(always)]
const fn pack_codon_upper(b1: u8, b2: u8, b3: u8) -> usize {
    let x1 = b1.wrapping_sub(b'A') as usize;
    let x2 = b2.wrapping_sub(b'A') as usize;
    let x3 = b3.wrapping_sub(b'A') as usize;
    (x1 & 0x1F) | ((x2 & 0x1F) << 5) | ((x3 & 0x1F) << 10)
}

const fn build_codon_table() -> [u8; 32768] {
    let mut tbl = [b'X'; 32768];
    let mut i = 0;
    while i < CODON_RECORDS.len() {
        let r = CODON_RECORDS[i];
        let idx = pack_codon_upper(r[0], r[1], r[2]);
        tbl[idx] = r[3];
        i += 1;
    }
    tbl
}

pub static CODON_TABLE: [u8; 32768] = build_codon_table();

#[inline(always)]
pub fn translate_codon(n1: u8, n2: u8, n3: u8) -> u8 {
    let b1 = n1.to_ascii_uppercase().wrapping_sub(b'A');
    let b2 = n2.to_ascii_uppercase().wrapping_sub(b'A');
    let b3 = n3.to_ascii_uppercase().wrapping_sub(b'A');
    if b1 < 26 && b2 < 26 && b3 < 26 {
        let idx = (b1 as usize) | ((b2 as usize) << 5) | ((b3 as usize) << 10);
        CODON_TABLE[idx]
    } else {
        b'X'
    }
}

/// Translate spliced CDS DNA into amino acids, matching gffread -y semantics:
/// - Translates complete 3-nt triplets using gclib's codonTable.
/// - Strips a single terminal stop codon ('.') at the end of the protein.
/// - Converts remaining internal stops from '.' to '*' when star_stop (-S) is true.
pub fn translate_cds_into(dna: &[u8], star_stop: bool, out: &mut Vec<u8>) {
    out.clear();
    let n_codons = dna.len() / 3;
    if n_codons == 0 {
        return;
    }
    out.reserve(n_codons);
    let mut i = 0usize;
    let end = n_codons * 3;
    while i < end {
        out.push(translate_codon(dna[i], dna[i + 1], dna[i + 2]));
        i += 3;
    }
    // Match gff_utils.cpp lines 649-658 and line 765:
    // A single terminal stop codon is stripped; internal stops remain.
    if out.last() == Some(&b'.') {
        out.pop();
    }
    if star_stop {
        for b in out.iter_mut() {
            if *b == b'.' {
                *b = b'*';
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_revcomp_iupac() {
        let mut s = b"ATGCRYSWKMBDHVNacgt".to_vec();
        revcomp_in_place(&mut s);
        assert_eq!(&s, b"acgtNBDHVKMWSRYGCAT");
    }

    #[test]
    fn test_translate_standard_and_stop() {
        let mut aa = Vec::new();
        translate_cds_into(b"ATGTTCTAA", false, &mut aa);
        assert_eq!(&aa, b"MF");

        // Internal stop + trailing stop: only trailing stop stripped.
        translate_cds_into(b"ATGTAATTCTAG", false, &mut aa);
        assert_eq!(&aa, b"M.F");

        // With -S (star_stop), internal stop becomes '*'.
        translate_cds_into(b"ATGTAATTCTAG", true, &mut aa);
        assert_eq!(&aa, b"M*F");

        // Single stop codon -> empty (skipped in -y).
        translate_cds_into(b"TAA", false, &mut aa);
        assert!(aa.is_empty());

        // Degenerate IUPAC codons matching gclib/codons.cpp.
        assert_eq!(translate_codon(b'A', b'A', b'R'), b'K');
        assert_eq!(translate_codon(b'G', b'C', b'N'), b'A');
        assert_eq!(translate_codon(b'Y', b'T', b'A'), b'L');
        assert_eq!(translate_codon(b'T', b'A', b'R'), b'.');
    }
}
