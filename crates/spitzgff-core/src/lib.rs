//! SpitzGFF Rust acceleration core (C-ABI FFI entrypoint into gffread v0.12.9).

pub mod codon;
pub mod extract;
pub mod fasta;
pub mod format;
pub mod gff;

use std::ffi::CStr;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::os::raw::{c_char, c_int};
use std::path::{Path, PathBuf};

use memmap2::Mmap;

use crate::extract::{run_fasta_extraction, validate_fasta_bounds, ExtractOptions};
use crate::fasta::MmapFasta;
use crate::format::{parse_table_format, write_main_output, OutputFormat, TableCol};
use crate::gff::{parse_gff, ParseOptions};

/// Sentinel return code instructing C++ main() to execute unmodified upstream gffread.
pub const FALLBACK_SENTINEL: c_int = -2;

const WRITER_BUF_SIZE: usize = 256 * 1024;

#[derive(Debug)]
struct CliConfig {
    input_path: PathBuf,
    genome_path: Option<PathBuf>,
    out_main: Option<String>,
    out_w: Option<String>,
    out_x: Option<String>,
    out_y: Option<String>,
    out_u: Option<String>,
    fmt: OutputFormat,
    full_attrs: bool,
    table_cols: Vec<TableCol>,
    write_exon_segs: bool,
    star_stop: bool,
    wfa_nocds: bool,
    w_padding: u32,
    sort_alpha: bool,
    track_override: Option<Vec<u8>>,
    max_intron: i32,
    min_len: u32,
}

enum OutSink {
    File(BufWriter<File>),
    Stdout(BufWriter<io::Stdout>),
}

impl OutSink {
    fn open(spec: &str) -> io::Result<Self> {
        if spec == "-" {
            Ok(OutSink::Stdout(BufWriter::with_capacity(
                WRITER_BUF_SIZE,
                io::stdout(),
            )))
        } else {
            let f = File::create(spec)?;
            Ok(OutSink::File(BufWriter::with_capacity(WRITER_BUF_SIZE, f)))
        }
    }
}

impl Write for OutSink {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            OutSink::File(w) => w.write(buf),
            OutSink::Stdout(w) => w.write(buf),
        }
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            OutSink::File(w) => w.write_all(buf),
            OutSink::Stdout(w) => w.write_all(buf),
        }
    }

    #[inline]
    fn flush(&mut self) -> io::Result<()> {
        match self {
            OutSink::File(w) => w.flush(),
            OutSink::Stdout(w) => w.flush(),
        }
    }
}

fn is_bed_or_tlf_path(path: &Path) -> bool {
    let ext = match path.extension().and_then(|e| e.to_str()) {
        Some(e) => e.to_ascii_lowercase(),
        None => return false,
    };
    ext == "bed" || ext == "tlf"
}

fn parse_cli(args: &[&str]) -> Result<CliConfig, ()> {
    if args.len() < 2 {
        return Err(());
    }

    let mut genome_path: Option<PathBuf> = None;
    let mut out_main: Option<String> = None;
    let mut out_w: Option<String> = None;
    let mut out_x: Option<String> = None;
    let mut out_y: Option<String> = None;
    let mut out_u: Option<String> = None;
    let mut fmt_gtf = false;
    let mut fmt_bed = false;
    let mut table_spec: Option<String> = None;
    let mut full_attrs = false;
    let mut write_exon_segs = false;
    let mut star_stop = false;
    let mut wfa_nocds = false;
    let mut w_padding: Option<u32> = None;
    let mut sort_alpha = false;
    let mut track_override: Option<Vec<u8>> = None;
    let mut max_intron: i32 = 999_000_000;
    let mut min_len: u32 = 0;
    let mut positional: Vec<&str> = Vec::new();

    let mut i = 1usize;
    let mut end_of_opts = false;

    while i < args.len() {
        let arg = args[i];
        if end_of_opts || !arg.starts_with('-') || arg == "-" {
            positional.push(arg);
            i += 1;
            continue;
        }
        if arg == "--" {
            end_of_opts = true;
            i += 1;
            continue;
        }
        if let Some(long) = arg.strip_prefix("--") {
            let (name, eq_val) = match long.split_once('=') {
                Some((n, v)) => (n, Some(v)),
                None => (long, None),
            };
            match name {
                "gtf" if eq_val.is_none() => fmt_gtf = true,
                "bed" if eq_val.is_none() => fmt_bed = true,
                "sort-alpha" if eq_val.is_none() => sort_alpha = true,
                "w-nocds" if eq_val.is_none() => wfa_nocds = true,
                "w-add" => {
                    let v = match eq_val {
                        Some(v) => v,
                        None => {
                            i += 1;
                            if i >= args.len() {
                                return Err(());
                            }
                            args[i]
                        }
                    };
                    let n = v.parse::<u32>().map_err(|_| ())?;
                    w_padding = Some(n);
                }
                "table" => {
                    let v = match eq_val {
                        Some(v) => v,
                        None => {
                            i += 1;
                            if i >= args.len() {
                                return Err(());
                            }
                            args[i]
                        }
                    };
                    table_spec = Some(v.to_string());
                }
                // Any other long option (e.g. --version, --merge, --keep-genes, --tlf, --stream,
                // --in-bed, --no-pseudo, --ids, --attrs, etc.) falls back to upstream gffread.
                _ => return Err(()),
            }
            i += 1;
            continue;
        }

        // Short option(s), possibly clustered (e.g. -TW, -gref.fa).
        let bytes = arg.as_bytes();
        let mut j = 1usize;
        while j < bytes.len() {
            let ch = bytes[j] as char;
            match ch {
                'T' => {
                    fmt_gtf = true;
                    j += 1;
                }
                'F' => {
                    full_attrs = true;
                    j += 1;
                }
                'W' => {
                    write_exon_segs = true;
                    j += 1;
                }
                'S' => {
                    star_stop = true;
                    j += 1;
                }
                'g' | 'w' | 'x' | 'y' | 'u' | 'o' | 't' | 'i' | 'l' => {
                    let val = if j + 1 < bytes.len() {
                        &arg[j + 1..]
                    } else {
                        i += 1;
                        if i >= args.len() {
                            return Err(());
                        }
                        args[i]
                    };
                    if val.is_empty() {
                        return Err(());
                    }
                    match ch {
                        'g' => genome_path = Some(PathBuf::from(val)),
                        'w' => out_w = Some(val.to_string()),
                        'x' => out_x = Some(val.to_string()),
                        'y' => out_y = Some(val.to_string()),
                        'u' => out_u = Some(val.to_string()),
                        'o' => out_main = Some(val.to_string()),
                        't' => track_override = Some(val.as_bytes().to_vec()),
                        'i' => {
                            let parsed = val.parse::<i32>().map_err(|_| ())?;
                            if parsed < 0 {
                                return Err(());
                            }
                            max_intron = parsed;
                        }
                        'l' => {
                            min_len = val.parse::<u32>().map_err(|_| ())?;
                        }
                        _ => unreachable!(),
                    }
                    break;
                }
                // All complex / validation / clustering / verbose flags (-M, -K, -Q, -Y, -V, -H,
                // -B, -J, -N, -P, -U, -C, -E, -v, -O, -D, -Z, -L, -G, -A, -r, -R, -s, -m, -j, -d, -h)
                // cleanly return Err(()) -> -2 to execute unmodified upstream gffread.
                _ => return Err(()),
            }
        }
        i += 1;
    }

    // Must have exactly 1 regular non-stdin GFF3/GTF input file.
    if positional.len() != 1 || positional[0] == "-" {
        return Err(());
    }
    let input_path = PathBuf::from(positional[0]);
    if is_bed_or_tlf_path(&input_path) {
        return Err(());
    }

    // Check mutually exclusive or invalid option combinations -> let upstream report exact error.
    let fmt_count = (fmt_gtf as u8) + (fmt_bed as u8) + (table_spec.is_some() as u8);
    if fmt_count > 1 && !(table_spec.is_some() && !fmt_gtf && !fmt_bed) {
        return Err(());
    }
    if (out_w.is_some() || out_x.is_some() || out_y.is_some() || out_u.is_some())
        && genome_path.is_none()
    {
        return Err(());
    }
    if w_padding.is_some() && out_w.is_none() && out_u.is_none() {
        return Err(());
    }

    // Avoid multiple outputs colliding on stdout "-".
    let stdout_count = [
        out_main.as_deref(),
        out_w.as_deref(),
        out_x.as_deref(),
        out_y.as_deref(),
        out_u.as_deref(),
    ]
    .iter()
    .filter(|&&p| p == Some("-"))
    .count();
    if stdout_count > 1 {
        return Err(());
    }

    let table_cols = match table_spec {
        Some(ref spec) => parse_table_format(spec)?,
        None => Vec::new(),
    };

    let fmt = if !table_cols.is_empty() {
        OutputFormat::Table
    } else if fmt_bed {
        OutputFormat::Bed
    } else if fmt_gtf {
        OutputFormat::Gtf
    } else {
        OutputFormat::Gff3
    };

    // If no output file was explicitly specified at all, main output goes to stdout.
    if out_main.is_none()
        && out_w.is_none()
        && out_x.is_none()
        && out_y.is_none()
        && out_u.is_none()
    {
        out_main = Some("-".to_string());
    }

    Ok(CliConfig {
        input_path,
        genome_path,
        out_main,
        out_w,
        out_x,
        out_y,
        out_u,
        fmt,
        full_attrs,
        table_cols,
        write_exon_segs,
        star_stop,
        wfa_nocds,
        w_padding: w_padding.unwrap_or(0),
        sort_alpha,
        track_override,
        max_intron,
        min_len,
    })
}

fn run_fast_path(cfg: &CliConfig, raw_argv: &[&[u8]]) -> Result<(), ()> {
    // 1. Validate input annotation file is a non-empty regular file and mmap it.
    let meta = std::fs::metadata(&cfg.input_path).map_err(|_| ())?;
    if !meta.is_file() || meta.len() == 0 {
        return Err(());
    }
    let gff_file = File::open(&cfg.input_path).map_err(|_| ())?;
    // Safety: read-only mmap of the input annotation file.
    let gff_mmap = unsafe { Mmap::map(&gff_file) }.map_err(|_| ())?;

    // 2. If FASTA extraction is requested, open and validate the reference FASTA before parsing.
    let need_fasta =
        cfg.out_w.is_some() || cfg.out_x.is_some() || cfg.out_y.is_some() || cfg.out_u.is_some();
    let fasta = if need_fasta {
        let gp = cfg.genome_path.as_ref().ok_or(())?;
        Some(MmapFasta::open(gp)?)
    } else {
        None
    };

    // Only request attribute storage when -F is passed or --table references custom attributes.
    let table_needs_attrs = cfg
        .table_cols
        .iter()
        .any(|c| matches!(c, TableCol::Attr(_)));
    let keep_attrs = cfg.full_attrs || table_needs_attrs;
    let gather_exon_attrs = !cfg.full_attrs;
    let require_dot_score = cfg.out_main.is_some()
        && matches!(cfg.fmt, OutputFormat::Gff3 | OutputFormat::Gtf);

    let ann = parse_gff(
        &gff_mmap[..],
        ParseOptions {
            keep_attrs,
            gather_exon_attrs,
            sort_alpha: cfg.sort_alpha,
            require_dot_score,
            max_intron: cfg.max_intron,
            min_len: cfg.min_len,
        },
    )
    .map_err(|_| ())?;

    // If --table queries custom attributes on GTF input (which keeps quotes in GffObj::attrs),
    // fall back to upstream for exact quote preservation.
    if ann.is_gtf && table_needs_attrs {
        return Err(());
    }

    // 4. Validate FASTA contig bounds BEFORE opening/truncating any output files.
    if let Some(ref fa) = fasta {
        validate_fasta_bounds(&ann, fa)?;
    }

    // 5. Execute FASTA extraction (-w, -x, -y, -u) if requested.
    if let Some(ref fa) = fasta {
        let mut w_sink = match cfg.out_w.as_deref() {
            Some(p) => Some(OutSink::open(p).map_err(|_| ())?),
            None => None,
        };
        let mut x_sink = match cfg.out_x.as_deref() {
            Some(p) => Some(OutSink::open(p).map_err(|_| ())?),
            None => None,
        };
        let mut y_sink = match cfg.out_y.as_deref() {
            Some(p) => Some(OutSink::open(p).map_err(|_| ())?),
            None => None,
        };
        let mut u_sink = match cfg.out_u.as_deref() {
            Some(p) => Some(OutSink::open(p).map_err(|_| ())?),
            None => None,
        };

        let ext_opts = ExtractOptions {
            want_w: cfg.out_w.is_some(),
            want_x: cfg.out_x.is_some(),
            want_y: cfg.out_y.is_some(),
            want_u: cfg.out_u.is_some(),
            write_exon_segs: cfg.write_exon_segs,
            star_stop: cfg.star_stop,
            wfa_nocds: cfg.wfa_nocds,
            w_padding: cfg.w_padding,
            table_cols: cfg.table_cols.clone(),
            track_override: cfg.track_override.clone(),
        };

        run_fasta_extraction(
            &ann,
            fa,
            &ext_opts,
            w_sink.as_mut(),
            x_sink.as_mut(),
            y_sink.as_mut(),
            u_sink.as_mut(),
        )
        .map_err(|_| ())?;

        if let Some(mut s) = w_sink {
            s.flush().map_err(|_| ())?;
        }
        if let Some(mut s) = x_sink {
            s.flush().map_err(|_| ())?;
        }
        if let Some(mut s) = y_sink {
            s.flush().map_err(|_| ())?;
        }
        if let Some(mut s) = u_sink {
            s.flush().map_err(|_| ())?;
        }
    }

    // 6. Write main annotation output (-T, --bed, --table, or GFF3) if requested.
    if let Some(ref main_path) = cfg.out_main {
        let mut main_sink = OutSink::open(main_path).map_err(|_| ())?;
        write_main_output(
            &ann,
            cfg.fmt,
            cfg.track_override.as_deref(),
            &cfg.table_cols,
            raw_argv,
            &mut main_sink,
        )
        .map_err(|_| ())?;
        main_sink.flush().map_err(|_| ())?;
    }

    Ok(())
}

/// C-ABI entrypoint called from gffread.cpp main().
/// Returns:
/// - `0` on successful Rust fast-path execution
/// - `-2` (FALLBACK_SENTINEL) to delegate to unmodified upstream gffread C++
#[no_mangle]
pub unsafe extern "C" fn spitzgff_try_dispatch(argc: c_int, argv: *const *const c_char) -> c_int {
    if argc <= 1 || argv.is_null() {
        return FALLBACK_SENTINEL;
    }

    let trace = std::env::var_os("SPITZGFF_TRACE")
        .map(|v| !v.is_empty() && v != "0")
        .unwrap_or(false);

    let mut raw_bytes: Vec<&[u8]> = Vec::with_capacity(argc as usize);
    let mut str_args: Vec<&str> = Vec::with_capacity(argc as usize);
    for idx in 0..(argc as usize) {
        let ptr = *argv.add(idx);
        if ptr.is_null() {
            return FALLBACK_SENTINEL;
        }
        let cstr = CStr::from_ptr(ptr);
        raw_bytes.push(cstr.to_bytes());
        match cstr.to_str() {
            Ok(s) => str_args.push(s),
            Err(_) => return FALLBACK_SENTINEL,
        }
    }

    let cfg = match parse_cli(&str_args) {
        Ok(c) => c,
        Err(()) => {
            if trace {
                eprintln!("[spitzgff] dispatch=upstream-fallback (cli)");
            }
            return FALLBACK_SENTINEL;
        }
    };

    match run_fast_path(&cfg, &raw_bytes) {
        Ok(()) => {
            if trace {
                eprintln!("[spitzgff] dispatch=rust-fastpath");
            }
            0
        }
        Err(()) => {
            if trace {
                eprintln!("[spitzgff] dispatch=upstream-fallback (data)");
            }
            FALLBACK_SENTINEL
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cli_accepts_fast_paths_and_rejects_complex_flags() {
        assert!(parse_cli(&["spitzgff", "-g", "ref.fa", "-w", "ex.fa", "in.gff3"]).is_ok());
        assert!(parse_cli(&["spitzgff", "-g", "ref.fa", "-w", "ex.fa", "-x", "cds.fa", "-y", "aa.fa", "in.gff3"]).is_ok());
        assert!(parse_cli(&["spitzgff", "-T", "in.gff3"]).is_ok());
        assert!(parse_cli(&["spitzgff", "--bed", "-o", "out.bed", "in.gtf"]).is_ok());
        assert!(parse_cli(&["spitzgff", "-F", "-T", "in.gff3"]).is_ok());
        assert!(parse_cli(&["spitzgff", "--table", "@id,@chr,@start,@end", "in.gff3"]).is_ok());

        // Complex / merge / validation / diagnostic flags must fall back (-2).
        assert!(parse_cli(&["spitzgff", "-M", "-K", "in.gff3"]).is_err());
        assert!(parse_cli(&["spitzgff", "--merge", "in.gff3"]).is_err());
        assert!(parse_cli(&["spitzgff", "-V", "-g", "ref.fa", "in.gff3"]).is_err());
        assert!(parse_cli(&["spitzgff", "-J", "-g", "ref.fa", "in.gff3"]).is_err());
        assert!(parse_cli(&["spitzgff", "-U", "in.gff3"]).is_err());
        assert!(parse_cli(&["spitzgff", "-C", "in.gff3"]).is_err());
        assert!(parse_cli(&["spitzgff", "-E", "in.gff3"]).is_err());
        assert!(parse_cli(&["spitzgff", "--version"]).is_err());
        assert!(parse_cli(&["spitzgff", "-T", "-"]).is_err());
    }

    #[test]
    fn test_end_to_end_extract_and_gtf() {
        let dir = std::env::temp_dir().join(format!("spitzgff_unit_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        // Forward gene (ATG TTC TAA -> MF) + reverse gene (TTA GAA CAT -> revcomp ATG TTC TAA -> MF).
        // Pos 1..15:  AAA ATG TTC TAA GGG (exon 1..15, CDS 4..12 -> ATGTTCTAA)
        // Pos 21..35: CCC TTA GAA CAT TTT (exon 21..35, CDS 24..32 -> revcomp(TTAGAACAT)=ATGTTCTAA)
        let fa_path = dir.join("ref.fa");
        let seq = "AAAATGTTCTAAGGGAAAAACCCTTAGAACATTTT";
        std::fs::write(&fa_path, format!(">chr1\n{}\n", seq)).unwrap();

        let gff_path = dir.join("ann.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
chr1\tSim\tgene\t1\t15\t.\t+\t.\tID=G1\n\
chr1\tSim\tmRNA\t1\t15\t.\t+\t.\tID=T1;Parent=G1\n\
chr1\tSim\texon\t1\t15\t.\t+\t.\tParent=T1\n\
chr1\tSim\tCDS\t4\t12\t.\t+\t0\tParent=T1\n\
chr1\tSim\tgene\t21\t35\t.\t-\t.\tID=G2\n\
chr1\tSim\tmRNA\t21\t35\t.\t-\t.\tID=T2;Parent=G2\n\
chr1\tSim\texon\t21\t35\t.\t-\t.\tParent=T2\n\
chr1\tSim\tCDS\t24\t32\t.\t-\t0\tParent=T2\n",
        )
        .unwrap();

        let w_out = dir.join("ex.fa");
        let x_out = dir.join("cds.fa");
        let y_out = dir.join("aa.fa");
        let gtf_out = dir.join("out.gtf");

        let cfg = parse_cli(&[
            "spitzgff",
            "-g",
            fa_path.to_str().unwrap(),
            "-w",
            w_out.to_str().unwrap(),
            "-x",
            x_out.to_str().unwrap(),
            "-y",
            y_out.to_str().unwrap(),
            "-T",
            "-o",
            gtf_out.to_str().unwrap(),
            gff_path.to_str().unwrap(),
        ])
        .unwrap();
        run_fast_path(&cfg, &[b"spitzgff"]).unwrap();

        assert_eq!(
            std::fs::read_to_string(&x_out).unwrap(),
            ">T1\nATGTTCTAA\n>T2\nATGTTCTAA\n"
        );
        assert_eq!(
            std::fs::read_to_string(&y_out).unwrap(),
            ">T1\nMF\n>T2\nMF\n"
        );
        assert_eq!(
            std::fs::read_to_string(&w_out).unwrap(),
            ">T1 CDS=4-12\nAAAATGTTCTAAGGG\n>T2 CDS=4-12\nAAAATGTTCTAAGGG\n"
        );
        assert!(std::fs::read_to_string(&gtf_out)
            .unwrap()
            .contains("transcript_id \"T1\"; gene_id \"G1\"\n"));

        let _ = std::fs::remove_dir_all(&dir);
    }
}
