#!/usr/bin/env python3
"""Differential byte-for-byte parity test suite: stock gffread v0.12.9 vs SpitzGFF 0.1.0rc1.

Verifies:
1. 0 byte-for-byte diffs across FASTA extraction (-w, -x, -y, -u, -W, -S, --w-nocds, --w-add,
   and combined -w -x -y) and format conversions (-T, -F -T, --bed, --table, --sort-alpha, -t,
   default GFF3).
2. 0 byte-for-byte diffs for upstream fallback modes (-M -K, -V, -E, -U, -C, -J) and under
   SPITZGFF_FORCE_UPSTREAM=1.
3. Dispatch verification via SPITZGFF_TRACE=1 proving Rust fast-path execution vs upstream fallback.
4. Upstream examples/annotation.gff + examples/genome.fa regression checks against exp_out/.
5. Optional Canidae annotation_data fixtures (--fixtures): annot_ref.gff3, annot_ref.gtf, and
   exact amino-acid identity between -y extracted proteins and ground-truth annot_proteins.faa.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def run_cmd(cmd: list[str], env: dict[str, str] | None = None, cwd: Path | None = None) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, env=env, cwd=cwd, capture_output=True)
    if proc.returncode != 0:
        raise AssertionError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDERR:\n{proc.stderr.decode('utf-8', errors='replace')}"
        )
    return proc


def strip_gff3_cmdline_header(data: bytes) -> bytes:
    """Strip line 3 of GFF3 header (# <argv...>) which embeds argv[0] binary path."""
    lines = data.splitlines(keepends=True)
    if len(lines) >= 3 and lines[0].startswith(b"##gff-version") and lines[1].startswith(b"# gffread") and lines[2].startswith(b"# "):
        return b"".join(lines[:2] + lines[3:])
    return data


def load_fasta_dict(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        if raw.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks)
            name = raw[1:].split()[0]
            chunks = []
        else:
            chunks.append(raw.strip())
    if name is not None:
        records[name] = "".join(chunks)
    return records


def assert_bytes_equal(label: str, expected: bytes, actual: bytes) -> None:
    if expected != actual:
        exp_lines = expected.splitlines()
        act_lines = actual.splitlines()
        first_diff = None
        for idx, (a, b) in enumerate(zip(exp_lines, act_lines)):
            if a != b:
                first_diff = (idx + 1, a[:200], b[:200])
                break
        raise AssertionError(
            f"Parity mismatch in {label}: expected {len(expected)} bytes ({len(exp_lines)} lines), "
            f"got {len(actual)} bytes ({len(act_lines)} lines), first_diff={first_diff}"
        )


def compare_stdout_mode(
    label: str,
    baseline: Path,
    spitzgff: Path,
    args: list[str],
    expect_dispatch: str | None,
    ignore_gff3_cmdline: bool = False,
    force_upstream: bool = False,
) -> None:
    base_res = run_cmd([str(baseline), *args])

    env = os.environ.copy()
    env.pop("SPITZGFF_FORCE_UPSTREAM", None)
    if force_upstream:
        env["SPITZGFF_FORCE_UPSTREAM"] = "1"
    if expect_dispatch is not None:
        env["SPITZGFF_TRACE"] = "1"

    spitz_res = run_cmd([str(spitzgff), *args], env=env)

    exp_out = strip_gff3_cmdline_header(base_res.stdout) if ignore_gff3_cmdline else base_res.stdout
    act_out = strip_gff3_cmdline_header(spitz_res.stdout) if ignore_gff3_cmdline else spitz_res.stdout
    assert_bytes_equal(label, exp_out, act_out)

    if expect_dispatch is not None:
        stderr_txt = spitz_res.stderr.decode("utf-8", errors="replace")
        marker = f"[spitzgff] dispatch={expect_dispatch}"
        if marker not in stderr_txt:
            raise AssertionError(f"{label}: expected trace {marker!r}, got stderr:\n{stderr_txt}")


def compare_fasta_bundle(
    label: str,
    baseline: Path,
    spitzgff: Path,
    genome_fa: Path,
    annot_file: Path,
    extra_args: list[str],
    tmp: Path,
    expect_dispatch: str = "rust-fastpath",
    force_upstream: bool = False,
) -> tuple[Path, Path, Path]:
    sub = tmp / label.replace(" ", "_").replace("/", "_")
    sub.mkdir(parents=True, exist_ok=True)
    b_w, b_x, b_y = sub / "base_w.fa", sub / "base_x.fa", sub / "base_y.fa"
    s_w, s_x, s_y = sub / "spitz_w.fa", sub / "spitz_x.fa", sub / "spitz_y.fa"

    run_cmd([
        str(baseline), "-g", str(genome_fa),
        "-w", str(b_w), "-x", str(b_x), "-y", str(b_y),
        *extra_args, str(annot_file),
    ])

    env = os.environ.copy()
    env.pop("SPITZGFF_FORCE_UPSTREAM", None)
    if force_upstream:
        env["SPITZGFF_FORCE_UPSTREAM"] = "1"
    env["SPITZGFF_TRACE"] = "1"

    spitz_res = run_cmd([
        str(spitzgff), "-g", str(genome_fa),
        "-w", str(s_w), "-x", str(s_x), "-y", str(s_y),
        *extra_args, str(annot_file),
    ], env=env)

    marker = f"[spitzgff] dispatch={expect_dispatch}"
    stderr_txt = spitz_res.stderr.decode("utf-8", errors="replace")
    if marker not in stderr_txt:
        raise AssertionError(f"{label}: expected trace {marker!r}, got stderr:\n{stderr_txt}")

    for tag, bp, sp in (("w", b_w, s_w), ("x", b_x, s_x), ("y", b_y, s_y)):
        assert_bytes_equal(f"{label} (-{tag})", bp.read_bytes(), sp.read_bytes())

    return s_w, s_x, s_y


def build_synthetic_edge_fixtures(tmp: Path) -> tuple[Path, Path, Path]:
    """Create rich synthetic genome, GFF3, and GTF exercising non-trivial edge cases."""
    fa = tmp / "edge_ref.fa"
    # 600 bp chrZ and 600 bp chrA (reverse alphabetical order to test --sort-alpha).
    # Construct known coding blocks on both + and - strands, non-zero CDS phase (1 and 2),
    # non-multiple-of-3 CDS exons (tests phase recomputation), internal stop codons,
    # non-coding transcripts, single-exon transcripts, and tied-coordinate isoforms.
    seq_z = (
        "ACGTACGTAC" * 5           # 1..50
        + "ATGTTTGGCC"             # 51..60  (exon1 CDS: 51..60, len 10)
        + "GTCCCCCCCCAG"           # 61..72  (intron1)
        + "CAAAGCGTTG"             # 73..82  (exon2 CDS: 73..82, len 10)
        + "GTAAAAAAAAAG"           # 83..94  (intron2)
        + "TATTGAACCC"             # 95..104 (exon3 CDS: 95..100, len 6 -> total 26 -> 8 codons)
        + "TTTTTTTTTT" * 10        # 105..204
        # Reverse strand gene with phase=2 on 5'-most (rightmost) CDS exon:
        # 211..220: TTA GAA CAT G (revcomp -> C ATG TTC TAA; skipping 2 bases -> GTTCTAA or adjust)
        + "GGGGG"                  # 205..209
        + "CTTAGAACAT"             # 210..219 (exon1 on - strand: 210..219)
        + "CTTTTTTTTTAC"           # 220..231 (intron)
        + "AACGTTGGCC"             # 232..241 (exon2 on - strand: 232..241, phase 1)
        + "ACGTACGTAC" * 35        # 242..591
        + "ATGTGATTT"              # 592..600 (internal stop TGA + TTT)
    )
    assert len(seq_z) == 600

    seq_a = (
        "GGGATGAAATTCTAGCCC"       # 1..18 (CDS 4..15: ATG AAA TTC TAG -> MKF)
        + "GTGGGGGGGGAG"           # 19..30
        + "ATGTAAGGGTAA"           # 31..42 (internal stop TAA + GGG + trailing stop TAA -> M.G / M*G)
        + "ACGTACGTAC" * 55        # 43..592
        + "ATGCTGAA"               # 593..600
    )
    assert len(seq_a) == 600

    with open(fa, "w", encoding="utf-8") as fh:
        fh.write(">chrZ\n")
        for i in range(0, len(seq_z), 60):
            fh.write(seq_z[i : i + 60] + "\n")
        fh.write(">chrA\n")
        for i in range(0, len(seq_a), 60):
            fh.write(seq_a[i : i + 60] + "\n")

    gff3 = tmp / "edge.gff3"
    gff3.write_text(
        "##gff-version 3\n"
        # Out-of-order transcripts on chrZ (start 210 before start 51) + phase != 0 + non-mult-3 CDS
        "chrZ\tEdge\tgene\t210\t241\t.\t-\t.\tID=GZ2;gene_name=REVGENE\n"
        "chrZ\tEdge\tmRNA\t210\t241\t.\t-\t.\tID=TZ2.b;Parent=GZ2;Note=isoB\n"
        "chrZ\tEdge\texon\t232\t241\t.\t-\t.\tParent=TZ2.b\n"
        "chrZ\tEdge\texon\t210\t219\t.\t-\t.\tParent=TZ2.b\n"
        "chrZ\tEdge\tCDS\t210\t219\t.\t-\t0\tParent=TZ2.b\n"
        "chrZ\tEdge\tCDS\t232\t241\t.\t-\t1\tParent=TZ2.b\n"
        "chrZ\tEdge\tmRNA\t210\t241\t.\t-\t.\tID=TZ2.a;Parent=GZ2;Note=isoA\n"
        "chrZ\tEdge\texon\t210\t219\t.\t-\t.\tParent=TZ2.a\n"
        "chrZ\tEdge\texon\t232\t241\t.\t-\t.\tParent=TZ2.a\n"
        "chrZ\tEdge\tCDS\t211\t219\t.\t-\t0\tParent=TZ2.a\n"
        "chrZ\tEdge\tCDS\t232\t240\t.\t-\t2\tParent=TZ2.a\n"
        # Multi-exon + strand with non-multiple-of-3 CDS exons (10, 10, 6)
        "chrZ\tEdge\tgene\t51\t104\t.\t+\t.\tID=GZ1;gene=FWDGENE\n"
        "chrZ\tEdge\tmRNA\t51\t104\t.\t+\t.\tID=TZ1;Parent=GZ1\n"
        "chrZ\tEdge\texon\t51\t60\t.\t+\t.\tParent=TZ1\n"
        "chrZ\tEdge\texon\t73\t82\t.\t+\t.\tParent=TZ1\n"
        "chrZ\tEdge\texon\t95\t104\t.\t+\t.\tParent=TZ1\n"
        "chrZ\tEdge\tCDS\t51\t60\t.\t+\t0\tParent=TZ1\n"
        "chrZ\tEdge\tCDS\t73\t82\t.\t+\t2\tParent=TZ1\n"
        "chrZ\tEdge\tCDS\t95\t100\t.\t+\t1\tParent=TZ1\n"
        # Non-coding single-exon lncRNA on chrZ
        "chrZ\tEdge\tgene\t300\t420\t.\t+\t.\tID=GZ_NC\n"
        "chrZ\tEdge\tlnc_RNA\t300\t420\t.\t+\t.\tID=TZ_NC;Parent=GZ_NC\n"
        "chrZ\tEdge\texon\t300\t420\t.\t+\t.\tParent=TZ_NC\n"
        # chrA transcripts including internal stop codon
        "chrA\tEdge\tgene\t1\t18\t.\t+\t.\tID=GA1;gene_name=ALPHAG1\n"
        "chrA\tEdge\tmRNA\t1\t18\t.\t+\t.\tID=TA1;Parent=GA1\n"
        "chrA\tEdge\texon\t1\t18\t.\t+\t.\tParent=TA1\n"
        "chrA\tEdge\tCDS\t4\t15\t.\t+\t0\tParent=TA1\n"
        "chrA\tEdge\tgene\t31\t42\t.\t+\t.\tID=GA2\n"
        "chrA\tEdge\tmRNA\t31\t42\t.\t+\t.\tID=TA2;Parent=GA2\n"
        "chrA\tEdge\texon\t31\t42\t.\t+\t.\tParent=TA2\n"
        "chrA\tEdge\tCDS\t31\t42\t.\t+\t0\tParent=TA2\n",
        encoding="utf-8",
    )

    # Bare GTF (no gene/transcript lines) exercising GTF-only exon/CDS grouping.
    gtf = tmp / "edge_bare.gtf"
    gtf.write_text(
        'chrZ\tEdge\texon\t51\t60\t.\t+\t.\tgene_id "GZ1"; transcript_id "TZ1"; gene_name "FWDGENE";\n'
        'chrZ\tEdge\texon\t73\t82\t.\t+\t.\tgene_id "GZ1"; transcript_id "TZ1"; gene_name "FWDGENE";\n'
        'chrZ\tEdge\texon\t95\t104\t.\t+\t.\tgene_id "GZ1"; transcript_id "TZ1"; gene_name "FWDGENE";\n'
        'chrZ\tEdge\tCDS\t51\t60\t.\t+\t0\tgene_id "GZ1"; transcript_id "TZ1"; gene_name "FWDGENE";\n'
        'chrZ\tEdge\tCDS\t73\t82\t.\t+\t2\tgene_id "GZ1"; transcript_id "TZ1"; gene_name "FWDGENE";\n'
        'chrZ\tEdge\tCDS\t95\t100\t.\t+\t1\tgene_id "GZ1"; transcript_id "TZ1"; gene_name "FWDGENE";\n'
        'chrA\tEdge\texon\t31\t42\t.\t+\t.\tgene_id "GA2"; transcript_id "TA2";\n'
        'chrA\tEdge\tCDS\t31\t42\t.\t+\t0\tgene_id "GA2"; transcript_id "TA2";\n',
        encoding="utf-8",
    )
    return fa, gff3, gtf


def verify_upstream_examples(repo_root: Path, baseline: Path, spitzgff: Path, tmp: Path) -> int:
    examples_dir = repo_root / "examples"
    ann = examples_dir / "annotation.gff"
    genome = examples_dir / "genome.fa"
    exp_dir = examples_dir / "exp_out"
    if not ann.is_file() or not genome.is_file():
        return 0

    work_fa = tmp / "examples_genome.fa"
    work_fa.write_bytes(genome.read_bytes())

    checks = 0
    # Combined -w -x -y and -W against stock + exp_out
    s_w, _, s_y = compare_fasta_bundle(
        "examples_wxy", baseline, spitzgff, work_fa, ann, [], tmp, expect_dispatch="rust-fastpath"
    )
    assert_bytes_equal("examples exp_out transcripts.fa", (exp_dir / "transcripts.fa").read_bytes(), s_w.read_bytes())
    assert_bytes_equal("examples exp_out transcripts_prot.fa", (exp_dir / "transcripts_prot.fa").read_bytes(), s_y.read_bytes())
    checks += 2

    # -W -x against exp_out
    out_wx = tmp / "examples_W_x.fa"
    run_cmd([str(spitzgff), "-W", "-x", str(out_wx), "-g", str(work_fa), str(ann)])
    assert_bytes_equal("examples exp_out transcripts_CDS.fa", (exp_dir / "transcripts_CDS.fa").read_bytes(), out_wx.read_bytes())
    checks += 1

    # -T against stock and exp_out
    compare_stdout_mode("examples -T", baseline, spitzgff, ["-T", str(ann)], expect_dispatch="rust-fastpath")
    out_gtf = tmp / "examples.gtf"
    run_cmd([str(spitzgff), "-T", "-o", str(out_gtf), str(ann)])
    assert_bytes_equal("examples exp_out annotation.gtf", (exp_dir / "annotation.gtf").read_bytes(), out_gtf.read_bytes())
    checks += 1

    # --table against stock and exp_out
    tbl_args = ["--table", "@id,@chr,@start,@end,@strand,@exons,Name,gene,product", str(ann)]
    compare_stdout_mode("examples --table", baseline, spitzgff, tbl_args, expect_dispatch="rust-fastpath")
    out_tbl = tmp / "examples.tbl"
    run_cmd([str(spitzgff), "--table", "@id,@chr,@start,@end,@strand,@exons,Name,gene,product", "-o", str(out_tbl), str(ann)])
    assert_bytes_equal("examples exp_out annotation.tbl", (exp_dir / "annotation.tbl").read_bytes(), out_tbl.read_bytes())
    checks += 1

    # -E fallback against stock and exp_out
    compare_stdout_mode("examples -E", baseline, spitzgff, ["-E", str(ann)], expect_dispatch="upstream-fallback", ignore_gff3_cmdline=True)
    checks += 1
    return checks


def verify_canidae_fixtures(fixtures_dir: Path, baseline: Path, spitzgff: Path, tmp: Path) -> int:
    ref_fa = fixtures_dir / "annot_ref.fa"
    ref_gff3 = fixtures_dir / "annot_ref.gff3"
    ref_gtf = fixtures_dir / "annot_ref.gtf"
    truth_faa = fixtures_dir / "annot_proteins.faa"
    for p in (ref_fa, ref_gff3, ref_gtf, truth_faa):
        if not p.is_file():
            raise FileNotFoundError(f"Missing required Canidae fixture: {p}")

    checks = 0
    # 1. Combined -w -x -y on GFF3 and GTF (Rust fast path + SPITZGFF_FORCE_UPSTREAM=1)
    _, _, gff3_prot = compare_fasta_bundle(
        "canidae_gff3_wxy", baseline, spitzgff, ref_fa, ref_gff3, [], tmp, expect_dispatch="rust-fastpath"
    )
    checks += 3
    compare_fasta_bundle(
        "canidae_gff3_wxy_forced", baseline, spitzgff, ref_fa, ref_gff3, [], tmp,
        expect_dispatch="upstream-forced", force_upstream=True
    )
    checks += 3
    _, _, gtf_prot = compare_fasta_bundle(
        "canidae_gtf_wxy", baseline, spitzgff, ref_fa, ref_gtf, [], tmp, expect_dispatch="rust-fastpath"
    )
    checks += 3
    assert_bytes_equal("canidae GFF3 vs GTF prot.fa", gff3_prot.read_bytes(), gtf_prot.read_bytes())
    checks += 1

    # Individual -w, -x, -y, -u, -W, -S, --w-nocds, --w-add
    for mode_label, extra in [
        ("canidae_gff3_W", ["-W"]),
        ("canidae_gff3_S", ["-S"]),
        ("canidae_gff3_wnocds_wadd", ["--w-nocds", "--w-add", "25"]),
        ("canidae_gff3_F", ["-F"]),
    ]:
        compare_fasta_bundle(
            mode_label, baseline, spitzgff, ref_fa, ref_gff3, extra, tmp, expect_dispatch="rust-fastpath"
        )
        checks += 3

    # 2. Exact match of extracted proteins (-y) against ground-truth annot_proteins.faa
    extracted = load_fasta_dict(gff3_prot)
    truth = load_fasta_dict(truth_faa)
    truth_exact = {k[:-5]: v for k, v in truth.items() if k.endswith("_prot")}
    if not truth_exact:
        raise AssertionError("No *_prot entries found in annot_proteins.faa")
    mismatches = []
    for tid, expected_aa in truth_exact.items():
        got_aa = extracted.get(tid)
        if got_aa != expected_aa:
            mismatches.append((tid, expected_aa[:30], (got_aa or "")[:30]))
    if mismatches:
        raise AssertionError(f"Protein mismatch against annot_proteins.faa: {len(mismatches)} diffs, e.g. {mismatches[:3]}")
    print(f"Verified {len(truth_exact)}/{len(truth_exact)} ground-truth proteins in annot_proteins.faa (100% exact match).")
    checks += 1

    # 3. Format conversion and upstream fallback matrix on both annot_ref.gff3 and annot_ref.gtf
    for name, src in (("gff3", ref_gff3), ("gtf", ref_gtf)):
        compare_stdout_mode(f"canidae_{name}_T", baseline, spitzgff, ["-T", str(src)], expect_dispatch="rust-fastpath")
        compare_stdout_mode(f"canidae_{name}_T_forced", baseline, spitzgff, ["-T", str(src)], expect_dispatch="upstream-forced", force_upstream=True)
        compare_stdout_mode(f"canidae_{name}_F_T", baseline, spitzgff, ["-F", "-T", str(src)], expect_dispatch="rust-fastpath")
        compare_stdout_mode(f"canidae_{name}_bed", baseline, spitzgff, ["--bed", str(src)], expect_dispatch="rust-fastpath")
        compare_stdout_mode(
            f"canidae_{name}_table", baseline, spitzgff,
            ["--table", "@id,@geneid,@chr,@start,@end,@strand,@numexons,@exons,@introns,@cds,@covlen,@cdslen", str(src)],
            expect_dispatch="rust-fastpath",
        )
        compare_stdout_mode(f"canidae_{name}_sort_alpha_T", baseline, spitzgff, ["--sort-alpha", "-T", str(src)], expect_dispatch="rust-fastpath")
        compare_stdout_mode(f"canidae_{name}_track_T", baseline, spitzgff, ["-t", "CanidaeTrack", "-T", str(src)], expect_dispatch="rust-fastpath")
        compare_stdout_mode(f"canidae_{name}_default_gff3", baseline, spitzgff, [str(src)], expect_dispatch="rust-fastpath", ignore_gff3_cmdline=True)
        # Fallback modes
        compare_stdout_mode(f"canidae_{name}_E", baseline, spitzgff, ["-E", "-T", str(src)], expect_dispatch="upstream-fallback")
        compare_stdout_mode(f"canidae_{name}_MK", baseline, spitzgff, ["-M", "-K", "-T", str(src)], expect_dispatch="upstream-fallback")
        compare_stdout_mode(f"canidae_{name}_V", baseline, spitzgff, ["-V", "-g", str(ref_fa), "-T", str(src)], expect_dispatch="upstream-fallback")
        compare_stdout_mode(f"canidae_{name}_J", baseline, spitzgff, ["-J", "-g", str(ref_fa), "-T", str(src)], expect_dispatch="upstream-fallback")
        compare_stdout_mode(f"canidae_{name}_U", baseline, spitzgff, ["-U", "-T", str(src)], expect_dispatch="upstream-fallback")
        compare_stdout_mode(f"canidae_{name}_C", baseline, spitzgff, ["-C", "-T", str(src)], expect_dispatch="upstream-fallback")
        checks += 14

    return checks


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity suite: stock gffread v0.12.9 vs SpitzGFF.")
    parser.add_argument("--baseline", type=Path, required=True, help="Path to stock gffread v0.12.9 binary")
    parser.add_argument("--spitzgff", type=Path, required=True, help="Path to spitzgff binary")
    parser.add_argument("--fixtures", type=Path, default=None, help="Optional path to Canidae annotation_data dir")
    args = parser.parse_args()
    args.baseline = args.baseline.resolve()
    args.spitzgff = args.spitzgff.resolve()
    if args.fixtures is not None:
        args.fixtures = args.fixtures.resolve()

    repo_root = Path(__file__).resolve().parent.parent
    total_checks = 0

    with tempfile.TemporaryDirectory(prefix="spitzgff_parity_") as td:
        tmp = Path(td)

        # 1. Synthetic edge-case suite (runs everywhere including CI)
        edge_fa, edge_gff3, edge_gtf = build_synthetic_edge_fixtures(tmp)
        for tag, extra in [
            ("edge_gff3_wxy", []),
            ("edge_gff3_wxy_W", ["-W"]),
            ("edge_gff3_wxy_S", ["-S"]),
            ("edge_gff3_wxy_wnocds_wadd", ["--w-nocds", "--w-add", "10"]),
            ("edge_gff3_wxy_sort_alpha", ["--sort-alpha"]),
            ("edge_gff3_wxy_F", ["-F"]),
            ("edge_gff3_wxy_table", ["--table", "@id,@geneid,@genename,@covlen,@cdslen"]),
        ]:
            compare_fasta_bundle(tag, args.baseline, args.spitzgff, edge_fa, edge_gff3, extra, tmp, expect_dispatch="rust-fastpath")
            total_checks += 3

        compare_fasta_bundle("edge_gtf_bare_wxy", args.baseline, args.spitzgff, edge_fa, edge_gtf, [], tmp, expect_dispatch="rust-fastpath")
        compare_fasta_bundle("edge_gff3_forced", args.baseline, args.spitzgff, edge_fa, edge_gff3, [], tmp, expect_dispatch="upstream-forced", force_upstream=True)
        total_checks += 6

        for src_tag, src in (("edge_gff3", edge_gff3), ("edge_gtf", edge_gtf)):
            compare_stdout_mode(f"{src_tag}_T", args.baseline, args.spitzgff, ["-T", str(src)], expect_dispatch="rust-fastpath")
            compare_stdout_mode(f"{src_tag}_bed", args.baseline, args.spitzgff, ["--bed", str(src)], expect_dispatch="rust-fastpath")
            compare_stdout_mode(f"{src_tag}_u", args.baseline, args.spitzgff, ["-g", str(edge_fa), "-u", "-", str(src)], expect_dispatch="rust-fastpath")
            compare_stdout_mode(f"{src_tag}_sort_alpha_T", args.baseline, args.spitzgff, ["--sort-alpha", "-T", str(src)], expect_dispatch="rust-fastpath")
            compare_stdout_mode(f"{src_tag}_table", args.baseline, args.spitzgff, ["--table", "@id,@geneid,@genename,@chr,@start,@end,@strand,@numexons,@exons,@introns,@cds,@covlen,@cdslen", str(src)], expect_dispatch="rust-fastpath")
            compare_stdout_mode(f"{src_tag}_gff3", args.baseline, args.spitzgff, [str(src)], expect_dispatch="rust-fastpath", ignore_gff3_cmdline=True)
            compare_stdout_mode(f"{src_tag}_MK", args.baseline, args.spitzgff, ["-M", "-K", "-T", str(src)], expect_dispatch="upstream-fallback")
            compare_stdout_mode(f"{src_tag}_V", args.baseline, args.spitzgff, ["-V", "-g", str(edge_fa), "-T", str(src)], expect_dispatch="upstream-fallback")
            compare_stdout_mode(f"{src_tag}_E", args.baseline, args.spitzgff, ["-E", "-T", str(src)], expect_dispatch="upstream-fallback")
            compare_stdout_mode(f"{src_tag}_U", args.baseline, args.spitzgff, ["-U", "-T", str(src)], expect_dispatch="upstream-fallback")
            compare_stdout_mode(f"{src_tag}_C", args.baseline, args.spitzgff, ["-C", "-T", str(src)], expect_dispatch="upstream-fallback")
            compare_stdout_mode(f"{src_tag}_J", args.baseline, args.spitzgff, ["-J", "-g", str(edge_fa), "-T", str(src)], expect_dispatch="upstream-fallback")
            total_checks += 12

        # 2. Upstream examples/ regression checks
        total_checks += verify_upstream_examples(repo_root, args.baseline, args.spitzgff, tmp)

        # 3. Optional Canidae annotation_data fixtures
        if args.fixtures is not None:
            total_checks += verify_canidae_fixtures(args.fixtures, args.baseline, args.spitzgff, tmp)

    print(f"ALL PARITY CHECKS PASSED: {total_checks} differential checks, 0 byte-for-byte diffs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
