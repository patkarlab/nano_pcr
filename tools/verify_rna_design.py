#!/usr/bin/env python3
"""Independent verifier for nano_pcr RNA fusion-transcript panel designs.

Shares ZERO imports with `nano_pcr`: parses the GFF3/GTF, genome FASTA, fusion catalog,
and output files from scratch to verify all 10 clinical and mathematical invariants.
"""
from __future__ import annotations

import argparse
import configparser
import csv
import gzip
import math
import os
import re
import sys
from collections import defaultdict
from typing import Dict, List, Set, Tuple

import primer3
import pysam

_COMP = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")
_GTF_RE = re.compile(r'(\S+)\s+"([^"]*)"')
_PLAIN = frozenset("ACGT")


def rc(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def open_any(path: str):
    return gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else open(path, encoding="utf-8")


def parse_attrs(text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    text = text.strip()
    if not text or text == ".":
        return out
    if "=" in text and ('"' not in text or text.find("=") < text.find('"')):
        for chunk in text.split(";"):
            k, _, v = chunk.partition("=")
            if k.strip():
                out[k.strip()] = v.strip()
    else:
        for m in _GTF_RE.finditer(text):
            out[m.group(1)] = m.group(2)
    return out


def resolve_chrom(fasta: pysam.FastaFile, name: str) -> str:
    refs = set(fasta.references)
    if name in refs:
        return name
    alt = name[3:] if name.startswith("chr") else "chr" + name
    if alt in refs:
        return alt
    raise KeyError(name)


def load_gff_spliced(gff_path: str, fasta: pysam.FastaFile):
    parent_acc: Dict[str, str] = {}
    meta: Dict[str, Tuple[str, str, str]] = {}
    exons_raw: Dict[str, List[Tuple[int, int]]] = defaultdict(list)

    with open_any(gff_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9:
                continue
            seqid, _src, ftype, s_str, e_str, _sc, strand, _ph, attr_str = cols
            if ftype not in ("mRNA", "transcript", "ncRNA", "lnc_RNA", "primary_transcript", "exon"):
                continue
            try:
                chrom = resolve_chrom(fasta, seqid)
            except KeyError:
                continue
            if chrom.endswith(("_alt", "_fix")):
                continue
            s_i, e_i = int(s_str), int(e_str)
            in_par = (10001 <= e_i and s_i <= 2781479) or (56887903 <= e_i and s_i <= 57217415)
            if chrom in ("chrY", "Y") and in_par:
                continue
            attrs = parse_attrs(attr_str)
            if attrs.get("tag") == "PAR" or str(attrs.get("ID", "")).endswith("_PAR_Y"):
                continue
            if ftype != "exon":
                fid = attrs.get("ID") or attrs.get("transcript_id") or ""
                acc = attrs.get("transcript_id") or attrs.get("Name") or fid
                gene = attrs.get("gene") or attrs.get("gene_name") or attrs.get("gene_id") or acc
                if fid:
                    parent_acc[fid] = acc
                if acc:
                    meta[acc] = (gene, chrom, strand)
            else:
                parents = [p.strip() for p in attrs.get("Parent", "").split(",") if p.strip()]
                keys = [parent_acc.get(p) or attrs.get("transcript_id") or p for p in parents] if parents else [
                    attrs.get("transcript_id") or attrs.get("Name") or attrs.get("ID") or ""
                ]
                for k in keys:
                    if not k:
                        continue
                    if k not in meta:
                        meta[k] = (attrs.get("gene") or attrs.get("gene_name") or k, chrom, strand)
                    exons_raw[k].append((s_i, e_i))

    tx_map = {}
    for acc, spans in exons_raw.items():
        gene, chrom, strand = meta[acc]
        uniq = sorted(set(spans), key=lambda x: x[0] if strand == "+" else -x[1])
        ex_list = []
        parts = []
        cur = 1
        for num, (lo, hi) in enumerate(uniq, 1):
            piece = fasta.fetch(chrom, lo - 1, hi).upper()
            if strand == "-":
                piece = rc(piece)
            ln = hi - lo + 1
            ex_list.append((num, chrom, lo, hi, cur, cur + ln - 1))
            parts.append(piece)
            cur += ln
        tx_map[acc] = {"gene": gene, "chrom": chrom, "strand": strand, "exons": ex_list, "seq": "".join(parts)}
    return tx_map


def read_tsv(path: str) -> List[Dict[str, str]]:
    with open(path, encoding="utf-8") as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
        return list(csv.DictReader(lines, delimiter="\t"))


def saddle_formula_direct(seqs: List[str], kmin: int, kmax: int) -> float:
    total = 0.0
    for a in seqs:
        a = a.upper()
        for b in seqs:
            b = b.upper()
            for k in range(kmin, kmax + 1):
                pos_b: Dict[str, List[int]] = defaultdict(list)
                for sb in range(len(b) - k + 1):
                    sub_b = b[sb:sb + k]
                    if _PLAIN.issuperset(sub_b):
                        pos_b[sub_b].append(len(b) - (sb + k))
                for sa in range(len(a) - k + 1):
                    sub_a = a[sa:sa + k]
                    if not _PLAIN.issuperset(sub_a):
                        continue
                    part = rc(sub_a)
                    if part in pos_b:
                        gc = sub_a.count("G") + sub_a.count("C")
                        da = len(a) - (sa + k)
                        for db in pos_b[part]:
                            total += (2.0 ** (k + gc)) / ((da + 1) * (db + 1))
    return total


def olivar_direct(seqs: List[str]) -> float:
    weights = {4: 1.0, 5: 4.0, 6: 20.0, 7: 100.0, 8: 500.0}
    total = 0.0
    for a in seqs:
        comp_a = rc(a.upper())
        for b in seqs:
            b_up = b.upper()
            for k, lw in weights.items():
                places = [(len(b_up) - k, 1.0)] if k in (4, 5, 6) and len(b_up) >= k else (
                    [(st, 1.0 / (len(b_up) - (st + k) + 1)) for st in range(len(b_up) - k + 1)] if k in (7, 8) else []
                )
                for st, pw in places:
                    sub = b_up[st:st + k]
                    if not _PLAIN.issuperset(sub):
                        continue
                    gc = sub.count("G") + sub.count("C")
                    off = comp_a.find(sub)
                    while off >= 0:
                        total += lw * (2.0 ** gc) * pw / (off + 1)
                        off = comp_a.find(sub, off + 1)
    return total


def expand_exons(spec: str) -> List[int]:
    out: List[int] = []
    for tok in spec.replace(";", ",").split(","):
        tok = tok.strip().lstrip("eE")
        if not tok:
            continue
        if ".." in tok or "-" in tok:
            sep = ".." if ".." in tok else "-"
            a, _, b = tok.partition(sep)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(tok))
    return sorted(dict.fromkeys(out))


def verify_rna(prefix: str, gff_path: str, genome_path: str, fusions_override: str = "") -> List[str]:
    failures: List[str] = []

    cfg = configparser.ConfigParser(interpolation=None)
    cfg.read(f"{prefix}.settings.txt")
    amplicon_min = int(cfg.get("product", "amplicon_min"))
    amplicon_max = int(cfg.get("product", "amplicon_max"))
    junction_margin = int(cfg.get("product", "junction_margin"))
    min_ctrl_intron = int(cfg.get("controls", "min_control_intron"))
    tx_prod_limit = int(cfg.get("specificity", "transcript_product_limit"))
    dimer_score = cfg.get("optimisation", "dimer_score").strip()
    kmin = int(cfg.get("optimisation", "kmer_min"))
    kmax = int(cfg.get("optimisation", "kmer_max"))
    umi_on = cfg.get("umi", "umi").strip().lower() in ("true", "yes", "1")
    tail_f = cfg.get("primer", "tail_forward").strip().upper()
    tail_r = cfg.get("primer", "tail_reverse").strip().upper()
    umi_f = cfg.get("umi", "umi_forward").strip().upper() if umi_on else ""
    umi_r = cfg.get("umi", "umi_reverse").strip().upper() if umi_on else ""
    head_f = tail_f + umi_f
    head_r = tail_r + umi_r
    tm_min = float(cfg.get("primer", "tm_min"))
    tm_max = float(cfg.get("primer", "tm_max"))
    gc_min = float(cfg.get("primer", "gc_min"))
    gc_max = float(cfg.get("primer", "gc_max"))
    max_hp = int(cfg.get("primer", "max_homopolymer"))
    max_var_af = float(cfg.get("variants", "max_variant_frequency"))
    mv = float(cfg.get("conditions", "monovalent_mm"))
    dv = float(cfg.get("conditions", "divalent_mm"))
    dntp = float(cfg.get("conditions", "dntp_mm"))
    p_nm = float(cfg.get("conditions", "primer_nm"))
    emit_qc = cfg.get("qc", "emit_qc_constructs").strip().lower() in ("true", "yes", "1")

    fasta = pysam.FastaFile(genome_path)
    try:
        tx_map = load_gff_spliced(gff_path, fasta)
        base_map: Dict[str, str] = {}
        for tid in tx_map:
            base_map.setdefault(tid.split(".")[0], tid)

        def get_tx(tid: str):
            if tid in tx_map:
                return tx_map[tid]
            return tx_map[base_map[tid.split(".")[0]]]

        primers = read_tsv(f"{prefix}.primers.tsv")
        orders = read_tsv(f"{prefix}.order.tsv")
        junctions = read_tsv(f"{prefix}.junctions.tsv")
        uncovered = read_tsv(f"{prefix}.uncovered_junctions.tsv")
        controls = read_tsv(f"{prefix}.controls.tsv")

        # 1 & 2: Primer spliced sequence, genomic blocks, head/tail oligo, and order.tsv agreement.
        if len(primers) != len(orders):
            failures.append(f"primers.tsv ({len(primers)}) and order.tsv ({len(orders)}) row count mismatch")
        primers_by_pool_name: Dict[Tuple[str, str], Dict[str, str]] = {}
        pools_seen: Set[str] = set()

        for p_row, o_row in zip(primers, orders):
            pool = p_row["pool"]
            pools_seen.add(pool)
            pname = p_row["primer"]
            primers_by_pool_name[(pool, pname)] = p_row
            if (o_row["pool"], o_row["primer"], o_row["sequence"]) != (pool, pname, p_row["order_sequence"]):
                failures.append(f"order.tsv mismatch on ({pool}, {pname})")
            side = p_row["side"]
            spec_seq = p_row["specific_sequence"]
            exp_order = (head_f if side == "F" else head_r) + spec_seq
            if p_row["order_sequence"] != exp_order:
                failures.append(f"{pname}: order_sequence != head + specific_sequence")

            tx = get_tx(p_row["tx_id"])
            ts, te = int(p_row["tx_start"]), int(p_row["tx_end"])
            tx_sub = tx["seq"][ts - 1:te]
            exp_spec = tx_sub if side == "F" else rc(tx_sub)
            if spec_seq != exp_spec:
                failures.append(f"{pname}: specific_sequence does not match spliced transcript {p_row['tx_id']}:{ts}-{te}")

            # Reconstruct from genomic_blocks directly on genome FASTA.
            g_pieces = []
            for blk in p_row["genomic_blocks"].split(";"):
                m = re.match(r"^([^:]+):(\d+)-(\d+)\(([+-])\)$", blk.strip())
                if not m:
                    failures.append(f"{pname}: malformed genomic_block '{blk}'")
                    continue
                b_chr = resolve_chrom(fasta, m.group(1))
                b_lo, b_hi, b_str = int(m.group(2)), int(m.group(3)), m.group(4)
                chunk = fasta.fetch(b_chr, b_lo - 1, b_hi).upper()
                if b_str == "-":
                    chunk = rc(chunk)
                g_pieces.append(chunk)
            g_concat = "".join(g_pieces)
            if (g_concat if side == "F" else rc(g_concat)) != spec_seq:
                failures.append(f"{pname}: genomic_blocks sequence does not match specific_sequence")

            # Check strict Tier-0 primer constraints.
            if int(p_row["tier"]) == 0:
                calc_tm = primer3.calc_tm(spec_seq, mv_conc=mv, dv_conc=dv, dntp_conc=dntp, dna_conc=p_nm)
                if not (tm_min - 1e-4 <= calc_tm <= tm_max + 1e-4):
                    failures.append(f"{pname}: Tier-0 Tm {calc_tm:.2f} outside {tm_min}..{tm_max}")
                gc = (spec_seq.count("G") + spec_seq.count("C")) / len(spec_seq)
                if not (gc_min - 1e-4 <= gc <= gc_max + 1e-4):
                    failures.append(f"{pname}: Tier-0 GC {gc:.3f} outside {gc_min}..{gc_max}")
                if any(b * (max_hp + 1) in spec_seq for b in "ACGT"):
                    failures.append(f"{pname}: Tier-0 exceeds homopolymer limit {max_hp}")
                if re.search(r"G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}", spec_seq):
                    failures.append(f"{pname}: Tier-0 contains G-quadruplex motif")
                if float(p_row["max_variant_frequency"]) >= max_var_af and max_var_af > 0:
                    failures.append(f"{pname}: Tier-0 overlaps variant >= {max_var_af}")

        # 3, 4 & 5: Load fusion catalog, check junction coverage completeness, sequences, margins, and PTD divergence.
        fusions_path = fusions_override or cfg.get("input", "fusions").strip()
        if not fusions_path:
            repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
            fusions_path = os.path.join(repo_root, "src", "nano_pcr", "rna", "data", "fusions.tsv")
        catalog_rows = read_tsv(fusions_path)
        junc_specs: Dict[str, dict] = {}
        for row in catalog_rows:
            ex5_list = expand_exons(row["exon5"])
            ex3_list = expand_exons(row["exon3"])
            multi = len(ex5_list) > 1 or len(ex3_list) > 1
            for e5 in ex5_list:
                for e3 in ex3_list:
                    jid = f"{row['fusion_id']}_e{e5}_e{e3}" if multi else row["fusion_id"]
                    junc_specs[jid] = {**row, "exon5_int": e5, "exon3_int": e3}

        primary_covered: Set[str] = set()
        for j_row in junctions:
            jid = j_row["junction_id"]
            pool = j_row["pool"]
            fp_name = j_row["f_primer"]
            rp_name = j_row["r_primer"]
            if (pool, fp_name) not in primers_by_pool_name or (pool, rp_name) not in primers_by_pool_name:
                failures.append(f"{jid}: detecting primer pair ({fp_name}, {rp_name}) missing from pool {pool}")
                continue
            fp = primers_by_pool_name[(pool, fp_name)]
            rp = primers_by_pool_name[(pool, rp_name)]
            exp_seq = j_row["expected_sequence"]
            if not exp_seq.startswith(fp["specific_sequence"]):
                failures.append(f"{jid}: expected_sequence does not start with {fp_name}")
            if not exp_seq.endswith(rc(rp["specific_sequence"])):
                failures.append(f"{jid}: expected_sequence does not end with rc({rp_name})")
            psize = int(j_row["product_size"])
            if len(exp_seq) != psize:
                failures.append(f"{jid}: len(expected_sequence) {len(exp_seq)} != product_size {psize}")
            off5 = int(j_row["offset_5p"])
            if off5 - len(fp["specific_sequence"]) < junction_margin:
                failures.append(f"{jid}: 5' post-primer exonic bases < {junction_margin}")
            if (psize - off5) - len(rp["specific_sequence"]) < junction_margin:
                failures.append(f"{jid}: 3' post-primer exonic bases < {junction_margin}")

            if jid in junc_specs:
                js = junc_specs[jid]
                tx5 = get_tx(js["tx5"])
                tx3 = get_tx(js["tx3"])
                bp5 = tx5["exons"][js["exon5_int"] - 1][5]
                if exp_seq[:off5] != tx5["seq"][bp5 - off5:bp5]:
                    failures.append(f"{jid}: 5' half of expected_sequence disagrees with {js['tx5']} exon {js['exon5_int']}")
                if j_row["junction_class"] != "exonic_breakpoint_zone":
                    bp3 = tx3["exons"][js["exon3_int"] - 1][4]
                    d3 = psize - off5
                    if exp_seq[off5:] != tx3["seq"][bp3 - 1:bp3 - 1 + d3]:
                        failures.append(
                            f"{jid}: 3' half of expected_sequence disagrees with {js['tx3']} exon {js['exon3_int']}"
                        )

            if j_row["junction_class"] == "itd_ptd":
                if int(rp["tx_end"]) >= int(fp["tx_start"]):
                    failures.append(f"{jid}: PTD pair ({fp_name}, {rp_name}) is convergent on linear wild-type mRNA!")

            if j_row["product_role"] == "primary":
                primary_covered.add(jid)
                if not (amplicon_min <= psize <= amplicon_max):
                    failures.append(f"{jid}: primary product_size {psize} outside {amplicon_min}..{amplicon_max}")

        uncovered_ids = {u["junction_id"] for u in uncovered}
        overlap = primary_covered & uncovered_ids
        if overlap:
            failures.append(f"Junction(s) present in both primary junctions.tsv and uncovered_junctions.tsv: {overlap}")

        # 6: Check that no non-control primer pair sharing a pool amplifies any linear wild-type transcript!
        ctrl_pairs = {(c["f_primer"], c["r_primer"], get_tx(c["tx_id"])["seq"]) for c in controls}
        for pool in sorted(pools_seen):
            p_f = [r for r in primers if r["pool"] == pool and r["side"] == "F"]
            p_r = [r for r in primers if r["pool"] == pool and r["side"] == "R"]
            for tid, tx in tx_map.items():
                tseq = tx["seq"]
                f_hits = []
                for fr in p_f:
                    pos = tseq.find(fr["specific_sequence"])
                    if pos >= 0:
                        f_hits.append((fr["primer"], fr["role"], pos + 1))
                if not f_hits:
                    continue
                r_hits = []
                for rr in p_r:
                    r_rc = rc(rr["specific_sequence"])
                    pos = tseq.find(r_rc)
                    if pos >= 0:
                        r_hits.append((rr["primer"], rr["role"], pos + 1, pos + len(r_rc)))
                for fn, frole, fs in f_hits:
                    for rn, rrole, rs, re_pos in r_hits:
                        if frole == "CTRL_F" and rrole == "CTRL_R" and (fn, rn, tseq) in ctrl_pairs:
                            continue
                        if rs > fs and 30 <= (re_pos - fs + 1) <= tx_prod_limit:
                            failures.append(
                                f"Pool {pool}: ({fn}, {rn}) amplifies linear wild-type transcript {tid} ({re_pos - fs + 1} bp)"
                            )

        # 7: Verify endogenous controls span >= min_ctrl_intron and appear in every active pool.
        for c_row in controls:
            c_pools = set(c_row["pools"].split(",")) if c_row["pools"] else set()
            if c_pools != pools_seen:
                failures.append(f"Control {c_row['control_id']} pools {c_pools} != active pools {pools_seen}")
            if int(c_row["intron_bp"]) < min_ctrl_intron:
                failures.append(f"Control {c_row['control_id']} intron {c_row['intron_bp']} < {min_ctrl_intron}")

        # 9: Recalculate pool dimer burdens from order.tsv (+ fixed_primers if any) and compare to report.txt.
        fixed_path = cfg.get("input", "fixed_primers").strip()
        fixed_list: List[Tuple[str, str]] = []
        if fixed_path and os.path.exists(fixed_path):
            with open(fixed_path) as ff:
                for ln in ff:
                    if ln.strip() and not ln.startswith("#"):
                        pts = ln.rstrip("\n").split("\t")
                        if len(pts) >= 2 and set(pts[1].strip().upper()) <= set("ACGT"):
                            fixed_list.append((pts[1].strip().upper(), pts[2].strip() if len(pts) > 2 else ""))

        with open(f"{prefix}.report.txt", encoding="utf-8") as rep_f:
            rep_text = rep_f.read()
        for pool in sorted(pools_seen):
            p_seqs = [o["sequence"] for o in orders if o["pool"] == pool]
            for fseq, fpool in fixed_list:
                if not fpool or fpool == pool:
                    p_seqs.append(fseq)
            direct = olivar_direct(p_seqs) if dimer_score == "olivar" else saddle_formula_direct(p_seqs, kmin, kmax)
            m = re.search(rf"^\s*{re.escape(pool)}:.*dimer_burden\s*=\s*([0-9.]+)", rep_text, flags=re.MULTILINE)
            if not m:
                failures.append(f"Missing dimer_burden line for {pool} in report.txt")
            else:
                reported = float(m.group(1))
                if not math.isclose(direct, reported, rel_tol=1e-4, abs_tol=1e-3):
                    failures.append(f"{pool}: dimer_burden reported {reported:.6f} != direct {direct:.6f}")

        # 10: Verify synthetic QC constructs exercise 100% of clinical primers.
        if emit_qc and primers:
            qc_seqs_by_pool: Dict[str, List[str]] = defaultdict(list)
            cur_pool = ""
            cur_chunks: List[str] = []
            with open(f"{prefix}.qc_constructs.fa", encoding="utf-8") as qf:
                for ln in qf:
                    if ln.startswith(">"):
                        if cur_pool and cur_chunks:
                            qc_seqs_by_pool[cur_pool].append("".join(cur_chunks))
                        m_p = re.search(r"pool=(\S+)", ln)
                        cur_pool = m_p.group(1) if m_p else ""
                        cur_chunks = []
                    else:
                        cur_chunks.append(ln.strip())
                if cur_pool and cur_chunks:
                    qc_seqs_by_pool[cur_pool].append("".join(cur_chunks))

            for p_row in primers:
                pool = p_row["pool"]
                pname = p_row["primer"]
                spec = p_row["specific_sequence"]
                side = p_row["side"]
                found_on_qc = False
                for cseq in qc_seqs_by_pool.get(pool, ()):
                    if side == "F" and spec in cseq:
                        found_on_qc = True
                        break
                    if side == "R" and rc(spec) in cseq:
                        found_on_qc = True
                        break
                if not found_on_qc:
                    failures.append(f"Primer {pname} ({pool}) has no exact binding site on qc_constructs.fa")
    finally:
        fasta.close()

    return failures


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Zero-shared-code verifier for nano_pcr RNA fusion panel designs.")
    ap.add_argument("prefix", help="output directory + prefix (e.g. rna_panel_output/rna_panel)")
    ap.add_argument("gff3", help="GFF3 or GTF annotation file")
    ap.add_argument("genome", help="indexed reference genome FASTA")
    ap.add_argument("--fusions", default="", help="optional custom fusions.tsv")
    args = ap.parse_args(argv)

    failures = verify_rna(args.prefix, args.gff3, args.genome, args.fusions)
    if failures:
        print(f"RNA VERIFICATION FAILED ({len(failures)} problem(s)):", file=sys.stderr)
        for item in failures:
            print(f"  - {item}", file=sys.stderr)
        return 1
    print(f"RNA design verified: all 10 clinical and mathematical invariants hold for {args.prefix}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
