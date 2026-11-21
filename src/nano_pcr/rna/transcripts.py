"""Spliced transcript structures, GFF3/GTF parsing, genomic liftover, and transcriptome FASTA construction."""
from __future__ import annotations

import gzip
import logging
import os
import re
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set, Tuple

from ..core.bwa_search import is_alt_or_fix_contig
from ..core.fasta import Genome
from ..core.seq import reverse_complement
from ..core.variants import VariantLookup

log = logging.getLogger("nano_pcr")

# GRCh38 pseudoautosomal regions on chrY, which are identical copies of chrX PAR1/PAR2 (e.g. CRLF2, P2RY8).
CHRY_PAR_SPANS = ((10_001, 2_781_479), (56_887_903, 57_217_415))
_GTF_ATTR = re.compile(r'(\S+)\s+"([^"]*)"')
STOP_CODONS = frozenset(("TAA", "TAG", "TGA"))


def is_chry_par(chrom: str, start: int, end: int) -> bool:
    norm = chrom if chrom.startswith("chr") else "chr" + chrom
    if norm != "chrY":
        return False
    return any(start <= hi and end >= lo for lo, hi in CHRY_PAR_SPANS)


@dataclass(frozen=True)
class Exon:
    number: int          # 1-based exon index from 5' to 3' along the transcript
    chrom: str
    g_start: int         # 1-based inclusive genomic coordinate (g_start <= g_end)
    g_end: int           # 1-based inclusive genomic coordinate
    tx_start: int        # 1-based inclusive spliced transcript coordinate
    tx_end: int          # 1-based inclusive spliced transcript coordinate

    @property
    def length(self) -> int:
        return self.g_end - self.g_start + 1


@dataclass
class SplicedTranscript:
    tx_id: str           # versioned RefSeq or Ensembl accession (e.g. NM_016734.3)
    gene: str
    chrom: str
    strand: str          # "+" or "-"
    exons: List[Exon]
    raw_seq: str         # 5' to 3' spliced sequence preserving reference case (lowercase = soft-masked)
    seq: str             # 5' to 3' spliced sequence in upper case
    cds_mask: List[bool] = field(default_factory=list)   # length == len(seq), True at CDS bases

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def exon_count(self) -> int:
        return len(self.exons)

    @property
    def has_cds(self) -> bool:
        return any(self.cds_mask)

    @property
    def cds_first_tx(self) -> Optional[int]:
        for idx, is_cds in enumerate(self.cds_mask, 1):
            if is_cds:
                return idx
        return None

    @property
    def cds_last_tx(self) -> Optional[int]:
        for idx in range(len(self.cds_mask), 0, -1):
            if self.cds_mask[idx - 1]:
                return idx
        return None

    def cds_prefix_count(self, tx_pos: int) -> int:
        """Number of CDS nucleotides in 1..tx_pos inclusive."""
        if tx_pos <= 0 or not self.cds_mask:
            return 0
        return sum(1 for flag in self.cds_mask[:min(tx_pos, len(self.cds_mask))] if flag)

    def get_exon(self, number: int) -> Exon:
        if not 1 <= number <= len(self.exons):
            raise ValueError(
                f"Transcript {self.tx_id} ({self.gene}) has {len(self.exons)} exons; exon {number} out of range"
            )
        return self.exons[number - 1]

    def exon_at_tx(self, tx_pos: int) -> int:
        for exon in self.exons:
            if exon.tx_start <= tx_pos <= exon.tx_end:
                return exon.number
        raise ValueError(f"Transcript position {tx_pos} outside {self.tx_id} (1..{self.length})")

    def tx_to_genomic_blocks(self, tx_start: int, tx_end: int) -> List[Tuple[str, int, int]]:
        """Map 1-based inclusive transcript interval [tx_start, tx_end] to 1 or more genomic (chrom, g_start, g_end) blocks,
        ordered 5' -> 3' along the transcript."""
        if tx_start < 1 or tx_end > self.length or tx_start > tx_end:
            raise ValueError(f"Interval {tx_start}..{tx_end} outside transcript {self.tx_id} (1..{self.length})")
        blocks: List[Tuple[str, int, int]] = []
        for exon in self.exons:
            if exon.tx_end < tx_start or exon.tx_start > tx_end:
                continue
            ov_lo = max(tx_start, exon.tx_start)
            ov_hi = min(tx_end, exon.tx_end)
            offset_lo = ov_lo - exon.tx_start
            offset_hi = ov_hi - exon.tx_start
            if self.strand == "+":
                g_lo = exon.g_start + offset_lo
                g_hi = exon.g_start + offset_hi
            else:
                g_hi = exon.g_end - offset_lo
                g_lo = exon.g_end - offset_hi
            blocks.append((self.chrom, g_lo, g_hi))
        return blocks

    def exons_spanned(self, tx_start: int, tx_end: int) -> List[int]:
        return [exon.number for exon in self.exons if not (exon.tx_end < tx_start or exon.tx_start > tx_end)]

    def genomic_intron_span(self, tx_a_end: int, tx_b_start: int) -> int:
        """Total intronic genomic bases strictly between two transcript positions (tx_a_end < tx_b_start)."""
        exon_a = self.exon_at_tx(tx_a_end)
        exon_b = self.exon_at_tx(tx_b_start)
        if exon_a >= exon_b:
            return 0
        intron_total = 0
        for idx in range(exon_a - 1, exon_b - 1):
            curr_ex = self.exons[idx]
            next_ex = self.exons[idx + 1]
            if self.strand == "+":
                intron_total += max(0, next_ex.g_start - curr_ex.g_end - 1)
            else:
                intron_total += max(0, curr_ex.g_start - next_ex.g_end - 1)
        return intron_total

    def project_variants(self, lookup: Optional[VariantLookup]) -> List[Tuple[int, int, float]]:
        """Project genomic variants across all exons onto 1-based transcript coordinates (tx_start, tx_end, af)."""
        if lookup is None:
            return []
        projected: List[Tuple[int, int, float]] = []
        for exon in self.exons:
            for g_lo, g_hi, freq in lookup.fetch(self.chrom, exon.g_start, exon.g_end):
                ov_lo = max(g_lo, exon.g_start)
                ov_hi = min(g_hi, exon.g_end)
                if ov_lo > ov_hi:
                    continue
                if self.strand == "+":
                    t_lo = exon.tx_start + (ov_lo - exon.g_start)
                    t_hi = exon.tx_start + (ov_hi - exon.g_start)
                else:
                    t_lo = exon.tx_start + (exon.g_end - ov_hi)
                    t_hi = exon.tx_start + (exon.g_end - ov_lo)
                projected.append((t_lo, t_hi, freq))
        projected.sort()
        return projected


def _open_text(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _parse_attributes(attr_text: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    attr_text = attr_text.strip()
    if not attr_text or attr_text == ".":
        return attrs
    if "=" in attr_text and ('"' not in attr_text or attr_text.find("=") < attr_text.find('"')):
        for part in attr_text.split(";"):
            if not part:
                continue
            key, _, val = part.partition("=")
            if key:
                attrs[key.strip()] = val.strip()
    else:
        for match in _GTF_ATTR.finditer(attr_text):
            attrs[match.group(1)] = match.group(2)
    return attrs


def _base_accession(tx_id: str) -> str:
    return tx_id.split(".", 1)[0]


class TranscriptDB:
    """In-memory collection of spliced transcripts parsed from a GFF3/GTF and reference genome."""

    def __init__(self, transcripts: Dict[str, SplicedTranscript]):
        self.by_id: Dict[str, SplicedTranscript] = dict(transcripts)
        self.by_base: Dict[str, List[SplicedTranscript]] = defaultdict(list)
        self.by_gene: Dict[str, List[SplicedTranscript]] = defaultdict(list)
        for tx in self.by_id.values():
            self.by_base[_base_accession(tx.tx_id)].append(tx)
            if tx.gene:
                self.by_gene[tx.gene].append(tx)

    def resolve(self, tx_id: str) -> SplicedTranscript:
        """Resolve an exact accession, or fall back to a unique base accession with a logged warning."""
        if tx_id in self.by_id:
            return self.by_id[tx_id]
        base = _base_accession(tx_id)
        matches = self.by_base.get(base, [])
        if len(matches) == 1:
            log.warning("Transcript %s matched %s by base accession (version differs)", tx_id, matches[0].tx_id)
            return matches[0]
        if len(matches) > 1:
            chosen = sorted(matches, key=lambda t: t.tx_id)[-1]
            log.warning("Transcript %s matched multiple versions (%s); using %s",
                        tx_id, ", ".join(m.tx_id for m in matches), chosen.tx_id)
            return chosen
        raise KeyError(f"Transcript '{tx_id}' was not found in the annotation file")

    def write_fasta(self, path: str) -> str:
        """Write all spliced transcripts to a FASTA file and index it with pysam.faidx."""
        import pysam

        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w") as handle:
            for tx_id in sorted(self.by_id):
                tx = self.by_id[tx_id]
                handle.write(f">{tx.tx_id} gene={tx.gene} chrom={tx.chrom} strand={tx.strand} exons={tx.exon_count}\n")
                seq = tx.seq
                for idx in range(0, len(seq), 80):
                    handle.write(seq[idx:idx + 80] + "\n")
        pysam.faidx(path)
        return path


def load_transcript_db(
    gff_path: str,
    genome: Genome,
    wanted_accessions: Optional[Iterable[str]] = None,
    include_all_for_transcriptome: bool = True,
) -> TranscriptDB:
    """Parse a RefSeq or GENCODE GFF3/GTF file and build SplicedTranscript objects from `genome`.

    If `include_all_for_transcriptome` is True, all valid spliced transcripts on primary chromosomes are
    loaded so transcriptome-wide specificity and wild-type amplification checks see the whole transcriptome.
    """
    if not os.path.exists(gff_path):
        raise FileNotFoundError(f"Transcript annotation file not found: {gff_path}")

    wanted_exact: Set[str] = set(wanted_accessions or ())
    wanted_base: Set[str] = {_base_accession(x) for x in wanted_exact}

    parent_to_acc: Dict[str, str] = {}
    parent_to_gene: Dict[str, str] = {}
    gene_id_to_name: Dict[str, str] = {}
    tx_meta: Dict[str, Tuple[str, str, str]] = {}   # tx_key -> (gene, chrom, strand)
    raw_exons: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    raw_cds: Dict[str, List[Tuple[int, int]]] = defaultdict(list)

    with _open_text(gff_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, _source, ftype, start_s, end_s, _score, strand, _phase, attr_s = parts
            if ftype not in ("gene", "mRNA", "transcript", "ncRNA", "lnc_RNA", "primary_transcript", "exon", "CDS"):
                continue
            try:
                chrom = genome.resolve(seqid)
            except KeyError:
                continue
            if is_alt_or_fix_contig(chrom):
                continue
            start, end = int(start_s), int(end_s)
            if is_chry_par(chrom, start, end):
                continue
            attrs = _parse_attributes(attr_s)
            if attrs.get("tag") == "PAR" or str(attrs.get("ID", "")).endswith("_PAR_Y"):
                continue

            if ftype == "gene":
                gid = attrs.get("ID") or attrs.get("gene_id") or ""
                gname = attrs.get("gene") or attrs.get("Name") or attrs.get("gene_name") or gid
                if gid and gname:
                    gene_id_to_name[gid] = gname
                continue

            if ftype in ("mRNA", "transcript", "ncRNA", "lnc_RNA", "primary_transcript"):
                fid = attrs.get("ID") or attrs.get("transcript_id") or ""
                acc = (attrs.get("transcript_id") or attrs.get("Name") or fid).strip()
                parent_gene = attrs.get("Parent", "").split(",")[0]
                gene = (
                    attrs.get("gene")
                    or attrs.get("gene_name")
                    or gene_id_to_name.get(parent_gene, "")
                    or attrs.get("gene_id")
                    or ""
                )
                if fid:
                    parent_to_acc[fid] = acc
                    if gene:
                        parent_to_gene[fid] = gene
                if acc:
                    tx_meta[acc] = (gene, chrom, strand)
                continue

            # exon or CDS
            parents = [p.strip() for p in attrs.get("Parent", "").split(",") if p.strip()]
            tx_keys: List[str] = []
            if parents:
                for p in parents:
                    acc = parent_to_acc.get(p) or attrs.get("transcript_id") or p
                    tx_keys.append(acc)
                    if acc not in tx_meta:
                        gene = (
                            attrs.get("gene")
                            or attrs.get("gene_name")
                            or parent_to_gene.get(p, "")
                            or gene_id_to_name.get(p, "")
                            or attrs.get("gene_id", "")
                        )
                        tx_meta[acc] = (gene, chrom, strand)
            else:
                acc = attrs.get("transcript_id") or attrs.get("Name") or attrs.get("ID") or ""
                if acc:
                    tx_keys.append(acc)
                    if acc not in tx_meta:
                        gene = attrs.get("gene") or attrs.get("gene_name") or attrs.get("gene_id") or ""
                        tx_meta[acc] = (gene, chrom, strand)

            for acc in tx_keys:
                if not include_all_for_transcriptome and wanted_exact:
                    if acc not in wanted_exact and _base_accession(acc) not in wanted_base:
                        continue
                if ftype == "exon":
                    raw_exons[acc].append((start, end))
                elif ftype == "CDS":
                    raw_cds[acc].append((start, end))

    transcripts: Dict[str, SplicedTranscript] = {}
    chrom_lengths = genome.lengths
    for acc, intervals in raw_exons.items():
        if not include_all_for_transcriptome and wanted_exact:
            if acc not in wanted_exact and _base_accession(acc) not in wanted_base:
                continue
        gene, chrom, strand = tx_meta.get(acc, ("", "", "+"))
        if not chrom or chrom not in chrom_lengths or strand not in ("+", "-"):
            continue
        # Deduplicate and order exons 5' -> 3' along the transcript.
        unique_spans = sorted(set(intervals), key=lambda sp: sp[0] if strand == "+" else -sp[1])
        if any(lo < 1 or hi > chrom_lengths[chrom] or lo > hi for lo, hi in unique_spans):
            continue
        # Skip corrupt annotations with overlapping exons in the same transcript.
        ordered_genomic = sorted(unique_spans)
        if any(ordered_genomic[i][1] >= ordered_genomic[i + 1][0] for i in range(len(ordered_genomic) - 1)):
            continue

        exons: List[Exon] = []
        pieces: List[str] = []
        tx_cursor = 1
        for number, (g_lo, g_hi) in enumerate(unique_spans, 1):
            piece = genome.fetch(chrom, g_lo, g_hi)
            if strand == "-":
                piece = reverse_complement(piece)
            length = g_hi - g_lo + 1
            exons.append(Exon(number, chrom, g_lo, g_hi, tx_cursor, tx_cursor + length - 1))
            pieces.append(piece)
            tx_cursor += length

        raw_seq = "".join(pieces)
        seq = raw_seq.upper()
        cds_mask = [False] * len(seq)
        for c_lo, c_hi in raw_cds.get(acc, ()):
            for exon in exons:
                ov_lo = max(c_lo, exon.g_start)
                ov_hi = min(c_hi, exon.g_end)
                if ov_lo > ov_hi:
                    continue
                if strand == "+":
                    t_lo = exon.tx_start + (ov_lo - exon.g_start)
                    t_hi = exon.tx_start + (ov_hi - exon.g_start)
                else:
                    t_lo = exon.tx_start + (exon.g_end - ov_hi)
                    t_hi = exon.tx_start + (exon.g_end - ov_lo)
                for pos in range(t_lo - 1, t_hi):
                    cds_mask[pos] = True

        transcripts[acc] = SplicedTranscript(
            tx_id=acc,
            gene=gene or acc,
            chrom=chrom,
            strand=strand,
            exons=exons,
            raw_seq=raw_seq,
            seq=seq,
            cds_mask=cds_mask,
        )

    return TranscriptDB(transcripts)


def check_junction_reading_frame(
    tx5: SplicedTranscript,
    exon5_num: int,
    tx3: SplicedTranscript,
    exon3_num: int,
) -> str:
    """Determine the reading-frame status ('in_frame', 'out_of_frame', 'utr_5prime', or 'noncoding')
    of joining the 3' end of `tx5` exon `exon5_num` to the 5' start of `tx3` exon `exon3_num`."""
    ex5 = tx5.get_exon(exon5_num)
    ex3 = tx3.get_exon(exon3_num)
    if not tx3.has_cds:
        return "noncoding"
    cds3_first = tx3.cds_first_tx
    cds3_last = tx3.cds_last_tx
    assert cds3_first is not None and cds3_last is not None

    # Donor breakpoint in 5' UTR (or noncoding 5' partner such as P2RY8 exon 1)
    if not tx5.has_cds or (tx5.cds_first_tx is not None and ex5.tx_end < tx5.cds_first_tx):
        if ex3.tx_start <= cds3_first:
            return "utr_5prime"
        return "out_of_frame"

    cds5_first = tx5.cds_first_tx
    cds5_last = tx5.cds_last_tx
    assert cds5_first is not None and cds5_last is not None
    if ex5.tx_end >= cds5_last or ex3.tx_start > cds3_last:
        return "out_of_frame"

    donor_rem = tx5.cds_prefix_count(ex5.tx_end) % 3
    if ex3.tx_start <= cds3_first:
        # Donor coding sequence reads through the 5' UTR leader of exon3 into tx3's start codon.
        utr_bridge = tx3.seq[ex3.tx_start - 1:cds3_first - 1]
        if (donor_rem + len(utr_bridge)) % 3 != 0:
            return "out_of_frame"
        tail5 = tx5.seq[ex5.tx_end - donor_rem:ex5.tx_end] if donor_rem else ""
        combined = tail5 + utr_bridge
        for idx in range(0, len(combined) - 2, 3):
            if combined[idx:idx + 3] in STOP_CODONS:
                return "out_of_frame"
        return "in_frame"

    prev3_rem = tx3.cds_prefix_count(ex3.tx_start - 1) % 3
    if donor_rem != prev3_rem:
        return "out_of_frame"
    if donor_rem in (1, 2):
        split_codon = tx5.seq[ex5.tx_end - donor_rem:ex5.tx_end] + tx3.seq[ex3.tx_start - 1:ex3.tx_start - 1 + (3 - donor_rem)]
        if len(split_codon) == 3 and split_codon in STOP_CODONS:
            return "out_of_frame"
    return "in_frame"
