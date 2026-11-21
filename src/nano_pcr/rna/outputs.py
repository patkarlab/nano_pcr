"""Output tables, FASTA references, and human-readable clinical report for RNA fusion panels."""
from __future__ import annotations

import os
from typing import Dict, List, Set, Tuple

from ..core.io_utils import cut_two_decimals, pool_order, write_table
from ..core.oligo import full_oligo
from .config import describe_rna
from .pipeline import RnaDesignResult


def _wrap_fasta(handle, header: str, seq: str, width: int = 80) -> None:
    handle.write(f">{header}\n")
    for idx in range(0, len(seq), width):
        handle.write(seq[idx:idx + width] + "\n")


def write_rna_outputs(result: RnaDesignResult) -> Dict[str, str]:
    """Write all RNA panel output files and return a dictionary of output file paths."""
    s = result.settings
    opt = result.optimiser
    os.makedirs(s.output_directory, exist_ok=True)
    base = os.path.join(s.output_directory, s.prefix)

    paths = {
        "report": f"{base}.report.txt",
        "primers": f"{base}.primers.tsv",
        "order": f"{base}.order.tsv",
        "rt_primers": f"{base}.rt_primers.tsv",
        "junctions": f"{base}.junctions.tsv",
        "uncovered": f"{base}.uncovered_junctions.tsv",
        "controls": f"{base}.controls.tsv",
        "expected_fasta": f"{base}.expected_products.fa",
        "qc_constructs": f"{base}.qc_constructs.fa",
        "validation_mates": f"{base}.validation_mates.tsv",
        "interactions": f"{base}.interactions.tsv",
        "products": f"{base}.products.tsv",
        "settings": f"{base}.settings.txt",
        "log": f"{base}.log",
    }

    # 1. primers.tsv and order.tsv
    primer_rows: List[list] = []
    order_rows: List[list] = []
    for p in range(opt.num_pools):
        plabel = opt.pool_label(p)
        in_pool = [idx for idx in opt.active_anchors if p in opt.pools_of_anchor[idx]]
        in_pool.sort(key=lambda idx: opt.anchors_by_idx[idx].anchor_id)
        for idx in in_pool:
            anc = opt.anchors_by_idx[idx]
            rc = opt.chosen_candidate(idx)
            c = rc.cand
            oligo_seq = full_oligo(rc.side, rc.seq, s)
            notes = list(c.notes)
            if rc.spans_splice_junction:
                notes.append("spans_exon_junction")
            if len(opt.pools_of_anchor[idx]) > 1:
                notes.append("replicated_across_pools")
            primer_rows.append([
                plabel,
                anc.anchor_id,
                anc.role,
                rc.side,
                anc.gene,
                ",".join(rc.declared_genes),
                rc.tx_id,
                rc.tx_start,
                rc.tx_end,
                ",".join(str(e) for e in rc.exons),
                rc.genomic_blocks_str(),
                len(rc.seq),
                f"{c.tm:.2f}",
                f"{c.gc:.3f}",
                f"{c.hairpin_tm:.1f}",
                f"{c.self_dimer_tm:.1f}",
                cut_two_decimals(c.tail_dg),
                c.tier,
                f"{c.max_variant_frequency:.4f}",
                f"{rc.tx_offtarget_load:.3f}",
                f"{rc.gdna_offtarget_load:.3f}",
                rc.seq,
                oligo_seq,
                "; ".join(notes),
            ])
            order_rows.append([plabel, anc.anchor_id, len(oligo_seq), oligo_seq])

    primer_rows.sort(key=lambda r: (pool_order(r[0]), r[1]))
    order_rows.sort(key=lambda r: (pool_order(r[0]), r[1]))

    write_table(
        paths["primers"],
        [
            "pool", "primer", "role", "side", "gene", "declared_genes", "tx_id", "tx_start", "tx_end",
            "exons", "genomic_blocks", "length", "tm", "gc", "hairpin_tm", "self_dimer_tm", "tail_dg",
            "tier", "max_variant_frequency", "tx_offtarget_load", "gdna_offtarget_load",
            "specific_sequence", "order_sequence", "notes",
        ],
        primer_rows,
    )
    write_table(paths["order"], ["pool", "primer", "length", "sequence"], order_rows)

    # 2. rt_primers.tsv
    rt_rows = [
        [
            e.pool, e.rt_primer_id, e.target_anchor_id, e.gene, e.tx_id,
            e.tx_start, e.tx_end, f"{e.tm:.2f}", e.mode, e.sequence,
        ]
        for e in sorted(result.rt_primers, key=lambda x: (pool_order(x.pool), x.rt_primer_id))
    ]
    write_table(
        paths["rt_primers"],
        ["pool", "rt_primer_id", "target_primer", "gene", "tx_id", "tx_start", "tx_end", "tm", "mode", "sequence"],
        rt_rows,
    )

    # 3. junctions.tsv
    junction_rows = []
    for ep in result.expected_products:
        srange = f"{ep.size_min}..{ep.size_max}" if ep.size_min != ep.size_max else str(ep.size)
        junction_rows.append([
            ep.junction_id,
            ep.fusion_id,
            ep.pair_label,
            ep.junction_class,
            ep.pool,
            ep.product_role,
            ep.f_anchor_id,
            ep.r_anchor_id,
            ep.size,
            srange,
            ep.offset_5p,
            ep.offset_3p,
            f"{ep.tm_diff:.2f}",
            ep.expected_sequence,
            ep.notes,
        ])
    write_table(
        paths["junctions"],
        [
            "junction_id", "fusion_id", "pair_label", "junction_class", "pool", "product_role",
            "f_primer", "r_primer", "product_size", "size_range", "offset_5p", "offset_3p",
            "pair_tm_diff", "expected_sequence", "notes",
        ],
        junction_rows,
    )

    # 4. uncovered_junctions.tsv
    unc_rows = [
        [u.junction_id, u.fusion_id, u.pair_label, u.gene5, u.tx5, u.exon5, u.gene3, u.tx3, u.exon3, u.reason]
        for u in result.uncovered
    ]
    write_table(
        paths["uncovered"],
        ["junction_id", "fusion_id", "pair_label", "gene5", "tx5", "exon5", "gene3", "tx3", "exon3", "reason"],
        unc_rows,
    )

    # 5. controls.tsv
    ctrl_rows = [
        [
            c.control_id, c.gene, c.tx_id, c.expression_level, ",".join(c.pools),
            c.f_anchor_id, c.r_anchor_id, c.spliced_size, c.intron_bp, c.expected_sequence,
        ]
        for c in result.control_amplicons
    ]
    write_table(
        paths["controls"],
        [
            "control_id", "gene", "tx_id", "expression_level", "pools",
            "f_primer", "r_primer", "spliced_size", "intron_bp", "expected_sequence",
        ],
        ctrl_rows,
    )

    # 6. expected_products.fa and qc_constructs.fa
    with open(paths["expected_fasta"], "w") as handle:
        for ep in result.expected_products:
            hdr = (
                f"{ep.junction_id}|{ep.f_anchor_id}__{ep.r_anchor_id} "
                f"pool={ep.pool} role={ep.product_role} size={ep.size} "
                f"range={ep.size_min}..{ep.size_max} offset_5p={ep.offset_5p}"
            )
            _wrap_fasta(handle, hdr, ep.expected_sequence)
        for ctrl in result.control_amplicons:
            hdr = (
                f"CONTROL_{ctrl.control_id}|{ctrl.f_anchor_id}__{ctrl.r_anchor_id} "
                f"pools={','.join(ctrl.pools)} spliced_size={ctrl.spliced_size} intron_bp={ctrl.intron_bp}"
            )
            _wrap_fasta(handle, hdr, ctrl.expected_sequence)
        for qc in result.qc_constructs:
            hdr = f"{qc.construct_id} pool={qc.pool} type=synthetic_qc_minigene length={len(qc.sequence)}"
            _wrap_fasta(handle, hdr, qc.sequence)

    with open(paths["qc_constructs"], "w") as handle:
        for qc in result.qc_constructs:
            hdr = (
                f"{qc.construct_id} pool={qc.pool} length={len(qc.sequence)} "
                f"forwards={','.join(qc.forward_anchors)} reverses={','.join(qc.reverse_anchors)}"
            )
            _wrap_fasta(handle, hdr, qc.sequence)

    # 7. validation_mates.tsv
    val_rows = [
        [
            m.anchor_id, m.clinical_side, m.gene, m.tx_id, m.clinical_seq,
            m.mate_id, m.mate_side, m.mate_tx_start, m.mate_tx_end, f"{m.mate_tm:.2f}",
            m.mate_seq, m.expected_wt_size, m.intron_bp, m.notes,
        ]
        for m in result.validation_mates
    ]
    write_table(
        paths["validation_mates"],
        [
            "clinical_primer", "clinical_side", "gene", "tx_id", "clinical_seq",
            "mate_id", "mate_side", "mate_tx_start", "mate_tx_end", "mate_tm",
            "mate_seq", "expected_wt_size", "intron_bp", "notes",
        ],
        val_rows,
    )

    # 8. interactions.tsv
    inter_rows = [
        [i.pool, i.first, i.second, cut_two_decimals(i.dg), f"{i.tm:.1f}"]
        for i in result.interactions_reported
    ]
    write_table(paths["interactions"], ["pool", "primer_3p", "partner", "dg_kcal_mol", "tm_c"], inter_rows)

    # 9. products.tsv (unintended off-target / wild-type products between chosen primers sharing a pool)
    prod_rows: List[list] = []
    cid_to_name = {opt.chosen_candidate(idx).cid: opt.anchors_by_idx[idx].anchor_id for idx in opt.active_anchors}
    seen_prod: Set[Tuple[str, int, int, str, int, int]] = set()
    for p in range(opt.num_pools):
        plabel = opt.pool_label(p)
        cids = sorted(opt.pool_cids[p])
        for cid in cids:
            for locus, l_lo, l_hi, l_size, both_int, w in result.spec.examples.get((cid, cid), ()):
                key = (plabel, cid, cid, locus, l_lo, l_hi)
                if key not in seen_prod:
                    seen_prod.add(key)
                    nm = cid_to_name.get(cid, str(cid))
                    prod_rows.append([plabel, nm, nm, locus, l_lo, l_hi, l_size, "yes" if both_int else "no", f"{w:.3f}"])
        for i, ca in enumerate(cids):
            for cb in cids[i + 1:]:
                for locus, l_lo, l_hi, l_size, both_int, w in result.spec.examples.get((ca, cb), ()):
                    key = (plabel, ca, cb, locus, l_lo, l_hi)
                    if key not in seen_prod:
                        seen_prod.add(key)
                        prod_rows.append([
                            plabel, cid_to_name.get(ca, str(ca)), cid_to_name.get(cb, str(cb)),
                            locus, l_lo, l_hi, l_size, "yes" if both_int else "no", f"{w:.3f}",
                        ])
    write_table(
        paths["products"],
        ["pool", "primer_a", "primer_b", "locus", "start", "end", "size", "both_intended_sites", "weight"],
        prod_rows,
    )

    # 10. settings.txt and report.txt
    with open(paths["settings"], "w") as handle:
        handle.write(describe_rna(s) + "\n")

    with open(paths["report"], "w") as handle:
        handle.write(_format_report(result, primer_rows))

    return paths


def _format_report(result: RnaDesignResult, primer_rows: List[list]) -> str:
    s = result.settings
    opt = result.optimiser
    primary_eps = [ep for ep in result.expected_products if ep.product_role == "primary"]
    co_eps = [ep for ep in result.expected_products if ep.product_role == "co_amplified"]
    covered_jids = {ep.junction_id for ep in primary_eps}

    lines = [
        "========================================================================",
        "nano_pcr RNA Fusion-Transcript Panel Report",
        "========================================================================",
        f"Panel preset:                 {s.panel}",
        f"Custom selector:              {s.select_fusions or '(none - full preset)'}",
        f"Selected junctions:           {len(result.selected_junctions)}",
        f"Covered in primary window:    {len(covered_jids)} / {len(result.selected_junctions)} "
        f"({s.amplicon_min} to {s.amplicon_max} bp, target {s.amplicon_size} bp)",
        f"Co-amplified stepped pairs:   {len(co_eps)} ({s.secondary_min} to {s.secondary_max} bp)",
        f"Uncovered junctions:          {len(result.uncovered)}",
        f"Endogenous controls:          {len(result.control_amplicons)} "
        f"({', '.join(c.gene for c in result.control_amplicons) or 'none'})",
        f"Unique clinical primers:      {len(opt.active_anchors)}",
        f"RNA PCR pools:                {opt.num_pools}",
        f"RT priming mode:              {s.rt_priming}",
        f"Unique molecular identifiers: {'yes' if s.umi else 'no'}",
        f"Dimer score model:            {s.dimer_score}",
        f"Dimer burden (init -> final): {result.initial_dimer_loss:.2f} -> {result.final_dimer_loss:.2f}",
        f"3' interactions <= {s.flag_dimer_dg:.1f} kcal/mol: {result.flagged_before_polish} before polish -> "
        f"{result.flagged_after_polish} after polish ({result.polished_anchors} anchor(s) replaced)",
        f"Synthetic QC constructs:      {len(result.qc_constructs)}",
        f"Runtime / peak memory:        {result.seconds:.1f} s / {result.peak_gb:.2f} GB",
        "",
        "Pool summary",
        "------------",
    ]
    for p in range(opt.num_pools):
        plabel = opt.pool_label(p)
        n_oligos = opt.burdens[p].size
        n_juncs = sum(1 for a in opt.assignments if a.pool_idx == p)
        lines.append(
            f"  {plabel}: {n_oligos} oligonucleotides, {n_juncs} primary junctions, "
            f"dimer_burden = {opt.burdens[p].loss:.6f}"
        )

    if result.pool_split_reasons:
        lines.extend(["", "Wild-type transcript conflicts separating pools", "-----------------------------------------------"])
        for reason in result.pool_split_reasons:
            lines.append(f"  - {reason}")

    # Clinical attention items.
    attention: List[str] = []
    if result.uncovered:
        attention.append(f"{len(result.uncovered)} junction(s) could not be covered; see {s.prefix}.uncovered_junctions.tsv.")
    ptd_pairs = sorted({ep.pair_label for ep in primary_eps if ep.junction_class == "itd_ptd"})
    if ptd_pairs:
        attention.append(
            f"PTD/iAmp target(s) ({', '.join(ptd_pairs)}) share exon back-splice topology with endogenous circRNA "
            f"under random-hexamer RT; call quantitatively above validated normal-marrow VAF/ratio cutoff."
        )
    relaxed = [r[1] for r in primer_rows if int(r[17]) > 0]
    if relaxed:
        attention.append(f"{len(set(relaxed))} primer(s) used relaxed Tier 1/2 limits: {', '.join(sorted(set(relaxed)))}.")
    paralog_primers = [f"{r[1]} ({r[5]})" for r in primer_rows if "," in r[5]]
    if paralog_primers:
        attention.append(f"Paralog-shared primer(s) declared: {', '.join(sorted(set(paralog_primers)))}.")
    if result.flagged_after_polish > 0:
        attention.append(
            f"{result.flagged_after_polish} 3' interaction(s) <= {s.flag_dimer_dg:.1f} kcal/mol remain; "
            f"inspect {s.prefix}.interactions.tsv."
        )

    lines.extend(["", "Items to inspect before ordering", "--------------------------------"])
    if attention:
        for item in attention:
            lines.append(f"  - {item}")
    else:
        lines.append("  - None. All selected junctions covered in primary window with strict Tier-0 primers.")
    lines.append("")
    return "\n".join(lines)
