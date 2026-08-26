#!/usr/bin/env python3
"""
design_primers.py — design intron-spanning qPCR primer pairs with Biopython.

INPUT   annotation/  (written by make_exon_gff.py)
OUTPUT  primers/qpcr_primers.tsv          the final table: one best pair per gene
        primers/primer_alternatives.tsv   the next best pairs per gene
        primers/primers.fasta             ready to paste into an order form
        primers/amplicons.fasta           the expected cDNA products
        primers/primer_report.txt         per-gene narrative, incl. failures

WHAT "INTRON-SPANNING" MEANS HERE
    Two accepted designs, both of which stop genomic DNA from giving a signal:

    junction-spanning   one primer straddles an exon-exon junction. Half of it
                        has no contiguous match in the genome, so it cannot
                        prime on gDNA at all. Strongest option.
    intron-flanking     the two primers sit in neighbouring exons. On cDNA the
                        product is short; on gDNA it also contains the intron,
                        so with an intron of >= MIN_GDNA_INTRON bp there is no
                        product under standard qPCR extension times.

    A gene with a single-exon transcript has neither option — it is reported as
    NOT POSSIBLE rather than silently given a non-specific pair.

THERMODYNAMICS
    Tm is the nearest-neighbour Tm of SantaLucia (1998) via Biopython's
    MeltingTemp.Tm_NN (DNA_NN3), with the salt correction of Owczarzy (2008)
    at the ionic conditions of a typical qPCR master mix (see PCR_CONDITIONS).
    Change those values if your mix differs — Tm shifts by a degree or two.

LIMITATION — READ THIS
    This script checks the primers against each other and against the 17 target
    transcripts only. It cannot check specificity against the whole
    transcriptome. Before ordering, paste each pair into NCBI Primer-BLAST
    (mouse RefSeq RNA) and confirm a single intended product.

USAGE
    /opt/homebrew/anaconda3/bin/python design_primers.py
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass, field
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from Bio.SeqUtils import gc_fraction


# =====================================================================
# Design criteria — edit these to retune the whole run
# =====================================================================

PCR_CONDITIONS = dict(
    nn_table=mt.DNA_NN3,   # SantaLucia (1998) unified nearest-neighbour set
    Na=50,                 # mM monovalent cation
    Mg=3.0,                # mM MgCl2, typical SYBR/probe master mix
    dNTPs=0.8,             # mM total dNTP
    dnac1=250,             # nM primer (in large excess)
    dnac2=0,               # nM template
    saltcorr=7,            # Owczarzy et al. (2008) correction
)

PRIMER_LEN = (18, 25)          # min, max primer length
TM_RANGE = (58.0, 63.0)        # acceptable Tm window
TM_OPT = 60.5
TM_PAIR_MAX_DIFF = 1.5         # max |Tm_F - Tm_R| within a pair
GC_RANGE = (0.40, 0.60)
AMPLICON_RANGE = (70, 160)     # bp on cDNA; short products amplify efficiently
AMPLICON_OPT = 110
MAX_HOMOPOLYMER = 4            # reject AAAAA / GGGGG etc.
MAX_GC_CLAMP = 3               # at most 3 G/C in the last 5 nt (avoids mispriming)
MAX_SELF_ANY = 8               # complementary bases anywhere (self / cross dimer)
MAX_SELF_END = 3               # complementary bases at the 3' end — the worst kind
MIN_JUNCTION_ANCHOR = 7        # nt a junction-spanning primer must place on the
                               # SHORTER side of the junction to be gDNA-proof
MIN_GDNA_INTRON = 1000         # intron size that makes a gDNA product unamplifiable
KEEP_ALTERNATIVES = 3          # extra pairs reported per gene


# =====================================================================
# 1. Load the annotation produced by make_exon_gff.py
# =====================================================================

@dataclass
class Exon:
    number: int
    m_start: int      # 1-based inclusive, in spliced-transcript coordinates
    m_end: int
    g_start: int      # 1-based inclusive, in gene-locus coordinates
    g_end: int


@dataclass
class Gene:
    symbol: str
    gene_id: str
    transcript: str
    seq: str = ""                      # the spliced transcript
    exons: list[Exon] = field(default_factory=list)
    junctions: list[dict] = field(default_factory=list)
    cds_start: int = 0                 # 1-based position of the A of the ATG
    cds_end: int = 0

    def intron_after(self, exon_number: int) -> int:
        """Length of the intron following the given exon (0 if none)."""
        for junction in self.junctions:
            if junction["Intron"] == exon_number:
                return junction["intron_length_bp"]
        return 0

    def to_genomic(self, m_pos: int) -> int:
        """Translate a transcript coordinate into a gene-locus coordinate."""
        for exon in self.exons:
            if exon.m_start <= m_pos <= exon.m_end:
                return exon.g_start + (m_pos - exon.m_start)
        raise ValueError(f"{self.symbol}: position {m_pos} is outside the transcript")

    def junction_positions(self) -> list[int]:
        """mRNA positions of the LAST base of each exon that is followed by an intron."""
        return [j["mRNA_junction_after"] for j in self.junctions]


def load_genes(anndir: Path) -> dict[str, Gene]:
    """Rebuild the gene models from spliced_transcripts.fasta + the two TSVs."""
    genes: dict[str, Gene] = {}

    # --- transcripts (mRNA coordinates are defined against this file) ---
    from Bio import SeqIO
    for record in SeqIO.parse(anndir / "spliced_transcripts.fasta", "fasta"):
        symbol, gene_field, transcript, _kind = record.id.split("|")
        gene_id = gene_field.split(":")[1]
        gene = Gene(symbol=symbol, gene_id=gene_id, transcript=transcript,
                    seq=str(record.seq).upper())
        # The header carries "CDS=start-end" in transcript coordinates.
        for token in record.description.split():
            if token.startswith("CDS="):
                start, end = token[4:].split("-")
                gene.cds_start, gene.cds_end = int(start), int(end)
        genes[gene_id] = gene

    # --- exons ---------------------------------------------------------
    with (anndir / "exon_map.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gene = genes.get(row["GeneID"])
            if gene is None:
                continue
            gene.exons.append(Exon(
                number=int(row["Exon"]),
                m_start=int(row["mRNA_start"]), m_end=int(row["mRNA_end"]),
                g_start=int(row["Gene_start"]), g_end=int(row["Gene_end"]),
            ))

    # --- junctions -----------------------------------------------------
    with (anndir / "junctions.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gene = genes.get(row["GeneID"])
            if gene is None:
                continue
            gene.junctions.append({
                "Junction": row["Junction"],
                "mRNA_junction_after": int(row["mRNA_junction_after"]),
                "Intron": int(row["Intron"]),
                "intron_length_bp": int(row["intron_length_bp"]),
                "splice_class": row["splice_class"],
                "in_CDS": row["in_CDS"],
            })

    for gene in genes.values():
        gene.exons.sort(key=lambda e: e.number)
        gene.junctions.sort(key=lambda j: j["Intron"])

    return genes


# =====================================================================
# 2. Primer-level quality: Tm, GC, runs, hairpins, dimers
# =====================================================================

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "X"}


def longest_homopolymer(seq: str) -> int:
    """Length of the longest single-base run — long runs slip and mis-prime."""
    best = run = 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        best = max(best, run)
    return best


def complementarity(seq_a: str, seq_b: str) -> tuple[int, int]:
    """
    Cheap stand-in for Primer3's self_any / self_end scores.

    Slides seq_b (already reversed) along seq_a in every ungapped register and
    counts complementary base pairs. Returns:
        any_score  best number of complementary bases in any register
        end_score  complementary bases involving the 3' end of seq_a, which is
                   what actually gets extended and so matters far more.
    """
    reverse_b = seq_b[::-1]
    best_any = 0
    best_end = 0

    for offset in range(-len(reverse_b) + 1, len(seq_a)):
        matches = 0
        end_matches = 0
        for i, base in enumerate(seq_a):
            j = i - offset
            if 0 <= j < len(reverse_b) and COMPLEMENT.get(base) == reverse_b[j]:
                matches += 1
                # the last 4 nt of seq_a = its 3' end
                if i >= len(seq_a) - 4:
                    end_matches += 1
        best_any = max(best_any, matches)
        best_end = max(best_end, end_matches)

    return best_any, best_end


def hairpin_score(seq: str) -> int:
    """Longest self-complementary stem that could fold back with a >=3 nt loop."""
    best = 0
    n = len(seq)
    for stem in range(3, 8):
        for i in range(0, n - 2 * stem - 3 + 1):
            left = seq[i:i + stem]
            for j in range(i + stem + 3, n - stem + 1):
                right = seq[j:j + stem]
                if all(COMPLEMENT.get(a) == b
                       for a, b in zip(left, reversed(right))):
                    best = max(best, stem)
    return best


@dataclass
class Primer:
    seq: str
    start: int            # 1-based inclusive, transcript coordinates
    end: int
    orientation: str      # "F" or "R"
    tm: float
    gc: float
    spans_junction: int = 0    # mRNA position of the junction it straddles, else 0
    anchor: int = 0            # nt on the shorter side of that junction
    penalty: float = 0.0

    @property
    def length(self) -> int:
        return len(self.seq)


def make_primer(transcript: str, start: int, end: int, orientation: str,
                junction_positions: tuple[int, ...] = ()) -> Primer | None:
    """
    Build a Primer from a transcript window, applying every single-primer filter.
    Returns None if the candidate fails any of them.

    `seq` is always written 5'->3' as it will be ordered: the reverse primer is
    the reverse complement of the transcript window.
    """
    window = transcript[start - 1:end]
    if "N" in window:
        return None

    seq = window if orientation == "F" else str(Seq(window).reverse_complement())

    gc = gc_fraction(seq)
    if not GC_RANGE[0] <= gc <= GC_RANGE[1]:
        return None
    if longest_homopolymer(seq) > MAX_HOMOPOLYMER:
        return None
    # GC clamp: a G or C at the 3' end helps, but 4-5 of them promote mispriming.
    if sum(1 for base in seq[-5:] if base in "GC") > MAX_GC_CLAMP:
        return None
    if seq[-1] not in "GC":            # prefer a 3'-terminal G/C
        return None

    tm = mt.Tm_NN(seq, **PCR_CONDITIONS)
    if not TM_RANGE[0] <= tm <= TM_RANGE[1]:
        return None

    self_any, self_end = complementarity(seq, seq)
    if self_any > MAX_SELF_ANY or self_end > MAX_SELF_END:
        return None
    if hairpin_score(seq) >= 5:
        return None

    # Does this primer straddle ANY exon-exon junction (not only the one being
    # targeted)? A primer that does has no contiguous genomic match and is
    # therefore gDNA-proof — but only if enough of it sits on the shorter side.
    # With a 2-3 nt overhang the rest still anneals to genomic DNA and primes.
    for junction_pos in junction_positions:
        if start <= junction_pos < end:
            anchor = min(junction_pos - start + 1, end - junction_pos)
            if anchor < MIN_JUNCTION_ANCHOR:
                return None            # partial genomic annealing: unusable
            primer_spans, primer_anchor_nt = junction_pos, anchor
            break
    else:
        primer_spans, primer_anchor_nt = 0, 0

    primer = Primer(seq=seq, start=start, end=end, orientation=orientation,
                    tm=tm, gc=gc, spans_junction=primer_spans,
                    anchor=primer_anchor_nt)
    # Lower is better: distance from the ideal primer.
    primer.penalty = (abs(tm - TM_OPT) * 1.0
                      + abs(gc - 0.50) * 10.0
                      + abs(len(seq) - 20) * 0.2
                      + self_any * 0.15 + self_end * 0.6)
    return primer


# =====================================================================
# 3. Candidate generation around one junction
# =====================================================================

def candidates_near(gene: Gene, junction_pos: int) -> tuple[list[Primer], list[Primer]]:
    """
    Every acceptable forward primer ending at or before the junction, and every
    acceptable reverse primer starting after it, within one amplicon's reach.

    A primer that straddles the junction is tagged with `spans_junction`, but
    only if it puts at least MIN_JUNCTION_ANCHOR nt on the shorter side — with
    fewer, the primer can still anneal to genomic DNA and the design is void.
    """
    transcript = gene.seq
    reach = AMPLICON_RANGE[1]
    all_junctions = tuple(gene.junction_positions())
    forwards: list[Primer] = []
    reverses: list[Primer] = []

    # --- forward primers: must start within reach and cover the junction ---
    for length in range(PRIMER_LEN[0], PRIMER_LEN[1] + 1):
        for start in range(max(1, junction_pos - reach + 1),
                           min(junction_pos, len(transcript) - length + 1) + 1):
            end = start + length - 1
            if end > len(transcript):
                break
            primer = make_primer(transcript, start, end, "F", all_junctions)
            if primer is not None:
                forwards.append(primer)

    # --- reverse primers: must end after the junction ------------------
    for length in range(PRIMER_LEN[0], PRIMER_LEN[1] + 1):
        for end in range(junction_pos + 1,
                         min(len(transcript), junction_pos + reach) + 1):
            start = end - length + 1
            if start < 1:
                continue
            primer = make_primer(transcript, start, end, "R", all_junctions)
            if primer is not None:
                reverses.append(primer)

    # Keep the search tractable: only the most promising candidates get paired.
    forwards.sort(key=lambda p: p.penalty)
    reverses.sort(key=lambda p: p.penalty)
    return forwards[:60], reverses[:60]


# =====================================================================
# 4. Pairing and scoring
# =====================================================================

@dataclass
class Pair:
    gene: Gene
    forward: Primer
    reverse: Primer
    junction_pos: int
    junction_label: str
    intron_bp: int
    strategy: str
    amplicon: str
    gdna_bp: int | None      # expected genomic product size, None = no product
    cross_any: int
    cross_end: int
    penalty: float
    warnings: list[str] = field(default_factory=list)
    gdna_proof: bool = True   # False = genomic DNA WILL give the same product

    @property
    def product_bp(self) -> int:
        return len(self.amplicon)


def build_pair(gene: Gene, forward: Primer, reverse: Primer,
               junction: dict) -> Pair | None:
    """Combine two primers into a scored pair, or reject the combination."""
    if forward.end >= reverse.start:            # primers must not overlap
        return None

    product_bp = reverse.end - forward.start + 1
    if not AMPLICON_RANGE[0] <= product_bp <= AMPLICON_RANGE[1]:
        return None
    if abs(forward.tm - reverse.tm) > TM_PAIR_MAX_DIFF:
        return None

    # Cross-dimer between the two primers (3'-end complementarity is the killer).
    cross_any, cross_end = complementarity(forward.seq, reverse.seq)
    if cross_any > MAX_SELF_ANY or cross_end > MAX_SELF_END:
        return None

    junction_pos = junction["mRNA_junction_after"]
    # Either primer crossing ANY junction makes the pair gDNA-proof.
    spanning = bool(forward.spans_junction or reverse.spans_junction)

    # --- genomic product size ------------------------------------------
    # A junction-spanning primer has no contiguous genomic target at all.
    # Otherwise, translate both ends into gene-locus coordinates: the distance
    # between them there includes every intron the amplicon crosses.
    if spanning:
        strategy = "junction-spanning primer"
        gdna_bp = None      # the primer has no contiguous target in the genome
    else:
        strategy = "intron-flanking pair"
        gdna_bp = gene.to_genomic(reverse.end) - gene.to_genomic(forward.start) + 1
        if gdna_bp < MIN_GDNA_INTRON:
            return None      # genomic DNA would amplify too: not gDNA-proof

    warnings: list[str] = []
    if junction["splice_class"] != "canonical":
        warnings.append(f"non-canonical splice site ({junction['splice_class']})")
    if junction["in_CDS"] != "yes":
        warnings.append("junction lies in a UTR")

    penalty = (forward.penalty + reverse.penalty
               + abs(forward.tm - reverse.tm) * 2.0
               + abs(product_bp - AMPLICON_OPT) * 0.05
               + cross_any * 0.15 + cross_end * 0.6
               # prefer the strictly gDNA-proof design and CDS junctions
               + (0.0 if spanning else 2.0)
               + (0.0 if junction["in_CDS"] == "yes" else 1.5)
               + (0.0 if junction["splice_class"] == "canonical" else 1.0))

    return Pair(
        gene=gene, forward=forward, reverse=reverse,
        junction_pos=junction_pos, junction_label=junction["Junction"],
        intron_bp=junction["intron_length_bp"], strategy=strategy,
        amplicon=gene.seq[forward.start - 1:reverse.end],
        gdna_bp=gdna_bp, cross_any=cross_any, cross_end=cross_end,
        penalty=penalty, warnings=warnings,
    )


def design_single_exon(gene: Gene) -> list[Pair]:
    """
    Fallback for a transcript with no introns (e.g. Htr1a).

    There is no junction to span and no intron to hide behind, so the primers
    amplify cDNA and genomic DNA identically — the assay is only valid with
    DNase-treated RNA and a no-RT control. Everything else (Tm, GC, dimers,
    amplicon size) is held to the same standard as the intron-spanning designs.

    The search is restricted to the CDS: it is the best-conserved part of the
    transcript and avoids UTR ends that differ between transcript versions.
    """
    transcript = gene.seq
    lo = gene.cds_start or 1
    hi = gene.cds_end or len(transcript)

    forwards: list[Primer] = []
    reverses: list[Primer] = []
    for length in range(PRIMER_LEN[0], PRIMER_LEN[1] + 1):
        for start in range(lo, hi - length + 2):
            end = start + length - 1
            # No junctions exist, so nothing can be tagged as junction-spanning.
            primer = make_primer(transcript, start, end, "F")
            if primer is not None:
                forwards.append(primer)
            primer = make_primer(transcript, start, end, "R")
            if primer is not None:
                reverses.append(primer)

    forwards.sort(key=lambda p: p.penalty)
    reverses.sort(key=lambda p: p.penalty)

    pairs: list[Pair] = []
    for forward in forwards[:120]:
        for reverse in reverses[:120]:
            if forward.end >= reverse.start:
                continue
            product_bp = reverse.end - forward.start + 1
            if not AMPLICON_RANGE[0] <= product_bp <= AMPLICON_RANGE[1]:
                continue
            if abs(forward.tm - reverse.tm) > TM_PAIR_MAX_DIFF:
                continue
            cross_any, cross_end = complementarity(forward.seq, reverse.seq)
            if cross_any > MAX_SELF_ANY or cross_end > MAX_SELF_END:
                continue

            penalty = (forward.penalty + reverse.penalty
                       + abs(forward.tm - reverse.tm) * 2.0
                       + abs(product_bp - AMPLICON_OPT) * 0.05
                       + cross_any * 0.15 + cross_end * 0.6)

            pairs.append(Pair(
                gene=gene, forward=forward, reverse=reverse,
                junction_pos=0, junction_label="none (single exon)",
                intron_bp=0,
                strategy="NOT intron-spanning (single-exon gene)",
                amplicon=transcript[forward.start - 1:reverse.end],
                # Single exon: the genomic product is the SAME size as the cDNA
                # one, so genomic contamination is indistinguishable by melt or
                # size. This is the design that needs DNase + a no-RT control.
                gdna_bp=product_bp,
                cross_any=cross_any, cross_end=cross_end, penalty=penalty,
                warnings=["genomic DNA gives an identical product — "
                          "requires DNase-treated RNA AND a no-RT control"],
                gdna_proof=False,
            ))

    pairs.sort(key=lambda p: p.penalty)

    # Keep spatially distinct alternatives (>=40 nt apart) rather than near-copies.
    selected: list[Pair] = []
    for pair in pairs:
        if all(abs(pair.forward.start - kept.forward.start) >= 40 for kept in selected):
            selected.append(pair)
        if len(selected) > KEEP_ALTERNATIVES:
            break
    return selected


def design_for_gene(gene: Gene) -> tuple[list[Pair], str]:
    """
    Return (pairs sorted best-first, reason-if-impossible).

    Junctions are tried best-first (largest intron, CDS first) and the search
    stops once enough good pairs have been found, so common genes are fast.
    """
    if not gene.junctions:
        # No junction exists. Rather than returning nothing, design a
        # conventional pair and label it loudly as not gDNA-proof.
        pairs = design_single_exon(gene)
        if pairs:
            return pairs, ""
        return [], ("single-exon transcript and no pair met the Tm/GC/dimer "
                    "criteria within the CDS")

    # Try the most useful junctions first: coding, big intron, canonical.
    ordered = sorted(
        gene.junctions,
        key=lambda j: (j["in_CDS"] == "yes",
                       j["splice_class"] == "canonical",
                       min(j["intron_length_bp"], 50000)),
        reverse=True,
    )

    pairs: list[Pair] = []
    productive_junctions = 0
    for junction in ordered:
        forwards, reverses = candidates_near(gene, junction["mRNA_junction_after"])
        found_here = len(pairs)
        for forward in forwards:
            for reverse in reverses:
                pair = build_pair(gene, forward, reverse, junction)
                if pair is not None:
                    pairs.append(pair)
        if len(pairs) > found_here:
            productive_junctions += 1
        # Stop once several DIFFERENT junctions have yielded pairs, so every
        # gene gets genuine fallbacks if the first pair fails in the lab.
        if productive_junctions > KEEP_ALTERNATIVES:
            break

    pairs.sort(key=lambda p: p.penalty)

    if not pairs:
        return [], ("no primer pair satisfied the Tm/GC/dimer criteria at any "
                    "junction — relax TM_RANGE or AMPLICON_RANGE and re-run")

    # Keep the best pair plus distinct alternatives (different junctions first).
    selected: list[Pair] = []
    used_junctions: set[str] = set()
    for pair in pairs:
        if pair.junction_label not in used_junctions:
            selected.append(pair)
            used_junctions.add(pair.junction_label)
        if len(selected) > KEEP_ALTERNATIVES:
            break
    return selected, ""


# =====================================================================
# 5. Output
# =====================================================================

COLUMNS = [
    "Gene", "GeneID", "Transcript", "Design", "Exon_junction", "Intron_bp",
    "Forward_primer", "F_start", "F_end", "F_len", "F_Tm", "F_GC",
    "Reverse_primer", "R_start", "R_end", "R_len", "R_Tm", "R_GC",
    "Tm_diff", "Amplicon_bp", "Amplicon_GC", "gDNA_product_bp",
    "Junction_anchor_nt", "Warnings",
]


def pair_row(pair: Pair, rank: int | None = None) -> dict:
    """Flatten one Pair into the output table."""
    f, r = pair.forward, pair.reverse
    anchor = f.anchor or r.anchor
    row = {
        "Gene": pair.gene.symbol,
        "GeneID": pair.gene.gene_id,
        "Transcript": pair.gene.transcript,
        "Design": pair.strategy,
        "Exon_junction": f"exons {pair.junction_label}",
        "Intron_bp": pair.intron_bp,
        "Forward_primer": f.seq, "F_start": f.start, "F_end": f.end,
        "F_len": f.length, "F_Tm": f"{f.tm:.1f}", "F_GC": f"{f.gc*100:.0f}%",
        "Reverse_primer": r.seq, "R_start": r.start, "R_end": r.end,
        "R_len": r.length, "R_Tm": f"{r.tm:.1f}", "R_GC": f"{r.gc*100:.0f}%",
        "Tm_diff": f"{abs(f.tm - r.tm):.1f}",
        "Amplicon_bp": pair.product_bp,
        "Amplicon_GC": f"{gc_fraction(pair.amplicon)*100:.0f}%",
        # None = the primer cannot anneal to genomic DNA at all.
        "gDNA_product_bp": ("none (primer spans the junction)"
                            if pair.gdna_bp is None
                            else f"{pair.gdna_bp:,} (too long to amplify)"
                            if pair.gdna_proof
                            else f"{pair.gdna_bp:,} (SAME as cDNA — not gDNA-proof)"),
        "Junction_anchor_nt": anchor or "",
        "Warnings": "; ".join(pair.warnings),
    }
    if rank is not None:
        row["Rank"] = rank
    return row


def cross_check(pairs: list[Pair]) -> dict[str, list[str]]:
    """
    Local specificity screen: does any primer match a DIFFERENT target
    transcript exactly? This is a weak test (it only covers these 17 genes) but
    it catches the obvious paralogue trap, e.g. Camk2a vs Camk2b.
    """
    hits: dict[str, list[str]] = {}
    transcripts = {p.gene.symbol: p.gene.seq for p in pairs}

    for pair in pairs:
        found = []
        for primer in (pair.forward, pair.reverse):
            # Search both strands of every other transcript.
            query = primer.seq
            rc = str(Seq(query).reverse_complement())
            for symbol, seq in transcripts.items():
                if symbol == pair.gene.symbol:
                    continue
                if query in seq or rc in seq:
                    found.append(f"{primer.orientation}->{symbol}")
        if found:
            hits[pair.gene.symbol] = found
    return hits


def write_outputs(results: dict[str, tuple[list[Pair], str]], outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)

    best = [pairs[0] for pairs, _ in results.values() if pairs]
    impossible = {sym: reason for sym, (pairs, reason) in results.items() if not pairs}
    off_target = cross_check(best)

    # --- final table ---------------------------------------------------
    with (outdir / "qpcr_primers.tsv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for pair in best:
            row = pair_row(pair)
            if pair.gene.symbol in off_target:
                extra = "matches another target: " + ", ".join(off_target[pair.gene.symbol])
                row["Warnings"] = "; ".join(filter(None, [row["Warnings"], extra]))
            writer.writerow(row)
        # Genes with no possible design still get a row, so the table is complete.
        for symbol, reason in impossible.items():
            writer.writerow({c: "" for c in COLUMNS} |
                            {"Gene": symbol, "Design": "NOT POSSIBLE", "Warnings": reason})

    # --- alternatives ---------------------------------------------------
    with (outdir / "primer_alternatives.tsv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["Rank"] + COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for pairs, _ in results.values():
            for rank, pair in enumerate(pairs, start=1):
                writer.writerow(pair_row(pair, rank=rank))

    # --- FASTA: primers to order, and the products to expect -------------
    with (outdir / "primers.fasta").open("w", encoding="utf-8") as fh:
        for pair in best:
            g = pair.gene.symbol
            fh.write(f">{g}_F {pair.forward.seq and ''}Tm={pair.forward.tm:.1f} "
                     f"pos={pair.forward.start}-{pair.forward.end}\n{pair.forward.seq}\n")
            fh.write(f">{g}_R Tm={pair.reverse.tm:.1f} "
                     f"pos={pair.reverse.start}-{pair.reverse.end}\n{pair.reverse.seq}\n")

    with (outdir / "amplicons.fasta").open("w", encoding="utf-8") as fh:
        for pair in best:
            fh.write(f">{pair.gene.symbol}_amplicon {pair.product_bp}bp "
                     f"exons_{pair.junction_label} {pair.strategy}\n")
            for i in range(0, len(pair.amplicon), 70):
                fh.write(pair.amplicon[i:i + 70] + "\n")

    # --- narrative report ------------------------------------------------
    with (outdir / "primer_report.txt").open("w", encoding="utf-8") as fh:
        fh.write("INTRON-SPANNING qPCR PRIMERS\n" + "=" * 78 + "\n\n")
        fh.write(f"Designed with Biopython MeltingTemp (SantaLucia 1998, DNA_NN3)\n")
        fh.write(f"at Na={PCR_CONDITIONS['Na']} mM, Mg={PCR_CONDITIONS['Mg']} mM, "
                 f"dNTP={PCR_CONDITIONS['dNTPs']} mM, primer="
                 f"{PCR_CONDITIONS['dnac1']} nM.\n")
        fh.write(f"Criteria: length {PRIMER_LEN[0]}-{PRIMER_LEN[1]} nt, "
                 f"Tm {TM_RANGE[0]}-{TM_RANGE[1]} C (pair diff <= {TM_PAIR_MAX_DIFF}), "
                 f"GC {GC_RANGE[0]:.0%}-{GC_RANGE[1]:.0%}, "
                 f"amplicon {AMPLICON_RANGE[0]}-{AMPLICON_RANGE[1]} bp.\n\n")

        for symbol, (pairs, reason) in sorted(results.items()):
            if not pairs:
                fh.write(f"{symbol}: *** NOT POSSIBLE ***\n  {reason}\n\n")
                continue
            pair = pairs[0]
            fh.write(f"{symbol} ({pair.gene.transcript}) — {pair.strategy}\n")
            fh.write(f"  exons {pair.junction_label}, intron {pair.intron_bp:,} bp\n")
            fh.write(f"  F  {pair.forward.seq}  Tm {pair.forward.tm:.1f} C  "
                     f"GC {pair.forward.gc:.0%}  pos {pair.forward.start}-{pair.forward.end}\n")
            fh.write(f"  R  {pair.reverse.seq}  Tm {pair.reverse.tm:.1f} C  "
                     f"GC {pair.reverse.gc:.0%}  pos {pair.reverse.start}-{pair.reverse.end}\n")
            gdna = ("no product" if pair.gdna_bp is None
                    else f"{pair.gdna_bp:,} bp"
                    + ("" if pair.gdna_proof else "  <-- IDENTICAL to the cDNA product"))
            fh.write(f"  product {pair.product_bp} bp on cDNA; on gDNA: {gdna}\n")
            if pair.forward.anchor or pair.reverse.anchor:
                side = "F" if pair.forward.anchor else "R"
                fh.write(f"  {side} straddles the junction with "
                         f"{pair.forward.anchor or pair.reverse.anchor} nt on the short side\n")
            if pair.warnings:
                fh.write(f"  warnings: {'; '.join(pair.warnings)}\n")
            if symbol in off_target:
                fh.write(f"  !! also matches: {', '.join(off_target[symbol])}\n")
            fh.write(f"  alternatives available: {len(pairs) - 1}\n\n")

        fh.write("\nBEFORE ORDERING\n")
        fh.write("  Run each pair through NCBI Primer-BLAST against mouse RefSeq RNA.\n")
        fh.write("  This script only screened the primers against these targets.\n")

    # --- console ---------------------------------------------------------
    print()
    print(f"Designed    : {len(best)}/{len(results)} genes")
    print(f"Final table : {outdir/'qpcr_primers.tsv'}")
    print(f"Alternatives: {outdir/'primer_alternatives.tsv'}")
    print(f"FASTA       : {outdir/'primers.fasta'}, {outdir/'amplicons.fasta'}")
    print(f"Report      : {outdir/'primer_report.txt'}")
    spanning = sum(1 for p in best if p.gdna_bp is None)
    not_proof = [p.gene.symbol for p in best if not p.gdna_proof]
    print(f"Design mix  : {spanning} junction-spanning, "
          f"{len(best) - spanning - len(not_proof)} intron-flanking, "
          f"{len(not_proof)} not gDNA-proof")
    if not_proof:
        print(f"DNase REQ'D : {', '.join(not_proof)} — single-exon gene, "
              f"genomic DNA gives an identical product")
    if off_target:
        print(f"Cross-match : {', '.join(off_target)} — check Primer-BLAST")
    if impossible:
        print("NOT POSSIBLE:")
        for symbol, reason in impossible.items():
            print(f"  - {symbol}: {reason}")


# =====================================================================
# 6. Main
# =====================================================================

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Design intron-spanning qPCR primers with Biopython.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--anndir", type=Path, default=Path("annotation"),
                        help="directory written by make_exon_gff.py")
    parser.add_argument("--outdir", type=Path, default=Path("primers"))
    args = parser.parse_args(argv)

    genes = load_genes(args.anndir)
    print(f"Loaded {len(genes)} gene models from {args.anndir}\n")

    results: dict[str, tuple[list[Pair], str]] = {}
    for index, gene in enumerate(genes.values(), start=1):
        print(f"[{index}/{len(genes)}] {gene.symbol}", end=" ", flush=True)
        pairs, reason = design_for_gene(gene)
        results[gene.symbol] = (pairs, reason)
        if pairs:
            best = pairs[0]
            print(f"-> exons {best.junction_label}, {best.product_bp} bp, "
                  f"Tm {best.forward.tm:.1f}/{best.reverse.tm:.1f} "
                  f"({best.strategy})")
        else:
            print(f"-> NOT POSSIBLE ({reason.split(chr(10))[0][:60]})")

    write_outputs(results, args.outdir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
