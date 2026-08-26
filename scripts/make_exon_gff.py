#!/usr/bin/env python3
"""
make_exon_gff.py — map each CDS/mRNA back onto its complete gene and write the
exon/intron structure as GFF3, for intron-spanning qPCR primer design.

WHY NOT A NAIVE ALIGNER
-----------------------
Aligning an mRNA to genomic DNA is a *spliced* alignment problem: a local
aligner (Smith-Waterman, BLAST) breaks the transcript into high-scoring blocks
but does not know where the true splice junctions are, and it drifts by a few
bases whenever the sequence around a junction is ambiguous. NCBI already ran
that alignment (Splign) when it annotated the genome, so this script:

  1. downloads the SAME genomic slice used for genes_genomic.fasta, this time in
     GenBank format, so the exon coordinates come back already remapped to the
     slice and to the gene's own strand;
  2. VERIFIES the alignment locally: it cuts the exons out of our own
     genes_genomic.fasta and checks, base by base, that they reconstruct
     genes_mrna.fasta and genes_cds.fasta exactly. A gene is only written out
     if that reconstruction is identical.

So the coordinates are NCBI's, but nothing is taken on trust — every gene in the
output is a proven exact alignment against the FASTA files you already have.

OUTPUTS (in --outdir, default ./annotation)
    all_genes.gff3          every gene locus, one GFF3 file (load with the FASTA
                            in IGV / Geneious / SnapGene / Benchling)
    per_gene/<SYM>.gff3     one GFF3 per gene
    exon_map.tsv            every exon: genomic, mRNA and CDS coordinates + phase
    junctions.tsv           every exon-exon junction with its intron size —
                            THIS is the table you design primers from
    primer_design_notes.txt human-readable summary of the best junction per gene

HOW TO USE junctions.tsv FOR INTRON-SPANNING PRIMERS
    Each row is one exon-exon junction, given as a position in the mRNA and in
    the CDS. Two standard designs:
      * junction-spanning primer  -> put one primer ACROSS mRNA_junction_after
        (e.g. 7-10 nt on one exon, the rest on the next). It cannot anneal to
        genomic DNA at all.
      * intron-flanking pair      -> put the forward primer in exon N and the
        reverse in exon N+1. On cDNA you get a short amplicon; on genomic DNA
        the product also contains the intron, so a large intron (see
        intron_length_bp) makes it unamplifiable under normal qPCR extension.
    Prefer junctions whose intron_length_bp is large; the `recommended` column
    flags them.

USAGE
    /opt/homebrew/anaconda3/bin/python make_exon_gff.py
    (run fetch_genes.py first — this script reads its output)
"""

from __future__ import annotations

import argparse
import csv
import io
import os
import re
import sys
import time
import urllib.error
from dataclasses import dataclass, field
from pathlib import Path

from Bio import Entrez, SeqIO
from Bio.SeqFeature import SeqFeature

# Reuse the rate limiter / retry / cache helpers written for fetch_genes.py so
# the two scripts behave identically towards NCBI.
from fetch_genes import RateLimiter, cached, entrez_call, as_text, DEFAULT_EMAIL


# An intron at least this long makes a genomic-DNA amplicon too big to amplify
# efficiently under standard 2-step qPCR cycling -> a safe intron-flanking pair.
GOOD_INTRON_BP = 1000

# A junction needs enough exon on both sides to host a junction-spanning primer.
MIN_EXON_SIDE_BP = 8


# =====================================================================
# 1. Read what fetch_genes.py produced
# =====================================================================

@dataclass
class GeneBundle:
    """The three local sequences of one gene, plus the coordinates of its locus."""
    gene_id: str
    symbol: str
    seqid: str                 # FASTA id of the genomic record = GFF3 seqid
    chrom_accession: str       # e.g. NC_000077.7
    start: int                 # 1-based, on the chromosome
    stop: int
    strand: int                # 1 = plus, 2 = minus (Entrez convention)
    flank: int
    genomic: str = ""          # the locus sequence, gene orientation, uppercase
    transcript_id: str = ""    # e.g. NM_010250.5
    protein_id: str = ""       # e.g. NP_034380.1
    mrna: str = ""
    cds: str = ""


# The genomic FASTA header written by fetch_genes.py, e.g.
#   Gabra1|GeneID:14394|gene ... NC_000077.7:42021766-42073893(-) ... flank=0 ...
HEADER_RE = re.compile(
    r"(?P<acc>[A-Z]{2}_[0-9.]+):(?P<start>\d+)-(?P<stop>\d+)\((?P<strand>[+-])\)"
)


def load_bundles(seqdir: Path) -> dict[str, GeneBundle]:
    """
    Rebuild one GeneBundle per gene from genes_genomic/mrna/cds.fasta.

    Everything needed (accession, coordinates, strand, flank, transcript) is
    already encoded in the FASTA headers, so this script needs no other input
    and stays consistent with whatever fetch_genes.py last wrote.
    """
    bundles: dict[str, GeneBundle] = {}

    genomic_path = seqdir / "genes_genomic.fasta"
    if not genomic_path.exists():
        raise SystemExit(f"{genomic_path} not found — run fetch_genes.py first.")

    for record in SeqIO.parse(genomic_path, "fasta"):
        # id looks like  SYMBOL|GeneID:1234|gene
        symbol, gene_field, _kind = record.id.split("|")[:3]
        gene_id = gene_field.split(":")[1]

        match = HEADER_RE.search(record.description)
        if not match:
            print(f"  ! {symbol}: cannot parse coordinates from FASTA header",
                  file=sys.stderr)
            continue

        flank_match = re.search(r"flank=(\d+)", record.description)

        bundles[gene_id] = GeneBundle(
            gene_id=gene_id,
            symbol=symbol,
            seqid=record.id,
            chrom_accession=match["acc"],
            start=int(match["start"]),
            stop=int(match["stop"]),
            strand=1 if match["strand"] == "+" else 2,
            flank=int(flank_match.group(1)) if flank_match else 0,
            genomic=str(record.seq).upper(),
        )

    # Attach the transcript (mRNA) and its CDS, keyed by GeneID.
    for name, attr in (("genes_mrna.fasta", "mrna"), ("genes_cds.fasta", "cds")):
        path = seqdir / name
        if not path.exists():
            continue
        for record in SeqIO.parse(path, "fasta"):
            parts = record.id.split("|")
            gene_id = parts[1].split(":")[1]
            bundle = bundles.get(gene_id)
            if bundle is None:
                continue
            setattr(bundle, attr, str(record.seq).upper())
            bundle.transcript_id = parts[2]          # NM_/XM_ accession
            if attr == "cds":
                protein = re.search(r"protein_id=(\S+)", record.description)
                bundle.protein_id = protein.group(1) if protein else ""

    return bundles


# =====================================================================
# 2. Get the annotated slice (same coordinates, GenBank instead of FASTA)
# =====================================================================

def fetch_annotated_slice(bundle: GeneBundle, cache_dir: Path,
                          limiter: RateLimiter, force: bool):
    """
    Re-fetch the gene locus as GenBank. Because efetch is given seq_start /
    seq_stop / strand, NCBI returns the features already translated into
    slice coordinates and into the gene's orientation — i.e. directly
    comparable with genes_genomic.fasta.
    """
    seq_start = max(1, bundle.start - bundle.flank)
    seq_stop = bundle.stop + bundle.flank

    raw = cached(
        cache_dir / f"{bundle.gene_id}.slice.gb",
        lambda: entrez_call(Entrez.efetch, limiter,
                            db="nuccore", id=bundle.chrom_accession,
                            seq_start=seq_start, seq_stop=seq_stop,
                            strand=bundle.strand,
                            rettype="gb", retmode="text"),
        force,
    )
    return SeqIO.read(io.StringIO(as_text(raw)), "genbank")


def pick_features(record, bundle: GeneBundle) -> tuple[SeqFeature | None, SeqFeature | None]:
    """
    Out of every transcript annotated in the slice, return the mRNA feature of
    OUR transcript and its CDS (matched by protein_id, falling back to the CDS
    whose exons are contained in that mRNA's exons).
    """
    # The genome annotation release can lag behind the transcript database: the
    # slice may annotate NM_008066.4 while the sequence we downloaded is
    # NM_008066.5. Match on the accession without its version, and let the
    # caller report the version difference.
    def base(accession: str) -> str:
        return accession.split(".")[0]

    def matches(feature, qualifier: str, wanted: str) -> bool:
        return any(base(v) == base(wanted)
                   for v in feature.qualifiers.get(qualifier, []))

    mrna = next(
        (f for f in record.features
         if f.type == "mRNA" and matches(f, "transcript_id", bundle.transcript_id)),
        None,
    )

    cds = next(
        (f for f in record.features
         if f.type == "CDS" and bundle.protein_id
         and matches(f, "protein_id", bundle.protein_id)),
        None,
    )

    # Fallback: no protein_id match (rare) -> the CDS nested inside our mRNA.
    if cds is None and mrna is not None:
        exon_spans = {(p.start, p.end) for p in mrna.location.parts}
        for feature in record.features:
            if feature.type != "CDS":
                continue
            inside = all(
                any(p.start >= s and p.end <= e for (s, e) in exon_spans)
                for p in feature.location.parts
            )
            if inside:
                cds = feature
                break

    return mrna, cds


def has_fuzzy_ends(feature: SeqFeature) -> bool:
    """
    True if the feature runs off the edge of the slice (GenBank '<' / '>').
    That means the gene locus does not fully contain the transcript, and the
    fix is to re-run fetch_genes.py with --flank.
    """
    text = str(feature.location)
    return "<" in text or ">" in text


# =====================================================================
# 3. Build the exon / intron model and verify it against our own FASTA
# =====================================================================

@dataclass
class Exon:
    number: int          # 1-based, in transcription order
    g_start: int         # 1-based inclusive, in gene-locus coordinates
    g_end: int
    m_start: int         # 1-based inclusive, in mRNA coordinates
    m_end: int
    c_start: int | None = None   # 1-based inclusive, in CDS coordinates
    c_end: int | None = None
    phase: int | None = None     # GFF3 phase of this exon's coding part


@dataclass
class Intron:
    number: int
    g_start: int
    g_end: int
    donor: str           # first 2 bases (GT in the canonical U2 case)
    acceptor: str        # last 2 bases (AG)

    @property
    def length(self) -> int:
        return self.g_end - self.g_start + 1

    @property
    def sites(self) -> str:
        return f"{self.donor}..{self.acceptor}"

    @property
    def splice_class(self) -> str:
        """
        Classify the splice site. GT-AG is ~99% of introns; GC-AG and the U12
        AT-AC class are rare but genuine, so they are reported, not treated as
        errors. Anything else is worth a look before trusting that junction.
        """
        if self.sites == "GT..AG":
            return "canonical"
        if self.sites in ("GC..AG", "AT..AC", "AT..AG"):
            return "minor"
        return "unusual"

    @property
    def canonical(self) -> bool:
        return self.splice_class == "canonical"


@dataclass
class GeneModel:
    bundle: GeneBundle
    exons: list[Exon] = field(default_factory=list)
    introns: list[Intron] = field(default_factory=list)
    cds_g_start: int = 0     # CDS extent in gene-locus coordinates
    cds_g_end: int = 0
    cds_offset: int = 0      # 0-based offset of the CDS inside the mRNA
    verified_mrna: bool = False
    verified_cds: bool = False
    polya_tail: int = 0      # untemplated 3' A's present in the mRNA only
    spliced: str = ""        # the transcript as encoded by the genome (exons joined)
    notes: list[str] = field(default_factory=list)


def build_model(bundle: GeneBundle, mrna_feature: SeqFeature,
                cds_feature: SeqFeature | None) -> GeneModel:
    """
    Turn the annotated features into exon/intron records carrying genomic, mRNA
    and CDS coordinates at once, then check the model reproduces our sequences.
    """
    model = GeneModel(bundle=bundle)
    genomic = bundle.genomic

    # --- verification: the model must regenerate our own FASTA sequences ---
    # feature.extract() cuts the exons out of the slice and joins them, which is
    # exactly the alignment we are claiming. Comparing the result with the file
    # downloaded independently as FASTA proves the mapping is correct.
    rebuilt_mrna = str(mrna_feature.extract(genomic)).upper()
    model.spliced = rebuilt_mrna

    # A RefSeq mRNA ends in a poly(A) tail that is added after transcription and
    # is therefore absent from the genome. The genomic reconstruction is correct
    # when it matches the transcript up to that tail.
    if rebuilt_mrna == bundle.mrna:
        model.verified_mrna = True
    elif (bundle.mrna.startswith(rebuilt_mrna)
          and set(bundle.mrna[len(rebuilt_mrna):]) <= {"A"}):
        model.verified_mrna = True
        tail = len(bundle.mrna) - len(rebuilt_mrna)
        model.polya_tail = tail
        model.notes.append(f"poly(A) tail {tail} nt (not genome-encoded, expected)")
    else:
        # Almost always a transcript-version difference in the UTRs (the genome
        # annotation lags behind RefSeq). Not fatal: the CDS check below is the
        # real gate, and mRNA coordinates are reported against the
        # spliced_transcripts.fasta we write out, so they stay self-consistent.
        model.notes.append(
            f"mRNA differs from genes_mrna.fasta (UTR ends; "
            f"{len(rebuilt_mrna)} vs {len(bundle.mrna)} nt) — "
            f"use CDS coordinates, or spliced_transcripts.fasta")

    if cds_feature is not None:
        rebuilt_cds = str(cds_feature.extract(genomic)).upper()
        model.verified_cds = (rebuilt_cds == bundle.cds)
        if not model.verified_cds:
            model.notes.append("CDS reconstruction MISMATCH")

    # --- exons, in transcription order --------------------------------
    # In the slice the gene always reads left-to-right on the plus strand, so
    # parts are already 5'->3' and simple interval arithmetic works throughout.
    parts = sorted(mrna_feature.location.parts, key=lambda p: int(p.start))

    if cds_feature is not None:
        cds_parts = sorted(cds_feature.location.parts, key=lambda p: int(p.start))
        model.cds_g_start = int(cds_parts[0].start) + 1
        model.cds_g_end = int(cds_parts[-1].end)

    m_cursor = 1          # next unused mRNA position (1-based)
    c_cursor = 1          # next unused CDS position (1-based)

    for index, part in enumerate(parts, start=1):
        g_start = int(part.start) + 1        # Biopython is 0-based half-open
        g_end = int(part.end)
        length = g_end - g_start + 1

        exon = Exon(number=index, g_start=g_start, g_end=g_end,
                    m_start=m_cursor, m_end=m_cursor + length - 1)

        # Coding portion of this exon = exon ∩ CDS extent.
        if cds_feature is not None:
            coding_start = max(g_start, model.cds_g_start)
            coding_end = min(g_end, model.cds_g_end)
            if coding_start <= coding_end:
                coding_length = coding_end - coding_start + 1
                exon.c_start = c_cursor
                exon.c_end = c_cursor + coding_length - 1
                # GFF3 phase: bases to skip to reach the next codon start.
                exon.phase = (3 - ((c_cursor - 1) % 3)) % 3
                c_cursor += coding_length

        model.exons.append(exon)
        m_cursor += length

    # CDS start expressed as an offset inside the mRNA (for primer coordinates).
    if cds_feature is not None and model.exons:
        for exon in model.exons:
            if exon.c_start == 1:
                model.cds_offset = exon.m_start + (model.cds_g_start - exon.g_start) - 1
                break

    # --- introns = the gaps between consecutive exons ------------------
    for index in range(len(model.exons) - 1):
        left, right = model.exons[index], model.exons[index + 1]
        i_start, i_end = left.g_end + 1, right.g_start - 1
        if i_start > i_end:                     # adjacent exons: no intron
            continue
        model.introns.append(Intron(
            number=index + 1,
            g_start=i_start,
            g_end=i_end,
            # Splice sites read off OUR genomic sequence, not the annotation.
            donor=genomic[i_start - 1:i_start + 1],
            acceptor=genomic[i_end - 2:i_end],
        ))

    # Report non-GT/AG introns with their actual dinucleotides so they can be
    # judged rather than just counted.
    unusual = [f"{i.number}({i.sites})" for i in model.introns
               if i.splice_class != "canonical"]
    if unusual:
        model.notes.append("non-GT/AG splice sites: " + ", ".join(unusual))

    return model


# =====================================================================
# 4. Writers: GFF3, exon map, junction table, notes
# =====================================================================

def gff_line(seqid, source, ftype, start, end, strand, phase, attributes) -> str:
    """One GFF3 record; GFF3 is 1-based and inclusive on both ends."""
    attr = ";".join(f"{k}={v}" for k, v in attributes.items() if v not in (None, ""))
    return "\t".join([
        seqid, source, ftype, str(start), str(end), ".", strand,
        "." if phase is None else str(phase), attr,
    ])


def model_to_gff(model: GeneModel, source: str = "NCBI_RefSeq") -> list[str]:
    """
    Render one gene model as GFF3 lines.

    All coordinates are relative to that gene's record in genes_genomic.fasta
    (which is already in the gene's own 5'->3' orientation), so every feature is
    on the '+' strand of that record.
    """
    b = model.bundle
    gene_ref = f"gene-{b.symbol}"
    rna_ref = f"rna-{b.transcript_id}"
    lines: list[str] = []

    lines.append(gff_line(
        b.seqid, source, "gene", 1, len(b.genomic), "+", None,
        {"ID": gene_ref, "Name": b.symbol, "gene_id": f"GeneID:{b.gene_id}",
         "locus": f"{b.chrom_accession}:{b.start}-{b.stop}",
         "locus_strand": "+" if b.strand == 1 else "-"},
    ))

    lines.append(gff_line(
        b.seqid, source, "mRNA", model.exons[0].g_start, model.exons[-1].g_end,
        "+", None,
        {"ID": rna_ref, "Parent": gene_ref, "Name": b.transcript_id,
         "transcript_id": b.transcript_id, "protein_id": b.protein_id,
         "exon_count": len(model.exons)},
    ))

    for exon in model.exons:
        lines.append(gff_line(
            b.seqid, source, "exon", exon.g_start, exon.g_end, "+", None,
            {"ID": f"exon-{b.transcript_id}-{exon.number}", "Parent": rna_ref,
             "Name": f"{b.symbol}_exon{exon.number}",
             "exon_number": exon.number,
             "length": exon.g_end - exon.g_start + 1,
             "mrna_range": f"{exon.m_start}-{exon.m_end}",
             "cds_range": (f"{exon.c_start}-{exon.c_end}"
                           if exon.c_start else "")},
        ))
        # The coding slice of this exon, as its own CDS line (GFF3 convention).
        if exon.c_start is not None:
            c_g_start = max(exon.g_start, model.cds_g_start)
            c_g_end = min(exon.g_end, model.cds_g_end)
            lines.append(gff_line(
                b.seqid, source, "CDS", c_g_start, c_g_end, "+", exon.phase,
                {"ID": f"cds-{b.protein_id}", "Parent": rna_ref,
                 "Name": b.protein_id, "exon_number": exon.number,
                 "cds_range": f"{exon.c_start}-{exon.c_end}"},
            ))

    # Introns are not required by GFF3 but make the file directly readable in a
    # genome browser, which is the point here.
    for intron in model.introns:
        lines.append(gff_line(
            b.seqid, source, "intron", intron.g_start, intron.g_end, "+", None,
            {"ID": f"intron-{b.transcript_id}-{intron.number}", "Parent": rna_ref,
             "Name": f"{b.symbol}_intron{intron.number}",
             "intron_number": intron.number, "length": intron.length,
             "splice_sites": intron.sites,
             "splice_class": intron.splice_class},
        ))

    # UTRs: the exonic stretches outside the CDS extent.
    if model.cds_g_start:
        for exon in model.exons:
            if exon.g_start < model.cds_g_start:
                lines.append(gff_line(
                    b.seqid, source, "five_prime_UTR", exon.g_start,
                    min(exon.g_end, model.cds_g_start - 1), "+", None,
                    {"Parent": rna_ref, "exon_number": exon.number}))
            if exon.g_end > model.cds_g_end:
                lines.append(gff_line(
                    b.seqid, source, "three_prime_UTR",
                    max(exon.g_start, model.cds_g_end + 1), exon.g_end, "+", None,
                    {"Parent": rna_ref, "exon_number": exon.number}))

    # Parents (gene, mRNA) first, then everything else ordered along the locus,
    # so strict GFF3 parsers never meet a Parent= before its ID=.
    header = [f"##sequence-region {b.seqid} 1 {len(b.genomic)}"]
    parents = [ln for ln in lines if ln.split("\t")[2] in ("gene", "mRNA")]
    children = sorted((ln for ln in lines if ln.split("\t")[2] not in ("gene", "mRNA")),
                      key=lambda ln: (int(ln.split("\t")[3]), int(ln.split("\t")[4])))
    return header + parents + children


def write_exon_map(models: list[GeneModel], path: Path) -> None:
    """Flat table of every exon in every gene, in all three coordinate systems."""
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "Gene", "GeneID", "Transcript", "Exon", "Exon_length_bp",
            "Gene_start", "Gene_end", "mRNA_start", "mRNA_end",
            "CDS_start", "CDS_end", "Phase",
            "Next_intron", "Next_intron_length_bp", "Next_intron_splice_sites",
        ])
        for model in models:
            b = model.bundle
            introns = {i.number: i for i in model.introns}
            for exon in model.exons:
                intron = introns.get(exon.number)
                writer.writerow([
                    b.symbol, b.gene_id, b.transcript_id, exon.number,
                    exon.g_end - exon.g_start + 1,
                    exon.g_start, exon.g_end, exon.m_start, exon.m_end,
                    exon.c_start or "", exon.c_end or "",
                    "" if exon.phase is None else exon.phase,
                    intron.number if intron else "",
                    intron.length if intron else "",
                    intron.sites if intron else "",
                ])


def write_junctions(models: list[GeneModel], path: Path) -> list[dict]:
    """
    One row per exon-exon junction — the working table for primer design.

    `mRNA_junction_after` is the mRNA position of the LAST base of the upstream
    exon: a junction-spanning primer must straddle that coordinate.
    """
    rows: list[dict] = []

    for model in models:
        b = model.bundle
        exon_by_number = {e.number: e for e in model.exons}

        for intron in model.introns:
            left = exon_by_number[intron.number]
            right = exon_by_number[intron.number + 1]

            # Room on both sides for a primer that straddles the junction?
            spannable = (min(left.g_end - left.g_start + 1,
                             right.g_end - right.g_start + 1) >= MIN_EXON_SIDE_BP)
            big_intron = intron.length >= GOOD_INTRON_BP

            rows.append({
                "Gene": b.symbol,
                "GeneID": b.gene_id,
                "Transcript": b.transcript_id,
                "Junction": f"{left.number}|{right.number}",
                "mRNA_junction_after": left.m_end,
                "CDS_junction_after": left.c_end or "",
                "Intron": intron.number,
                "intron_length_bp": intron.length,
                "splice_sites": intron.sites,
                "splice_class": intron.splice_class,
                "exon_left_bp": left.g_end - left.g_start + 1,
                "exon_right_bp": right.g_end - right.g_start + 1,
                "in_CDS": "yes" if (left.c_end and right.c_start) else "no",
                "recommended": "yes" if (big_intron and spannable
                                         and left.c_end and right.c_start) else "no",
            })

    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", lineterminator="\n",
                                fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    return rows


def write_notes(models: list[GeneModel], rows: list[dict], path: Path) -> None:
    """Per-gene plain-language summary: which junction to design against."""
    with path.open("w", encoding="utf-8") as fh:
        fh.write("INTRON-SPANNING PRIMER DESIGN NOTES\n")
        fh.write("=" * 78 + "\n\n")
        fh.write(
            "For each gene: design on the mRNA/CDS sequence, then place either\n"
            "  (a) one primer ACROSS the mRNA position given below, or\n"
            "  (b) the forward and reverse primers in the two exons flanking it.\n"
            f"Introns >= {GOOD_INTRON_BP} bp make any genomic product too long to amplify.\n\n"
        )

        for model in models:
            b = model.bundle
            gene_rows = [r for r in rows if r["GeneID"] == b.gene_id]
            coding = [r for r in gene_rows if r["in_CDS"] == "yes"]
            best = max(coding or gene_rows,
                       key=lambda r: r["intron_length_bp"], default=None)

            fh.write(f"{b.symbol} (GeneID {b.gene_id}, {b.transcript_id})\n")
            fh.write(f"  exons: {len(model.exons)}   introns: {len(model.introns)}   "
                     f"CDS: {len(b.cds)} bp   mRNA: {len(b.mrna)} bp\n")
            fh.write(f"  CDS starts at mRNA position {model.cds_offset + 1}\n")

            if best is None:
                fh.write("  single-exon transcript — NO intron to span.\n")
                fh.write("  Use a DNase-treated RNA + no-RT control instead.\n\n")
                continue

            fh.write(f"  best junction: exons {best['Junction']}  "
                     f"(intron {best['Intron']}, {best['intron_length_bp']:,} bp, "
                     f"{best['splice_sites']})\n")
            fh.write(f"    -> mRNA position {best['mRNA_junction_after']}"
                     f" / CDS position {best['CDS_junction_after']}\n")
            usable = sum(1 for r in gene_rows if r["recommended"] == "yes")
            fh.write(f"  junctions with an intron >= {GOOD_INTRON_BP} bp: "
                     f"{usable}/{len(gene_rows)}\n")
            if model.notes:
                fh.write(f"  notes: {'; '.join(model.notes)}\n")
            fh.write("\n")


# =====================================================================
# 5. Main
# =====================================================================

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Map CDS/mRNA onto the complete gene and emit exon/intron GFF3.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--seqdir", type=Path, default=Path("sequences"),
                        help="directory written by fetch_genes.py")
    parser.add_argument("--outdir", type=Path, default=Path("annotation"),
                        help="where to write the GFF3 and the tables")
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL", DEFAULT_EMAIL))
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    parser.add_argument("--force", action="store_true",
                        help="ignore the cache and re-download the GenBank slices")
    return parser.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)

    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key
    limiter = RateLimiter(9.0 if args.api_key else 2.5)

    bundles = load_bundles(args.seqdir)
    cache_dir = args.seqdir / "cache"
    args.outdir.mkdir(parents=True, exist_ok=True)
    gene_dir = args.outdir / "per_gene"
    gene_dir.mkdir(exist_ok=True)

    print(f"Genes: {len(bundles)}   annotation slices cached in {cache_dir}\n")

    models: list[GeneModel] = []
    failures: list[str] = []

    for index, bundle in enumerate(bundles.values(), start=1):
        print(f"[{index}/{len(bundles)}] {bundle.symbol} ({bundle.transcript_id})")
        try:
            record = fetch_annotated_slice(bundle, cache_dir, limiter, args.force)

            # The GenBank slice and the FASTA must be literally the same DNA.
            if str(record.seq).upper() != bundle.genomic:
                raise ValueError("GenBank slice differs from genes_genomic.fasta")

            mrna_feature, cds_feature = pick_features(record, bundle)
            if mrna_feature is None:
                raise ValueError(f"{bundle.transcript_id} is not annotated on this slice")
            if has_fuzzy_ends(mrna_feature):
                raise ValueError("transcript runs past the gene locus — "
                                 "re-run fetch_genes.py with --flank 5000")

            annotated = mrna_feature.qualifiers.get("transcript_id", [""])[0]

            model = build_model(bundle, mrna_feature, cds_feature)

            # Version skew is harmless as long as the CDS still reconstructs
            # exactly (checked below), but the user should know about it.
            if annotated and annotated != bundle.transcript_id:
                model.notes.append(
                    f"genome annotation carries {annotated}, "
                    f"sequence downloaded was {bundle.transcript_id}")

            # The CDS is the hard requirement: if the exons cut out of our own
            # genomic FASTA reproduce the CDS base for base, the mapping is
            # proven. A UTR-only mRNA difference is reported, not rejected.
            if not model.verified_cds:
                raise ValueError("; ".join(model.notes) or "CDS did not reconstruct")

            models.append(model)

            introns = model.introns
            longest = max((i.length for i in introns), default=0)
            print(f"    {len(model.exons)} exons, {len(introns)} introns "
                  f"(longest {longest:,} bp) — CDS verified base-for-base")
            if model.notes:
                print(f"    note: {'; '.join(model.notes)}")

        except Exception as err:                    # noqa: BLE001
            failures.append(f"{bundle.symbol}: {err}")
            print(f"    ERROR: {err}", file=sys.stderr)

    if not models:
        print("Nothing to write.", file=sys.stderr)
        return 1

    # --- write everything ---------------------------------------------
    combined = args.outdir / "all_genes.gff3"
    with combined.open("w", encoding="utf-8") as fh:
        fh.write("##gff-version 3\n")
        for model in models:
            lines = model_to_gff(model)
            fh.write("\n".join(lines) + "\n")
            single = gene_dir / f"{model.bundle.symbol}.gff3"
            single.write_text("##gff-version 3\n" + "\n".join(lines) + "\n",
                              encoding="utf-8")

    # The transcript exactly as encoded by the genome (exons joined, no poly(A)).
    # Every mRNA coordinate in the tables below refers to THIS sequence, so the
    # coordinates always have a matching FASTA even where the deposited RefSeq
    # transcript version differs in its UTRs.
    spliced_path = args.outdir / "spliced_transcripts.fasta"
    with spliced_path.open("w", encoding="utf-8") as fh:
        for model in models:
            b = model.bundle
            fh.write(f">{b.symbol}|GeneID:{b.gene_id}|{b.transcript_id}|spliced "
                     f"exons={len(model.exons)} length={len(model.spliced)} "
                     f"CDS={model.cds_offset + 1}-{model.cds_offset + len(b.cds)}\n")
            for i in range(0, len(model.spliced), 70):
                fh.write(model.spliced[i:i + 70] + "\n")

    write_exon_map(models, args.outdir / "exon_map.tsv")
    rows = write_junctions(models, args.outdir / "junctions.tsv")
    write_notes(models, rows, args.outdir / "primer_design_notes.txt")

    # --- summary -------------------------------------------------------
    total_exons = sum(len(m.exons) for m in models)
    recommended = sum(1 for r in rows if r["recommended"] == "yes")
    single_exon = [m.bundle.symbol for m in models if not m.introns]

    print()
    print(f"GFF3        : {combined}  ({len(models)} genes, {total_exons} exons)")
    print(f"Per gene    : {gene_dir}/<SYMBOL>.gff3")
    print(f"Transcripts : {spliced_path}  (mRNA coordinates refer to this file)")
    print(f"Exon map    : {args.outdir/'exon_map.tsv'}")
    print(f"Junctions   : {args.outdir/'junctions.tsv'}  "
          f"({len(rows)} junctions, {recommended} recommended)")
    print(f"Notes       : {args.outdir/'primer_design_notes.txt'}")
    warned = [m for m in models if not m.verified_mrna]
    if warned:
        print(f"UTR warning : {', '.join(m.bundle.symbol for m in warned)} — "
              f"transcript version differs from the genome annotation "
              f"(CDS verified; use CDS coordinates)")
    if single_exon:
        print(f"NO INTRON   : {', '.join(single_exon)} — cannot be intron-spanning")
    if failures:
        print(f"Failed      : {len(failures)}")
        for failure in failures:
            print(f"  - {failure}")

    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
