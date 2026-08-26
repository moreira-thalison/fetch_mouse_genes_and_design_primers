#!/usr/bin/env python3
"""
fetch_genes.py — download the COMPLETE GENE (genomic locus) and the CDS
(coding sequence) for every gene listed in `target_genes.txt`, using NCBI Entrez.

For each gene ID the script produces:

  1. the complete gene   -> the genomic region spanned by the gene on its
                            chromosome/scaffold (optionally with flanking bp),
                            i.e. exons + introns + UTRs, on the gene's strand;
  2. the CDS             -> the coding sequence extracted from the gene's
                            RefSeq mRNA (start codon .. stop codon, no UTRs);
  3. the mRNA            -> the full RefSeq transcript (UTRs included), which
                            is what you actually want when designing qPCR
                            primers/probes that span exon-exon junctions.

Outputs (in --outdir, default ./sequences):

    genes_genomic.fasta      one record per gene (complete gene locus)
    genes_cds.fasta          one record per selected transcript (CDS only)
    genes_mrna.fasta         one record per selected transcript (full mRNA)
    per_gene/<SYMBOL>_*.fasta   the same sequences split per gene
    download_report.tsv      one row per input gene: what was found / lengths
    cache/                   raw NCBI responses, so re-runs are offline & fast

Typical use:

    /opt/homebrew/anaconda3/bin/python fetch_genes.py \
        --input data/target_genes.txt --outdir sequences \
        --email you@example.com --api-key $NCBI_API_KEY

Requires: biopython (available in /opt/homebrew/anaconda3, not in Homebrew python).
"""

from __future__ import annotations

import argparse
import csv
import io
import os
import sys
import time
import urllib.error
from dataclasses import dataclass, field
from pathlib import Path

from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# =====================================================================
# 1. Configuration
# =====================================================================

# NCBI requires an e-mail address so it can contact you if a script misbehaves.
# Order of precedence: --email flag > $NCBI_EMAIL > this default.
DEFAULT_EMAIL = "thalisommoreiraskt@gmail.com"

# An API key raises the Entrez rate limit from 3 to 10 requests/second.
# Get one at https://www.ncbi.nlm.nih.gov/account/settings/ and export it as
# NCBI_API_KEY, or pass --api-key.
DEFAULT_API_KEY = os.environ.get("NCBI_API_KEY")

# Which RefSeq transcript prefixes we accept, best first:
#   NM_ = curated mRNA, XM_ = model (predicted) mRNA,
#   NR_/XR_ = non-coding RNA (no CDS, but still worth saving).
CODING_PREFIXES = ("NM_", "XM_")
NONCODING_PREFIXES = ("NR_", "XR_")


# =====================================================================
# 2. Small helpers: rate limiting, retries, caching
# =====================================================================

class RateLimiter:
    """Sleeps just enough to stay under NCBI's requests-per-second limit."""

    def __init__(self, requests_per_second: float):
        self.min_interval = 1.0 / requests_per_second
        self._last_call = 0.0

    def wait(self) -> None:
        elapsed = time.monotonic() - self._last_call
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)
        self._last_call = time.monotonic()


def entrez_call(func, limiter: RateLimiter, retries: int = 4, **kwargs) -> bytes:
    """
    Run one Entrez call (esummary/efetch/elink) and return the raw response.

    NCBI regularly answers with transient HTTP 429/500 errors, so every call is
    rate-limited and retried with exponential backoff before giving up.
    """
    last_error: Exception | None = None

    for attempt in range(retries):
        limiter.wait()
        try:
            with func(**kwargs) as handle:
                data = handle.read()
            # Depending on the endpoint, Biopython hands back str or bytes;
            # normalise to bytes so the cache layer is uniform.
            return data.encode("utf-8") if isinstance(data, str) else data
        except (urllib.error.HTTPError, urllib.error.URLError, OSError) as err:
            last_error = err
            # 1s, 2s, 4s, 8s ... give the server room to recover.
            backoff = 2 ** attempt
            print(f"    ! NCBI call failed ({err}); retrying in {backoff}s", file=sys.stderr)
            time.sleep(backoff)

    raise RuntimeError(f"NCBI call failed after {retries} attempts: {last_error}")


def cached(path: Path, produce, force: bool = False) -> bytes:
    """
    Return `path`'s contents, calling `produce()` (a network fetch) only when
    the file is missing, empty, or --force was given. This makes re-runs
    idempotent: fix a bug, re-run, and nothing is downloaded twice.
    """
    if path.exists() and path.stat().st_size > 0 and not force:
        return path.read_bytes()

    data = produce()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return data


def as_text(data: bytes) -> str:
    """Entrez returns bytes; decode leniently (a few GenBank files carry latin-1)."""
    return data.decode("utf-8", errors="replace")


# =====================================================================
# 3. Input parsing
# =====================================================================

@dataclass
class TargetGene:
    """One row of the input table."""
    gene_id: str            # NCBI GeneID, e.g. "14394"
    symbol: str             # gene symbol as written by the user, e.g. "GABRA1"
    category: str = ""      # free-text columns kept only for the report
    subcategory: str = ""
    note: str = ""


def read_targets(path: Path) -> tuple[list[TargetGene], list[TargetGene]]:
    """
    Parse the target table and split it into (usable, skipped).

    Accepts either:
      * the tab-separated table with a header containing 'GeneID' (and ideally
        'Gene'), as in target_genes.txt — extra columns are ignored; or
      * a plain list of GeneIDs, one per line (the old gene_ids.txt format).

    Rows without a numeric GeneID (e.g. the "AKT / Could not find" row) are
    reported as skipped instead of silently disappearing.
    """
    # newline="" + utf-8-sig: handle CRLF line endings and a possible BOM.
    with path.open(newline="", encoding="utf-8-sig") as fh:
        first_line = fh.readline()
        fh.seek(0)

        # Header-less plain ID list -> simplest possible parse.
        if "GeneID" not in first_line:
            targets = [
                TargetGene(gene_id=line.strip(), symbol=f"GeneID_{line.strip()}")
                for line in fh
                if line.strip() and not line.startswith("#")
            ]
            return targets, []

        reader = csv.DictReader(fh, delimiter="\t")
        usable: list[TargetGene] = []
        skipped: list[TargetGene] = []

        for row in reader:
            # .get(...) or "" guards against ragged rows / missing columns.
            gene_id = (row.get("GeneID") or "").strip()
            symbol = (row.get("Gene") or "").strip()
            target = TargetGene(
                gene_id=gene_id,
                symbol=symbol or f"GeneID_{gene_id}",
                category=(row.get("Category") or "").strip(),
                subcategory=(row.get("Subcategory") or "").strip(),
                note=(row.get("Notes") or "").strip(),
            )
            # Only rows with a numeric GeneID can be queried.
            (usable if gene_id.isdigit() else skipped).append(target)

        return usable, skipped


# =====================================================================
# 4. NCBI queries
# =====================================================================

@dataclass
class GeneInfo:
    """Metadata + coordinates pulled from the Entrez `gene` database."""
    gene_id: str
    symbol: str             # official symbol at NCBI (may differ in case from input)
    description: str
    organism: str
    chrom_accession: str    # e.g. NC_000077.7
    start: int              # 1-based inclusive, min(start, stop)
    stop: int               # 1-based inclusive, max(start, stop)
    strand: int             # 1 = plus, 2 = minus (Entrez convention)


def fetch_gene_info(gene_id: str, cache_dir: Path, limiter: RateLimiter,
                    force: bool) -> GeneInfo:
    """esummary on db=gene -> symbol, description, organism and genomic span."""
    raw = cached(
        cache_dir / f"{gene_id}.summary.xml",
        lambda: entrez_call(Entrez.esummary, limiter,
                            db="gene", id=gene_id, retmode="xml"),
        force,
    )
    record = Entrez.read(io.BytesIO(raw))
    summary = record["DocumentSummarySet"]["DocumentSummary"][0]

    # GenomicInfo is empty for a few unplaced/withdrawn genes.
    if not summary.get("GenomicInfo"):
        raise ValueError("no genomic coordinates in the Gene record "
                         "(gene may be discontinued or unplaced)")

    location = summary["GenomicInfo"][0]
    raw_start = int(location["ChrStart"])
    raw_stop = int(location["ChrStop"])

    return GeneInfo(
        gene_id=gene_id,
        symbol=summary["Name"],
        description=summary["Description"],
        organism=summary["Organism"]["ScientificName"],
        chrom_accession=location["ChrAccVer"],
        # Entrez reports 0-based coordinates -> add 1 for the 1-based efetch API.
        start=min(raw_start, raw_stop) + 1,
        stop=max(raw_start, raw_stop) + 1,
        # ChrStart > ChrStop means the gene is encoded on the minus strand.
        strand=2 if raw_start > raw_stop else 1,
    )


def fetch_genomic_sequence(info: GeneInfo, flank: int, cache_dir: Path,
                           limiter: RateLimiter, force: bool) -> SeqRecord:
    """
    Download the complete gene: the chromosomal slice from gene start to gene
    stop (exons + introns + UTRs), already reverse-complemented for minus-strand
    genes so the record always reads 5'->3' in the gene's own orientation.

    `flank` adds that many bp upstream and downstream (useful for promoters or
    for primers that must sit outside the annotated gene boundaries).
    """
    # max(1, ...) keeps the coordinate valid for genes near a sequence start.
    seq_start = max(1, info.start - flank)
    seq_stop = info.stop + flank   # NCBI clips this to the sequence length

    raw = cached(
        cache_dir / f"{info.gene_id}.genomic.fasta",
        lambda: entrez_call(Entrez.efetch, limiter,
                            db="nuccore", id=info.chrom_accession,
                            seq_start=seq_start, seq_stop=seq_stop,
                            strand=info.strand,
                            rettype="fasta", retmode="text"),
        force,
    )
    record = SeqIO.read(io.StringIO(as_text(raw)), "fasta")

    # Rewrite the header into something self-describing and grep-friendly.
    strand_symbol = "+" if info.strand == 1 else "-"
    record.id = f"{info.symbol}|GeneID:{info.gene_id}|gene"
    record.name = info.symbol
    record.description = (
        f"{info.description} [{info.organism}] "
        f"{info.chrom_accession}:{seq_start}-{seq_stop}({strand_symbol}) "
        f"complete_gene flank={flank} length={len(record.seq)}"
    )
    return record


def fetch_transcript_accessions(gene_id: str, cache_dir: Path,
                                limiter: RateLimiter, force: bool) -> list[str]:
    """
    elink from db=gene to db=nuccore, restricted to RefSeq RNA, i.e. the
    NM_/XM_/NR_ transcripts annotated for this gene.
    """
    raw = cached(
        cache_dir / f"{gene_id}.refseqrna.xml",
        lambda: entrez_call(Entrez.elink, limiter,
                            dbfrom="gene", db="nuccore", id=gene_id,
                            linkname="gene_nuccore_refseqrna", retmode="xml"),
        force,
    )
    records = Entrez.read(io.BytesIO(raw))

    uids: list[str] = []
    for record in records:
        for linkset in record.get("LinkSetDb", []):
            for link in linkset["Link"]:
                uids.append(str(link["Id"]))
    return uids


def fetch_transcript_records(uids: list[str], gene_id: str, cache_dir: Path,
                             limiter: RateLimiter, force: bool) -> list[SeqRecord]:
    """
    Fetch all transcripts of a gene in ONE GenBank request. GenBank (rather than
    FASTA) is used because it carries the CDS feature coordinates, which is how
    we cut the coding sequence out of the mRNA.
    """
    if not uids:
        return []

    raw = cached(
        cache_dir / f"{gene_id}.transcripts.gb",
        lambda: entrez_call(Entrez.efetch, limiter,
                            db="nuccore", id=",".join(uids),
                            rettype="gb", retmode="text"),
        force,
    )
    return list(SeqIO.parse(io.StringIO(as_text(raw)), "genbank"))


# =====================================================================
# 5. Transcript selection and CDS extraction
# =====================================================================

def cds_feature(record: SeqRecord):
    """Return the record's first CDS feature, or None for non-coding RNAs."""
    for feature in record.features:
        if feature.type == "CDS":
            return feature
    return None


def is_select(record: SeqRecord) -> bool:
    """
    True if NCBI flags this transcript as RefSeq Select / MANE Select, i.e. the
    one representative isoform per gene. That is the transcript you normally
    want for qPCR assay design.
    """
    keywords = " ".join(record.annotations.get("keywords", [])).lower()
    return "select" in keywords


def transcript_rank(record: SeqRecord) -> tuple[int, int, int]:
    """
    Sort key used to pick the 'representative' transcript when a gene has many.

    Preference, in order:
      1. RefSeq Select / MANE Select flag (NCBI's own representative isoform);
      2. curated (NM_) over predicted (XM_) over non-coding (NR_/XR_);
      3. longest CDS, as a tie-break proxy for the principal isoform.
    The caller sorts DESCENDING, so bigger tuple = better transcript.
    """
    accession = record.id
    if accession.startswith("NM_"):
        tier = 3
    elif accession.startswith("XM_"):
        tier = 2
    elif accession.startswith(NONCODING_PREFIXES):
        tier = 1
    else:
        tier = 0

    feature = cds_feature(record)
    cds_length = len(feature.location) if feature is not None else 0
    return (int(is_select(record)), tier, cds_length)


def extract_cds(record: SeqRecord, info: GeneInfo) -> SeqRecord | None:
    """
    Cut the CDS out of an mRNA record using the CDS feature coordinates and
    return it as its own SeqRecord (start codon .. stop codon inclusive).

    A quick sanity check is logged if the CDS is not a multiple of 3 or does not
    begin with ATG — that happens for a handful of RefSeqs with annotated
    sequence gaps or non-AUG starts, and is worth knowing before primer design.
    """
    feature = cds_feature(record)
    if feature is None:
        return None

    # feature.extract handles joins and strand for us.
    cds_seq: Seq = feature.extract(record.seq)
    qualifiers = feature.qualifiers
    protein_id = qualifiers.get("protein_id", ["NA"])[0]
    product = qualifiers.get("product", [info.description])[0]

    warnings = []
    if len(cds_seq) % 3 != 0:
        warnings.append("not_multiple_of_3")
    if not str(cds_seq[:3]).upper() == "ATG":
        warnings.append("no_ATG_start")

    cds_record = SeqRecord(
        cds_seq,
        id=f"{info.symbol}|GeneID:{info.gene_id}|{record.id}|CDS",
        name=info.symbol,
        description=(
            f"{product} [{info.organism}] "
            f"protein_id={protein_id} "
            f"location={feature.location} length={len(cds_seq)}"
            + (" RefSeq_Select" if is_select(record) else "")
            + (" warning=" + ",".join(warnings) if warnings else "")
        ),
    )
    return cds_record


def relabel_mrna(record: SeqRecord, info: GeneInfo) -> SeqRecord:
    """Copy an mRNA record with a header matching the gene/CDS files."""
    mrna = SeqRecord(
        record.seq,
        id=f"{info.symbol}|GeneID:{info.gene_id}|{record.id}|mRNA",
        name=info.symbol,
        description=(
            f"{record.description} [{info.organism}] length={len(record.seq)}"
        ),
    )
    return mrna


# =====================================================================
# 6. Per-gene driver
# =====================================================================

@dataclass
class GeneResult:
    """Everything collected for one input row — feeds the FASTA files + report."""
    target: TargetGene
    info: GeneInfo | None = None
    genomic: SeqRecord | None = None
    mrnas: list[SeqRecord] = field(default_factory=list)
    cds: list[SeqRecord] = field(default_factory=list)
    status: str = "ok"
    message: str = ""


def process_gene(target: TargetGene, args, cache_dir: Path,
                 limiter: RateLimiter) -> GeneResult:
    """Run the full download for a single gene; never raises, always reports."""
    result = GeneResult(target=target)

    try:
        # --- metadata + coordinates -----------------------------------
        info = fetch_gene_info(target.gene_id, cache_dir, limiter, args.force)
        result.info = info

        # The input table mixes species (e.g. GeneID 2555 is HUMAN GABRA2 while
        # the rest are mouse); warn loudly instead of silently mixing organisms.
        if args.organism and args.organism.lower() not in info.organism.lower():
            result.status = "warning"
            result.message = (f"organism is {info.organism}, expected {args.organism}")
            print(f"    ! ORGANISM MISMATCH: {info.organism} "
                  f"(expected {args.organism})", file=sys.stderr)

        # --- complete gene (genomic locus) ----------------------------
        result.genomic = fetch_genomic_sequence(
            info, args.flank, cache_dir, limiter, args.force
        )
        print(f"    gene   : {info.chrom_accession} "
              f"{len(result.genomic.seq):,} bp")

        # --- transcripts -> mRNA + CDS --------------------------------
        uids = fetch_transcript_accessions(target.gene_id, cache_dir, limiter, args.force)
        transcripts = fetch_transcript_records(uids, target.gene_id, cache_dir,
                                               limiter, args.force)

        if not transcripts:
            result.status = "warning"
            result.message = (result.message + "; " if result.message else "") + \
                "no RefSeq transcript linked to this gene"
            print("    cds    : none (no RefSeq transcript)", file=sys.stderr)
            return result

        # Best transcript first; keep only the top one unless --all-transcripts.
        transcripts.sort(key=transcript_rank, reverse=True)
        chosen = transcripts if args.all_transcripts else transcripts[:1]

        for transcript in chosen:
            result.mrnas.append(relabel_mrna(transcript, info))
            cds = extract_cds(transcript, info)
            if cds is not None:
                result.cds.append(cds)

        if result.cds:
            summary = ", ".join(f"{c.id.split('|')[2]} ({len(c.seq)} bp)"
                                for c in result.cds)
            print(f"    cds    : {summary}")
        else:
            result.status = "warning"
            result.message = (result.message + "; " if result.message else "") + \
                "transcripts found but none has a CDS (non-coding gene?)"
            print("    cds    : none (non-coding transcripts only)", file=sys.stderr)

    except Exception as err:                      # noqa: BLE001 - report, don't crash
        result.status = "error"
        result.message = str(err)
        print(f"    ERROR: {err}", file=sys.stderr)

    return result


# =====================================================================
# 7. Output writing
# =====================================================================

def write_outputs(results: list[GeneResult], skipped: list[TargetGene],
                  outdir: Path, per_gene: bool) -> None:
    """Write the combined FASTA files, optional per-gene files, and the report."""
    outdir.mkdir(parents=True, exist_ok=True)

    genomic = [r.genomic for r in results if r.genomic is not None]
    mrna = [rec for r in results for rec in r.mrnas]
    cds = [rec for r in results for rec in r.cds]

    SeqIO.write(genomic, outdir / "genes_genomic.fasta", "fasta")
    SeqIO.write(mrna, outdir / "genes_mrna.fasta", "fasta")
    SeqIO.write(cds, outdir / "genes_cds.fasta", "fasta")

    # One folder with three files per gene, handy for BLAST/Primer3 one at a time.
    if per_gene:
        gene_dir = outdir / "per_gene"
        gene_dir.mkdir(exist_ok=True)
        for result in results:
            # Prefer NCBI's official symbol; fall back to the table's spelling.
            symbol = (result.info.symbol if result.info else result.target.symbol)
            safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in symbol)
            if result.genomic:
                SeqIO.write([result.genomic], gene_dir / f"{safe}_gene.fasta", "fasta")
            if result.mrnas:
                SeqIO.write(result.mrnas, gene_dir / f"{safe}_mrna.fasta", "fasta")
            if result.cds:
                SeqIO.write(result.cds, gene_dir / f"{safe}_cds.fasta", "fasta")

    # --- tabular report ------------------------------------------------
    report_path = outdir / "download_report.tsv"
    with report_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "Category", "Subcategory", "Input_gene", "GeneID", "NCBI_symbol",
            "Organism", "Chromosome_accession", "Start", "Stop", "Strand",
            "Gene_length_bp", "Transcripts", "CDS_lengths_bp", "Status", "Message",
        ])

        for r in results:
            i = r.info
            writer.writerow([
                r.target.category, r.target.subcategory, r.target.symbol,
                r.target.gene_id,
                i.symbol if i else "",
                i.organism if i else "",
                i.chrom_accession if i else "",
                i.start if i else "", i.stop if i else "",
                ("+" if i.strand == 1 else "-") if i else "",
                len(r.genomic.seq) if r.genomic else "",
                ";".join(rec.id.split("|")[2] for rec in r.mrnas),
                ";".join(str(len(rec.seq)) for rec in r.cds),
                r.status, r.message,
            ])

        # Rows we could not query at all (no GeneID in the input table).
        for t in skipped:
            writer.writerow([t.category, t.subcategory, t.symbol, "", "", "", "",
                             "", "", "", "", "", "", "skipped",
                             t.note or "no GeneID in input table"])

    # --- console summary ----------------------------------------------
    n_ok = sum(1 for r in results if r.status == "ok")
    n_warn = sum(1 for r in results if r.status == "warning")
    n_err = sum(1 for r in results if r.status == "error")

    print()
    print(f"Complete genes : {len(genomic)} sequences -> {outdir/'genes_genomic.fasta'}")
    print(f"mRNAs          : {len(mrna)} sequences -> {outdir/'genes_mrna.fasta'}")
    print(f"CDS            : {len(cds)} sequences -> {outdir/'genes_cds.fasta'}")
    print(f"Report         : {report_path}")
    print(f"Status         : {n_ok} ok, {n_warn} warning, {n_err} error, "
          f"{len(skipped)} skipped (no GeneID)")


# =====================================================================
# 8. Command line interface
# =====================================================================

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Download complete gene (genomic) + CDS + mRNA sequences "
                    "for the genes listed in a target table.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", type=Path, default=Path("data/target_genes.txt"),
                        help="TSV with a GeneID column (or a plain list of GeneIDs)")
    parser.add_argument("--outdir", type=Path, default=Path("sequences"),
                        help="directory for FASTA files, per-gene files and report")
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL", DEFAULT_EMAIL),
                        help="e-mail address required by NCBI Entrez")
    parser.add_argument("--api-key", default=DEFAULT_API_KEY,
                        help="NCBI API key (raises the rate limit to 10 req/s)")
    parser.add_argument("--flank", type=int, default=0,
                        help="extra bp downloaded up- and downstream of the gene")
    parser.add_argument("--all-transcripts", action="store_true",
                        help="keep every RefSeq transcript instead of only the "
                             "representative one (longest curated CDS)")
    parser.add_argument("--organism", default="Mus musculus",
                        help="expected organism; a mismatch is flagged in the "
                             "report (use '' to disable the check)")
    parser.add_argument("--per-gene", action="store_true", default=True,
                        help="also write one FASTA per gene under per_gene/")
    parser.add_argument("--no-per-gene", dest="per_gene", action="store_false",
                        help="write only the combined FASTA files")
    parser.add_argument("--force", action="store_true",
                        help="ignore the cache and re-download everything")
    parser.add_argument("--limit", type=int, default=0,
                        help="process only the first N genes (0 = all); useful "
                             "for a quick test run")
    return parser.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)

    # Entrez is configured globally in Biopython.
    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key

    # NCBI allows 3 requests/s anonymously, 10 with an API key; stay just under.
    limiter = RateLimiter(9.0 if args.api_key else 2.5)

    if not args.input.exists():
        print(f"Input file not found: {args.input}", file=sys.stderr)
        return 1

    targets, skipped = read_targets(args.input)
    if args.limit:
        targets = targets[:args.limit]

    print(f"Input          : {args.input}")
    print(f"Genes to fetch : {len(targets)} "
          f"({len(skipped)} rows skipped: no GeneID)")
    print(f"API key        : {'yes' if args.api_key else 'no (slower, 3 req/s)'}")
    print()

    cache_dir = args.outdir / "cache"
    results: list[GeneResult] = []

    for index, target in enumerate(targets, start=1):
        print(f"[{index}/{len(targets)}] {target.symbol} (GeneID {target.gene_id})")
        results.append(process_gene(target, args, cache_dir, limiter))

    write_outputs(results, skipped, args.outdir, args.per_gene)

    # Non-zero exit if anything failed outright, so the script is CI/pipeline safe.
    return 1 if any(r.status == "error" for r in results) else 0


if __name__ == "__main__":
    raise SystemExit(main())
