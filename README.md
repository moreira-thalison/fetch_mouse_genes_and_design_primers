# Intron-spanning qPCR primer design for mouse neurotransmitter-signalling genes

A small pipeline that goes from a list of NCBI Gene IDs to
validated intron-spanning qPCR primer pairs, with every intermediate step
verified against the source sequence.

This is a collaboration and it aims to end in the Relative Gene Expression qPCR by ΔΔCq of mouse brain tissue.

The ΔΔCq results will be added as soon as they are ready.

**Targets:** 28 mouse (*Mus musculus*) genes across GABAergic and glutamatergic
signalling, K<sup>+</sup>/Cl<sup>-</sup> cotransport, calcium signalling, the
serotonergic / monoaminergic system, and downstream effectors, plus *Tbp* and
*Hprt1* as reference genes for normalisation.

![Exon-intron structure and primer placement](figures/gene_models_primers.png)

---

## What it does

| # | Script | Does | Writes |
|---|--------|------|--------|
| 1 | `scripts/fetch_genes.py` | Downloads the **complete gene** (genomic locus), the **CDS**, and the **mRNA** for every GeneID, picking NCBI's RefSeq Select transcript | `sequences/` |
| 2 | `scripts/make_exon_gff.py` | Maps each CDS back onto its genomic locus and emits the **exon/intron structure as GFF3** | `annotation/` |
| 3 | `scripts/design_primers.py` | Designs **intron-spanning qPCR primers** with Biopython thermodynamics | `primers/` |
| 4 | `scripts/plot_gene_models.R` | Draws gene models with primer positions (ggplot2) | `figures/` |

### Two accepted primer designs

- **junction-spanning** — one primer straddles an exon-exon junction, so half of
  it has no contiguous match in the genome and it cannot prime on genomic DNA
  at all. Requires ≥ 7 nt on the shorter side of the junction.
- **intron-flanking** — the primers sit in neighbouring exons separated by an
  intron ≥ 1000 bp, so any genomic product is too long to amplify under
  standard qPCR extension.

---

## Results

**28/28 genes have a primer pair:** 19 junction-spanning, 8 intron-flanking,
1 not gDNA-proof (see caveat below).

Primers are filtered on length 18–25 nt, Tm 58–63 °C (≤ 1.5 °C apart within a
pair), GC 40–60 %, amplicon 70–160 bp, a 3'-terminal G/C, no run > 4 identical
bases, and hairpin / self-dimer / cross-dimer screening. What the selected
pairs actually achieve is tighter than that: **92–146 bp amplicons, 18–22 nt,
Tm 59.5–61.1 °C, ΔTm ≤ 0.4 °C, GC 41–56 %**.

The working table is **`primers/qpcr_primers.tsv`** (24 columns: sequences,
coordinates, Tm, GC, amplicon size, expected genomic product, warnings).
`primers/primer_alternatives.tsv` holds 3 further pairs per gene at different
junctions for when one fails in the lab — except *Htr2a* (only 1) and the
two-exon *Slc32a1* (no alternative junction).

### Caveats I will act on

1. **`Htr1a` is a single-exon transcript.** No exon-exon junction exists, so no
   intron-spanning design is possible for it *by any tool*. Its pair amplifies
   cDNA and genomic DNA **identically** (110 bp both ways) — genomic
   contamination is indistinguishable by product size or melt curve. It is
   labelled `NOT intron-spanning` throughout and **requires DNase-treated RNA
   plus a no-RT control.**
2. **Run every pair through NCBI Primer-BLAST** (mouse RefSeq RNA) before
   ordering. The pipeline only screens primers against these 28 transcripts, so
   it cannot see paralogues elsewhere in the transcriptome. Most relevant for
   *Akt1* (vs *Akt2*/*Akt3*), *Camk2a*/*Camk2b*, *Cacna1c*/*Cacna1d*, *Gria1*
   (vs *Gria2*–*Gria4*), *Slc17a7* (vs *Slc17a6*/*Slc17a8*) and *Slc18a2*
   (vs *Slc18a1*).
3. **`Gabra2`**: the genome annotation still carries `NM_008066.4` while the
   deposited transcript is `.5`. The UTR ends differ; the CDS is identical and
   verified. Use CDS coordinates for this gene.
4. **Minor-class splice sites**: `Cacna1c` intron 2
   `AT..AG`; `Cacna2d1` intron 23, `Gnai1` intron 6, `Slc12a5` intron 22,
   `Tph2` intron 3 `GC..AG`. Avoid these junctions if you want strictly
   canonical boundaries — none of the selected pairs sit on them.
5. **`Uchl1` (GeneID 22223) was added to the list labelled `GAD 67`.** GeneID
   22223 is *Uchl1* (ubiquitin C-terminal hydrolase L1), **not** GAD67, whose
   gene is *Gad1* (GeneID 14415). The pipeline fetched *Uchl1* — swap the GeneID
   for 14415 and re-run if *Gad1* was intended.

---

## Verification

Each stage is checked against the sequence itself:

- **CDS integrity** — all 28 CDS are valid ORFs (length ÷ 3, ATG start, stop codon).
- **Exon coordinates** — the exons are cut out of the *locally downloaded*
  genomic FASTA and must reconstruct the CDS base-for-base. A gene is only
  written out if it does. Re-splicing the CDS from the finished GFF3
  coordinates alone reproduces all 28 CDS exactly.
- **Primers** — every sequence, Tm, GC, length, ΔTm and amplicon size is
  re-derived from the output files. Each "no genomic product" claim is proven
  by showing the primer has **no contiguous match** in its genomic locus; each
  intron-flanking product is confirmed ≥ 1000 bp.
- **Figure** — the plotted data is exported to `figures/plot_data_panel*.tsv`
  and checked back against the annotation (449 exons, 421 introns, every primer
  segment inside an annotated exon).

The 19 primers that split into two genomic segments are exactly the 19
junction-spanning designs — the visual proof of why they cannot prime gDNA.

---

## Requirements

- **Python** ≥ 3.9 with **Biopython** ≥ 1.80
- **R** ≥ 4.2 with `ggplot2`, `dplyr`, `tidyr`, `readr`, `stringr`, `scales`, `patchwork`
- Internet access to NCBI Entrez on the first run

```bash
pip install biopython
Rscript -e 'install.packages(c("ggplot2","dplyr","tidyr","readr","stringr","scales","patchwork"))'
```

## Running it

Run every script **from the repository root** — paths are relative to it.

```bash
python scripts/fetch_genes.py        # 1. sequences  (needs NCBI; caches locally)
python scripts/make_exon_gff.py      # 2. exon/intron GFF3
python scripts/design_primers.py     # 3. primers
Rscript scripts/plot_gene_models.R   # 4. figure
```

Set an NCBI API key to lift the rate limit from 3 to 10 requests/second:

```bash
export NCBI_API_KEY=your_key_here
export NCBI_EMAIL=you@example.com
```

Downloads are cached in `sequences/cache/`, so re-runs are offline and instant.
Use `--force` to re-download. `python scripts/fetch_genes.py --help` lists the
other options (`--flank`, `--all-transcripts`, `--limit`, `--organism`).

## Adding or changing a target

Edit `data/target_genes.txt` (tab-separated; `GeneID` is the only column the
pipeline requires) and re-run all four steps. Only new genes are downloaded.
The scripts flag a GeneID whose organism does not match `--organism`
(default *Mus musculus*) — this caught a human GeneID in the original list.

---

## Layout

```
data/target_genes.txt            input: the target list (edit this)
data/target_genes.xlsx           the same table as originally supplied
data/target_genes_all_genes.xlsx the full 28-gene list in spreadsheet form

scripts/                         the four pipeline stages, in order

sequences/                       [1] genes_genomic / _cds / _mrna .fasta
                                     download_report.tsv  (per-gene status)
annotation/                      [2] all_genes.gff3   exon/intron/CDS/UTR
                                     exon_map.tsv     exons in 3 coordinate systems
                                     junctions.tsv    every junction + intron size
                                     spliced_transcripts.fasta
primers/                         [3] qpcr_primers.tsv         <- the final table
                                     primer_alternatives.tsv
                                     primers.fasta, amplicons.fasta
figures/                         [4] gene_models_primers.pdf / .png
```

Coordinates in `annotation/` are relative to each gene's record in
`sequences/genes_genomic.fasta`, which is already in the gene's 5'→3'
orientation — load the two together in IGV, Geneious or SnapGene.

`sequences/cache/` (raw NCBI responses) and `sequences/per_gene/` (a per-gene
split of the same FASTAs) are git-ignored: both are regenerable and neither
holds anything the committed files do not.

---

## Provenance

Sequences and annotation: NCBI Gene / Nucleotide (RefSeq), fetched via Entrez.
Melting temperatures: nearest-neighbour model of SantaLucia (1998) via
Biopython `MeltingTemp.Tm_NN` (`DNA_NN3`), salt-corrected per Owczarzy et al.
(2008), at 50 mM Na<sup>+</sup>, 3 mM Mg<sup>2+</sup>, 0.8 mM dNTP, 250 nM
primer. Adjust `PCR_CONDITIONS` in `scripts/design_primers.py` if your master
mix differs.
