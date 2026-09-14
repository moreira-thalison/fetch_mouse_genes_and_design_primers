#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# plot_gene_models.R - exon/intron structure of every target gene, with the
# chosen qPCR primers marked on it.
#
# Visual style follows Colaboracoes/Chad_Knockout/"Visualizing the gRNA"
# (code_gRNAs_visu.Rmd): grey backbone line through each gene, outlined exon
# boxes, triangle markers on stems for the features of interest, an italic
# "N bp" span annotation, theme_minimal(base_size = 14) with no y gridlines and
# italic gene labels.
#
# INPUT   annotation/exon_map.tsv     exon coordinates, genomic AND transcript
#         annotation/all_genes.gff3   CDS features (for coding vs UTR shading)
#         primers/qpcr_primers.tsv    the final primer pair per gene
#         data/target_genes.txt       pathway category, for grouping the Y axis
#
# OUTPUT  figures/gene_models_primers.pdf / .png
#         figures/plot_data_panelA.tsv / plot_data_panelB.tsv
#
# WHY TWO PANELS
#   The loci span 4,591 bp (Htr1a) to 610,145 bp (Cacna1c) - a 133x range. On a
#   single shared genomic axis at 3000 px the median exon renders 0.6 px and a
#   20 nt primer renders 0.098 px, i.e. nothing. So:
#
#     Panel A  genomic coordinates, true scale. Answers "how big are the
#              introns, and what would genomic DNA give?". Primers appear as
#              TRIANGLE MARKERS - a point glyph has a fixed size in points, so
#              it stays visible at any data scale, which a 20 nt bar cannot.
#     Panel B  spliced-transcript coordinates (2.7-13.6 kb, only 5.1x). Exons
#              tile continuously and primers ARE drawn to scale.
#
#   Every coordinate is relative to that gene's own record in
#   sequences/genes_genomic.fasta, already in the gene's 5'->3' orientation, so
#   both panels read left-to-right as transcribed.
#
# WHY A CONTINUOUS Y AXIS RATHER THAN facet_grid(Category ~ .)
#   Exons and primers are drawn at numeric y positions. Under
#   facet_grid(scales = "free_y") each facet re-maps its own gene levels to
#   1..k, so a global factor index lands outside the facet range and every row
#   collapses. Instead all genes share ONE continuous y axis and the pathway
#   grouping is drawn explicitly as shaded bands.
#
# USAGE   Rscript plot_gene_models.R
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(ggplot2); library(scales); library(patchwork)
})

ANN_DIR <- "annotation"; PRIMER_DIR <- "primers"; OUT_DIR <- "figures"
dir.create(OUT_DIR, showWarnings = FALSE)

# --- palette, inherited from the gRNA figure -------------------------------
EXON_FILL_CDS <- "#A8DADC"   # coding exon  (the reference's exon fill)
EXON_FILL_UTR <- "#DCEFF1"   # untranslated exon portion, same hue, lighter
EXON_COLOR    <- "#1D3557"   # exon outline
BACKBONE      <- "grey55"    # the intron line running through the gene
PRIMER_COLOR  <- c(forward = "#E63946", reverse = "#457B9D")
PRIMER_SHAPE  <- c(forward = 25, reverse = 24)   # 25 = down triangle, 24 = up
DESIGN_COLOR  <- c("junction-spanning" = "#1D3557",
                   "intron-flanking"   = "#2A9D8F",
                   "not gDNA-proof"    = "#E76F51")
BAND_FILL     <- c(a = "#F7FAFA", b = "#FFFFFF")

# Row geometry in y units (genes sit 1.0 apart), mirroring the reference:
# exon half-height 0.16, stem to 0.26, marker at 0.30, span below the gene.
H_EXON <- 0.16
Y_STEM <- 0.26
Y_MARK <- 0.30
Y_SPAN <- 0.30

# ===========================================================================
# 1. Load and join
# ===========================================================================

exons_raw <- read_tsv(file.path(ANN_DIR, "exon_map.tsv"), show_col_types = FALSE,
                      col_types = cols(GeneID = col_character()))
primers <- read_tsv(file.path(PRIMER_DIR, "qpcr_primers.tsv"), show_col_types = FALSE,
                    col_types = cols(GeneID = col_character()))

# target_genes.txt supplies the pathway grouping. Its `Gene` column casing
# differs from the NCBI symbol (GABRA1 vs Gabra1), so join through GeneID.
targets <- read_tsv("data/target_genes.txt", show_col_types = FALSE,
                    col_types = cols(GeneID = col_character())) %>%
  filter(!is.na(GeneID)) %>% select(GeneID, Category)

# GFF3 is a plain 9-column TSV once the ## directives are dropped; it carries
# the CDS features in gene-locus coordinates.
gff <- read_tsv(file.path(ANN_DIR, "all_genes.gff3"), comment = "#",
                col_names = FALSE, show_col_types = FALSE,
                col_types = cols(X1 = col_character(), X4 = col_double(),
                                 X5 = col_double(), .default = col_character())) %>%
  select(seqid = X1, type = X3, start = X4, end = X5) %>%
  mutate(GeneID = str_match(seqid, "GeneID:(\\d+)")[, 2])
cds_blocks <- gff %>% filter(type == "CDS") %>% select(GeneID, start, end)

gene_info <- exons_raw %>%
  group_by(GeneID, Gene, Transcript) %>%
  summarise(locus_bp = max(Gene_end), tx_nt = max(mRNA_end),
            n_exons = n(), n_introns = sum(!is.na(Next_intron_length_bp)),
            .groups = "drop") %>%
  left_join(targets, by = "GeneID")
stopifnot(!any(is.na(gene_info$Category)))

primers <- primers %>%
  mutate(design_class = case_when(
    str_detect(Design, "junction-spanning") ~ "junction-spanning",
    str_detect(Design, "intron-flanking")   ~ "intron-flanking",
    TRUE                                    ~ "not gDNA-proof"),
    # genomic product size, parsed back out of the primer table's text column
    gdna_bp = suppressWarnings(as.numeric(str_replace_all(
      str_extract(gDNA_product_bp, "^[0-9,]+"), ",", ""))))

# --- Y positions: pathway category, then largest locus first inside it ------
category_order <- c("GABAergic pathway", "Glutamatergic pathway",
                    "Potassium chloride cotransporter",
                    "Calcium signaling pathway", "Serotonergic system",
                    "Downstream signals")
# Any pathway not named above still gets its own Y-axis group (inserted before
# the reference genes) instead of silently collapsing to NA when the target
# list grows a new category.
extra <- setdiff(unique(as.character(gene_info$Category)),
                 c(category_order, "Reference genes"))
category_order <- c(category_order, sort(extra), "Reference genes")
gene_info <- gene_info %>%
  mutate(Category = factor(Category, levels = category_order)) %>%
  arrange(Category, desc(locus_bp)) %>%
  mutate(y = rev(seq_len(n())))   # row 1 of the arrangement at the TOP

gene_y <- gene_info %>% select(GeneID, y, Category)
exons <- exons_raw %>% left_join(gene_y, by = "GeneID") %>%
  left_join(select(gene_info, GeneID, locus_bp, tx_nt), by = "GeneID")
primers <- primers %>% left_join(gene_y, by = "GeneID")

cat_bands <- gene_info %>% group_by(Category) %>%
  summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5,
            ymid = (min(y) + max(y)) / 2, .groups = "drop") %>%
  arrange(desc(ymid)) %>% mutate(stripe = rep_len(c("a", "b"), n()))

# ===========================================================================
# 2. Geometry
# ===========================================================================

# Coding portion of each exon, in locus coordinates: exon INTERSECT CDS.
exon_parts <- exons %>%
  select(GeneID, y, Exon, Gene_start, Gene_end) %>%
  left_join(cds_blocks, by = "GeneID", relationship = "many-to-many") %>%
  mutate(ov_start = pmax(Gene_start, start), ov_end = pmin(Gene_end, end)) %>%
  filter(!is.na(ov_start), ov_start <= ov_end) %>%
  select(GeneID, y, Exon, cds_start = ov_start, cds_end = ov_end)

# Introns: the gap between consecutive exons of the same gene.
introns <- exons %>% arrange(GeneID, Exon) %>%
  group_by(GeneID, y) %>% mutate(next_start = lead(Gene_start)) %>% ungroup() %>%
  filter(!is.na(next_start)) %>%
  transmute(GeneID, y, intron_start = Gene_end + 1, intron_end = next_start - 1) %>%
  filter(intron_end >= intron_start)

#' Map a transcript interval onto the gene locus.
#'
#' A primer that straddles an exon-exon junction intersects TWO exons and so
#' returns TWO genomic segments - which is exactly why it cannot anneal to
#' genomic DNA. Vectorised over all primers at once: one join, no loops.
map_to_genomic <- function(df, start_col, end_col, label) {
  df %>%
    select(GeneID, Gene, y, design_class,
           tx_start = all_of(start_col), tx_end = all_of(end_col)) %>%
    inner_join(select(exons, GeneID, Exon, mRNA_start, mRNA_end, Gene_start),
               by = "GeneID", relationship = "many-to-many") %>%
    mutate(ov_start = pmax(tx_start, mRNA_start), ov_end = pmin(tx_end, mRNA_end)) %>%
    filter(ov_start <= ov_end) %>%
    transmute(GeneID, Gene, y, design_class, Exon,
              g_start = Gene_start + (ov_start - mRNA_start),
              g_end   = Gene_start + (ov_end - mRNA_start),
              primer  = label)
}

primer_segments <- bind_rows(
  map_to_genomic(primers, "F_start", "F_end", "forward"),
  map_to_genomic(primers, "R_start", "R_end", "reverse"))

# One marker per primer, at the midpoint of its genomic footprint. For a
# junction-spanning primer that midpoint sits on the junction itself.
primer_marks_g <- primer_segments %>%
  group_by(GeneID, Gene, y, design_class, primer) %>%
  summarise(x = (min(g_start) + max(g_end)) / 2, n_seg = n(), .groups = "drop")

# Amplicon footprint in the genome: forward primer's first base to reverse
# primer's last base, introns included.
amplicon_genomic <- primer_segments %>%
  group_by(GeneID, Gene, y, design_class) %>%
  summarise(amp_start = min(g_start), amp_end = max(g_end), .groups = "drop") %>%
  left_join(select(primers, GeneID, gdna_bp, Amplicon_bp), by = "GeneID") %>%
  mutate(label = ifelse(is.na(gdna_bp), "no product on gDNA",
                        paste0(format(gdna_bp, big.mark = ",", trim = TRUE), " bp on gDNA")))

# ===========================================================================
# 3. Panel A - genomic architecture, true scale
# ===========================================================================

max_locus <- max(gene_info$locus_bp)

# A 15-120 bp exon is sub-pixel on a 610 kb axis. Give every exon box a minimum
# rendered width so the structure stays visible: this distorts exon WIDTH only,
# exon positions and intron lengths stay exact (stated in the caption).
MIN_BOX <- max_locus * 0.0018
widen_min <- function(s, e) (s + e) / 2 - pmax((e - s) / 2, MIN_BOX / 2)
widen_max <- function(s, e) (s + e) / 2 + pmax((e - s) / 2, MIN_BOX / 2)

exon_boxes <- exons %>%
  mutate(xmin = widen_min(Gene_start, Gene_end), xmax = widen_max(Gene_start, Gene_end))
cds_boxes <- exon_parts %>%
  mutate(xmin = widen_min(cds_start, cds_end), xmax = widen_max(cds_start, cds_end))

x_lab_a <- max_locus * 1.03
x_cat_a <- max_locus * 1.22

panel_a <- ggplot() +
  geom_rect(data = cat_bands,
            aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax, fill = stripe),
            colour = NA, show.legend = FALSE) +
  scale_fill_manual(values = c(BAND_FILL, PRIMER_COLOR), guide = "none") +
  # backbone: the intron line running the length of the gene
  geom_segment(data = gene_info, aes(x = 1, xend = locus_bp, y = y, yend = y),
               linewidth = 0.5, colour = BACKBONE) +
  # exons: pale = UTR, solid = coding
  geom_rect(data = exon_boxes,
            aes(xmin = xmin, xmax = xmax, ymin = y - H_EXON, ymax = y + H_EXON),
            fill = EXON_FILL_UTR, colour = EXON_COLOR, linewidth = 0.2) +
  geom_rect(data = cds_boxes,
            aes(xmin = xmin, xmax = xmax, ymin = y - H_EXON, ymax = y + H_EXON),
            fill = EXON_FILL_CDS, colour = EXON_COLOR, linewidth = 0.2) +
  # amplicon footprint on genomic DNA, with its size, below the gene
  geom_segment(data = amplicon_genomic,
               aes(x = amp_start, xend = amp_end,
                   y = y - Y_SPAN, yend = y - Y_SPAN, colour = design_class),
               linewidth = 0.7) +
  # The product size goes in a right-hand column rather than next to the bar:
  # placed inline it lands on top of the rest of the gene for any amplicon that
  # sits near the 5' end.
  geom_text(data = amplicon_genomic,
            aes(x = x_lab_a, y = y, label = label, colour = design_class),
            hjust = 0, size = 3.3, fontface = "italic", show.legend = FALSE) +
  # primer markers: a point glyph keeps a fixed size at any data scale
  geom_segment(data = primer_marks_g,
               aes(x = x, xend = x, y = y + H_EXON, yend = y + Y_STEM),
               linewidth = 0.35, colour = "grey45") +
  geom_point(data = primer_marks_g,
             aes(x = x, y = y + Y_MARK, shape = primer, fill = primer),
             colour = EXON_COLOR, size = 2.6, stroke = 0.3) +
  scale_shape_manual(values = PRIMER_SHAPE, name = "Primer",
                     labels = c(forward = "forward", reverse = "reverse")) +
  scale_colour_manual(values = DESIGN_COLOR, name = "Design") +
  # the fill scale is shared with the background bands, so the legend keys need
  # their colours restated explicitly
  guides(shape = guide_legend(override.aes = list(
    fill = unname(PRIMER_COLOR), colour = EXON_COLOR, size = 3.4))) +
  geom_text(data = cat_bands,
            aes(x = x_cat_a, y = ymid, label = Category),
            hjust = 0, size = 3.8, colour = "grey30", fontface = "bold") +
  scale_x_continuous(labels = label_number(scale = 1e-3),
                     breaks = seq(0, 600000, by = 100000),
                     expand = expansion(mult = c(0.01, 0.62))) +
  scale_y_continuous(breaks = gene_info$y, labels = gene_info$Gene,
                     expand = expansion(mult = c(0.02, 0.04))) +
  coord_cartesian(clip = "off") +
  labs(title = "A   Genomic architecture, true scale",
       subtitle = paste0("Boxes are exons (solid = coding, pale = UTR); the line through each gene is intronic. ",
                         "Triangles mark the primers; the bar below each gene is the product genomic DNA would give."),
       x = "Genomic position (kb relative to gene start)", y = NULL)

# ===========================================================================
# 4. Panel B - spliced transcript, primers to scale
# ===========================================================================

max_tx <- max(gene_info$tx_nt)

tx_junctions <- exons %>% filter(!is.na(Next_intron_length_bp)) %>%
  select(GeneID, y, m_end = mRNA_end)
tx_cds <- exons %>% filter(!is.na(CDS_start)) %>%
  group_by(GeneID, y) %>%
  summarise(cds_lo = min(mRNA_start), cds_hi = max(mRNA_end), .groups = "drop")

primer_marks_t <- bind_rows(
  primers %>% transmute(GeneID, Gene, y, design_class, primer = "forward",
                        x = (F_start + F_end) / 2, xs = F_start, xe = F_end),
  primers %>% transmute(GeneID, Gene, y, design_class, primer = "reverse",
                        x = (R_start + R_end) / 2, xs = R_start, xe = R_end))

x_lab_b <- max_tx * 1.03
x_cat_b <- max_tx * 1.22

panel_b <- ggplot() +
  geom_rect(data = cat_bands,
            aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax, fill = stripe),
            colour = NA, show.legend = FALSE) +
  scale_fill_manual(values = c(BAND_FILL, PRIMER_COLOR), guide = "none") +
  geom_segment(data = gene_info, aes(x = 1, xend = tx_nt, y = y, yend = y),
               linewidth = 0.4, colour = BACKBONE) +
  # Exons tile the transcript, so the coding stretch is one contiguous block.
  # Order matters: UTR base, then the CDS fill, then the exon OUTLINES on top -
  # otherwise the CDS rectangle paints over every exon boundary.
  geom_rect(data = exons,
            aes(xmin = mRNA_start, xmax = mRNA_end,
                ymin = y - H_EXON, ymax = y + H_EXON),
            fill = EXON_FILL_UTR, colour = NA) +
  geom_rect(data = tx_cds,
            aes(xmin = cds_lo, xmax = cds_hi, ymin = y - H_EXON, ymax = y + H_EXON),
            fill = EXON_FILL_CDS, colour = NA) +
  geom_rect(data = exons,
            aes(xmin = mRNA_start, xmax = mRNA_end,
                ymin = y - H_EXON, ymax = y + H_EXON),
            fill = NA, colour = EXON_COLOR, linewidth = 0.2) +
  # exon-exon junctions
  geom_segment(data = tx_junctions,
               aes(x = m_end, xend = m_end,
                   y = y - H_EXON - 0.06, yend = y + H_EXON + 0.06),
               colour = EXON_COLOR, linewidth = 0.28) +
  # amplicon, with its cDNA product size
  geom_segment(data = primers,
               aes(x = F_start, xend = R_end,
                   y = y - Y_SPAN, yend = y - Y_SPAN, colour = design_class),
               linewidth = 0.7) +
  geom_text(data = primers,
            aes(x = x_lab_b, y = y, label = paste0(Amplicon_bp, " bp on cDNA"),
                colour = design_class),
            hjust = 0, size = 3.3, fontface = "italic", show.legend = FALSE) +
  # primers drawn TO SCALE, plus the same triangle markers as panel A
  geom_segment(data = primer_marks_t,
               aes(x = xs, xend = xe, y = y + H_EXON + 0.02, yend = y + H_EXON + 0.02,
                   colour = NULL), linewidth = 1.1, colour = "grey45") +
  geom_segment(data = primer_marks_t,
               aes(x = x, xend = x, y = y + H_EXON, yend = y + Y_STEM),
               linewidth = 0.35, colour = "grey45") +
  geom_point(data = primer_marks_t,
             aes(x = x, y = y + Y_MARK, shape = primer, fill = primer),
             colour = EXON_COLOR, size = 2.6, stroke = 0.3) +
  scale_shape_manual(values = PRIMER_SHAPE, name = "Primer") +
  scale_colour_manual(values = DESIGN_COLOR, name = "Design") +
  guides(shape = guide_legend(override.aes = list(
    fill = unname(PRIMER_COLOR), colour = EXON_COLOR, size = 3.4))) +
  geom_text(data = cat_bands,
            aes(x = x_cat_b, y = ymid, label = Category),
            hjust = 0, size = 3.8, colour = "grey30", fontface = "bold") +
  scale_x_continuous(labels = label_number(scale = 1e-3),
                     breaks = seq(0, 14000, by = 2000),
                     expand = expansion(mult = c(0.01, 0.62))) +
  scale_y_continuous(breaks = gene_info$y, labels = gene_info$Gene,
                     expand = expansion(mult = c(0.02, 0.04))) +
  coord_cartesian(clip = "off") +
  labs(title = "B   Spliced transcript, primers drawn to scale",
       subtitle = paste0("Vertical ticks are exon-exon junctions. A primer sitting ON a tick cannot anneal to genomic DNA. ",
                         "The bar below each gene is the cDNA product."),
       x = "Position in spliced transcript (kb)", y = NULL)

# the one gene with no junction to span
not_proof <- primers %>% filter(design_class == "not gDNA-proof")
if (nrow(not_proof) > 0) {
  panel_b <- panel_b +
    geom_text(data = not_proof,
              aes(x = R_end + max_tx * 0.12, y = y - Y_SPAN,
                  label = "single exon: no junction, needs DNase + no-RT control"),
              hjust = 0, size = 3.0, fontface = "italic",
              colour = DESIGN_COLOR[["not gDNA-proof"]])
}

# ===========================================================================
# 5. Assemble and save
# ===========================================================================

# Shared theme, taken from the gRNA figure.
theme_gene <- theme_minimal(base_size = 18) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
        legend.position    = "top",
        legend.title       = element_text(face = "bold", size = 14),
        legend.text        = element_text(size = 13),
        plot.title         = element_text(face = "bold", size = 18, margin = margin(b = 6)),
        plot.subtitle      = element_text(size = 12.5, colour = "grey40", margin = margin(b = 12)),
        axis.title.x       = element_text(size = 15, face = "bold", margin = margin(t = 10)),
        axis.text.y        = element_text(face = "italic", size = 12.5),
        axis.text.x        = element_text(size = 13),
        plot.margin        = margin(6, 6, 6, 6))

panel_a <- panel_a + theme_gene
panel_b <- panel_b + theme_gene

n_gene <- nrow(gene_info)
caption_txt <- paste0(
  "Mouse (Mus musculus) RefSeq Select transcripts. Coordinates are relative to each gene's record in ",
  "sequences/genes_genomic.fasta, already in the gene's 5'->3' orientation, so both panels read left-to-right as transcribed.\n",
  "Panel A: intron lengths and exon POSITIONS are exact; exon box WIDTH has a ",
  format(round(MIN_BOX), big.mark = ","), " bp rendering floor, because the median exon (119 bp) would be 0.6 px on a ",
  format(max_locus, big.mark = ","), " bp axis. Primer triangles are markers, not to scale.\n",
  "Panel B: primers are to scale; intron lengths are not represented there (that is panel A's job). ",
  "Only the rank-1 pair per gene is drawn; 3 alternatives per gene are in primers/primer_alternatives.tsv."
)

figure <- (panel_a / panel_b) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = paste0("Exon-intron structure and qPCR primer placement (", n_gene, " target genes)"),
    subtitle = "Intron-spanning design: a primer on a junction, or a pair separated by an intron too long to amplify from genomic DNA.",
    caption = caption_txt,
    theme = theme(plot.title = element_text(face = "bold", size = 22, margin = margin(b = 4)),
                  plot.subtitle = element_text(size = 14, colour = "grey40", margin = margin(b = 10)),
                  plot.caption = element_text(size = 9, colour = "grey45", hjust = 0))) &
  theme(legend.position = "top")

ggsave(file.path(OUT_DIR, "gene_models_primers.pdf"), figure, width = 15, height = 14)
ggsave(file.path(OUT_DIR, "gene_models_primers.png"), figure, width = 15, height = 14,
       dpi = 300, bg = "white")

# --- export exactly what was plotted ---------------------------------------
gene_lut <- gene_info %>% select(GeneID, Gene, Category, y)

panel_a_data <- bind_rows(
  exons %>% transmute(GeneID, feature = "exon", number = Exon,
                      start = Gene_start, end = Gene_end),
  introns %>% transmute(GeneID, feature = "intron", number = NA_integer_,
                        start = intron_start, end = intron_end),
  primer_segments %>% transmute(GeneID, feature = paste0("primer_", primer),
                                number = Exon, start = g_start, end = g_end),
  amplicon_genomic %>% transmute(GeneID, feature = "amplicon", number = NA_integer_,
                                 start = amp_start, end = amp_end)) %>%
  left_join(gene_lut, by = "GeneID") %>%
  select(Gene, GeneID, Category, y, feature, number, start, end) %>%
  arrange(desc(y), start)

panel_b_data <- bind_rows(
  exons %>% transmute(GeneID, feature = "exon", number = Exon,
                      start = mRNA_start, end = mRNA_end),
  primers %>% transmute(GeneID, feature = "primer_forward", number = NA_integer_,
                        start = F_start, end = F_end),
  primers %>% transmute(GeneID, feature = "primer_reverse", number = NA_integer_,
                        start = R_start, end = R_end)) %>%
  left_join(gene_lut, by = "GeneID") %>%
  select(Gene, GeneID, Category, y, feature, number, start, end) %>%
  arrange(desc(y), start)

write_tsv(panel_a_data, file.path(OUT_DIR, "plot_data_panelA.tsv"))
write_tsv(panel_b_data, file.path(OUT_DIR, "plot_data_panelB.tsv"))

split_primers <- primer_marks_g %>% filter(n_seg > 1) %>% distinct(Gene)

cat("\n")
cat(sprintf("Genes plotted : %d  (%d exons, %d introns)\n", n_gene, nrow(exons), nrow(introns)))
cat(sprintf("Locus range   : %s - %s bp   transcript range: %s - %s nt\n",
            format(min(gene_info$locus_bp), big.mark = ","), format(max_locus, big.mark = ","),
            format(min(gene_info$tx_nt), big.mark = ","), format(max_tx, big.mark = ",")))
cat(sprintf("Split primers : %d genes have a primer crossing a junction\n", nrow(split_primers)))
cat(sprintf("Design mix    : %s\n",
            paste(names(table(primers$design_class)), table(primers$design_class),
                  sep = "=", collapse = ", ")))
cat(sprintf("Figure        : %s/gene_models_primers.pdf (+ .png)\n", OUT_DIR))
