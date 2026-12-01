# =============================================================================
#  Wzi Loop Conservation Figure (L1-L9) -- from a pre-made MAFFT alignment
#
#  Run this on Windows (or anywhere) AFTER align_wzi.py has produced the
#  alignment on the Mac. No MAFFT, no CDS translation, no KL table needed.
#
#  Inputs (put in the working directory, or edit the paths below):
#    1. wzi_aligned.faa    MAFFT protein alignment (FASTA), containing a
#                          sequence named "KPPR1" (rows = KL types)
#    2. wzi_features.csv   loop/helix/turn residue numbers in KPPR1 numbering:
#                              name,start,end
#
#  Outputs (all written to OUTPUT_<today>/, e.g. OUTPUT_2026-11-09/):
#    wzi_loop_conservation.pdf / .png / .tiff  (track + identity + conservation + table)
#    wzi_alignment_verification.pdf       (one page per loop)
# =============================================================================


# ── CONFIG ────────────────────────────────────────────────────────────────────

ALIGNED_FILE  <- "wzi_aligned.faa"
FEATURE_FILE  <- "wzi_features.csv"
REF_NAME      <- "KPPR1"

# Predicted structure for ChimeraX mapping (only used to write the .cxc script)
STRUCTURE_FILE <- "wzi_KPPR1_predicted.cif"
CHAIN_ID       <- "A"

# All outputs go into a dated folder created in the working directory,
# e.g. OUTPUT_2026-11-09/. Re-running on the same day overwrites the files in
# that day's folder; a run on a new day gets a new folder.
OUT_DIR       <- paste0("OUTPUT_", format(Sys.Date(), "%Y-%m-%d"))
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

OUT_PDF       <- file.path(OUT_DIR, "wzi_loop_conservation.pdf")    # vector, fonts embedded
OUT_PNG       <- file.path(OUT_DIR, "wzi_loop_conservation.png")
OUT_TIFF      <- file.path(OUT_DIR, "wzi_loop_conservation.tiff")   # for journal submission
OUT_SUMMARY   <- file.path(OUT_DIR, "wzi_loop_summary.csv")

# Final print size in INCHES. 7.2 in (~183 mm) is a typical double-column
# width; use ~3.5 in for single column. Fonts below are sized in points for
# THIS final size, so set the size here first and judge legibility at 100%.
FIGURE_WIDTH  <- 7.2
FIGURE_HEIGHT <- 5.6
FIGURE_DPI    <- 300     # PNG
TIFF_DPI      <- 600     # TIFF (LZW-compressed)

LOOP_PATTERN  <- "^L[0-9]+$"

LOOP_COLOR    <- "#3182BD"   # blue
HELIX_COLOR   <- "#E67E22"   # orange
TURN_COLOR    <- "#8E44AD"   # purple
OTHER_COLOR   <- "grey50"

SHADE_ALPHA      <- 0.18     # background shading behind each loop
SHOW_GUIDE_LINES <- FALSE    # dashed loop-boundary lines (shading alone is enough)
GUIDE_LTY        <- "dashed"
Y_TICK_SPACING   <- 20

# Fonts (points, at final print size)
FONT_FAMILY     <- "sans"    # Arial/Helvetica-like on every platform
FONT_BASE       <- 8
FONT_AXIS_TITLE <- 8
FONT_AXIS_TEXT  <- 7
FONT_TAG        <- 11        # panel letters A, B, C, D
FONT_LEGEND     <- 7
FONT_TRACK      <- 7.5       # H1/L1/T1 labels above the track
FONT_TABLE      <- 6.5
LABEL_SIZE      <- FONT_TRACK / 2.845  # geom_text size is in mm (1 mm = 2.845 pt)


# ── PACKAGES ──────────────────────────────────────────────────────────────────
# (Biostrings is no longer needed: the alignment is read with base R)

cran_needed <- c("ggplot2", "scales", "patchwork", "dplyr", "gridExtra")
cran_needed <- cran_needed[!cran_needed %in% installed.packages()[, "Package"]]
if (length(cran_needed) > 0) install.packages(cran_needed)

library(ggplot2)
library(scales)
library(patchwork)
library(dplyr)
library(gridExtra)
library(grid)


# =============================================================================
#  HELPER FUNCTIONS
# =============================================================================

# Reads an aligned FASTA into a character matrix (rows = sequences, cols =
# alignment columns). MAFFT writes lowercase letters, which Biostrings'
# AA reader rejects, so everything is upper-cased here.
read_alignment <- function(file) {
  lines <- trimws(readLines(file, warn = FALSE))
  lines <- lines[nzchar(lines)]
  hdr   <- which(startsWith(lines, ">"))
  if (length(hdr) == 0) stop("No FASTA headers found in ", file)
  ends  <- c(hdr[-1] - 1, length(lines))
  seqs  <- mapply(function(s, e) toupper(paste(lines[(s + 1):e], collapse = "")),
                  hdr, ends)
  names(seqs) <- sub("\\s.*$", "", sub("^>\\s*", "", lines[hdr]))
  if (length(unique(nchar(seqs))) != 1)
    stop("Sequences in ", file, " are not all the same length -- is this an alignment?")
  mat <- do.call(rbind, strsplit(seqs, ""))
  rownames(mat) <- names(seqs)
  mat
}

feature_mean <- function(df, col, start, end, digits = 3) {
  vals <- df[[col]][df$position >= start & df$position <= end]
  if (length(vals) == 0) return(NA)
  round(mean(vals, na.rm = TRUE), digits)
}

aa_class <- function(aa) {
  aa <- toupper(aa)
  dplyr::case_when(
    aa == "G"                                  ~ "glycine",
    aa == "P"                                  ~ "proline",
    aa %in% c("A","V","L","I","M","F","W","C") ~ "hydrophobic",
    aa %in% c("K","R")                         ~ "positive",
    aa %in% c("D","E")                         ~ "negative",
    aa %in% c("N","Q","S","T")                 ~ "polar",
    aa %in% c("H","Y")                         ~ "aromatic",
    TRUE                                        ~ NA_character_
  )
}

NON_RESIDUE <- c("-", "X", "*")


# =============================================================================
#  LOAD DATA
# =============================================================================

cat("Loading alignment:", ALIGNED_FILE, "\n")
aln_full <- read_alignment(ALIGNED_FILE)
n_seq    <- nrow(aln_full)
cat("  ->", n_seq, "sequences,", ncol(aln_full), "alignment columns\n")

ref_row <- match(REF_NAME, rownames(aln_full))
if (is.na(ref_row))
  stop("No sequence named '", REF_NAME, "' in ", ALIGNED_FILE,
       ". Names found include: ", paste(head(rownames(aln_full), 5), collapse = ", "))

# True residue numbers for every sequence (computed BEFORE trimming)
cum_nongap_full <- t(apply(aln_full, 1, function(r) cumsum(r != "-")))

# Keep only columns where KPPR1 has a residue -> column index == KPPR1 residue
# number, so the feature table applies directly. (Insertions relative to
# KPPR1 are dropped from the figures.)
ref_cols   <- which(aln_full[ref_row, ] != "-")
aln_mat    <- aln_full[, ref_cols, drop = FALSE]
cum_nongap <- cum_nongap_full[, ref_cols, drop = FALSE]
ref_seq    <- paste(aln_mat[ref_row, ], collapse = "")
cat("  -> trimmed to", length(ref_cols), "KPPR1 positions\n")

cat("\nLoading features from:", FEATURE_FILE, "\n")
domain_df <- read.csv(FEATURE_FILE, stringsAsFactors = FALSE)
names(domain_df) <- tolower(names(domain_df))
stopifnot(all(c("name", "start", "end") %in% names(domain_df)))
domain_df <- domain_df[, c("name", "start", "end")]
domain_df$start <- as.integer(domain_df$start)
domain_df$end   <- as.integer(domain_df$end)
if (any(domain_df$end > nchar(ref_seq)))
  warning("Some features end beyond the ", nchar(ref_seq), "-aa KPPR1 sequence")

cat("\nFeature check (KPPR1 residues under each feature):\n")
for (i in seq_len(nrow(domain_df)))
  cat(sprintf("  %-4s %4d-%-4d %s\n", domain_df$name[i], domain_df$start[i],
              domain_df$end[i], substr(ref_seq, domain_df$start[i], domain_df$end[i])))


# =============================================================================
#  PER-POSITION METRICS
# =============================================================================

conservation <- apply(aln_mat, 2, function(col) {
  col <- col[!col %in% NON_RESIDUE]
  if (length(col) == 0) return(0)
  max(table(col)) / length(col)
})

df <- data.frame(position = seq_along(conservation), score = conservation)

class_conservation <- apply(aln_mat, 2, function(col) {
  col <- col[!col %in% NON_RESIDUE]
  if (length(col) == 0) return(0)
  modal_aa    <- names(sort(table(col), decreasing = TRUE))[1]
  modal_class <- aa_class(modal_aa)
  sum(aa_class(col) == modal_class, na.rm = TRUE) / length(col)
})
df$class_score <- class_conservation


# =============================================================================
#  DOMAIN TRACK DATA (loops + helices + turns)
# =============================================================================

track_df       <- domain_df
track_df$type  <- gsub("[0-9]+$", "", track_df$name)
track_df$color <- dplyr::case_when(
  track_df$type == "L" ~ LOOP_COLOR,
  track_df$type == "H" ~ HELIX_COLOR,
  track_df$type == "T" ~ TURN_COLOR,
  TRUE                  ~ OTHER_COLOR
)
track_df$plot_label <- track_df$name

cat("\nDomain track feature counts by type:\n")
print(table(track_df$type))


# =============================================================================
#  LOOPS (drive panels 2-4)
# =============================================================================

loop_df <- domain_df[grepl(LOOP_PATTERN, domain_df$name), ]
loop_df <- loop_df[order(loop_df$start), ]
if (nrow(loop_df) == 0)
  stop("No features matching LOOP_PATTERN ('", LOOP_PATTERN, "') in ", FEATURE_FILE)

loop_df$color  <- LOOP_COLOR
loop_df$length <- loop_df$end - loop_df$start + 1

loop_df$mean_identity <- round(mapply(
  feature_mean, list(df), "score", loop_df$start, loop_df$end, digits = 3
) * 100, 1)

loop_df$mean_conservation <- round(mapply(
  feature_mean, list(df), "class_score", loop_df$start, loop_df$end, digits = 3
) * 100, 1)

cat("\nLoop summary:\n")
print(loop_df[, c("name", "start", "end", "length", "mean_identity", "mean_conservation")])


# =============================================================================
#  SHARED SCALES / THEME
# =============================================================================

max_pos <- max(df$position)

data_min_pct <- min(c(df$score, df$class_score), na.rm = TRUE) * 100
y_axis_min   <- floor(data_min_pct / Y_TICK_SPACING) * Y_TICK_SPACING
y_breaks     <- seq(y_axis_min, 100, by = Y_TICK_SPACING)

# First tick at 1 (not 0), since residue numbering starts at 1
shared_x_scale <- scale_x_continuous(
  name   = "Amino acid position (KPPR1 Wzi numbering)",
  breaks = c(1, seq(50, max_pos, by = 50)),
  limits = c(1, max_pos),
  expand = expansion(mult = 0.005)
)

shared_theme <- theme_bw(base_size = FONT_BASE, base_family = FONT_FAMILY) +
  theme(
    legend.position    = "none",
    plot.margin        = margin(2, 8, 2, 8),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title         = element_text(face = "bold", size = FONT_AXIS_TITLE),
    axis.text          = element_text(size = FONT_AXIS_TEXT, color = "black")
  )

# Loop shading (and optional dashed boundary lines) for panels B and C
loop_shade_layer <- geom_rect(
  data = loop_df,
  aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
  inherit.aes = FALSE, fill = LOOP_COLOR, alpha = SHADE_ALPHA
)

loop_guides_layer <- if (SHOW_GUIDE_LINES) {
  list(
    geom_vline(data = loop_df, aes(xintercept = start), inherit.aes = FALSE,
               linetype = GUIDE_LTY, color = LOOP_COLOR, linewidth = 0.4),
    geom_vline(data = loop_df, aes(xintercept = end), inherit.aes = FALSE,
               linetype = GUIDE_LTY, color = LOOP_COLOR, linewidth = 0.4)
  )
} else list()


# =============================================================================
#  PANELS
#  A = domain track (with colour key), B = % identity,
#  C = % class conservation, D = summary table
#  No in-figure title: put the title in the figure legend / caption.
# =============================================================================

type_cols <- c(L = LOOP_COLOR, H = HELIX_COLOR, T = TURN_COLOR)

p_track <- ggplot() +
  geom_rect(aes(xmin = 1, xmax = max_pos, ymin = 0.3, ymax = 0.7),
            fill = "white", color = "black", linewidth = 0.3) +
  geom_rect(data = track_df,
            aes(xmin = start, xmax = end, ymin = 0.3, ymax = 0.7, fill = type),
            inherit.aes = FALSE) +
  geom_text(data = track_df,
            aes(x = (start + end) / 2, y = 0.85, label = plot_label),
            inherit.aes = FALSE, size = LABEL_SIZE, fontface = "bold",
            family = FONT_FAMILY, vjust = 0, color = track_df$color) +
  scale_fill_manual(values = type_cols, breaks = c("L", "H", "T"),
                    labels = c("Loop", "Helix", "Turn"),
                    na.value = OTHER_COLOR, name = NULL) +
  shared_x_scale +
  scale_y_continuous(limits = c(0, 1.4), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  shared_theme +
  theme(
    legend.position      = "top",
    legend.justification = "right",
    legend.direction     = "horizontal",
    legend.key.size      = unit(0.3, "cm"),
    legend.text          = element_text(size = FONT_LEGEND),
    legend.margin        = margin(0, 0, 0, 0),
    legend.box.margin    = margin(0, 0, 0, 0),
    axis.title   = element_blank(),
    axis.text    = element_blank(),
    axis.ticks   = element_blank(),
    panel.border = element_blank(),
    panel.grid   = element_blank()
  )

p_identity <- ggplot(df, aes(x = position, ymin = score * 100, ymax = 100)) +
  loop_shade_layer + loop_guides_layer +
  geom_ribbon(fill = "black", color = NA) +
  shared_x_scale +
  scale_y_continuous(name = "% Identity", breaks = y_breaks,
                     limits = c(y_axis_min, 100), expand = c(0, 0)) +
  shared_theme +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

p_conservation <- ggplot(df, aes(x = position, ymin = class_score * 100, ymax = 100)) +
  loop_shade_layer + loop_guides_layer +
  geom_ribbon(fill = "black", color = NA) +
  shared_x_scale +
  scale_y_continuous(name = "% Class\nconservation", breaks = y_breaks,
                     limits = c(y_axis_min, 100), expand = c(0, 0)) +
  shared_theme


# =============================================================================
#  TABLE
#  Position/length are stacked on two lines so 9 columns fit at journal width.
# =============================================================================

table_df <- data.frame(
  Loop                          = loop_df$name,
  `Position\n(Length)`          = paste0(loop_df$start, "-", loop_df$end,
                                         "\n(", loop_df$length, ")"),
  `Mean identity (%)`           = loop_df$mean_identity,
  `Mean class conservation (%)` = loop_df$mean_conservation,
  check.names = FALSE
)
table_t <- as.data.frame(t(table_df), stringsAsFactors = FALSE)
colnames(table_t) <- table_df$Loop
table_t <- table_t[-1, ]

TABLE_BORDER_COLOR <- "black"
TABLE_BORDER_WIDTH <- 0.8

table_theme <- ttheme_default(
  base_size   = FONT_TABLE,
  base_family = FONT_FAMILY,
  padding     = unit(c(1.8, 2), "mm"),     # (horizontal, vertical) cell padding
  core = list(
    fg_params = list(fontsize = FONT_TABLE),
    bg_params = list(fill = "white", col = TABLE_BORDER_COLOR, lwd = TABLE_BORDER_WIDTH)
  ),
  colhead = list(
    fg_params = list(fontsize = FONT_TABLE, fontface = "bold"),
    bg_params = list(fill = "grey90", col = TABLE_BORDER_COLOR, lwd = TABLE_BORDER_WIDTH)
  ),
  rowhead = list(
    fg_params = list(fontsize = FONT_TABLE, fontface = "bold", hjust = 1, x = 0.95),
    bg_params = list(fill = "grey95", col = TABLE_BORDER_COLOR, lwd = TABLE_BORDER_WIDTH)
  )
)

p_table <- wrap_elements(full = tableGrob(table_t, theme = table_theme))


# =============================================================================
#  COMBINE AND SAVE
#  PDF uses cairo_pdf so fonts are embedded and everything stays vector.
#  TIFF (LZW) is provided for journals that ask for it.
# =============================================================================

combined <- (p_track / p_identity / p_conservation / p_table) +
  plot_layout(heights = c(0.85, 1, 1.1, 0.95)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(face = "bold", size = FONT_TAG,
                                          family = FONT_FAMILY),
                  plot.tag.position = "topleft")
  )

print(combined)
ggsave(OUT_PDF,  combined, width = FIGURE_WIDTH, height = FIGURE_HEIGHT, device = cairo_pdf)
ggsave(OUT_PNG,  combined, width = FIGURE_WIDTH, height = FIGURE_HEIGHT, dpi = FIGURE_DPI)
tryCatch(
  ggsave(OUT_TIFF, combined, width = FIGURE_WIDTH, height = FIGURE_HEIGHT,
         dpi = TIFF_DPI, compression = "lzw"),
  error = function(e) message("TIFF export failed: ", conditionMessage(e))
)
cat("\nSaved:", OUT_PDF, ",", OUT_PNG, "and", OUT_TIFF, "\n")

# Also save the loop summary as a CSV for the manuscript / supplement
write.csv(loop_df[, c("name", "start", "end", "length", "mean_identity", "mean_conservation")],
          OUT_SUMMARY, row.names = FALSE)
cat("Saved:", OUT_SUMMARY, "\n")


# =============================================================================
#  CHIMERAX MAPPING FILES
#  Writes per-residue scores as ChimeraX attribute files plus a .cxc script that
#  opens the predicted structure, loads the scores and colours the cartoon.
#  Numbering = KPPR1 residue numbers (so the structure must use the same
#  numbering; see the notes in the ChimeraX section of the chat/README).
# =============================================================================

OUT_DEFATTR_ID  <- file.path(OUT_DIR, "wzi_identity.defattr")
OUT_DEFATTR_CC  <- file.path(OUT_DIR, "wzi_class_cons.defattr")
OUT_CXC         <- file.path(OUT_DIR, "wzi_map_conservation.cxc")
OUT_PERRES      <- file.path(OUT_DIR, "wzi_per_residue_scores.csv")

per_res <- data.frame(residue = df$position,
                      kppr1_aa = strsplit(ref_seq, "")[[1]],
                      identity = round(df$score * 100, 1),
                      class_conservation = round(df$class_score * 100, 1))
write.csv(per_res, OUT_PERRES, row.names = FALSE)

write_defattr <- function(file, attr, values, chain) {
  writeLines(c(paste0("attribute: ", attr),
               "recipient: residues",
               "match mode: 1-to-1",
               paste0("\t/", chain, ":", seq_along(values), "\t", values)),
             file)
}
write_defattr(OUT_DEFATTR_ID, "wzi_identity",  per_res$identity,           CHAIN_ID)
write_defattr(OUT_DEFATTR_CC, "wzi_class_cons", per_res$class_conservation, CHAIN_ID)

cx_path <- function(x) normalizePath(x, winslash = "/", mustWork = FALSE)

cxc <- c(
  "# Auto-generated by wzi_loop_conservation_aligned.R",
  sprintf('open "%s"', cx_path(STRUCTURE_FILE)),
  sprintf('open "%s" models #1', cx_path(OUT_DEFATTR_ID)),
  sprintf('open "%s" models #1', cx_path(OUT_DEFATTR_CC)),
  "",
  "# named selections for each loop / helix / turn (e.g.  select L1  or  show L1 atoms)",
  sprintf("name %s /%s:%d-%d", domain_df$name, CHAIN_ID, domain_df$start, domain_df$end),
  "",
  "hide atoms",
  "cartoon",
  "# low = orange-red (variable), high = blue (conserved); residues with no score = light grey",
  "color byattribute r:wzi_class_cons palette 50,orangered:75,gainsboro:100,steelblue range 50,100 noValueColor lightgray target c key true",
  "# for exact identity instead, comment the line above and use:",
  "# color byattribute r:wzi_identity palette 50,orangered:75,gainsboro:100,steelblue range 50,100 noValueColor lightgray target c key true",
  "",
  "lighting soft",
  "graphics silhouettes true",
  "view"
)
writeLines(cxc, OUT_CXC)
cat("Saved ChimeraX files:", OUT_CXC, ",", OUT_DEFATTR_ID, ",", OUT_DEFATTR_CC,
    "and", OUT_PERRES, "\n")


# =============================================================================
#  ALIGNMENT VERIFICATION FIGURE (one PDF page per loop)
# =============================================================================

OUT_ALIGN_PDF     <- file.path(OUT_DIR, "wzi_alignment_verification.pdf")
ALIGN_PAGE_WIDTH  <- 14
ALIGN_ROW_HEIGHT  <- 0.16
ALIGN_MIN_HEIGHT  <- 5
ALIGN_LETTER_SIZE <- 2.4

CLUSTAL_COLORS <- c(
  Hydrophobic = "#80B3FF", Positive = "#FF6B6B", Negative = "#FF99FF",
  Polar = "#66CC99", Aromatic = "#66CCEE", Glycine = "#FFB84D",
  Proline = "#FFE066", Gap = "#FFFFFF", Other = "#DDDDDD"
)

classify_clustal <- function(aa) {
  aa <- toupper(aa)
  dplyr::case_when(
    aa == "-"                                  ~ "Gap",
    aa == "G"                                  ~ "Glycine",
    aa == "P"                                  ~ "Proline",
    aa %in% c("A","V","L","I","M","F","W","C") ~ "Hydrophobic",
    aa %in% c("K","R")                         ~ "Positive",
    aa %in% c("D","E")                         ~ "Negative",
    aa %in% c("N","Q","S","T")                 ~ "Polar",
    aa %in% c("H","Y")                         ~ "Aromatic",
    TRUE                                        ~ "Other"
  )
}

seq_names <- rownames(aln_mat)

make_loop_page <- function(loop_row) {
  
  cols   <- loop_row$start:loop_row$end
  block  <- aln_mat[, cols, drop = FALSE]
  n_rows <- nrow(block)
  n_cols <- length(cols)
  
  long_df <- data.frame(
    row_idx = rep(seq_len(n_rows), times = n_cols),
    col_idx = rep(seq_len(n_cols), each = n_rows),
    residue = as.vector(block),
    stringsAsFactors = FALSE
  )
  long_df$group    <- classify_clustal(long_df$residue)
  long_df$seq_name <- factor(seq_names[long_df$row_idx], levels = rev(seq_names))
  
  row_label_df <- data.frame(
    seq_name  = factor(seq_names, levels = rev(seq_names)),
    left_num  = cum_nongap[, cols[1]],
    right_num = cum_nongap[, cols[n_cols]]
  )
  
  col_cons <- apply(block, 2, function(cc) {
    cc <- cc[!cc %in% NON_RESIDUE]
    if (length(cc) == 0) return(0)
    max(table(cc)) / length(cc)
  })
  col_consensus <- apply(block, 2, function(cc) {
    cc <- cc[!cc %in% NON_RESIDUE]
    if (length(cc) == 0) return("-")
    names(sort(table(cc), decreasing = TRUE))[1]
  })
  
  cons_df <- data.frame(col_idx = seq_len(n_cols), score = col_cons * 100,
                        letter = col_consensus)
  cons_df$group <- classify_clustal(cons_df$letter)
  
  x_lims <- c(-3, n_cols + 4)
  
  p_block <- ggplot(long_df, aes(x = col_idx, y = seq_name)) +
    geom_tile(aes(fill = group), color = "white", linewidth = 0.15) +
    geom_text(aes(label = residue), size = ALIGN_LETTER_SIZE, fontface = "bold") +
    geom_text(data = row_label_df, aes(x = -0.7, y = seq_name, label = left_num),
              inherit.aes = FALSE, hjust = 1, size = ALIGN_LETTER_SIZE * 0.85) +
    geom_text(data = row_label_df, aes(x = n_cols + 1.7, y = seq_name, label = right_num),
              inherit.aes = FALSE, hjust = 0, size = ALIGN_LETTER_SIZE * 0.85) +
    scale_fill_manual(values = CLUSTAL_COLORS, guide = "none") +
    scale_x_continuous(limits = x_lims, expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_blank(),
          axis.text.y = element_text(size = 6),
          panel.grid  = element_blank(),
          plot.margin = margin(4, 6, 0, 2))
  
  p_cons_bar <- ggplot(cons_df, aes(x = col_idx, y = score)) +
    geom_col(fill = "#DAA520", width = 0.9) +
    scale_x_continuous(limits = x_lims, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 100)) +
    labs(x = NULL, y = "Cons.\n(%)") +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_blank(),
          axis.title.y = element_text(size = 7),
          panel.grid = element_blank(),
          plot.margin = margin(0, 6, 0, 2))
  
  p_consensus <- ggplot(cons_df, aes(x = col_idx, y = 1)) +
    geom_tile(aes(fill = group), color = "white", linewidth = 0.15) +
    geom_text(aes(label = letter), size = ALIGN_LETTER_SIZE, fontface = "bold") +
    scale_fill_manual(values = CLUSTAL_COLORS, guide = "none") +
    scale_x_continuous(limits = x_lims, expand = c(0, 0)) +
    labs(x = paste0(loop_row$name, "  (KPPR1 aa ", loop_row$start, "-", loop_row$end,
                    ",  mean identity ", loop_row$mean_identity, "%)"),
         y = "Consensus") +
    theme_minimal(base_size = 8) +
    theme(axis.text = element_blank(),
          axis.title.x = element_text(face = "bold", size = 9),
          axis.title.y = element_text(size = 7),
          panel.grid = element_blank(),
          plot.margin = margin(0, 6, 4, 2))
  
  (p_block / p_cons_bar / p_consensus) +
    plot_layout(heights = c(n_rows, 4, 1.2))
}

page_height <- max(ALIGN_MIN_HEIGHT, ALIGN_ROW_HEIGHT * n_seq + 2)

pdf(OUT_ALIGN_PDF, width = ALIGN_PAGE_WIDTH, height = page_height, onefile = TRUE)
for (i in seq_len(nrow(loop_df))) print(make_loop_page(loop_df[i, ]))
dev.off()

cat("\nSaved:", OUT_ALIGN_PDF, "(", nrow(loop_df), "pages, one per loop )\n")
