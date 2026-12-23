
library(data.table)

# ---- 1. Settings -------------------------------------

fst_file  <- "nov28_2000_mergedsampsfst.csv"  #unmerged FST file
cmh_file  <- "CMH_final_candidates.csv"         # the final list from the CMH script
gene_file <- "dmel-all-r6.67.gtf"   # gene annotation (.gff, .gff3 or .gtf) to name the genes.

prefix <- "merged_treatments"
anc <- 1     # ancestors a1-a4
sel <- 2     # selection s1-s4
ctl <- 3    # controls   c1-c4

fst_top  <- 0.05  # "high" = top 10% of windows. Smaller number = stricter.
min_snps <- 2     # ignore windows with fewer SNPs than this (too few to
# trust). The window's SNP count is in the file.
# ---- 2. Read the FST file ---------------------------------------------------

if (!file.exists(fst_file)) stop("Cannot find ", fst_file, ". Set fst_file at the top.")
w <- fread(fst_file, na.strings = c("NA", "nan", "-nan", "NaN"))
cat("Windows in the file:", nrow(w), "\n")

# Column names look like  merged_treatments.1:merged_treatments.2.fst
# (smaller sample number first). Fetch one value type for a pair of samples.
get_pair <- function(i, j, what) {
  col <- sprintf("%s.%d:%s.%d.%s", prefix, min(i, j), prefix, max(i, j), what)
  if (!col %in% names(w))
    stop("Cannot find column ", col, ". Check 'prefix' and the sample numbers. ",
         "Some column names: ", paste(head(names(w), 12), collapse = " | "))
  as.numeric(w[[col]])
}

fst.as <- get_pair(anc, sel, "fst")   # A) ancestor vs selection
fst.ac <- get_pair(anc, ctl, "fst")   # B) ancestor vs control
fst.cs <- get_pair(ctl, sel, "fst")   # C) control vs selection

# How many SNPs each window has, in the least-covered of the 3 comparisons
n.snps <- pmin(get_pair(anc, sel, "passed"),
               get_pair(anc, ctl, "passed"),
               get_pair(ctl, sel, "passed"))

# Keep windows with enough SNPs and an FST value in all 3 comparisons
keep <- complete.cases(fst.as, fst.ac, fst.cs) & !is.na(n.snps) & n.snps >= min_snps
cat("Windows used (enough SNPs, no missing values):", sum(keep), "\n")

fst.as <- fst.as[keep]
fst.ac <- fst.ac[keep]
fst.cs <- fst.cs[keep]

# ---- 3. Which windows are high -------------------------------------------
# The FST value that marks the top fst_top of windows, for each comparison
cut.as <- quantile(fst.as, 1 - fst_top)
cut.ac <- quantile(fst.ac, 1 - fst_top)
cut.cs <- quantile(fst.cs, 1 - fst_top)

cat("\nA window is 'high' if its FST is at least:\n")
cat("  A) ancestor vs selection:", round(cut.as, 4), "\n")
cat("  B) ancestor vs control:  ", round(cut.ac, 4), "\n")
cat("  C) control vs selection: ", round(cut.cs, 4), "\n")

windows <- data.table(
  chr    = as.character(w$chrom[keep]),
  start  = as.integer(w$start[keep]),
  end    = as.integer(w$end[keep]),
  n_snps = n.snps[keep],
  fst_ancestor_vs_selection  = fst.as,
  fst_ancestor_vs_control    = fst.ac,
  fst_control_vs_selection   = fst.cs,
  high_ancestor_vs_selection = fst.as >= cut.as,
  high_ancestor_vs_control   = fst.ac >= cut.ac,
  high_control_vs_selection  = fst.cs >= cut.cs)

cat("\nWindows that are high (top", 100 * fst_top, "%):\n")
cat("  A) ancestor vs selection:", sum(windows$high_ancestor_vs_selection), "\n")
cat("  B) ancestor vs control:  ", sum(windows$high_ancestor_vs_control), "\n")
cat("  C) control vs selection: ", sum(windows$high_control_vs_selection), "\n")

# ---- 4. The final FST windows -----------------------------------------------


windows[, fst_final := high_ancestor_vs_selection & high_control_vs_selection &
          !high_ancestor_vs_control]
cat("\nFINAL FST windows (high in A and C, not high in B):", sum(windows$fst_final), "\n")

# ---- 5. Which windows contain a CMH SNP -------------------------------------

if (!file.exists(cmh_file)) stop("Cannot find ", cmh_file, ". Set cmh_file at the top.")
cmh <- fread(cmh_file)
setnames(cmh, c("chromosome", "position"), c("chr", "pos"))
cmh[, chr := as.character(chr)]
cmh[, `:=`(start = as.integer(pos), end = as.integer(pos))]

setkey(windows, chr, start, end)
hits <- foverlaps(cmh, windows, by.x = c("chr", "start", "end"), nomatch = NULL)
n.cmh <- hits[, .(n_cmh_snps = .N), by = .(chr, start, end)]
windows[n.cmh, n_cmh_snps := i.n_cmh_snps, on = c("chr", "start", "end")]
windows[is.na(n_cmh_snps), n_cmh_snps := 0L]

has.cmh <- windows$n_cmh_snps > 0
cat("CMH SNPs in the list:", nrow(cmh), "\n")
cat("Windows containing at least one CMH SNP:", sum(has.cmh), "\n")
if (sum(has.cmh) == 0)
  stop("No CMH SNP fell inside any window. Check that chromosome names match ",
       "(for example '2L' vs 'chr2L').")

# ---- 6. Do the CMH windows stand out on FST ---------------------------------

# This checks whether the two methods agree at all. If CMH windows have higher
# FST than other windows, they do. If they look just like everyone else, FST is
# not picking out the same places.

cmp <- list(`ancestor vs selection` = c("fst_ancestor_vs_selection", "high_ancestor_vs_selection"),
            `control vs selection`  = c("fst_control_vs_selection",  "high_control_vs_selection"),
            `ancestor vs control`   = c("fst_ancestor_vs_control",   "high_ancestor_vs_control"))

cat("\nTypical FST (the middle value) in windows with a CMH SNP vs all other windows:\n")
print(rbindlist(lapply(names(cmp), function(nm) {
  x <- windows[[cmp[[nm]][1]]]
  data.table(comparison = nm,
             windows_with_CMH_SNP = round(median(x[has.cmh]), 4),
             other_windows        = round(median(x[!has.cmh]), 4),
             p_value = format.pval(wilcox.test(x[has.cmh], x[!has.cmh])$p.value, digits = 2))
})))

cat("\n% of windows that are high:\n")
print(rbindlist(lapply(names(cmp), function(nm) {
  h <- windows[[cmp[[nm]][2]]]
  data.table(comparison = nm,
             windows_with_CMH_SNP = round(100 * mean(h[has.cmh]), 1),
             other_windows        = round(100 * mean(h[!has.cmh]), 1))
})))
cat("(By chance alone, about", 100 * fst_top, "% of any group of windows would be high.)\n")

# ---- 7. Overlap: FST final windows that contain a CMH SNP -------------------

overlap <- windows[fst_final == TRUE & n_cmh_snps > 0]
cat("\nFINAL FST windows:                       ", sum(windows$fst_final), "\n")
cat("...of those, containing a CMH SNP (BOTH): ", nrow(overlap), "\n")

save_win <- function(dt, file) {
  out <- copy(dt)
  setnames(out, "chr", "chromosome")
  fwrite(out, file)
}

save_win(windows[fst_final == TRUE], "FSTmerged_final_windows.csv")
save_win(overlap, "CMH_and_FSTmerged_overlap_windows.csv")

# Same windows as a BED file (a list of regions; BED starts counting from 0)
fwrite(overlap[, .(chr, start = start - 1L, end)],
       "CMH_and_FSTmerged_overlap_windows.bed", sep = "\t", col.names = FALSE)

# ---- 8. From windows to genes -----------------------------------------------

# A gene is a stretch of DNA with a start and end. A window "hits" a gene if
# the two stretches overlap. (A 2,000-letter window can touch part of a gene,
# so the CMH SNP inside the window is not always inside the gene itself.)

# Reads gene start/end positions from a GFF/GFF3 or GTF file.
# (The two formats write the gene's name differently; this handles both.)
read_genes <- function(path) {
  # Read the file in chunks and keep only the gene rows, so a huge file (for
  # example one that ends with the whole genome's DNA sequence) never has to
  # fit in memory. Odd characters in the file are skipped.
  con <- file(path, open = "r")
  on.exit(close(con))
  gene.lines <- character(0)
  labels <- character(0)
  repeat {
    chunk <- readLines(con, n = 500000, skipNul = TRUE, warn = FALSE)
    if (length(chunk) == 0) break
    fasta <- which(startsWith(chunk, "##FASTA"))   # GFF3: the DNA sequence starts here
    if (length(fasta)) chunk <- chunk[seq_len(fasta[1] - 1)]
    chunk <- chunk[!startsWith(chunk, "#")]
    chunk <- chunk[grepl("^[^\t]+\t[^\t]+\t[^\t]+\t", chunk)]   # real table rows only
    type  <- sub("^[^\t]+\t[^\t]+\t([^\t]+).*$", "\\1", chunk)
    labels <- head(unique(c(labels, type)), 20)
    gene.lines <- c(gene.lines, chunk[type == "gene"])
    if (length(fasta)) break                       # nothing useful after the DNA starts
  }
  if (length(gene.lines) == 0)
    stop("No rows labelled 'gene' in ", path, ". This may not be a gene annotation ",
         "(repeat-annotation files, for example, contain no genes). ",
         "Labels found in column 3: ", paste(head(labels, 10), collapse = ", "))
  x <- fread(text = paste0(paste(gene.lines, collapse = "\n"), "\n"),
             sep = "\t", header = FALSE, quote = "", fill = TRUE)
  
  # Pull one named item out of the last column, whichever format it is in:
  #   GTF:  gene_id "FBgn001";      GFF:  ID=FBgn001;
  pick <- function(key) {
    p.gtf <- paste0('(?:^|[; ])', key, ' "([^"]+)"')
    p.gff <- paste0('(?:^|;)', key, '=([^;]+)')
    out <- rep(NA_character_, nrow(x))
    h <- grepl(p.gtf, x$V9, perl = TRUE)
    out[h] <- sub(paste0(".*", p.gtf, ".*"), "\\1", x$V9[h], perl = TRUE)
    h <- grepl(p.gff, x$V9, perl = TRUE)
    out[h] <- sub(paste0(".*", p.gff, ".*"), "\\1", x$V9[h], perl = TRUE)
    out
  }
  
  data.table(chr         = as.character(x$V1),
             start       = as.integer(x$V4),
             end         = as.integer(x$V5),
             gene_id     = fcoalesce(pick("gene_id"), pick("ID")),
             gene_symbol = fcoalesce(pick("gene_symbol"), pick("Name"), pick("gene")))
}

if (!is.null(gene_file) && file.exists(gene_file)) {
  genes <- read_genes(gene_file)
  setkey(genes, chr, start, end)
  
  ow <- copy(overlap)
  setkey(ow, chr, start, end)
  win.genes <- foverlaps(ow, genes, by.x = c("chr", "start", "end"), nomatch = NULL)
  
  gene.list <- win.genes[, .(n_windows = .N,
                             n_cmh_snps_in_those_windows = sum(n_cmh_snps),
                             gene_start = min(start), gene_end = max(end)),
                         by = .(chromosome = chr, gene_id, gene_symbol)]
  
  cat("\nGenes touched by a final window:", nrow(gene.list), "\n")
  fwrite(gene.list, "CMH_and_FSTmerged_genes.csv")
} else {
  cat("\nNo gene annotation given (gene_file): stopping at windows.\n")
}
