# "Allele frequency" = what fraction of the copies in a group carry one version.
#   Example: 20% G at this position.

# The groups:
#   a1-a4 = ancestors (the starting point, generation 0)
#   s1-s4 = selection lines after 25 generations
#   c1-c4 = control lines after 25 generations (no selection applied)
#   The 4 copies of each are "replicates": the same experiment done 4 times.
#
# THE QUESTION
# At which positions did the allele frequency change more than luck explains,
# in the same direction across replicates?
#
# Frequencies wobble by luck for two reasons:
#   1. Drift: only some flies become parents, so by chance one version gets
#      passed on more often. Smaller populations wobble more.
#   2. Sampling: you only caught some flies and only read some of their DNA.
#
# THE COMPARISONS
#   A) Ancestor vs SELECTION: what changed in the selected lines?
#      Could be selection, but also adapting to lab life, or luck.
#   B) Ancestor vs CONTROL: what changed without your selection?
#      A picture of lab adaptation and luck.
#   C) In A but not B ("selection only"): your best candidates.
#   D) In both A and B ("shared"): changed either way, so probably not
#      specific to your selection (for example, lab adaptation).
#   E) In B but not A ("control only"): changed in controls only.
#   F) Ancestor vs selection, IGNORING drift: same data as A, but pretending
#      drift doesn't exist. Only a side check. Expect more hits, many of which
#      could be luck.

library(data.table)
library(poolSeq)
library(ACER)

# ---- 1. Read the data -------------------------------------------------------

sample_names <- c(paste0("a", 1:4), paste0("s", 1:4), paste0("c", 1:4))
gen  <- c(rep(0, 4), rep(25, 8))   # generation of each sample
reps <- 1:12                       # a unique ID for each sample

# "biallelic" = keep positions with exactly two versions
# "minor"     = track the rarer of the two
sync <- read.sync("nov9_filtered.sync",
                  gen = gen, repl = reps,
                  polarization = "minor",
                  keepOnlyBiallelic = TRUE)

# Where each SNP is: chromosome and position along it
loc <- as.data.table(sync@alleles)[, 1:2] #location
setnames(loc, c("chr", "pos"))

# Two tables: one row per SNP, one column per sample
af.all  <- sapply(seq_along(sample_names),
                  function(i) as.numeric(af(sync, repl = reps[i], gen = gen[i])))
cov.all <- sapply(seq_along(sample_names),
                  function(i) as.numeric(poolSeq::coverage(sync, repl = reps[i], gen = gen[i])))
colnames(af.all) <- colnames(cov.all) <- sample_names

# ---- 2. Set up datasets ---------------------------------------------

# Ancestors plus one treatment; drop positions with missing data
build_set <- function(trt) {
  cols <- c(paste0("a", 1:4), paste0(trt, 1:4))
  freq <- af.all[, cols]
  cov  <- cov.all[, cols]
  cov[cov == 0] <- NA
  keep <- complete.cases(freq) & complete.cases(cov)
  cat(trt, ": ", sum(keep), "of", length(keep), "sites kept\n")
  list(freq = freq[keep, ], cov = cov[keep, ], loc = loc[keep])
}

cont <- build_set("c")
sel  <- build_set("s")

# ---- 3. How much drift should we expect ------------------------------------

# Ne ("effective population size") = roughly how many flies' worth of parents
# the population behaves like. Small Ne = lots of random wobble.
# It is estimated from how much frequencies moved across all SNPs.

pool_anc <- 750   # flies in each ancestral pool
pool_trt <- 150   # flies in each generation-25 pool
t_gen    <- 25

estimate_ne_set <- function(set, t = t_gen) {
  sapply(1:4, function(i) {
    f  <- set$freq[, c(i, 4 + i)]   # ancestor i and its descendant i
    cv <- set$cov[,  c(i, 4 + i)]
    
    checkd <- checkSNP(p0   = f[, 1, drop = FALSE],
                       pt   = f[, 2, drop = FALSE],
                       cov0 = cv[, 1, drop = FALSE],
                       covt = cv[, 2, drop = FALSE])
    idx <- which(checkd == TRUE)
    
    estimateNe(p0 = f[idx, 1], pt = f[idx, 2],
               cov0 = cv[idx, 1], covt = cv[idx, 2],
               t = t, method = "P.planII",
               poolSize = c(pool_anc, pool_trt))
  })
}

control.ne <- as.integer(estimate_ne_set(cont))
selection.ne <- as.integer(estimate_ne_set(sel))

#should be pos
print(control.ne)
print(selection.ne)

# ---- 4. The statistical test ------------------------------------------------

# adapted CMH test gives each SNP a p-value

repl_id <- 1:4
ps      <- c(rep(pool_anc, 4), rep(pool_trt, 4))   # pool size per column

run_cmh <- function(set, ne, generations) {
  adapted.cmh.test(freq = set$freq, coverage = set$cov,
                   Ne = ne, gen = generations,
                   repl = repl_id, poolSize = ps,
                   order = 1,     # columns: all ancestors, then all descendants
                   RetVal = 0)    # return p-values
}

c.pval       <- run_cmh(cont, control.ne,   c(0, t_gen))   # comparison B
sel.pval     <- run_cmh(sel,  selection.ne, c(0, t_gen))   # comparison A
nodrift.pval <- run_cmh(sel,  selection.ne, c(0, 0))       # F: Ne is ignored

# ---- 5. Correct for testing a huge number of positions ----------------------

# Test enough SNPs and some look special by pure chance.
# FDR correction --> stricter.

make_table <- function(set, p) data.table(set$loc, padj = p.adjust(p, "fdr"))

sel.sites     <- make_table(sel,  sel.pval)[padj < 0.05]
cont.sites    <- make_table(cont, c.pval)[padj < 0.05]
nodrift.sites <- make_table(sel,  nodrift.pval)[padj < 0.05]

# ---- 6. Compare the lists (match on chromosome AND position) ----------------

keys <- c("chr", "pos")

# C: on the selection list but not the control list
sel.only <- sel.sites[!cont.sites, on = keys]

# D: on both lists. Columns: chr, pos, padj.sel, padj.cont
shared <- merge(sel.sites, cont.sites, by = keys, suffixes = c(".sel", ".cont"))

# E: on the control list but not the selection list
cont.only <- cont.sites[!sel.sites, on = keys]

cat("A) Significant in selection:      ", nrow(sel.sites), "\n")
cat("B) Significant in control:        ", nrow(cont.sites), "\n")
cat("C) Selection only:                ", nrow(sel.only), "\n")
cat("D) Shared:                        ", nrow(shared), "\n")
cat("E) Control only:                  ", nrow(cont.only), "\n")
cat("F) Selection, drift ignored:      ", nrow(nodrift.sites), "\n")

# ---- 7. Save ----------------------------------------------------------------

write.csv(setnames(copy(sel.only),
                   c("chr", "pos", "padj"),
                   c("chromosome", "position", "adj_p_ancestor_vs_selection")),
          "CMH_selection_only.csv", row.names = FALSE)
write.csv(setnames(copy(shared),
                   c("chr", "pos", "padj.sel", "padj.cont"),
                   c("chromosome", "position", "adj_p_ancestor_vs_selection", "adj_p_ancestor_vs_control")),
          "CMH_shared.csv", row.names = FALSE)
write.csv(setnames(copy(cont.only),
                   c("chr", "pos", "padj"),
                   c("chromosome", "position", "adj_p_ancestor_vs_control")),
          "CMH_control_only.csv", row.names = FALSE)

# ---- 8. Final candidate list ------------------------------------------------

# Control vs selection at generation 25 (no drift correction)
cols <- c(paste0("c", 1:4), paste0("s", 1:4))
keep <- complete.cases(af.all[, cols]) & rowSums(cov.all[, cols] == 0) == 0

svc.pval <- adapted.cmh.test(freq = af.all[keep, cols],
                             coverage = cov.all[keep, cols],
                             gen = c(0, 0),
                             repl = repl_id,
                             poolSize = rep(pool_trt, 8),
                             order = 1, RetVal = 0)

svc <- data.table(loc[keep], padj = p.adjust(svc.pval, "fdr"))
svc.sites <- svc[padj < 0.05]

# Steps 1 + 2: significant in BOTH comparisons against selection
both <- merge(sel.sites, svc.sites, by = keys, suffixes = c(".anc", ".ctrl"))

# Step 3: all 4 replicates agree. TRUE where selection is higher than both
# ancestor and control in every replicate, or lower than both in every one
diff.anc  <- af.all[, paste0("s", 1:4)] - af.all[, paste0("a", 1:4)]
diff.ctrl <- af.all[, paste0("s", 1:4)] - af.all[, paste0("c", 1:4)]
d <- cbind(diff.anc, diff.ctrl)
consistent <- which(rowSums(d > 0) == 8 | rowSums(d < 0) == 8)

both.consistent <- both[loc[consistent], on = keys, nomatch = NULL]

# Step 4: must have been tested in ancestor vs control, and not significant
tested <- both.consistent[cont$loc, on = keys, nomatch = NULL]
final  <- tested[!cont.sites, on = keys]

cat("Significant in both comparisons:  ", nrow(both), "\n")
cat("...and all replicates agree:      ", nrow(both.consistent), "\n")
cat("...and after domestication filter:", nrow(final), "\n")

write.csv(setnames(copy(final),
                   c("chr", "pos", "padj.anc", "padj.ctrl"),
                   c("chromosome", "position", "adj_p_ancestor_vs_selection", "adj_p_control_vs_selection")),
          "CMH_final_candidates.csv", row.names = FALSE)