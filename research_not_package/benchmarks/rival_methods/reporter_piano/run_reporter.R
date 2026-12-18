# Reporter features (Patil & Nielsen 2005) via Bioconductor piano::runGSA(geneSetStat = "reporter"),
# run in the reverse direction: the measured features are metabolites (their DAA p-values), and each
# candidate gene is a "set" = the measured metabolites on its reactions (MetaboCatalyst network:
# Human-GEM with currency metabolites pruned). A gene's reporter score is the background-corrected
# Stouffer Z of its metabolites' p-values; genes are ranked by the non-directional p, then by the score.
# Genes whose reactions touch no measured metabolite cannot be scored (they tie at the bottom later).
#
#   Rscript run_reporter.R        (piano installed in %TEMP%/ext/Rlib)
# Writes reporter_scores.tsv.gz: label, ensembl, p_nondir, stat (one row per scored gene and comparison).
.libPaths(c(file.path(Sys.getenv("TEMP"), "ext", "Rlib"), .libPaths()))
suppressMessages(library(piano))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
sh <- file.path(here, "..", "_shared")
units <- read.delim(file.path(sh, "units.tsv"))
gr <- read.delim(file.path(sh, "gene_reactions.tsv"))
ed <- read.delim(file.path(sh, "edges.tsv"))
gm <- unique(merge(gr, ed, by = "reaction")[, c("metabolite", "ensembl")])   # metabolite -> gene set
out <- list()
for (lab in units$label) {
  m <- read.delim(file.path(sh, "metabolites", paste0(lab, ".tsv")))
  p <- pmin(pmax(m$p, 1e-300), 1); names(p) <- as.character(m$node)
  sets <- gm[as.character(gm$metabolite) %in% names(p), ]
  sets$metabolite <- as.character(sets$metabolite)
  gsc <- loadGSC(sets, type = "data.frame")
  res <- suppressMessages(suppressWarnings(runGSA(p, geneSetStat = "reporter", signifMethod = "nullDist",
                                                  gsc = gsc, gsSizeLim = c(1, Inf), verbose = FALSE)))
  tab <- GSAsummaryTable(res)
  out[[lab]] <- data.frame(label = lab, ensembl = tab$Name, p_nondir = tab[["p (non-dir.)"]],
                           stat = tab[["Stat (non-dir.)"]])
  cat(lab, nrow(tab), "\n")
}
z <- gzfile(file.path(here, "reporter_scores.tsv.gz"), "w")
write.table(do.call(rbind, out), z, sep = "\t", quote = FALSE, row.names = FALSE); close(z)
