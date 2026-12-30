# Phylogenetic logistic regression (phyloglm, logistic_MPLE; Smith & Brown 2018 ALLMB) of untoothed margin on MAT: woody dicots, trees, herbs.
.libPaths(c("~/tmp/flopo-trait-vision/Rlib", .libPaths()))
suppressMessages({library(ape); library(phylolm)})
d <- read.delim("data/phylo_input.tsv", stringsAsFactors = FALSE, quote = "")
tree <- read.tree("/mnt/data2/leechuck/flopoontology/local-corpora/trait-vision/applications/phylo/v0.1/ALLMB.tre")
out <- NULL
for (g in c("woody", "tree", "herb")) {
  x <- d[d[[g]] == 1 & d$tip %in% tree$tip.label & !duplicated(d$tip), ]; rownames(x) <- x$tip
  tr <- keep.tip(tree, x$tip); x <- x[tr$tip.label, ]
  m0 <- glm(y ~ mat, data = x, family = binomial); s0 <- summary(m0)$coefficients
  m <- tryCatch(phyloglm(y ~ mat, data = x, phy = tr, method = "logistic_MPLE", btol = 30, boot = 0), error = function(e) NULL)
  r <- data.frame(group = g, n = nrow(x), share_untoothed = mean(x$y), glm_logodds_per_C = s0[2, 1], glm_se = s0[2, 2])
  if (!is.null(m)) { s <- summary(m)$coefficients; r$phylo_logodds_per_C <- s[2, 1]; r$phylo_se <- s[2, 2]; r$phylo_p <- s[2, 4]; r$alpha <- m$alpha } 
  out <- rbind(out, r); print(r)
}
write.table(out, "out/H3_phyloglm.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
