# Primary and key secondary tests of paper 3, fixed 2026-12-23 before any RNA read of the 24 species was counted.
# Usage: Rscript primary_model.R classified.csv lineages.csv
#   classified.csv: one row per CLASSIFIED candidate exon (<= 51 nt); columns species, exon_nt, class
#                   (class: error, alternative, low). Undetermined and no-RNA exons are left out.
#   lineages.csv  : columns species, kingdom (plant/animal), lineage
library(lme4)
a <- commandArgs(TRUE); x <- merge(read.csv(a[1]), read.csv(a[2]), by = "species")
x$err <- as.integer(x$class == "error"); x$plant <- ifelse(x$kingdom == "plant", .5, -.5); x$short <- ifelse(x$exon_nt <= 30, .5, -.5)
fit <- function(f, d) {  # first optimiser that converges; a variance estimated as zero is accepted
  for (o in c("bobyqa", "nlminbwrap", "Nelder_Mead")) {
    m <- tryCatch(do.call(glmer, list(f, d, binomial, control = glmerControl(optimizer = o, optCtrl = if (o == "nlminbwrap") list() else list(maxfun = 1e5)))), error = function(e) NULL)
    if (!is.null(m) && m@optinfo$conv$opt == 0 && !any(grepl("failed to converge", m@optinfo$conv$lme4$messages))) return(list(m = m, how = o))
  }
  if (!requireNamespace("blme", quietly = TRUE)) stop("no optimiser converged; install blme for the penalised model")
  list(m = blme::bglmer(f, d, binomial), how = "blme::bglmer")
}
test <- function(m, term, df) { b <- coef(summary(m))[term, 1:2]; t <- b[[1]] / b[[2]]
  c(log_odds = b[[1]], OR = exp(b[[1]]), OR_lo = exp(b[[1]] - qt(.975, df) * b[[2]]), OR_hi = exp(b[[1]] + qt(.975, df) * b[[2]]), t = t, df = df, p = 2 * pt(-abs(t), df)) }
pp <- function(m) { b <- fixef(m); 100 * unname(plogis(b[1] + b[2] / 2) - plogis(b[1] - b[2] / 2)) }
# per species: counts and Wilson interval
for (s in split(x, x$species)) { ci <- 100 * suppressWarnings(prop.test(sum(s$err), nrow(s), correct = FALSE))$conf.int
  cat(sprintf("%-30s %s %3d/%3d %5.1f%% (%.1f-%.1f)\n", s$species[1], s$kingdom[1], sum(s$err), nrow(s), 100 * mean(s$err), ci[1], ci[2])) }
# primary
g <- aggregate(cbind(err, n = 1) ~ species + lineage + plant, x, sum)
p <- fit(cbind(err, n - err) ~ plant + (1 | lineage) + (1 | species), g)
cat("\nPRIMARY (", p$how, ")\n"); print(VarCorr(p$m)); print(test(p$m, "plant", length(unique(g$lineage)) - 2))
set.seed(20261223); b <- suppressMessages(suppressWarnings(bootMer(p$m, pp, nsim = 2000)))
cat("difference, percentage points:", round(pp(p$m), 1), " 95% bootstrap interval:", round(quantile(b$t, c(.025, .975), na.rm = TRUE), 1), "\n")
# key secondary: kingdom x length
h <- aggregate(cbind(err, n = 1) ~ species + lineage + plant + short, x, sum)
k <- fit(cbind(err, n - err) ~ plant * short + (1 | lineage) + (1 | species) + (0 + short | species), h)
cat("\nKEY SECONDARY (", k$how, ")\n"); print(test(k$m, "plant:short", length(unique(h$species)) - 2))
