# Sensitivity analyses of paper 3 (statistics plan, sections 6 and 7). Same model as plan/primary_model.R.
# Usage: Rscript sensitivity.R <folder with base/psi80/psi95/reads5/reads20.csv> <lineages.csv> <output folder>
suppressMessages({library(lme4); library(parallel)})
a <- commandArgs(TRUE); IN <- a[1]; lin <- read.csv(a[2]); OUT <- a[3]
get <- function(n) { x <- merge(read.csv(file.path(IN, paste0(n, ".csv"))), lin[, 1:3], by = "species")
  x$err <- as.integer(x$class == "error"); x$plant <- ifelse(x$kingdom == "plant", .5, -.5); x }
fit <- function(f, d) { for (o in c("bobyqa", "nlminbwrap", "Nelder_Mead")) {
    m <- tryCatch(do.call(glmer, list(f, d, binomial, control = glmerControl(optimizer = o, optCtrl = if (o == "nlminbwrap") list() else list(maxfun = 1e5)))), error = function(e) NULL)
    if (!is.null(m) && m@optinfo$conv$opt == 0 && !any(grepl("failed to converge", m@optinfo$conv$lme4$messages))) return(m) }
  stop("no optimiser converged") }
pp <- function(m) { b <- fixef(m); 100 * unname(plogis(b[1] + b[2] / 2) - plogis(b[1] - b[2] / 2)) }
run <- function(name, x, cov = NULL, nsim = 2000) {
  if (is.null(cov)) { d <- aggregate(cbind(err, n = 1) ~ species + lineage + plant, x, sum); f <- cbind(err, n - err) ~ plant + (1 | lineage) + (1 | species)
  } else { x$z <- (cov - mean(cov)) / sd(cov); d <- aggregate(cbind(err, n = 1) ~ species + lineage + plant + z, x, sum); f <- cbind(err, n - err) ~ plant + z + (1 | lineage) + (1 | species) }
  m <- suppressMessages(fit(f, d)); df <- length(unique(x$lineage)) - 2; s <- coef(summary(m)); b <- s["plant", 1]; se <- s["plant", 2]; q <- qt(.975, df)
  ci <- c(NA, NA); if (nsim > 0) { set.seed(20261223); bt <- suppressMessages(suppressWarnings(bootMer(m, pp, nsim = nsim))); ci <- quantile(bt$t, c(.025, .975), na.rm = TRUE) }
  P <- x$plant > 0
  data.frame(analysis = name, plant_err = sum(x$err[P]), plant_n = sum(P), animal_err = sum(x$err[!P]), animal_n = sum(!P), species = length(unique(x$species)), df = df,
    log_odds = b, se = se, OR = exp(b), OR_lo = exp(b - q * se), OR_hi = exp(b + q * se), p = 2 * pt(-abs(b / se), df), diff_pp = pp(m), diff_lo = ci[[1]], diff_hi = ci[[2]],
    cov_logodds_per_sd = if (is.null(cov)) NA else s["z", 1], cov_se = if (is.null(cov)) NA else s["z", 2], cov_sd = if (is.null(cov)) NA else sd(cov), singular = isSingular(m)) }
B <- get("base"); four <- c("Zingiber officinale", "Papaver somniferum", "Raphanus sativus", "Vitis vinifera"); no <- function(s) B[!B$species %in% s, ]
L10 <- B; L10$lineage[L10$species %in% c("Papaver somniferum", "Amborella trichopoda")] <- "early-diverging"
jobs <- list(
  primary = list(B), lt10_candidates_out = list(no(c("Juglans regia", "Glycine max", "Cucumis sativus"))), high_loss_4_out = list(no(four)), soybean_grape_out = list(no(c("Glycine max", "Vitis vinifera"))),
  informative_ge3 = list(B[B$samples >= 3, ]), le3nt_out = list(B[B$exon_nt > 3, ]), psi80 = list(get("psi80")), psi95 = list(get("psi95")), reads5 = list(get("reads5")), reads20 = list(get("reads20")), lineages10 = list(L10),
  cov_organs = list(B, B$organs), cov_community_year = list(B, B$cyear), cov_year_gap = list(B, log2(1 + B$gap)), cov_intron = list(B, log10(B$intron)), cov_exon_length = list(B, B$exon_nt), cov_informative_samples = list(B, B$samples))
r <- do.call(rbind, mclapply(names(jobs), function(n) run(n, jobs[[n]][[1]], if (length(jobs[[n]]) > 1) jobs[[n]][[2]]), mc.cores = 4, mc.preschedule = FALSE))
write.csv(r, file.path(OUT, "sensitivity_models.csv"), row.names = FALSE)
u <- c(lapply(sort(unique(B$species)), function(s) list(paste("species:", s), no(s))), lapply(sort(unique(B$lineage)), function(l) list(paste("lineage:", l), B[B$lineage != l, ])))
write.csv(do.call(rbind, mclapply(u, function(j) run(j[[1]], j[[2]], nsim = 0), mc.cores = 4)), file.path(OUT, "leave_one_out.csv"), row.names = FALSE)
g <- aggregate(cbind(err, n = 1) ~ species + kingdom, B, sum); g <- g[g$n >= 5, ]; g$pct <- 100 * g$err / g$n
sink(file.path(OUT, "equal_weight.txt")); print(g); print(t.test(pct ~ kingdom, g)); print(wilcox.test(pct ~ kingdom, g, conf.int = TRUE, exact = FALSE)); print(sessionInfo()); sink()
