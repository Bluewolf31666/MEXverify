# Main model of paper 3 (error ~ plant/animal + (1|lineage) + (1|species), logit, Laplace) for the
# organ-matched analysis, whose counts are fractions. lme4::glmer rounds fractional counts inside its
# likelihood, so the same Laplace likelihood is written out here without rounding.
# usage: Rscript organ_matched_model.R <prefix>.species.csv lineages.csv [kind, default candidate]
frac_fit <- function(y, n, plant, lineage, species, df = length(unique(lineage)) - 2) {
  X <- cbind(1, plant); Z1 <- model.matrix(~0 + factor(lineage)); Z2 <- model.matrix(~0 + factor(species)); q1 <- ncol(Z1); q2 <- ncol(Z2)
  dev <- function(par, u0 = rep(0, q1 + q2)) {          # -2 log Laplace likelihood; par = sd lineage, sd species, beta
    Z <- cbind(par[1] * Z1, par[2] * Z2); fx <- drop(X %*% par[3:4]); u <- u0
    pen <- function(u) { e <- fx + drop(Z %*% u); -2 * sum(y * plogis(e, log.p = TRUE) + (n - y) * plogis(-e, log.p = TRUE)) + sum(u^2) }
    old <- pen(u)
    for (i in 1:200) {
      e <- fx + drop(Z %*% u); p <- plogis(e); H <- crossprod(Z, n * p * (1 - p) * Z) + diag(q1 + q2)
      st <- solve(H, drop(crossprod(Z, y - n * p)) - u); a <- 1
      repeat { new <- pen(u + a * st); if (new <= old + 1e-12 || a < 1e-8) break; a <- a / 2 }
      u <- u + a * st; if (abs(old - new) < 1e-11) break; old <- new
    }
    e <- fx + drop(Z %*% u); p <- plogis(e); H <- crossprod(Z, n * p * (1 - p) * Z) + diag(q1 + q2)
    pen(u) + as.numeric(determinant(H)$modulus)
  }
  st <- c(qlogis((sum(y) + .5) / (sum(n) + 1)), 0); best <- NULL; ob <- c()
  for (s in list(c(.5, .5), c(.1, 1), c(1, .1))) {
    o <- nlminb(c(s, st), dev, lower = c(0, 0, -15, -15), upper = c(10, 10, 15, 15), control = list(iter.max = 500, eval.max = 2000, rel.tol = 1e-12))
    ob <- c(ob, o$objective); if (is.null(best) || o$objective < best$objective - 1e-9) best <- o
  }
  h <- optimHess(best$par, dev, control = list(ndeps = rep(1e-3, 4))); V <- tryCatch(2 * solve(h), error = function(e) NULL)
  if (is.null(V) || any(diag(V)[3:4] <= 0)) V <- rbind(matrix(NA, 2, 4), cbind(matrix(NA, 2, 2), 2 * solve(h[3:4, 3:4])))
  b <- best$par[3:4]; se <- sqrt(V[4, 4]); q <- qt(.975, df)
  pr <- plogis(b[1] + c(.5, -.5) * b[2]); g <- pr * (1 - pr); G <- c(g[1] - g[2], .5 * sum(g)); gap <- pr[1] - pr[2]; gse <- sqrt(drop(t(G) %*% V[3:4, 3:4] %*% G))  # delta method
  c(log_odds = b[2], se = se, OR = exp(b[2]), OR_lo = exp(b[2] - q * se), OR_hi = exp(b[2] + q * se), df = df, p = 2 * pt(-abs(b[2] / se), df),
    gap_pp = 100 * gap, gap_lo = 100 * (gap - q * gse), gap_hi = 100 * (gap + q * gse), sd_lineage = best$par[1], sd_species = best$par[2], starts_agree = as.numeric(sum(ob - min(ob) < 1e-4) >= 2))
}


if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); kind <- if (length(a) > 2) a[3] else "candidate"
  x <- merge(subset(read.csv(a[1]), kind == get("kind", globalenv())), read.csv(a[2]), by = "species"); stopifnot(nrow(x) == 24)
  r <- sapply(c("full", "design4", "design3_no_whole_body", "exon3"), function(m) {
    y <- x[[paste0(m, "_error")]]; n <- x[[paste0(m, "_classified")]]; k <- n > 0
    c(species = sum(k), frac_fit(y[k], n[k], ifelse(x$kingdom[k] == "plant", .5, -.5), x$lineage[k], x$species[k])) })
  r <- rbind(r, retained = r["gap_pp", ] / r["gap_pp", "full"]); print(round(r, 4))
  write.csv(r, sub("species.csv$", "model.csv", a[1]))
  # Species bootstrap (species drawn again within plants and within animals; the number of organ combinations never enters)
  B <- as.integer(Sys.getenv("NBOOT", "2000")); RNGkind("L'Ecuyer-CMRG"); set.seed(20261223)
  one <- function(i) { z <- do.call(rbind, lapply(split(x, x$kingdom), function(d) d[sample(nrow(d), replace = TRUE), ]))
    f <- function(m) { y <- z[[paste0(m, "_error")]]; n <- z[[paste0(m, "_classified")]]; k <- n > 0
      tryCatch(suppressWarnings(frac_fit(y[k], n[k], ifelse(z$kingdom[k] == "plant", .5, -.5), z$lineage[k], seq_len(nrow(z))[k], df = 9))[["gap_pp"]], error = function(e) NA) }
    c(full = f("full"), design4 = f("design4")) }
  b <- do.call(rbind, parallel::mclapply(seq_len(B), one, mc.cores = max(1, parallel::detectCores() - 1)))
  q <- function(v) quantile(v, c(.025, .5, .975), na.rm = TRUE)
  o <- rbind(gap_full = q(b[, 1]), gap_M1 = q(b[, 2]), change = q(b[, 2] - b[, 1]), retained = q(b[, 2] / b[, 1])); o <- cbind(o, failed = sum(!complete.cases(b)))
  cat("\nspecies bootstrap,", B, "resamples\n"); print(round(o, 3)); write.csv(o, sub("species.csv$", "bootstrap.csv", a[1]))
}

