## =============================================================================
##  What the Invariant Model Estimates: Standardized Latent Mean Differences
##  Under Approximate Measurement Invariance (binary items, two groups)
##
##  One script runs the complete analysis:
##    theory      exact pseudo-true values of four estimators (ULS, WLSMV, MML, GMM),
##                their weights on the item-implied differences, and the
##                first-order representation
##    simulation  inference about each estimator's pseudo-true value and the
##                partition of the overidentification statistic
##    empirical   Rosenberg Self-Esteem Scale (Open Psychometrics)
##    tables and figures
##
##  Output folders (created in the working directory)
##    theory/       weights, pseudo-true values, first-order predictions,
##                  numerical checks
##    simulation/   one file per design cell, summary.csv, session_info.txt
##    empirical/    downloaded and cleaned data, estimates, item-level results
##    tables/       tables as CSV and Markdown
##    figures/      figures as PNG (300 dpi)
##
##  How to run
##    setwd("<folder containing this file>"); source("invariant_model_estimand.R")
##    or, from a terminal:  Rscript invariant_model_estimand.R > run_log.txt 2>&1
##
##  Finished stages and simulation cells are stored, so an interrupted run
##  continues where it stopped when the script is sourced again.
##
##  Sections
##    0  configuration
##    1  items, data generation, and exact population moments
##    2  model-implied probabilities and analytic gradients
##    3  model specification with equality constraints
##    4  estimators, population limits, weights, and tests
##    5  theory stage
##    6  simulation stage
##    7  empirical stage
##    8  tables
##    9  figures
##   10  main
##
##  Requires pbivnorm. Uses lavaan (least squares), mirt (MML), and ggplot2
##  (figures); missing packages are installed on first use. Parallel execution
##  uses a socket cluster and works on Windows, macOS, and Linux.
## =============================================================================

need <- function(p) { if (!requireNamespace(p, quietly = TRUE)) install.packages(p); requireNamespace(p, quietly = TRUE) }
stopifnot(need("pbivnorm")); library(pbivnorm)
HAS_LAVAAN <- need("lavaan"); HAS_MIRT <- need("mirt"); HAS_GG <- need("ggplot2")
if (HAS_GG) library(ggplot2)

## ============================ 0. Configuration ===============================
n_cores <- parallel::detectCores(); if (is.na(n_cores)) n_cores <- 2L
cfg <- list(
  clean_start = FALSE,                 # TRUE deletes the five output folders before the run
  preflight = TRUE,                    # short end-to-end test in a temporary folder before the full run
  run_theory = TRUE, run_simulation = TRUE, run_empirical = TRUE, make_outputs = TRUE,
  seed = 20261120L,
  J_grid = c(5, 10),                   # number of binary items (exact MML limits need all 2^J patterns)
  d_grid = c(0, 0.4),                  # true standardized latent mean difference in the theory stage
  dif_prop = 0.20,                     # proportion of items with DIF (rounded up)
  grid_threshold = c(0.10, 0.25, 0.50, 0.75, 1.00),   # threshold DIF: focal thresholds lowered by this amount
  grid_loading = c(0.90, 0.80, 0.70, 0.60, 0.50),     # loading DIF: focal loadings multiplied by this factor
  eps_weight = 0.02,                   # step of the central differences that give the estimator weights
  n_quad = 81L,                        # Gauss-Hermite nodes for exact population moments
  n_quad2 = 61L,                       # nodes per dimension when a second factor is present
  check_quad = 161L,                   # nodes used in the numerical check of the quadrature
  check_eps = 0.01,                    # step used in the numerical check of the weights
  mml_link = "logistic",               # response function of the MML estimator ("logistic" or "probit")
  max_J_patterns = 10L,
  n_rep = 1000L,                       # replications per simulation cell
  n_grid = c(500, 2000),               # sample size per group in the simulation
  sim_d = 0.4,                         # true difference in the simulation
  sim_dif = 0.50,                      # size of threshold DIF in the simulation
  method_gamma = 0.40,                 # loading of the second factor in the configural-violation condition
  use_lavaan = HAS_LAVAAN, use_mirt = HAS_MIRT, alpha = 0.05,
  emp_url = "https://openpsychometrics.org/_rawdata/RSE.zip",
  emp_neg_items = c(3, 5, 8, 9, 10),   # negatively worded items of the Rosenberg Self-Esteem Scale
  cores = max(1L, as.integer(n_cores) - 1L),
  dir_thy = "theory", dir_sim = "simulation", dir_emp = "empirical", dir_tab = "tables", dir_fig = "figures"
)
all_dirs <- function() c(cfg$dir_thy, cfg$dir_sim, cfg$dir_emp, cfg$dir_tab, cfg$dir_fig)
ensure_dirs <- function() for (d in all_dirs()) dir.create(d, showWarnings = FALSE, recursive = TRUE)

EST_LEVELS <- c("ULS", "WLSMV", "MML", "GMM")
SIM_CONDS <- c("Invariance", "DIF, high weight gap", "DIF, low weight gap", "DIF, neutral placement", "Second factor")

## Parallel map over a vector on a socket cluster. The workers receive the current global
## objects before every call, so they always use the current configuration. A task that
## fails returns an object of class "par_error"; par_rows() computes such tasks again serially.
if (exists(".PAR", envir = globalenv()) && !is.null(get(".PAR", envir = globalenv())$cl))
  try(parallel::stopCluster(get(".PAR", envir = globalenv())$cl), silent = TRUE)
.PAR <- new.env()
get_cluster <- function() {
  if (is.null(.PAR$cl)) {
    .PAR$cl <- parallel::makeCluster(cfg$cores)
    parallel::clusterEvalQ(.PAR$cl, { library(pbivnorm); NULL })
  }
  .PAR$cl
}
stop_cluster <- function() {
  if (!is.null(.PAR$cl)) { try(parallel::stopCluster(.PAR$cl), silent = TRUE); .PAR$cl <- NULL }
  invisible(NULL)
}
make_safe <- function(FUN) {
  force(FUN)
  function(x) tryCatch(FUN(x), error = function(e) structure(conditionMessage(e), class = "par_error"))
}
par_lapply <- function(X, FUN) {
  if (cfg$cores <= 1 || length(X) < 2) return(lapply(X, FUN))
  parallel::clusterExport(get_cluster(), ls(globalenv()), envir = globalenv())
  parallel::clusterApplyLB(get_cluster(), X, make_safe(FUN))
}
par_rows <- function(X, FUN) {
  res <- par_lapply(X, FUN)
  bad <- which(!vapply(res, is.data.frame, logical(1)))
  for (k in bad) res[[k]] <- FUN(X[[k]])
  do.call(rbind, res)
}

## ======== 1. Items, data generation, and exact population moments ============
## Items: loadings equally spaced on [0.55, 0.85] in a fixed random order, thresholds
## equally spaced on [-0.8, 0.8].
item_params <- function(J) {
  set.seed(1000 + J)
  list(lam = sample(seq(0.55, 0.85, length.out = J)), tau = seq(-0.8, 0.8, length.out = J))
}
pair_index <- function(J) { pr <- combn(J, 2); list(pj = pr[1, ], pl = pr[2, ]) }

## Index structure shared by samples and populations. Mem[a, j] = 1 if moment a involves item j.
shell <- function(J, w = c(0.5, 0.5)) {
  P <- pair_index(J); K <- length(P$pj); NM <- J + K
  Mem <- matrix(0, NM, J); Mem[cbind(1:J, 1:J)] <- 1
  Mem[cbind(J + 1:K, P$pj)] <- 1; Mem[cbind(J + 1:K, P$pl)] <- 1
  list(J = J, NM = NM, NPH = 4 * J + 2, pj = P$pj, pl = P$pl, w = w, Mem = Mem,
       ix = list(tau = list(1:J, 2 * J + 1:J), lam = list(J + 1:J, 3 * J + 1:J), mu = 4 * J + 1, v = 4 * J + 2))
}

## A population: reference group N(0, 1) with item parameters (tau0, lam0); focal group
## N(mu, v) with item parameters (tau1, lam1). The residual variance of item j is
## 1 - lam0_j^2 in both groups. Exact invariance means tau1 = tau0 and lam1 = lam0.
make_pop <- function(J, d, w = c(0.5, 0.5)) {
  ip <- item_params(J)
  list(J = J, tau0 = ip$tau, lam0 = ip$lam, tau1 = ip$tau, lam1 = ip$lam, mu = d, v = 1, w = w)
}
pop_phi <- function(pop) c(pop$tau0, pop$lam0, pop$tau1, pop$lam1, pop$mu, pop$v)
## Noninvariance in the focal group. "threshold": thresholds lowered by size; "opposite":
## thresholds lowered and raised by size in alternation; "loading": loadings multiplied by size.
dif_pop <- function(pop, type, size, items) {
  if (type == "threshold") pop$tau1[items] <- pop$tau0[items] - size
  if (type == "opposite")  pop$tau1[items] <- pop$tau0[items] + rep(c(-1, 1), length.out = length(items)) * size
  if (type == "loading")   pop$lam1[items] <- size * pop$lam0[items]
  pop
}
## Items at equally spaced positions, chosen without reference to the estimators' weights
neutral_items <- function(J) unique(round(seq(2, J - 1, length.out = max(1, ceiling(cfg$dif_prop * J - 1e-9)))))
## Item-implied pair: the focal mean and variance under which item j would be invariant
item_implied <- function(pop) {
  mu_j <- (pop$lam1 * pop$mu - pop$tau1 + pop$tau0) / pop$lam0; v_j <- (pop$lam1 / pop$lam0)^2 * pop$v
  cbind(mu = mu_j, v = v_j, d = mu_j / sqrt((1 + v_j) / 2))
}
## Moves the item-implied pair of item j of an invariant population and leaves the other items unchanged
perturb_pop <- function(pop, j, dmu = 0, dv = 0) {
  cj <- sqrt((pop$v + dv) / pop$v); mu_j <- pop$mu + dmu
  pop$lam1[j] <- cj * pop$lam0[j]
  pop$tau1[j] <- pop$tau0[j] + pop$lam1[j] * pop$mu - pop$lam0[j] * mu_j
  pop
}

## Binary responses of m persons in group gg (0 = reference, 1 = focal). gamma holds the
## loadings on a second factor that is independent of the trait and common to both groups.
draw_items <- function(m, gg, pop, gamma) {
  J <- pop$J
  lam <- if (gg == 0) pop$lam0 else pop$lam1; tau <- if (gg == 0) pop$tau0 else pop$tau1
  eta <- if (gg == 0) rnorm(m) else pop$mu + sqrt(pop$v) * rnorm(m)
  ystar <- outer(eta, lam) + outer(rnorm(m), gamma) +
    matrix(rnorm(m * J), m, J) %*% diag(sqrt(1 - pop$lam0^2 - gamma^2), J)
  (ystar > matrix(tau, m, J, byrow = TRUE)) * 1L
}
## Moment structure of a data set: indicator matrix I (items and item pairs), group vector g
mom_from_data <- function(X, g) {
  X <- as.matrix(X); J <- ncol(X); sh <- shell(J, c(mean(g == 0), mean(g == 1)))
  I <- cbind(X, X[, sh$pj, drop = FALSE] * X[, sh$pl, drop = FALSE])
  c(sh, list(n = length(g),
             Ibar = lapply(0:1, function(gg) colMeans(I[g == gg, , drop = FALSE])),
             M2 = lapply(0:1, function(gg) crossprod(I[g == gg, , drop = FALSE]) / sum(g == gg)),
             I = I, g = g))
}
gen_data <- function(n_per, pop, gamma, seed) {
  set.seed(seed)
  X <- rbind(draw_items(n_per, 0, pop, gamma), draw_items(n_per, 1, pop, gamma))
  mom_from_data(X, rep(0:1, each = n_per))
}

## Gauss-Hermite nodes and weights for the standard normal distribution (Golub-Welsch)
gauss_hermite <- function(k) {
  i <- seq_len(k - 1); Jm <- matrix(0, k, k); Jm[cbind(i, i + 1)] <- sqrt(i); Jm[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(Jm, symmetric = TRUE); o <- order(e$values)
  list(x = e$values[o], w = e$vectors[1, o]^2)
}
GH <- gauss_hermite(cfg$n_quad)
## Quadrature grid of one group: nodes for the trait and, when a second factor is present,
## for the second factor, which is standard normal and independent of the trait
node_grid <- function(mu, v, gamma = NULL) {
  if (is.null(gamma) || all(gamma == 0)) return(list(eta = mu + sqrt(v) * GH$x, xi = numeric(length(GH$x)), w = GH$w))
  g2 <- gauss_hermite(cfg$n_quad2); k <- length(g2$x)
  list(eta = mu + sqrt(v) * rep(g2$x, each = k), xi = rep(g2$x, times = k), w = rep(g2$w, each = k) * rep(g2$w, times = k))
}
## Standardized latent responses of one group at the quadrature nodes (nodes x items)
node_z <- function(tau, lam, lam0, gamma, grid) {
  K <- length(grid$eta); J <- length(tau); if (is.null(gamma)) gamma <- numeric(J)
  (outer(grid$eta, lam) + outer(grid$xi, gamma) - matrix(tau, K, J, byrow = TRUE)) /
      matrix(sqrt(1 - lam0^2 - gamma^2), K, J, byrow = TRUE)
}
## Exact first moments and exact second-moment matrix of the indicators of one group.
## Items are independent given the trait, so E[I_a I_b] is the integral of the product of
## the conditional probabilities of the items that appear in moment a or moment b.
group_moments <- function(tau, lam, lam0, mu, v, sh, gamma = NULL) {
  grid <- node_grid(mu, v, gamma); lp <- pnorm(node_z(tau, lam, lam0, gamma, grid), log.p = TRUE)
  Ibar <- colSums(grid$w * exp(lp %*% t(sh$Mem)))
  M2 <- matrix(0, sh$NM, sh$NM)
  for (a in seq_len(sh$NM)) {
    U <- pmax(sh$Mem, matrix(sh$Mem[a, ], sh$NM, sh$J, byrow = TRUE))
    M2[a, ] <- colSums(grid$w * exp(lp %*% t(U)))
  }
  list(Ibar = Ibar, M2 = M2)
}
## Exact moment structure of a population (no sampling error). gamma holds the loadings on
## a second factor common to both groups; NULL or zeros give the one-factor population.
pop_structure <- function(pop, gamma = NULL) {
  sh <- shell(pop$J, pop$w)
  g0 <- group_moments(pop$tau0, pop$lam0, pop$lam0, 0, 1, sh, gamma)
  g1 <- group_moments(pop$tau1, pop$lam1, pop$lam0, pop$mu, pop$v, sh, gamma)
  c(sh, list(n = 1, Ibar = list(g0$Ibar, g1$Ibar), M2 = list(g0$M2, g1$M2), I = NULL, g = NULL))
}
## Exact probabilities of all 2^J response patterns of one group
pattern_matrix <- function(J) unname(as.matrix(expand.grid(rep(list(0:1), J))))
pattern_probs <- function(tau, lam, lam0, mu, v, Xp, gamma = NULL) {
  grid <- node_grid(mu, v, gamma); z <- node_z(tau, lam, lam0, gamma, grid)
  drop(exp(Xp %*% t(pnorm(z, log.p = TRUE)) + (1 - Xp) %*% t(pnorm(-z, log.p = TRUE))) %*% grid$w)
}

## ================= 2. Model probabilities and analytic gradients ==============
## phi = (tau0[J], lam0[J], tau1[J], lam1[J], mu1, sig1sq); residual var = 1 - lam0^2
grp_par <- function(phi, g, S) list(tau = phi[S$ix$tau[[g + 1]]], lam = phi[S$ix$lam[[g + 1]]], lam0 = phi[S$ix$lam[[1]]],
                                    mu = if (g == 1) phi[S$ix$mu] else 0, v = if (g == 1) phi[S$ix$v] else 1)
probs <- function(phi, g, S) {
  p <- grp_par(phi, g, S); s <- sqrt(p$lam^2 * p$v + 1 - p$lam0^2); a <- (p$lam * p$mu - p$tau) / s
  rho <- p$lam[S$pj] * p$lam[S$pl] * p$v / (s[S$pj] * s[S$pl])
  c(pnorm(a), pbivnorm(a[S$pj], a[S$pl], rho))
}
phi2 <- function(x, y, r) exp(-(x * x - 2 * r * x * y + y * y) / (2 * (1 - r^2))) / (2 * pi * sqrt(1 - r^2))
jac_probs <- function(phi, g, S) {
  J <- S$J; NPH <- S$NPH; p <- grp_par(phi, g, S); lam <- p$lam; lam0 <- p$lam0; tau <- p$tau; mu <- p$mu; v <- p$v
  s2 <- lam^2 * v + 1 - lam0^2; s <- sqrt(s2); a <- (lam * mu - tau) / s
  it <- S$ix$tau[[g + 1]]; il <- S$ix$lam[[g + 1]]; il0 <- S$ix$lam[[1]]
  dA <- matrix(0, J, NPH)
  dA[cbind(1:J, it)] <- -1 / s
  dA[cbind(1:J, il)] <- dA[cbind(1:J, il)] + mu / s - (lam * mu - tau) * lam * v / s^3
  dA[cbind(1:J, il0)] <- dA[cbind(1:J, il0)] + (lam * mu - tau) * lam0 / s^3
  if (g == 1) { dA[, S$ix$mu] <- lam / s; dA[, S$ix$v] <- -(lam * mu - tau) * lam^2 / (2 * s^3) }
  pj <- S$pj; pl <- S$pl; K <- length(pj); rho <- lam[pj] * lam[pl] * v / (s[pj] * s[pl])
  dR <- matrix(0, K, NPH)
  dR[cbind(1:K, il[pj])] <- dR[cbind(1:K, il[pj])] + rho * (1 / lam[pj] - lam[pj] * v / s2[pj])
  dR[cbind(1:K, il[pl])] <- dR[cbind(1:K, il[pl])] + rho * (1 / lam[pl] - lam[pl] * v / s2[pl])
  dR[cbind(1:K, il0[pj])] <- dR[cbind(1:K, il0[pj])] + rho * lam0[pj] / s2[pj]
  dR[cbind(1:K, il0[pl])] <- dR[cbind(1:K, il0[pl])] + rho * lam0[pl] / s2[pl]
  if (g == 1) dR[, S$ix$v] <- rho / v - rho * (lam[pj]^2 / (2 * s2[pj]) + lam[pl]^2 / (2 * s2[pl]))
  G1 <- dnorm(a) * dA; x <- a[pj]; y <- a[pl]; q <- sqrt(1 - rho^2)
  Fx <- dnorm(x) * pnorm((y - rho * x) / q); Fy <- dnorm(y) * pnorm((x - rho * y) / q); Fr <- phi2(x, y, rho)
  rbind(G1, Fx * dA[pj, , drop = FALSE] + Fy * dA[pl, , drop = FALSE] + Fr * dR)
}
mbar <- function(phi, S) c((S$Ibar[[1]] - probs(phi, 0, S)) * S$w[1], (S$Ibar[[2]] - probs(phi, 1, S)) * S$w[2])
Gphi <- function(phi, S) rbind(-S$w[1] * jac_probs(phi, 0, S), -S$w[2] * jac_probs(phi, 1, S))
Wmat <- function(phi, S) {
  NM <- S$NM; W <- matrix(0, 2 * NM, 2 * NM)
  for (gg in 0:1) { p <- probs(phi, gg, S); Ib <- S$Ibar[[gg + 1]]
  W[gg * NM + 1:NM, gg * NM + 1:NM] <- S$w[gg + 1] * (S$M2[[gg + 1]] - outer(p, Ib) - outer(Ib, p) + outer(p, p)) }
  W
}
u_mat <- function(phi, S) {
  U <- matrix(0, S$n, 2 * S$NM)
  for (gg in 0:1) { sel <- S$g == gg; U[sel, gg * S$NM + 1:S$NM] <- sweep(S$I[sel, , drop = FALSE], 2, probs(phi, gg, S)) }
  U
}
numjac <- function(f, x, eps = 1e-5) {
  f0 <- f(x); Jm <- matrix(0, length(f0), length(x))
  for (k in seq_along(x)) { e <- numeric(length(x)); e[k] <- eps; Jm[, k] <- (f(x + e) - f(x - e)) / (2 * eps) }
  Jm
}


## ================== 3. Specification with equality constraints ================
## untied: items whose focal threshold and loading are free. fixdist = TRUE fixes the focal
## trait distribution at its starting value, which gives the configural model when all items
## are untied and the starting value is N(0, 1).
make_spec <- function(S, untied = integer(0), fixdist = FALSE) {
  list(untied = sort(untied), fixdist = fixdist, keep = 1:(2 * S$NM))
}
build_map <- function(spec, S, phi_ref) {
  J <- S$J; NPH <- S$NPH; ix <- S$ix; items <- 1:J
  free <- c(ix$tau[[1]], ix$lam[[1]], ix$tau[[2]][spec$untied], ix$lam[[2]][spec$untied],
            if (!isTRUE(spec$fixdist)) c(ix$mu, ix$v))
  M <- matrix(0, NPH, length(free)); M[cbind(free, seq_along(free))] <- 1
  tied <- setdiff(items, spec$untied)
  M[cbind(ix$tau[[2]][tied], match(ix$tau[[1]][tied], free))] <- 1
  M[cbind(ix$lam[[2]][tied], match(ix$lam[[1]][tied], free))] <- 1
  c0 <- phi_ref; c0[rowSums(M) > 0] <- 0
  type <- rep("id", length(free)); type[free %in% c(ix$lam[[1]], ix$lam[[2]])] <- "lam"; type[free == ix$v] <- "var"
  list(M = M, c0 = c0, free = free, type = type)
}
## Loadings are estimated on the logit scale and the variance on the log scale
nat_from_z <- function(z, type) { out <- z; i <- type == "lam"; out[i] <- plogis(z[i]); i <- type == "var"; out[i] <- exp(z[i]); out }
z_from_nat <- function(pf, type) { out <- pf; i <- type == "lam"; out[i] <- qlogis(pf[i]); i <- type == "var"; out[i] <- log(pf[i]); out }
dnat_dz    <- function(pf, type) { out <- rep(1, length(pf)); i <- type == "lam"; out[i] <- pf[i] * (1 - pf[i]); i <- type == "var"; out[i] <- pf[i]; out }
start_phi <- function(S) {
  p0 <- pmin(pmax(S$Ibar[[1]][1:S$J], .02), .98); tau <- -qnorm(p0)
  c(tau, rep(.6, S$J), tau, rep(.6, S$J), .2, 1)
}

## ======== 4. Estimators, population limits, weights, and tests ===============
## Iterated GMM with the efficient weight (Hansen, 1982). With a population moment structure
## (pop_structure) the same function returns the exact pseudo-true value.
gmm_fit <- function(S, spec, phi_init = NULL, Wfix = NULL, maxit = 50) {
  if (is.null(phi_init)) phi_init <- start_phi(S)
  mp <- build_map(spec, S, phi_init); M <- mp$M; c0 <- mp$c0; keep <- spec$keep; nk <- length(keep)
  phi_of <- function(pf) drop(M %*% pf) + c0
  pf <- phi_init[mp$free]; phi <- phi_of(pf)
  for (it in 1:maxit) {
    W <- if (is.null(Wfix)) Wmat(phi, S)[keep, keep] else Wfix; Winv <- solve(W)
    crit <- function(z) { m <- mbar(phi_of(nat_from_z(z, mp$type)), S)[keep]; drop(crossprod(m, Winv %*% m)) }
    grad <- function(z) { pfz <- nat_from_z(z, mp$type); ph <- phi_of(pfz); m <- mbar(ph, S)[keep]
    Gz <- (Gphi(ph, S)[keep, , drop = FALSE] %*% M) * rep(dnat_dz(pfz, mp$type), each = nk)
    drop(2 * crossprod(Gz, Winv %*% m)) }
    res <- optim(z_from_nat(pf, mp$type), crit, grad, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14))
    pf_new <- nat_from_z(res$par, mp$type); conv <- max(abs(pf_new - pf)) < 1e-8; pf <- pf_new; phi <- phi_of(pf)
    if (conv || !is.null(Wfix)) break
  }
  m <- mbar(phi, S)[keep]; Jstat <- S$n * drop(crossprod(m, Winv %*% m)); df <- nk - length(mp$free)
  Gk <- Gphi(phi, S)[keep, , drop = FALSE]; Gf <- Gk %*% M
  Vf <- solve(crossprod(Gf, Winv %*% Gf)) / S$n
  list(phi = phi, J = Jstat, df = df, pJ = 1 - pchisq(Jstat, df), Gk = Gk, M = M, W = W, Winv = Winv,
       V = M %*% Vf %*% t(M), spec = spec, map = mp, iters = it, converged = conv)
}
effect_size <- function(phi, V, S) {
  m1 <- phi[S$ix$mu]; v1 <- phi[S$ix$v]; sd_p <- sqrt((1 + v1) / 2)
  gr <- numeric(S$NPH); gr[S$ix$mu] <- 1 / sd_p; gr[S$ix$v] <- -m1 / (4 * sd_p^3)
  c(d = m1 / sd_p, se = sqrt(drop(crossprod(gr, V %*% gr))), cl = pnorm(m1 / sqrt(1 + v1)))
}
robust_V <- function(fit, S) {                 # Hansen & Lee (2021)
  n <- S$n; keep <- fit$spec$keep; M <- fit$M; c0 <- fit$map$c0; pf <- fit$phi[fit$map$free]
  phi_of <- function(p) drop(M %*% p) + c0
  Ffun <- function(p) { ph <- phi_of(p); m <- mbar(ph, S)[keep]; W <- Wmat(ph, S)[keep, keep]
  G <- Gphi(ph, S)[keep, , drop = FALSE] %*% M; drop(crossprod(G, solve(W, m))) }
  H <- numjac(Ffun, pf, eps = 1e-4)
  U <- u_mat(fit$phi, S)[, keep, drop = FALSE]; W <- Wmat(fit$phi, S)[keep, keep]; Winv <- solve(W); m <- colMeans(U)
  G <- fit$Gk %*% M; GW <- crossprod(G, Winv); Wm <- Winv %*% m
  qg <- sapply(0:1, function(gg) {
    Qi <- rbind(-jac_probs(fit$phi, 0, S) * (gg == 0), -jac_probs(fit$phi, 1, S) * (gg == 1))[keep, , drop = FALSE] %*% M
    drop(crossprod(Qi, Wm)) })
  A <- U %*% t(GW); psi <- A + t(qg[, S$g + 1, drop = FALSE]) - A * drop(U %*% Wm)
  Om <- crossprod(psi) / n; Hinv <- solve(H)
  M %*% (Hinv %*% Om %*% t(Hinv) / n) %*% t(M)
}
## Configural model: one factor in each group, all focal item parameters free, focal trait N(0, 1)
configural_fit <- function(S) {
  ph <- start_phi(S); p1 <- pmin(pmax(S$Ibar[[2]][1:S$J], .02), .98)
  ph[S$ix$tau[[2]]] <- -qnorm(p1); ph[S$ix$mu] <- 0; ph[S$ix$v] <- 1
  gmm_fit(S, make_spec(S, untied = 1:S$J, fixdist = TRUE), phi_init = ph)
}
## Partition of the overidentification statistic of the invariant model (Newey & West, 1987).
## Both parts use the weight matrix of the configural fit, so that
##   J(invariant) = J(configural) + D(invariance),
## where the configural part tests the one-factor structure within groups (2 NM - 4 J df)
## and the invariance part tests equality of the item-implied pairs (2 J - 2 df).
partition_test <- function(S) {
  cf <- configural_fit(S); rs <- gmm_fit(S, make_spec(S), Wfix = cf$W)
  D <- rs$J - cf$J; dfD <- rs$df - cf$df
  list(cf = cf, J_conf = cf$J, df_conf = cf$df, p_conf = cf$pJ, D_inv = D, df_inv = dfD, p_inv = 1 - pchisq(D, dfD))
}
## Item-implied pairs and item-implied standardized differences from a configural fit,
## with delta-method standard errors
implied_from_fit <- function(cf, S) {
  J <- S$J; ix <- S$ix; ph <- cf$phi
  t0 <- ph[ix$tau[[1]]]; l0 <- ph[ix$lam[[1]]]; t1 <- ph[ix$tau[[2]]]; l1 <- ph[ix$lam[[2]]]
  mu_j <- (t0 - t1) / l0; v_j <- (l1 / l0)^2; sp <- sqrt((1 + v_j) / 2); d_j <- mu_j / sp
  dmu <- 1 / sp; dv <- -mu_j / (4 * sp^3)
  Gd <- matrix(0, J, S$NPH)
  Gd[cbind(1:J, ix$tau[[1]])] <- dmu / l0
  Gd[cbind(1:J, ix$tau[[2]])] <- -dmu / l0
  Gd[cbind(1:J, ix$lam[[1]])] <- -dmu * mu_j / l0 - dv * 2 * v_j / l0
  Gd[cbind(1:J, ix$lam[[2]])] <- dv * 2 * l1 / l0^2
  Vd <- Gd %*% cf$V %*% t(Gd)
  data.frame(item = 1:J, mu_j = mu_j, v_j = v_j, d_j = d_j, se_d = sqrt(pmax(diag(Vd), 0)))
}

## Thresholds and tetrachoric correlations implied by the model in one group
kappa_model <- function(phi, g, S) {
  p <- grp_par(phi, g, S); s <- sqrt(p$lam^2 * p$v + 1 - p$lam0^2); a <- (p$lam * p$mu - p$tau) / s
  c(-a, p$lam[S$pj] * p$lam[S$pl] * p$v / (s[S$pj] * s[S$pl]))
}
## Population thresholds and tetrachoric correlations of one group. A second factor adds
## gamma_j gamma_l to the covariance of the latent responses of items j and l.
kappa_pop <- function(pop, g, S, gamma = NULL) {
  J <- pop$J; if (is.null(gamma)) gamma <- numeric(J)
  lam <- if (g == 0) pop$lam0 else pop$lam1; tau <- if (g == 0) pop$tau0 else pop$tau1
  mu <- if (g == 0) 0 else pop$mu; v <- if (g == 0) 1 else pop$v
  s <- sqrt(lam^2 * v + 1 - pop$lam0^2)
  c((tau - lam * mu) / s, (lam[S$pj] * lam[S$pl] * v + gamma[S$pj] * gamma[S$pl]) / (s[S$pj] * s[S$pl]))
}
## Asymptotic variances of the sample thresholds and of the two-step tetrachoric correlations,
## given the population thresholds and correlations k
kappa_var <- function(k, S) {
  J <- S$J; a <- -k[1:J]; rho <- k[-(1:J)]
  x <- a[S$pj]; y <- a[S$pl]; q <- sqrt(1 - rho^2)
  pj <- pnorm(x); pl <- pnorm(y); pjl <- pbivnorm(x, y, rho)
  g1 <- -pnorm((y - rho * x) / q); g2 <- -pnorm((x - rho * y) / q)
  vr <- (g1^2 * pj * (1 - pj) + g2^2 * pl * (1 - pl) + pjl * (1 - pjl) +
           2 * g1 * g2 * (pjl - pj * pl) + 2 * g1 * pjl * (1 - pj) + 2 * g2 * pjl * (1 - pl)) / phi2(x, y, rho)^2
  c(pnorm(a) * (1 - pnorm(a)) / dnorm(a)^2, vr)
}
## Exact population limit of the least squares estimators: the invariant model is fit to the
## population thresholds and tetrachoric correlations. With weighted = TRUE the weights are
## the inverse asymptotic variances of the sample thresholds and correlations (diagonally
## weighted least squares, WLSMV); with weighted = FALSE all weights are equal (unweighted
## least squares, ULS).
ls_pop <- function(S, pop, weighted = TRUE, gamma = NULL) {
  phi_start <- c(pop$tau0, pop$lam0, pop$tau0, pop$lam0, pop$mu, pop$v)
  mp <- build_map(make_spec(S), S, phi_start); phi_of <- function(pf) drop(mp$M %*% pf) + mp$c0
  target <- lapply(0:1, function(g) kappa_pop(pop, g, S, gamma))
  wt <- lapply(0:1, function(g) if (weighted) S$w[g + 1] / kappa_var(target[[g + 1]], S) else rep(S$w[g + 1], S$NM))
  obj <- function(z) {
    ph <- phi_of(nat_from_z(z, mp$type))
    sum(wt[[1]] * (target[[1]] - kappa_model(ph, 0, S))^2) + sum(wt[[2]] * (target[[2]] - kappa_model(ph, 1, S))^2)
  }
  z <- z_from_nat(phi_start[mp$free], mp$type); ctl <- list(maxit = 5000, reltol = 1e-15, ndeps = rep(1e-6, length(z)))
  for (pass in 1:2) z <- optim(z, obj, method = "BFGS", control = ctl)$par
  phi_of(nat_from_z(z, mp$type))
}
## Exact population limit of the MML estimator: the invariant model with the chosen response
## function is fit to the exact response pattern probabilities by minimizing the
## Kullback-Leibler divergence (White, 1982).
mml_pop <- function(pop, link = cfg$mml_link, gamma = NULL) {
  J <- pop$J; K <- length(GH$x); Xp <- pattern_matrix(J); Xq <- 1 - Xp
  P0 <- pattern_probs(pop$tau0, pop$lam0, pop$lam0, 0, 1, Xp, gamma)
  P1 <- pattern_probs(pop$tau1, pop$lam1, pop$lam0, pop$mu, pop$v, Xp, gamma)
  lcdf <- if (link == "logistic") function(x) plogis(x, log.p = TRUE) else function(x) pnorm(x, log.p = TRUE)
  sc <- if (link == "logistic") 1.702 else 1; rs <- sqrt(1 - pop$lam0^2)
  logp <- function(beta, alpha, mu, v) {
    lin <- outer(mu + sqrt(v) * GH$x, alpha) + matrix(beta, K, J, byrow = TRUE)
    log(drop(exp(Xp %*% t(lcdf(lin)) + Xq %*% t(lcdf(-lin))) %*% GH$w))
  }
  obj <- function(par) {
    beta <- par[1:J]; alpha <- exp(par[J + 1:J])
    -(pop$w[1] * sum(P0 * logp(beta, alpha, 0, 1)) + pop$w[2] * sum(P1 * logp(beta, alpha, par[2 * J + 1], exp(par[2 * J + 2]))))
  }
  par <- c(-sc * pop$tau0 / rs, log(sc * pop$lam0 / rs), pop$mu, log(pop$v))
  ctl <- list(maxit = 5000, reltol = 1e-14, ndeps = rep(1e-5, length(par)))
  for (pass in 1:2) par <- optim(par, obj, method = "BFGS", control = ctl)$par
  mu <- par[2 * J + 1]; v <- exp(par[2 * J + 2])
  c(mu = mu, v = v, d = mu / sqrt((1 + v) / 2))
}
## Exact pseudo-true focal mean, focal variance, and standardized difference of the four
## estimators of the invariant model in a given population (rows ULS, WLSMV, MML, GMM).
## gamma holds the loadings on a second factor common to both groups, if there is one.
pseudo_true_pop <- function(pop, gamma = NULL) {
  S <- pop_structure(pop, gamma); ix <- S$ix; na3 <- c(mu = NA_real_, v = NA_real_, d = NA_real_)
  es <- function(mu, v) c(mu = unname(mu), v = unname(v), d = unname(mu / sqrt((1 + v) / 2)))
  phi0 <- c(pop$tau0, pop$lam0, pop$tau0, pop$lam0, pop$mu, pop$v)
  gm <- tryCatch({ f <- gmm_fit(S, make_spec(S), phi_init = phi0); es(f$phi[ix$mu], f$phi[ix$v]) }, error = function(e) na3)
  ul <- tryCatch({ p <- ls_pop(S, pop, weighted = FALSE, gamma = gamma); es(p[ix$mu], p[ix$v]) }, error = function(e) na3)
  dw <- tryCatch({ p <- ls_pop(S, pop, weighted = TRUE, gamma = gamma); es(p[ix$mu], p[ix$v]) }, error = function(e) na3)
  mm <- if (pop$J <= cfg$max_J_patterns) tryCatch(mml_pop(pop, gamma = gamma), error = function(e) na3) else na3
  rbind(ULS = ul, WLSMV = dw, MML = mm, GMM = gm)
}
## Weights of each estimator on the item-implied differences, from central differences of the
## exact pseudo-true values at an invariant population. For item j and each estimator:
##   weight = d(d*) / d(d_j) at equal variances, so that d* - d = sum_j weight_j (d_j - d)
##            for threshold DIF and the weights sum to one;
##   a11, a12, a21, a22 = derivatives of (mu*, v*) with respect to (mu_j, v_j).
estimator_weights <- function(pop0) {
  eps <- cfg$eps_weight; sp <- sqrt((1 + pop0$v) / 2)
  one <- function(j) {
    dm <- (pseudo_true_pop(perturb_pop(pop0, j, dmu = eps)) - pseudo_true_pop(perturb_pop(pop0, j, dmu = -eps))) / (2 * eps)
    dv <- (pseudo_true_pop(perturb_pop(pop0, j, dv = eps)) - pseudo_true_pop(perturb_pop(pop0, j, dv = -eps))) / (2 * eps)
    data.frame(item = j, est = rownames(dm), weight = sp * dm[, "d"], dd_dv = dv[, "d"],
               a11 = dm[, "mu"], a21 = dm[, "v"], a12 = dv[, "mu"], a22 = dv[, "v"], row.names = NULL, stringsAsFactors = FALSE)
  }
  par_rows(seq_len(pop0$J), one)
}
## First-order prediction of the pseudo-true standardized difference in a population with DIF
first_order <- function(mu_j, v_j, mu0, v0, W, base) {
  bm <- mu_j - mu0; bv <- v_j - v0
  vapply(EST_LEVELS, function(e) {
    w <- W[W$est == e, ]; w <- w[order(w$item), ]
    mu <- base[e, "mu"] + sum(w$a11 * bm + w$a12 * bv); v <- base[e, "v"] + sum(w$a21 * bm + w$a22 * bv)
    mu / sqrt((1 + v) / 2)
  }, numeric(1))
}
## Items on which the estimators' weights differ most (high) and least (low)
weight_sets <- function(W, J) {
  wm <- sapply(EST_LEVELS, function(e) { w <- W[W$est == e, ]; w$weight[order(w$item)] })
  spread <- apply(wm, 1, function(x) if (all(is.na(x))) NA else diff(range(x, na.rm = TRUE)))
  k <- max(1, ceiling(cfg$dif_prop * J - 1e-9))
  list(high = order(-spread)[seq_len(k)], low = order(spread)[seq_len(k)], spread = spread)
}

## Least squares estimators (lavaan): thresholds and tetrachoric correlations are fit with a
## diagonal weight matrix (estimator "WLSMV") or with equal weights (estimator "ULSMV").
## Both report sandwich standard errors.
lavaan_d <- function(S, estimator = "WLSMV") {
  if (!cfg$use_lavaan) return(c(d = NA, se = NA))
  J <- S$J; df <- as.data.frame(S$I[, 1:J, drop = FALSE]); names(df) <- paste0("x", 1:J)
  df$g <- factor(S$g, levels = c(0, 1), labels = c("g0", "g1"))   # explicit order: g0 is the reference group
  items <- names(df)[1:J]
  ## Theta parameterization. All fixed/free settings are given as NUMERIC vectors:
  ## a mixed vector such as c(0, m1) is coerced to character and read by lavaan as labels.
  ## Residual variances and latent-response intercepts are fixed in both groups; with
  ## binary items this is required for the group-2 mean and variance to be identified
  ## (Millsap & Yun-Tein, 2004). Parameters are read back by free-parameter index.
  model <- paste(c(paste0("F =~ NA*x1 + ", paste(items[-1], collapse = " + ")),
                   "F ~ c(0, NA)*1",                        # latent mean: 0 in g0, free in g1
                   "F ~~ c(1, NA)*F",                       # latent variance: 1 in g0, free in g1
                   paste0(items, " ~~ c(1, 1)*", items),    # residual variances = 1 in both groups
                   paste0(items, " ~ c(0, 0)*1")),          # intercepts = 0 in both groups
                 collapse = "\n")
  fit <- lavaan::cfa(model, data = df, group = "g", group.label = c("g0", "g1"),   # fix group order
                     ordered = items, estimator = estimator,
                     parameterization = "theta", group.equal = c("loadings", "thresholds"))
  pt <- lavaan::parTable(fit)
  i_mu <- pt$free[pt$lhs == "F" & pt$op == "~1" & pt$group == 2]
  i_v  <- pt$free[pt$lhs == "F" & pt$op == "~~" & pt$rhs == "F" & pt$group == 2]
  if (length(i_mu) != 1 || length(i_v) != 1 || i_mu == 0 || i_v == 0) stop("lavaan_d: group-2 mean/variance not free")
  th <- lavaan::coef(fit); V <- lavaan::lavInspect(fit, "vcov")
  mu <- unname(th[i_mu]); v <- unname(th[i_v]); Vs <- V[c(i_mu, i_v), c(i_mu, i_v)]
  sd_p <- sqrt((1 + v) / 2); gr <- c(1 / sd_p, -mu / (4 * sd_p^3))
  c(d = mu / sd_p, se = sqrt(drop(crossprod(gr, Vs %*% gr))))
}
wlsmv_d <- function(S) lavaan_d(S, "WLSMV")
uls_d   <- function(S) lavaan_d(S, "ULSMV")
## MML (mirt): multiple-group two-parameter logistic model (Bock & Aitkin, 1981) with invariant
## slopes and intercepts, a standard normal trait in the first group, and a free mean and
## variance in the second group. Returns the estimate with the conventional standard error
## (information matrix) and the sandwich standard error.
mml_values <- function(fit) {
  mv <- mirt::mod2values(fit)
  sel <- mv[mv$group == "g1" & mv$item == "GROUP" & mv$name %in% c("MEAN_1", "COV_11"), ]
  sel <- sel[match(c("MEAN_1", "COV_11"), sel$name), ]
  mu <- sel$value[1]; v <- sel$value[2]; sd_p <- sqrt((1 + v) / 2)
  V <- mirt::extract.mirt(fit, "vcov"); nm <- colnames(V)
  i_mu <- grep("^MEAN_1\\.", nm); i_v <- grep("^COV_11\\.", nm)
  if (length(i_mu) != 1 || length(i_v) != 1) stop("mml_values: cannot locate MEAN_1/COV_11 in vcov")
  Vs <- V[c(i_mu, i_v), c(i_mu, i_v)]; gr <- c(1 / sd_p, -mu / (4 * sd_p^3))
  c(d = mu / sd_p, se = sqrt(drop(crossprod(gr, Vs %*% gr))))
}
mml_d <- function(S) {
  if (!cfg$use_mirt) return(c(d = NA, se = NA, se_sand = NA))
  J <- S$J; dat <- as.data.frame(S$I[, 1:J, drop = FALSE]); names(dat) <- paste0("x", 1:J)
  grp <- factor(S$g, levels = c(0, 1), labels = c("g0", "g1"))
  inv <- c("slopes", "intercepts", "free_means", "free_var")
  conv <- mml_values(mirt::multipleGroup(dat, 1, group = grp, itemtype = "2PL", SE = TRUE, verbose = FALSE, invariance = inv))
  sand <- tryCatch(mml_values(mirt::multipleGroup(dat, 1, group = grp, itemtype = "2PL", SE = TRUE, SE.type = "sandwich",
                                                  verbose = FALSE, invariance = inv)),
                   error = function(e) c(d = NA, se = NA))
  c(d = conv[["d"]], se = conv[["se"]], se_sand = sand[["se"]])
}
## Analysis of one data set: four estimators of the invariant model, conventional and
## sandwich standard errors, and the partition of the overidentification statistic.
## A failure of the main GMM fit is an error; every other stage records its own failure.
analyze_sample <- function(S) {
  fit <- gmm_fit(S, make_spec(S)); es <- effect_size(fit$phi, fit$V, S)
  Vr <- tryCatch(robust_V(fit, S), error = function(e) NULL)
  se_rob <- if (is.null(Vr)) NA else effect_size(fit$phi, Vr, S)[["se"]]
  pt <- tryCatch(partition_test(S), error = function(e) NULL)
  ul <- tryCatch(uls_d(S), error = function(e) c(d = NA, se = NA))
  wl <- tryCatch(wlsmv_d(S), error = function(e) c(d = NA, se = NA))
  ml <- tryCatch(mml_d(S), error = function(e) c(d = NA, se = NA, se_sand = NA))
  na <- function(x) if (is.null(pt)) NA else x
  list(fit = fit, Vr = Vr, part = pt,
       row = data.frame(d_gmm = es[["d"]], se_gmm = es[["se"]], se_gmm_sand = se_rob, cl = es[["cl"]],
                        d_uls = ul[["d"]], se_uls = ul[["se"]], d_wlsmv = wl[["d"]], se_wlsmv = wl[["se"]],
                        d_mml = ml[["d"]], se_mml = ml[["se"]], se_mml_sand = ml[["se_sand"]],
                        J_inv = fit$J, df_J = fit$df, p_J = fit$pJ, converged = fit$converged,
                        J_conf = na(pt$J_conf), df_conf = na(pt$df_conf), p_conf = na(pt$p_conf),
                        D_inv = na(pt$D_inv), df_inv = na(pt$df_inv), p_inv = na(pt$p_inv),
                        fail_rob = is.null(Vr), fail_part = is.null(pt), fail_uls = is.na(ul[["d"]]), fail_wlsmv = is.na(wl[["d"]]),
                        fail_mml = is.na(ml[["d"]]), fail_mml_sand = is.na(ml[["se_sand"]])))
}
## Two checks before the long stages. (1) On one correctly specified data set the four
## estimators should agree. (2) On one large data set with DIF each sample estimate should be
## close to its exact population limit, which checks the population functions against the
## software used for the sample estimates. The run stops if either check fails clearly.
consistency_check <- function() {
  pop0 <- make_pop(5, 0.4); zero <- numeric(5)
  a <- analyze_sample(gen_data(2000, pop0, zero, seed = 123))$row
  message(sprintf("consistency check 1 (invariance, n = 2000 per group): GMM %.3f (%.3f) | ULS %.3f (%.3f) | WLSMV %.3f (%.3f) | MML %.3f (%.3f)",
                  a$d_gmm, a$se_gmm, a$d_uls, a$se_uls, a$d_wlsmv, a$se_wlsmv, a$d_mml, a$se_mml))
  tol <- 4 * a$se_gmm
  if (cfg$use_lavaan && (is.na(a$d_uls) || abs(a$d_uls - a$d_gmm) > tol)) stop("ULS disagrees with GMM on correctly specified data")
  if (cfg$use_lavaan && (is.na(a$d_wlsmv) || abs(a$d_wlsmv - a$d_gmm) > tol)) stop("WLSMV disagrees with GMM on correctly specified data")
  if (cfg$use_mirt && (is.na(a$d_mml) || abs(a$d_mml - a$d_gmm) > tol)) stop("MML disagrees with GMM on correctly specified data")
  popd <- dif_pop(pop0, "threshold", 0.5, 2); lim <- pseudo_true_pop(popd)
  b <- analyze_sample(gen_data(20000, popd, zero, seed = 124))$row
  message(sprintf("consistency check 2 (threshold DIF, n = 20000 per group), estimate vs exact limit: GMM %.3f vs %.3f | ULS %.3f vs %.3f | WLSMV %.3f vs %.3f | MML %.3f vs %.3f",
                  b$d_gmm, lim["GMM", "d"], b$d_uls, lim["ULS", "d"], b$d_wlsmv, lim["WLSMV", "d"], b$d_mml, lim["MML", "d"]))
  far <- function(est, se, target) !is.na(est) && !is.na(target) && abs(est - target) > 5 * max(se, 0.005, na.rm = TRUE)
  if (far(b$d_gmm, b$se_gmm_sand, lim["GMM", "d"])) stop("GMM estimate is far from its exact population limit")
  if (far(b$d_uls, b$se_uls, lim["ULS", "d"])) stop("ULS estimate is far from its exact population limit; check ls_pop()")
  if (far(b$d_wlsmv, b$se_wlsmv, lim["WLSMV", "d"])) stop("WLSMV estimate is far from its exact population limit; check ls_pop()")
  if (far(b$d_mml, b$se_mml, lim["MML", "d"])) stop("MML estimate is far from its exact population limit; check mml_pop()")
  if (cfg$use_mirt && is.na(b$se_mml_sand)) message("note: the sandwich standard error of MML is not available from mirt in this installation")
  invisible(TRUE)
}

## ============================== 5. Theory stage ==============================
## For every test length and true difference:
##   (a) the weights of each estimator on the item-implied differences,
##   (b) the exact pseudo-true values over a grid of DIF sizes, and
##   (c) their first-order prediction from the weights.
## Threshold DIF is placed in the items on which the estimators' weights differ most ("high"),
## in the items on which they differ least ("low"), or in items at fixed positions chosen
## without reference to the weights ("neutral"). With two or more neutral items, thresholds
## are also moved in opposite directions. Everything is computed from exact population
## moments, so no result in this stage has sampling error.
run_theory <- function() {
  f_out <- file.path(cfg$dir_thy, "theory.rds")
  if (file.exists(f_out)) { message("theory: stored results reused"); return(readRDS(f_out)) }
  grid <- expand.grid(J = cfg$J_grid, d = cfg$d_grid); W_all <- list(); P_all <- list(); B_all <- list()
  for (k in seq_len(nrow(grid))) {
    J <- grid$J[k]; d <- grid$d[k]; pop0 <- make_pop(J, d)
    message(sprintf("theory: J = %d, d = %.1f: weights [%s]", as.integer(J), d, format(Sys.time(), "%H:%M:%S")))
    W <- estimator_weights(pop0); base <- pseudo_true_pop(pop0); sets <- weight_sets(W, J); sets$neutral <- neutral_items(J)
    mk <- function(type, set, size) data.frame(type = type, set = set, size = size, stringsAsFactors = FALSE)
    pg <- rbind(mk("threshold", "high", cfg$grid_threshold), mk("threshold", "low", cfg$grid_threshold),
                mk("threshold", "neutral", cfg$grid_threshold), mk("loading", "high", cfg$grid_loading))
    if (length(sets$neutral) >= 2) pg <- rbind(pg, mk("opposite", "neutral", cfg$grid_threshold))
    message(sprintf("theory: J = %d, d = %.1f: %d DIF populations [%s]", as.integer(J), d, nrow(pg), format(Sys.time(), "%H:%M:%S")))
    one <- function(r) {
      pop <- dif_pop(pop0, pg$type[r], pg$size[r], sets[[pg$set[r]]]); imp <- item_implied(pop)
      ex <- pseudo_true_pop(pop); pr <- first_order(imp[, "mu"], imp[, "v"], pop0$mu, pop0$v, W, base)
      data.frame(J = J, d = d, type = pg$type[r], set = pg$set[r], size = pg$size[r], est = EST_LEVELS,
                 exact = ex[EST_LEVELS, "d"], predicted = pr[EST_LEVELS], baseline = base[EST_LEVELS, "d"],
                 row.names = NULL, stringsAsFactors = FALSE)
    }
    P_all[[k]] <- par_rows(seq_len(nrow(pg)), one)
    W$J <- J; W$d <- d; W$tau <- pop0$tau0[W$item]; W$lambda <- pop0$lam0[W$item]; W$spread <- sets$spread[W$item]
    W$set <- ifelse(W$item %in% sets$high, "high", ifelse(W$item %in% sets$low, "low", ""))
    W$neutral <- W$item %in% sets$neutral
    W_all[[k]] <- W
    B_all[[k]] <- data.frame(J = J, d = d, est = EST_LEVELS, mu = base[EST_LEVELS, "mu"], v = base[EST_LEVELS, "v"],
                             d_star = base[EST_LEVELS, "d"], row.names = NULL, stringsAsFactors = FALSE)
  }
  out <- list(weights = do.call(rbind, W_all), prediction = do.call(rbind, P_all), baseline = do.call(rbind, B_all))
  saveRDS(out, f_out)
  write.csv(out$weights, file.path(cfg$dir_thy, "weights.csv"), row.names = FALSE)
  write.csv(out$prediction, file.path(cfg$dir_thy, "prediction.csv"), row.names = FALSE)
  write.csv(out$baseline, file.path(cfg$dir_thy, "baseline.csv"), row.names = FALSE)
  out
}
## Item sets of the theory stage for a given test length and true difference
theory_sets <- function(thy, J, d) {
  w <- thy$weights[thy$weights$J == J & abs(thy$weights$d - d) < 1e-8 & thy$weights$est == "GMM", ]
  list(high = w$item[w$set == "high"], low = w$item[w$set == "low"], neutral = neutral_items(J))
}
## Numerical checks at the true difference of the simulation: (a) pseudo-true values under
## noninvariance with a denser quadrature, (b) weights with a smaller difference step, and
## (c) the limit and weights of MML with a probit instead of a logistic response function.
run_checks <- function(thy) {
  f_out <- file.path(cfg$dir_thy, "numerical_checks.rds")
  if (file.exists(f_out)) { message("numerical checks: stored results reused"); return(readRDS(f_out)) }
  old_cfg <- cfg; old_GH <- GH
  on.exit({ cfg <<- old_cfg; GH <<- old_GH }, add = TRUE)
  rows <- list(); d <- cfg$sim_d
  add <- function(check, J, est, ref, alt, diff) {
    rows[[length(rows) + 1]] <<- data.frame(check = check, J = J, d = d, est = est, reference = ref, alternative = alt,
                                            abs_diff = diff, stringsAsFactors = FALSE)
  }
  wvec <- function(W, e) { w <- W[W$est == e, ]; w$weight[order(w$item)] }
  for (J in cfg$J_grid) {
    message(sprintf("numerical checks: J = %d [%s]", as.integer(J), format(Sys.time(), "%H:%M:%S")))
    pop0 <- make_pop(J, d); sets <- theory_sets(thy, J, d); popd <- dif_pop(pop0, "threshold", cfg$sim_dif, sets$high)
    W0 <- thy$weights[thy$weights$J == J & abs(thy$weights$d - d) < 1e-8, ]
    ref <- pseudo_true_pop(popd)
    GH <<- gauss_hermite(cfg$check_quad); alt <- pseudo_true_pop(popd); GH <<- old_GH
    for (e in EST_LEVELS) add("Pseudo-true value under noninvariance, denser quadrature", J, e, ref[e, "d"], alt[e, "d"], abs(alt[e, "d"] - ref[e, "d"]))
    tc <- old_cfg; tc$eps_weight <- old_cfg$check_eps; cfg <<- tc; W1 <- estimator_weights(pop0); cfg <<- old_cfg
    for (e in EST_LEVELS) add("Sum of weights and largest change in a weight, smaller step", J, e, sum(wvec(W0, e)), sum(wvec(W1, e)),
                              max(abs(wvec(W1, e) - wvec(W0, e))))
    tc <- old_cfg; tc$mml_link <- "probit"; cfg <<- tc
    b_pro <- pseudo_true_pop(pop0)["MML", "d"]; d_pro <- pseudo_true_pop(popd)["MML", "d"]; W2 <- estimator_weights(pop0)
    cfg <<- old_cfg
    b_log <- thy$baseline$d_star[thy$baseline$J == J & abs(thy$baseline$d - d) < 1e-8 & thy$baseline$est == "MML"]
    add("MML limit under invariance, logistic and probit", J, "MML", b_log, b_pro, abs(b_pro - b_log))
    add("MML limit under noninvariance, logistic and probit", J, "MML", ref["MML", "d"], d_pro, abs(d_pro - ref["MML", "d"]))
    add("MML sum of weights and largest change in a weight, logistic and probit", J, "MML", sum(wvec(W0, "MML")), sum(wvec(W2, "MML")),
        max(abs(wvec(W2, "MML") - wvec(W0, "MML"))))
  }
  out <- do.call(rbind, rows); saveRDS(out, f_out)
  write.csv(out, file.path(cfg$dir_thy, "numerical_checks.csv"), row.names = FALSE)
  out
}

## ============================ 6. Simulation stage ============================
## Five conditions: exact invariance; threshold DIF in the high-gap items, in the low-gap
## items, and in the neutral items; and a second factor that is identical in both groups,
## so that the one-factor model is misspecified within groups while the item parameters are
## equal across groups. In every condition, each estimator is evaluated against its exact
## pseudo-true value.
make_design <- function() {
  des <- expand.grid(n = cfg$n_grid, J = cfg$J_grid, d = cfg$sim_d, cond = SIM_CONDS, stringsAsFactors = FALSE)
  rownames(des) <- NULL; des
}
cell_key <- function(cell) sprintf("%d|%d|%.3f|%s", as.integer(cell$n), as.integer(cell$J), cell$d, cell$cond)
cell_population <- function(J, d, cond, thy) {
  pop <- make_pop(J, d); gamma <- numeric(J); sets <- theory_sets(thy, J, d)
  if (length(sets$high) == 0 || length(sets$low) == 0) stop("theory stage has no item sets for J = ", J, ", d = ", d)
  if (cond == "DIF, high weight gap") pop <- dif_pop(pop, "threshold", cfg$sim_dif, sets$high)
  if (cond == "DIF, low weight gap")  pop <- dif_pop(pop, "threshold", cfg$sim_dif, sets$low)
  if (cond == "DIF, neutral placement") pop <- dif_pop(pop, "threshold", cfg$sim_dif, sets$neutral)
  if (cond == "Second factor") gamma[(floor(J / 2) + 1):J] <- cfg$method_gamma
  list(pop = pop, gamma = gamma)
}
compute_targets <- function(thy) {
  f_out <- file.path(cfg$dir_sim, "targets.rds")
  if (file.exists(f_out)) { message("simulation targets: stored values reused"); return(readRDS(f_out)) }
  grid <- unique(design[, c("J", "d", "cond")]); rownames(grid) <- NULL
  message(sprintf("simulation targets: %d populations [%s]", nrow(grid), format(Sys.time(), "%H:%M:%S")))
  one <- function(k) {
    g <- grid[k, ]; cp <- cell_population(g$J, g$d, g$cond, thy)
    tg <- pseudo_true_pop(cp$pop, cp$gamma)[EST_LEVELS, "d"]
    data.frame(g, target_uls = tg[["ULS"]], target_wlsmv = tg[["WLSMV"]], target_mml = tg[["MML"]], target_gmm = tg[["GMM"]],
               row.names = NULL, stringsAsFactors = FALSE)
  }
  out <- par_rows(seq_len(nrow(grid)), one)
  if (any(is.na(out[, grep("^target_", names(out))])))
    message("simulation targets: some exact limits could not be computed; the affected estimators have no bias or coverage in those cells")
  saveRDS(out, f_out); write.csv(out, file.path(cfg$dir_sim, "targets.csv"), row.names = FALSE)
  out
}
run_cell <- function(i, thy, targets) {
  cell <- design[i, ]; f_out <- file.path(cfg$dir_sim, sprintf("cell_%03d.rds", i))
  if (file.exists(f_out)) {
    if (!identical(readRDS(f_out)$key, cell_key(cell)))
      stop("stored file ", f_out, " belongs to a different design; delete the folder '", cfg$dir_sim, "' or set cfg$clean_start = TRUE")
    message(sprintf("cell %d/%d: stored results reused", i, nrow(design))); return(invisible(NULL))
  }
  cp <- cell_population(cell$J, cell$d, cell$cond, thy)
  tg <- targets[targets$J == cell$J & abs(targets$d - cell$d) < 1e-8 & targets$cond == cell$cond, ]
  message(sprintf("cell %d/%d: n=%d J=%d d=%.1f %s | targets: ULS %.3f, WLSMV %.3f, MML %.3f, GMM %.3f | %d reps, %d core(s) [%s]",
                  i, nrow(design), as.integer(cell$n), as.integer(cell$J), cell$d, cell$cond,
                  tg$target_uls, tg$target_wlsmv, tg$target_mml, tg$target_gmm, as.integer(cfg$n_rep), as.integer(cfg$cores), format(Sys.time(), "%H:%M:%S")))
  f <- function(r) tryCatch(cbind(rep = r, analyze_sample(gen_data(cell$n, cp$pop, cp$gamma, seed = cfg$seed + 100000L * i + r))$row),
                            error = function(e) structure(conditionMessage(e), class = "sim_error"))
  reps <- par_lapply(seq_len(cfg$n_rep), f)
  ok <- vapply(reps, is.data.frame, logical(1)); errs <- unlist(lapply(reps[!ok], as.character))
  if (!any(ok)) stop("cell ", i, ": all replications failed: ", errs[1])
  if (any(!ok)) message(sprintf("  main-fit failures: %d (%.1f%%)", sum(!ok), 100 * mean(!ok)))
  saveRDS(list(key = cell_key(cell), cell = cell, targets = tg, results = do.call(rbind, reps[ok]),
               n_failed_main = sum(!ok), n_attempted = cfg$n_rep, errors = errs), f_out)
  invisible(NULL)
}
row_stats <- function(est, se, target) {
  ok <- !is.na(est) & !is.na(se); est <- est[ok]; se <- se[ok]
  if (length(est) < 2 || is.na(target)) return(c(mean = NA, bias = NA, emp_SD = NA, mean_SE = NA, SE_over_SD = NA, RMSE = NA, cover = NA, cover_mcse = NA, R_eff = length(est)))
  cv <- mean(abs(est - target) <= qnorm(.975) * se)
  c(mean = mean(est), bias = mean(est) - target, emp_SD = sd(est), mean_SE = mean(se), SE_over_SD = mean(se) / sd(est),
    RMSE = sqrt(mean((est - target)^2)), cover = cv, cover_mcse = sqrt(cv * (1 - cv) / length(est)), R_eff = length(est))
}
## One row per cell, estimator, and variance estimator; cell-level test results are repeated on each row
summarize_simulation <- function() {
  files <- list.files(cfg$dir_sim, "^cell_\\d+\\.rds$", full.names = TRUE); rows <- list()
  for (f in files) {
    o <- readRDS(f); r <- o$results; tg <- o$targets
    combos <- list(list("ULS", "Sandwich", r$d_uls, r$se_uls, tg$target_uls),
                   list("WLSMV", "Sandwich", r$d_wlsmv, r$se_wlsmv, tg$target_wlsmv),
                   list("MML", "Conventional", r$d_mml, r$se_mml, tg$target_mml),
                   list("MML", "Sandwich", r$d_mml, r$se_mml_sand, tg$target_mml),
                   list("GMM", "Conventional", r$d_gmm, r$se_gmm, tg$target_gmm),
                   list("GMM", "Sandwich", r$d_gmm, r$se_gmm_sand, tg$target_gmm))
    for (cb in combos) {
      st <- row_stats(cb[[3]], cb[[4]], cb[[5]])
      rows[[length(rows) + 1]] <- data.frame(o$cell, est = cb[[1]], variance = cb[[2]], target = cb[[5]], t(st),
                                             J_reject = mean(r$p_J < cfg$alpha), conf_reject = mean(r$p_conf < cfg$alpha, na.rm = TRUE),
                                             inv_reject = mean(r$p_inv < cfg$alpha, na.rm = TRUE),
                                             mean_J_conf = mean(r$J_conf, na.rm = TRUE), df_conf = r$df_conf[which(!is.na(r$df_conf))[1]],
                                             mean_D_inv = mean(r$D_inv, na.rm = TRUE), df_inv = r$df_inv[which(!is.na(r$df_inv))[1]],
                                             fail_main = o$n_failed_main / o$n_attempted, fail_part = mean(r$fail_part), fail_uls = mean(r$fail_uls), fail_wlsmv = mean(r$fail_wlsmv),
                                             fail_mml = mean(r$fail_mml), fail_mml_sand = mean(r$fail_mml_sand), fail_gmm_sand = mean(r$fail_rob),
                                             row.names = NULL, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}
run_simulation <- function(thy) {
  targets <- compute_targets(thy)
  message("simulation: ", nrow(design), " cells x ", cfg$n_rep, " replications; lavaan = ", cfg$use_lavaan, "; mirt = ", cfg$use_mirt)
  for (i in seq_len(nrow(design))) run_cell(i, thy, targets)
  summ <- summarize_simulation()
  write.csv(summ, file.path(cfg$dir_sim, "summary.csv"), row.names = FALSE); saveRDS(summ, file.path(cfg$dir_sim, "summary.rds"))
  summ
}

## ============================= 7. Empirical stage ============================
download_rse <- function() {
  zipf <- file.path(cfg$dir_emp, "RSE.zip")
  if (!file.exists(zipf)) {
    ok <- tryCatch({ download.file(cfg$emp_url, zipf, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE)
    if (!ok) stop("Download failed. Place RSE.zip from ", cfg$emp_url, " into the folder '", cfg$dir_emp, "'")
  }
  unzip(zipf, exdir = file.path(cfg$dir_emp, "raw"), overwrite = TRUE)
  csv <- list.files(file.path(cfg$dir_emp, "raw"), "\\.csv$", recursive = TRUE, full.names = TRUE)[1]
  raw <- read.delim(csv, stringsAsFactors = FALSE)
  if (!all(paste0("Q", 1:10) %in% names(raw))) raw <- read.csv(csv, stringsAsFactors = FALSE)
  raw
}
prepare_rse <- function(raw) {
  items <- paste0("Q", 1:10); stopifnot(all(items %in% names(raw)), "gender" %in% names(raw))
  d <- raw[raw$gender %in% c(1, 2), c(items, "gender", "age")]; n1 <- nrow(d)
  d <- d[apply(d[, items], 1, function(r) all(r %in% 1:4)), ]; n2 <- nrow(d)
  d <- d[!is.na(d$age) & d$age >= 13 & d$age <= 90, ]
  flow <- data.frame(step = c("Records in the file", "Recorded gender female or male", "All ten items answered",
                              "Reported age between 13 and 90 years"), n = c(nrow(raw), n1, n2, nrow(d)), stringsAsFactors = FALSE)
  flow$excluded <- c(0, -diff(flow$n))
  d[, paste0("Q", cfg$emp_neg_items)] <- 5 - d[, paste0("Q", cfg$emp_neg_items)]   # high score = high self-esteem
  X <- (d[, items] >= 3) * 1L                      # 1 = one of the two more positive categories
  g <- as.integer(d$gender == 1)                   # 0 = female (reference group), 1 = male (focal group)
  list(X = X, g = g, flow = flow)
}
## Analysis of one item set: estimates with conventional and sandwich standard errors, the
## partition of the overidentification statistic, the item-implied differences, the weights
## of each estimator at the fitted invariant model, and the first-order prediction of each
## estimate from the weights and the item-implied pairs.
analyze_scale <- function(X, g, label, item_ids = seq_len(ncol(X))) {
  X <- as.matrix(X); S <- mom_from_data(X, g); J <- S$J; ix <- S$ix; z <- qnorm(.975)
  message(sprintf("empirical: %s (%d items, n = %d); fitting [%s]", label, J, S$n, format(Sys.time(), "%H:%M:%S")))
  a <- analyze_sample(S); r <- a$row; fit <- a$fit
  if (is.null(a$part)) stop("the configural model could not be fit for: ", label)
  imp <- implied_from_fit(a$part$cf, S)
  pop_hat <- list(J = J, tau0 = fit$phi[ix$tau[[1]]], lam0 = fit$phi[ix$lam[[1]]], tau1 = fit$phi[ix$tau[[1]]],
                  lam1 = fit$phi[ix$lam[[1]]], mu = fit$phi[ix$mu], v = fit$phi[ix$v], w = S$w)
  W <- estimator_weights(pop_hat); base <- pseudo_true_pop(pop_hat)
  pred <- first_order(imp$mu_j, imp$v_j, pop_hat$mu, pop_hat$v, W, base)
  wide <- sapply(EST_LEVELS, function(e) { w <- W[W$est == e, ]; w$weight[order(w$item)] })
  estimates <- data.frame(scale = label, est = c("ULS", "WLSMV", "MML", "MML", "GMM", "GMM"),
                          variance = c("Sandwich", "Sandwich", "Conventional", "Sandwich", "Conventional", "Sandwich"),
                          estimate = c(r$d_uls, r$d_wlsmv, r$d_mml, r$d_mml, r$d_gmm, r$d_gmm),
                          se = c(r$se_uls, r$se_wlsmv, r$se_mml, r$se_mml_sand, r$se_gmm, r$se_gmm_sand), stringsAsFactors = FALSE)
  point <- c(ULS = r$d_uls, WLSMV = r$d_wlsmv, MML = r$d_mml, GMM = r$d_gmm)
  estimates$ci_low <- estimates$estimate - z * estimates$se; estimates$ci_high <- estimates$estimate + z * estimates$se
  list(label = label, estimates = estimates,
       representation = data.frame(scale = label, est = EST_LEVELS, estimate = unname(point[EST_LEVELS]),
                                   predicted = unname(pred[EST_LEVELS]), sum_weights = unname(colSums(wide)), stringsAsFactors = FALSE),
       items = data.frame(scale = label, item = item_ids, endorse_ref = colMeans(X[g == 0, , drop = FALSE]),
                          endorse_foc = colMeans(X[g == 1, , drop = FALSE]), tau = pop_hat$tau0, lambda = pop_hat$lam0,
                          mu_j = imp$mu_j, v_j = imp$v_j, d_j = imp$d_j, se_d = imp$se_d,
                          w_uls = wide[, "ULS"], w_wlsmv = wide[, "WLSMV"], w_mml = wide[, "MML"], w_gmm = wide[, "GMM"], row.names = NULL, stringsAsFactors = FALSE),
       partition = data.frame(scale = label, n_ref = sum(g == 0), n_foc = sum(g == 1), items = J,
                              J_invariant = r$J_inv, df_invariant = r$df_J, p_invariant = r$p_J,
                              J_configural = r$J_conf, df_configural = r$df_conf, p_configural = r$p_conf,
                              D_invariance = r$D_inv, df_invariance = r$df_inv, p_invariance = r$p_inv, stringsAsFactors = FALSE))
}
## All items and the positively worded items, which are free of the wording method factor
analyze_empirical <- function(X, g) {
  pos <- setdiff(seq_len(ncol(X)), cfg$emp_neg_items)
  parts <- list(analyze_scale(X, g, "All items"), analyze_scale(X[, pos, drop = FALSE], g, "Positively worded items", pos))
  bind <- function(nm) do.call(rbind, lapply(parts, function(p) p[[nm]]))
  list(estimates = bind("estimates"), representation = bind("representation"), items = bind("items"), partition = bind("partition"))
}
run_empirical <- function() {
  f_out <- file.path(cfg$dir_emp, "empirical_results.rds")
  if (file.exists(f_out)) { message("empirical: stored results reused"); return(readRDS(f_out)) }
  message("empirical: downloading and preparing the Rosenberg Self-Esteem Scale data")
  prep <- prepare_rse(download_rse()); saveRDS(prep, file.path(cfg$dir_emp, "rse_clean.rds"))
  out <- analyze_empirical(prep$X, prep$g); out$sample_flow <- prep$flow; saveRDS(out, f_out)
  for (nm in names(out)) write.csv(out[[nm]], file.path(cfg$dir_emp, paste0(nm, ".csv")), row.names = FALSE)
  out
}

## ================================ 8. Tables ==================================
df_to_md <- function(df, digits = 3) {
  f <- function(x) if (is.numeric(x)) formatC(x, digits = digits, format = "f") else as.character(x)
  m <- as.data.frame(lapply(df, f), stringsAsFactors = FALSE)
  paste(c(paste("|", paste(names(df), collapse = " | "), "|"), paste("|", paste(rep("---", ncol(df)), collapse = " | "), "|"),
          apply(m, 1, function(r) paste("|", paste(r, collapse = " | "), "|"))), collapse = "\n")
}
save_table <- function(df, name, digits = 3) {
  write.csv(df, file.path(cfg$dir_tab, paste0(name, ".csv")), row.names = FALSE)
  writeLines(df_to_md(df, digits), file.path(cfg$dir_tab, paste0(name, ".md")))
}
## Writes one table. A failure is reported and does not stop the remaining tables.
try_tab <- function(name, expr, digits = 3) {
  tryCatch({ save_table(expr, name, digits); message("saved table ", name) },
           error = function(e) message("table ", name, " skipped: ", conditionMessage(e)))
}
## One column per estimator
est_wide <- function(x, keys, value, prefix) {
  out <- unique(x[, keys, drop = FALSE]); rownames(out) <- NULL
  for (e in EST_LEVELS) {
    xe <- x[x$est == e, c(keys, value)]; names(xe)[length(keys) + 1] <- paste(prefix, tolower(e), sep = "_")
    out <- merge(out, xe, by = keys, all.x = TRUE, sort = FALSE)
  }
  out[do.call(order, unname(as.list(out[, keys, drop = FALSE]))), , drop = FALSE]
}

make_tables <- function(thy, summ, emp, chk = NULL) {
  if (!is.null(thy)) {
    W <- thy$weights; P <- thy$prediction
    ## Table 1: weights of each estimator on the item-implied differences
    try_tab("table1_estimator_weights", est_wide(W, c("J", "d", "item", "tau", "lambda", "set", "neutral"), "weight", "weight"), digits = 4)
    ## Table 2: the weights sum to one, and the derivatives of (mu*, v*) sum to the identity matrix
    try_tab("table2_weight_sums", {
      s <- aggregate(cbind(weight, a11, a12, a21, a22, dd_dv) ~ J + d + est, data = W, FUN = sum)
      names(s)[4:9] <- c("sum_weight", "sum_a11", "sum_a12", "sum_a21", "sum_a22", "sum_dd_dv")
      s$dd_dv_expected <- -s$d / 4          # derivative of d with respect to the common variance at v = 1
      s[order(s$J, s$d, match(s$est, EST_LEVELS)), ] }, digits = 4)
    ## Table 3: departure of each estimator's weights from equal weighting (1 / J per item)
    try_tab("table3_equal_weighting", {
      eq <- do.call(rbind, lapply(split(W, list(W$J, W$d, W$est), drop = TRUE), function(x)
        data.frame(J = x$J[1], d = x$d[1], est = x$est[1], equal_weight = 1 / x$J[1],
                   min_weight = min(x$weight), max_weight = max(x$weight), sd_weight = sd(x$weight),
                   max_abs_deviation = max(abs(x$weight - 1 / x$J[1])),
                   cor_with_loading = cor(x$weight, x$lambda), cor_with_abs_threshold = cor(x$weight, abs(x$tau)),
                   stringsAsFactors = FALSE)))
      eq <- eq[order(eq$J, eq$d, match(eq$est, EST_LEVELS)), ]; rownames(eq) <- NULL; eq }, digits = 4)
    ## Table 4: exact pseudo-true values and their first-order prediction
    try_tab("table4_first_order_prediction", {
      p <- P[order(P$J, P$d, P$type, P$set, P$size, match(P$est, EST_LEVELS)), ]
      p$displacement <- p$exact - p$d; p$predicted_displacement <- p$predicted - p$d; p$error <- p$predicted - p$exact
      p[, c("J", "d", "type", "set", "size", "est", "exact", "predicted", "displacement", "predicted_displacement", "error")] }, digits = 4)
    ## Table 5: gap between estimators by placement of the DIF
    try_tab("table5_estimator_gap", {
      p <- P[P$type == "threshold", ]; ex <- est_wide(p, c("J", "d", "set", "size"), "exact", "exact")
      pr <- est_wide(p, c("J", "d", "set", "size"), "predicted", "pred"); g <- merge(ex, pr, by = c("J", "d", "set", "size"), sort = FALSE)
      g$gap_exact <- apply(g[, paste0("exact_", tolower(EST_LEVELS))], 1, function(v) diff(range(v, na.rm = TRUE)))
      g$gap_predicted <- apply(g[, paste0("pred_", tolower(EST_LEVELS))], 1, function(v) diff(range(v, na.rm = TRUE)))
      g[order(g$J, g$d, g$set, g$size), ] }, digits = 4)
  }
  if (!is.null(summ)) {
    ord <- function(x) x[order(match(x$cond, SIM_CONDS), x$J, x$n, match(x$est, EST_LEVELS), x$variance), ]
    ## Table 6: estimation and inference about each estimator's pseudo-true value
    try_tab("table6_simulation_inference", ord(summ)[, c("cond", "J", "n", "est", "variance", "target", "mean", "bias", "emp_SD",
                                                         "mean_SE", "SE_over_SD", "RMSE", "cover", "cover_mcse", "R_eff")])
    ## Table 7: partition of the overidentification statistic
    try_tab("table7_partition_test", {
      s <- ord(summ[summ$est == "GMM" & summ$variance == "Conventional", ])
      s[, c("cond", "J", "n", "J_reject", "conf_reject", "mean_J_conf", "df_conf", "inv_reject", "mean_D_inv", "df_inv")] })
    try_tab("tableS1_failure_rates", {
      s <- ord(summ[summ$est == "GMM" & summ$variance == "Conventional", ])
      s[, c("cond", "J", "n", "fail_main", "fail_part", "fail_gmm_sand", "fail_uls", "fail_wlsmv", "fail_mml", "fail_mml_sand")] })
  }
  if (!is.null(emp)) {
    ## Tables 8 to 11: empirical illustration
    try_tab("table8_empirical_estimates", emp$estimates)
    try_tab("table9_empirical_partition", emp$partition)
    try_tab("table10_empirical_items", emp$items)
    try_tab("table11_empirical_representation", emp$representation, digits = 4)
    if (!is.null(emp$sample_flow)) try_tab("tableS3_sample_flow", emp$sample_flow, digits = 0)
  }
  if (!is.null(chk)) try_tab("tableS2_numerical_checks", chk, digits = 5)
  invisible(NULL)
}

## ================================ 9. Figures =================================
## One colour and one point shape per estimator in every figure
EST_COL   <- c(ULS = "#CC79A7", WLSMV = "#0072B2", MML = "#D55E00", GMM = "#009E73")
EST_SHAPE <- c(ULS = 18, WLSMV = 16, MML = 17, GMM = 15)
VAR_LTY   <- c(Conventional = "22", Sandwich = "solid")
PART_COL  <- c("Configural part" = "#000000", "Invariance part" = "#888888")
est_scales <- function() list(scale_colour_manual(values = EST_COL, drop = FALSE), scale_shape_manual(values = EST_SHAPE, drop = FALSE))
base_theme <- function() {
  theme_bw(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank(),
                                   strip.background = element_rect(fill = "grey92"), legend.title = element_blank())
}
n_lab <- function(n) {
  lev <- format(sort(unique(n)), big.mark = ",", trim = TRUE, scientific = FALSE)
  factor(format(n, big.mark = ",", trim = TRUE, scientific = FALSE), levels = lev)
}
J_lab <- function(J) factor(paste0("J = ", J), levels = paste0("J = ", sort(unique(J))))
est_fac <- function(e) factor(e, levels = EST_LEVELS)
## Draws and saves one figure. A failure is reported and does not stop the remaining figures.
try_fig <- function(name, expr, w = 7, h = 5) {
  tryCatch({ p <- expr; ggsave(file.path(cfg$dir_fig, paste0(name, ".png")), plot = p, width = w, height = h, dpi = 300)
  message("saved figure ", name) },
  error = function(e) message("figure ", name, " skipped: ", conditionMessage(e)))
}

make_figures <- function(thy, summ, emp) {
  if (!HAS_GG) { message("ggplot2 not available; figures skipped"); return(invisible(NULL)) }
  if (!is.null(thy)) {
    ## Figure 1: weights of each estimator on the item-implied differences (common vertical axis)
    try_fig("fig1_estimator_weights", {
      f <- thy$weights[!is.na(thy$weights$weight), ]
      f$Estimator <- est_fac(f$est); f$Jlab <- J_lab(f$J); f$dlab <- paste0("d = ", f$d); f$equal <- 1 / f$J
      ggplot(f, aes(x = factor(item), y = weight, colour = Estimator, shape = Estimator, group = Estimator)) +
        geom_hline(aes(yintercept = equal), linetype = 3, colour = "grey50") + geom_line() + geom_point(size = 2) +
        facet_grid(dlab ~ Jlab, scales = "free_x", space = "free_x") + est_scales() +
        labs(x = "Item (ordered by threshold)", y = "Weight on the item-implied difference") + base_theme()
    }, w = 7.5, h = 1.3 + 2.2 * length(unique(thy$weights$d)))
    ## Figure 2: exact displacement of the pseudo-true value and its first-order prediction
    ## (common vertical axis; the horizontal axis is the size of DIF in each panel)
    try_fig("fig2_first_order_prediction", {
      p <- thy$prediction[!is.na(thy$prediction$exact), ]
      labs_panel <- c("threshold high" = "Threshold DIF,\nhigh weight gap", "threshold low" = "Threshold DIF,\nlow weight gap",
                      "threshold neutral" = "Threshold DIF,\nneutral placement", "opposite neutral" = "Opposite threshold DIF,\nneutral placement",
                      "loading high" = "Loading DIF,\nhigh weight gap")
      p$panel <- factor(unname(labs_panel[paste(p$type, p$set)]), levels = unname(labs_panel))
      p$x <- ifelse(p$type == "loading", 1 - p$size, p$size)
      rl <- unique(p[order(p$J, p$d), c("J", "d")])
      p$row <- factor(sprintf("J = %d, d = %.1f", as.integer(p$J), p$d), levels = sprintf("J = %d, d = %.1f", as.integer(rl$J), rl$d))
      p$Estimator <- est_fac(p$est)
      long <- rbind(data.frame(p[, c("panel", "row", "x", "Estimator")], Value = "Exact", y = p$exact - p$d),
                    data.frame(p[, c("panel", "row", "x", "Estimator")], Value = "First-order prediction", y = p$predicted - p$d))
      long$Value <- factor(long$Value, levels = c("Exact", "First-order prediction"))
      ggplot(long, aes(x = x, y = y, colour = Estimator, linetype = Value, group = interaction(Estimator, Value))) +
        geom_hline(yintercept = 0, colour = "grey60") + geom_line() +
        geom_point(data = long[long$Value == "Exact", ], aes(shape = Estimator), size = 1.8) +
        facet_grid(row ~ panel, scales = "free_x") + est_scales() +
        scale_linetype_manual(values = c("Exact" = "solid", "First-order prediction" = "22")) +
        labs(x = "Size of DIF (threshold shift, or proportional reduction of the loading)",
             y = "Displacement of the pseudo-true value") + base_theme() + theme(legend.box = "vertical")
    }, w = 10.5, h = 1.6 + 1.7 * nrow(unique(thy$prediction[, c("J", "d")])))
  }
  if (!is.null(summ)) {
    summ$condlab <- factor(summ$cond, levels = SIM_CONDS); summ$Jlab <- J_lab(summ$J); summ$nlab <- n_lab(summ$n)
    summ$Estimator <- est_fac(summ$est); summ$Variance <- factor(summ$variance, levels = c("Conventional", "Sandwich"))
    ## Figure 3: coverage of each estimator's pseudo-true value (common vertical axis)
    try_fig("fig3_coverage", {
      f <- summ[!is.na(summ$cover), ]; lo <- min(0.80, floor(min(f$cover) * 20) / 20)
      ggplot(f, aes(x = nlab, y = cover, colour = Estimator, shape = Estimator, linetype = Variance, group = interaction(Estimator, Variance))) +
        geom_hline(yintercept = 0.95, linetype = 3, colour = "grey50") + geom_line() + geom_point(size = 2) +
        facet_grid(Jlab ~ condlab) + est_scales() + scale_linetype_manual(values = VAR_LTY, drop = FALSE) +
        coord_cartesian(ylim = c(lo, 1)) +
        labs(x = "Sample size per group", y = "Coverage of nominal 95% intervals") + base_theme() + theme(legend.box = "vertical")
    }, w = 10, h = 1.8 + 2.0 * length(unique(summ$J)))
    ## Figure 4: accuracy of the standard errors (common vertical axis)
    try_fig("fig4_se_accuracy", {
      f <- summ[!is.na(summ$SE_over_SD), ]; rng <- range(c(f$SE_over_SD, 1)); pad <- 0.05
      ggplot(f, aes(x = nlab, y = SE_over_SD, colour = Estimator, shape = Estimator, linetype = Variance, group = interaction(Estimator, Variance))) +
        geom_hline(yintercept = 1, linetype = 3, colour = "grey50") + geom_line() + geom_point(size = 2) +
        facet_grid(Jlab ~ condlab) + est_scales() + scale_linetype_manual(values = VAR_LTY, drop = FALSE) +
        coord_cartesian(ylim = c(rng[1] - pad, rng[2] + pad)) +
        labs(x = "Sample size per group", y = "Mean standard error / empirical standard deviation") + base_theme() + theme(legend.box = "vertical")
    }, w = 10, h = 1.8 + 2.0 * length(unique(summ$J)))
    ## Figure 5: rejection rates of the two parts of the overidentification statistic (axis from 0 to 1)
    try_fig("fig5_partition_test", {
      s <- summ[summ$est == "GMM" & summ$variance == "Conventional", ]
      keys <- s[, c("condlab", "Jlab", "nlab")]
      long <- rbind(data.frame(keys, Part = "Configural part", reject = s$conf_reject),
                    data.frame(keys, Part = "Invariance part", reject = s$inv_reject))
      long$Part <- factor(long$Part, levels = names(PART_COL))
      ggplot(long, aes(x = nlab, y = reject, colour = Part, shape = Part, group = Part)) +
        geom_hline(yintercept = cfg$alpha, linetype = 3, colour = "grey50") + geom_line() + geom_point(size = 2) +
        facet_grid(Jlab ~ condlab) + scale_colour_manual(values = PART_COL) + scale_shape_manual(values = c(16, 1)) +
        coord_cartesian(ylim = c(0, 1)) +
        labs(x = "Sample size per group", y = "Rejection rate at the .05 level") + base_theme()
    }, w = 10, h = 1.6 + 2.0 * length(unique(summ$J)))
  }
  if (!is.null(emp)) {
    sc_lev <- unique(emp$items$scale)
    ## Figure 6: item-implied differences with 95% intervals and the estimates (common horizontal axis)
    try_fig("fig6_empirical_item_differences", {
      it <- emp$items; it$scale <- factor(it$scale, levels = sc_lev)
      it$lo <- it$d_j - qnorm(.975) * it$se_d; it$hi <- it$d_j + qnorm(.975) * it$se_d
      it$itemlab <- factor(paste("Item", it$item), levels = rev(paste("Item", sort(unique(it$item)))))
      rp <- emp$representation; rp$scale <- factor(rp$scale, levels = sc_lev); rp$Estimator <- est_fac(rp$est)
      ggplot(it, aes(x = d_j, y = itemlab)) +
        geom_vline(data = rp, aes(xintercept = estimate, colour = Estimator)) +
        geom_segment(aes(x = lo, xend = hi, yend = itemlab), colour = "grey30") + geom_point(size = 2, colour = "grey10") +
        facet_grid(scale ~ ., scales = "free_y", space = "free_y") + scale_colour_manual(values = EST_COL, drop = FALSE) +
        labs(x = "Item-implied standardized difference (focal minus reference group)", y = NULL) + base_theme()
    }, w = 7, h = 6)
    ## Figure 7: weights of each estimator at the fitted model (common vertical axis)
    try_fig("fig7_empirical_weights", {
      it <- emp$items
      long <- rbind(data.frame(it[, c("scale", "item")], est = "ULS", weight = it$w_uls),
                    data.frame(it[, c("scale", "item")], est = "WLSMV", weight = it$w_wlsmv),
                    data.frame(it[, c("scale", "item")], est = "MML", weight = it$w_mml),
                    data.frame(it[, c("scale", "item")], est = "GMM", weight = it$w_gmm))
      long <- long[!is.na(long$weight), ]; long$Estimator <- est_fac(long$est); long$scale <- factor(long$scale, levels = sc_lev)
      ggplot(long, aes(x = factor(item), y = weight, colour = Estimator, shape = Estimator, group = Estimator)) +
        geom_hline(yintercept = 0, colour = "grey60") + geom_line() + geom_point(size = 2) +
        facet_grid(. ~ scale, scales = "free_x", space = "free_x") + est_scales() +
        labs(x = "Item", y = "Weight on the item-implied difference") + base_theme()
    }, w = 7.5, h = 3.8)
  }
  invisible(NULL)
}

## ================================= 10. Main ==================================
## All stages. Stored results in the output folders are reused.
run_pipeline <- function(emp_fun = run_empirical) {
  thy <- NULL; summ <- NULL; emp <- NULL; chk <- NULL
  f_thy <- file.path(cfg$dir_thy, "theory.rds"); f_summ <- file.path(cfg$dir_sim, "summary.rds")
  f_emp <- file.path(cfg$dir_emp, "empirical_results.rds"); f_chk <- file.path(cfg$dir_thy, "numerical_checks.rds")
  if (cfg$run_theory) {
    thy <- run_theory()
    chk <- tryCatch(run_checks(thy), error = function(e) { message("numerical checks failed: ", conditionMessage(e)); NULL })
  } else {
    if (file.exists(f_thy)) thy <- readRDS(f_thy)
    if (file.exists(f_chk)) chk <- readRDS(f_chk)
  }
  if (cfg$run_simulation) {
    if (is.null(thy)) stop("the simulation stage needs the theory stage; set cfg$run_theory = TRUE")
    summ <- run_simulation(thy)
  } else if (file.exists(f_summ)) {
    summ <- readRDS(f_summ)
  }
  if (cfg$run_empirical) {
    emp <- tryCatch(emp_fun(), error = function(e) { message("empirical stage failed: ", conditionMessage(e)); NULL })
  } else if (file.exists(f_emp)) {
    emp <- readRDS(f_emp)
  }
  if (cfg$make_outputs) { make_tables(thy, summ, emp, chk); make_figures(thy, summ, emp) }
  list(thy = thy, summ = summ, emp = emp, chk = chk)
}
## Short end-to-end test of every stage with a small design in a temporary folder. It stops
## the run before the full analysis starts if a stage does not work. The empirical stage is
## tested on simulated data with ten items, so nothing is downloaded.
preflight <- function() {
  message("preflight: testing every stage with a small design [", format(Sys.time(), "%H:%M:%S"), "]")
  old_cfg <- cfg; old_design <- design
  on.exit({ cfg <<- old_cfg; design <<- old_design }, add = TRUE)
  tmp <- file.path(tempdir(), paste0("preflight_", format(Sys.time(), "%Y%m%d%H%M%S")))
  tc <- cfg
  tc$J_grid <- 5; tc$d_grid <- 0.4; tc$grid_threshold <- c(0.25, 0.50); tc$grid_loading <- 0.70
  tc$dif_prop <- 0.40; tc$check_quad <- 101L          # two noninvariant items of five, so that every placement is exercised
  tc$n_rep <- 2L * as.integer(cfg$cores); tc$n_grid <- 500; tc$sim_d <- 0.4
  tc$run_theory <- TRUE; tc$run_simulation <- TRUE; tc$run_empirical <- TRUE; tc$make_outputs <- TRUE
  tc$dir_thy <- file.path(tmp, "theory"); tc$dir_sim <- file.path(tmp, "simulation"); tc$dir_emp <- file.path(tmp, "empirical")
  tc$dir_tab <- file.path(tmp, "tables"); tc$dir_fig <- file.path(tmp, "figures")
  cfg <<- tc; design <<- make_design(); ensure_dirs()
  fake_empirical <- function() {
    pop <- dif_pop(make_pop(10, 0.2), "threshold", 0.3, c(2, 7)); S <- gen_data(2000, pop, numeric(10), seed = cfg$seed + 98000000L)
    analyze_empirical(S$I[, 1:10, drop = FALSE], S$g)
  }
  res <- run_pipeline(emp_fun = fake_empirical)
  if (is.null(res$thy) || any(is.na(res$thy$weights$weight[res$thy$weights$est != "MML"]))) stop("preflight: the theory stage did not return weights for WLSMV and GMM")
  if (all(is.na(res$thy$weights$weight[res$thy$weights$est == "MML"]))) stop("preflight: the theory stage did not return weights for MML")
  if (is.null(res$summ) || !nrow(res$summ)) stop("preflight: the simulation stage returned no results")
  for (e in EST_LEVELS) if (all(is.na(res$summ$mean[res$summ$est == e]))) stop("preflight: no estimates for ", e)
  if (all(is.na(res$summ$conf_reject))) stop("preflight: the partition test returned no results")
  if (is.null(res$emp)) stop("preflight: the empirical stage failed")
  if (is.null(res$chk)) stop("preflight: the numerical checks failed")
  sf <- res$summ[res$summ$cond == "Second factor", ]
  if (all(is.na(sf$target))) stop("preflight: no exact limits in the second-factor condition")
  message("preflight: exact limits in the second-factor condition: ",
          paste(sprintf("%s %.3f", sf$est[!duplicated(sf$est)], sf$target[!duplicated(sf$est)]), collapse = ", "))
  sw <- aggregate(weight ~ est, data = res$thy$weights, FUN = sum)
  message("preflight: sum of weights by estimator (should be close to 1): ", paste(sprintf("%s %.3f", sw$est, sw$weight), collapse = ", "))
  if (all(is.na(res$summ$mean_SE[res$summ$est == "MML" & res$summ$variance == "Sandwich"])))
    message("preflight: the sandwich standard error of MML is not available; MML is reported with the conventional standard error only")
  n_tab <- length(list.files(cfg$dir_tab, "\\.csv$")); n_fig <- length(list.files(cfg$dir_fig, "\\.png$"))
  message(sprintf("preflight: finished with %d tables and %d figures [%s]", n_tab, n_fig, format(Sys.time(), "%H:%M:%S")))
  if (n_tab == 0) stop("preflight: no table could be written")
  if (HAS_GG && n_fig == 0) warning("preflight: no figure could be written; the analysis continues and figures can be drawn later from the stored results")
  unlink(tmp, recursive = TRUE)
  invisible(TRUE)
}

design <- make_design()
if (!isTRUE(getOption("es.skip_main"))) {
  t0 <- Sys.time()
  if (isTRUE(cfg$clean_start)) unlink(all_dirs(), recursive = TRUE)
  ensure_dirs()
  message(sprintf("simulation design: %d cells, %d replications each, %d parallel worker(s)", nrow(design), as.integer(cfg$n_rep), as.integer(cfg$cores)))
  consistency_check()
  if (isTRUE(cfg$preflight)) preflight()
  res <- run_pipeline()
  stop_cluster()
  writeLines(capture.output(sessionInfo()), file.path(cfg$dir_sim, "session_info.txt"))
  if (!is.null(res$emp)) { cat("\nEmpirical estimates\n"); print(res$emp$estimates, digits = 3, row.names = FALSE)
    cat("\nPartition of the overidentification statistic\n"); print(res$emp$partition, digits = 4, row.names = FALSE) }
  message("Done in ", format(round(difftime(Sys.time(), t0, units = "hours"), 2)), ". Results: ", paste(all_dirs(), collapse = ", "))
}