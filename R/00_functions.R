# Outils du cours, codes a la main (R de base uniquement).

# Autocorrelation empirique rho(h), h = 0..H
acf_emp <- function(x, H) {
  n <- length(x); d <- x - mean(x); g0 <- sum(d^2)
  sapply(0:H, function(h) sum(d[1:(n - h)] * d[(1 + h):n]) / g0)
}

# Autocorrelation partielle par l'algorithme de Durbin-Levinson (retards 1..H)
pacf_dl <- function(x, H) {
  rho <- acf_emp(x, H)[-1]
  pac <- numeric(H); phi <- numeric(0)
  for (k in 1:H) {
    if (k == 1) {
      a <- rho[1]
    } else {
      a <- (rho[k] - sum(phi * rho[(k - 1):1])) / (1 - sum(phi * rho[1:(k - 1)]))
    }
    phi <- c(phi - a * rev(phi), a)
    pac[k] <- a
  }
  pac
}

# Test de Ljung-Box ; fitdf = p + q retire des degres de liberte
ljung_box <- function(x, H, fitdf = 0) {
  n <- length(x); r <- acf_emp(x, H)[-1]
  Q <- n * (n + 2) * sum(r^2 / (n - seq_len(H)))
  c(Q = Q, df = H - fitdf, p = pchisq(Q, H - fitdf, lower.tail = FALSE))
}

# Estimateur de Yule-Walker d'un AR(p)
yule_walker <- function(x, p) {
  rho <- acf_emp(x, p)
  solve(toeplitz(rho[1:p]), rho[2:(p + 1)])
}

# Moindres carres d'un AR(p) avec constante
ar_ols <- function(x, p) {
  M <- embed(x, p + 1)
  A <- cbind(1, M[, -1, drop = FALSE])
  as.numeric(solve(crossprod(A), crossprod(A, M[, 1])))
}

# Moyenne mobile centree de longueur impaire k (NA aux bords)
mm_centree <- function(x, k) {
  stopifnot(k %% 2 == 1)
  as.numeric(stats::filter(x, rep(1 / k, k), sides = 2))
}

# Innovations d'un ARMA(p,q) a parametres fixes (initialisees a 0)
innovations_arma <- function(x, mu, phi, theta) {
  n <- length(x); p <- length(phi); q <- length(theta)
  z <- x - mu; e <- numeric(n)
  for (t in seq_len(n)) {
    ar <- if (p > 0 && t > p) sum(phi * z[t - seq_len(p)]) else 0
    ma <- 0
    if (q > 0) for (j in seq_len(q)) if (t > j) ma <- ma + theta[j] * e[t - j]
    e[t] <- if (t > p) z[t] - ar - ma else 0
  }
  e
}

# Prevision a horizon h depuis chaque date origine (indices dans x).
# Recursion : les innovations futures sont remplacees par 0.
prevision_arma <- function(x, mu, phi, theta, origines, h) {
  e <- innovations_arma(x, mu, phi, theta)
  z <- x - mu; p <- length(phi); q <- length(theta)
  sapply(origines, function(t0) {
    zz <- z[seq_len(t0)]; ee <- e[seq_len(t0)]
    for (k in seq_len(h)) {
      m <- length(zz)
      ar <- if (p > 0) sum(phi * zz[m + 1 - seq_len(p)]) else 0
      ma <- if (q > 0) sum(theta * ee[m + 1 - seq_len(q)]) else 0
      zz <- c(zz, ar + ma); ee <- c(ee, 0)
    }
    mu + zz[t0 + h]
  })
}

# Coefficients psi de la representation MA(infini) : psi_0..psi_{h-1}
psi_arma <- function(phi, theta, h) {
  psi <- c(1, numeric(h - 1))
  if (h > 1) for (j in 1:(h - 1)) {
    v <- if (j <= length(theta)) theta[j] else 0
    for (i in seq_along(phi)) if (j - i >= 0) v <- v + phi[i] * psi[j - i + 1]
    psi[j + 1] <- v
  }
  psi
}

rmse <- function(e) sqrt(mean(e^2))
mae  <- function(e) mean(abs(e))
asymetrie <- function(x) mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5
kurtosis  <- function(x) mean((x - mean(x))^4) / mean((x - mean(x))^2)^2

# Diebold-Mariano (perte quadratique), variance a long terme a noyau de Bartlett.
# Statistique > 0 : le modele 2 est meilleur que le modele 1.
diebold_mariano <- function(e1, e2, h) {
  d <- e1^2 - e2^2; n <- length(d); L <- max(h - 1, floor(n^(1 / 3)))
  dc <- d - mean(d)
  v <- sum(dc^2) / n
  for (k in 1:L) v <- v + 2 * (1 - k / (L + 1)) * sum(dc[-(1:k)] * dc[1:(n - k)]) / n
  stat <- mean(d) / sqrt(v / n)
  c(stat = stat, p = 2 * pnorm(-abs(stat)))
}

# Ecriture d'un tableau LaTeX (aucune sortie R brute dans le rapport)
tableau_tex <- function(df, fichier) {
  esc <- function(s) gsub("([_%])", "\\\\\\1", s)
  lignes <- apply(as.matrix(format(df)), 1, function(r) paste(esc(trimws(r)), collapse = " & "))
  writeLines(c(sprintf("\\begin{tabular}{l%s}", strrep("r", ncol(df) - 1)), "\\toprule",
               paste(paste(esc(names(df)), collapse = " & "), "\\\\"), "\\midrule",
               paste(lignes, "\\\\"), "\\bottomrule", "\\end{tabular}"),
             file.path("output/tables", fichier))
}

figure <- function(nom, w = 8, h = 4) {
  pdf(file.path("output/figures", nom), width = w, height = h)
  par(mar = c(4, 4, 2, 1), cex = 0.9)
}

barres_acf <- function(r, n, titre) {
  lim <- 1.96 / sqrt(n)
  plot(seq_along(r), r, type = "h", xlab = "Retard", ylab = "", main = titre,
       ylim = range(c(r, -lim, lim)))
  abline(h = c(-lim, 0, lim), lty = c(2, 1, 2), col = c("blue", "black", "blue"))
}
