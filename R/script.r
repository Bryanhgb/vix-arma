# 0. Mise en place ----

# Recupere le dossier du script quel que soit le mode de lancement
# (Rscript, source(), RStudio ligne par ligne, ou repertoire courant).
trouver_dossier <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) {
    p <- sub("^--file=", "", f)
    if (!file.exists(p)) p <- gsub("~+~", " ", p, fixed = TRUE)
    if (file.exists(p)) return(dirname(normalizePath(p, mustWork = TRUE)))
  }

  for (i in rev(seq_len(sys.nframe()))) {
    ofile <- sys.frame(i)$ofile
    if (is.character(ofile) && length(ofile) == 1 && nzchar(ofile) && file.exists(ofile)) {
      return(dirname(normalizePath(ofile, mustWork = TRUE)))
    }
  }

  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (is.character(p) && length(p) == 1 && nzchar(p) && file.exists(p)) {
      return(dirname(normalizePath(p, mustWork = TRUE)))
    }
  }

  normalizePath(getwd(), mustWork = TRUE)
}

dossier    <- trouver_dossier()
csv_path   <- file.path(dossier, "vix_daily.csv")
dir_tables <- file.path(dossier, "output", "tables")
dir_figs   <- file.path(dossier, "output", "figures")

if (!file.exists(csv_path)) {
  stop("Fichier introuvable : ", csv_path,
       " (placer vix_daily.csv dans le meme dossier que ce script).", call. = FALSE)
}

dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_figs,   recursive = TRUE, showWarnings = FALSE)


# 1. Fonctions auxiliaires (outils du cours) ----

# -- Series temporelles et tests

# Autocorrelation empirique rho(0..H) ; recodee ici pour retourner un simple
# vecteur numerique en gardant rho(0) = 1 (sans passer par l'objet acf de R).
acf_emp <- function(x, H) {
  n <- length(x)
  d <- x - mean(x)
  g0 <- sum(d^2)
  sapply(0:H, function(h) sum(d[1:(n - h)] * d[(1 + h):n]) / g0)
}

# PACF aux retards 1..H par Durbin-Levinson, calculee a partir de acf_emp.
pacf_dl <- function(x, H) {
  rho <- acf_emp(x, H)[-1]
  pac <- numeric(H)
  phi <- numeric(0)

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

# Test de Ljung-Box jusqu'au retard H ; fitdf (= p + q sur des residus ARMA)
# corrige les degres de liberte du chi2.
ljung_box <- function(x, H, fitdf = 0) {
  n <- length(x)
  r <- acf_emp(x, H)[-1]
  Q <- n * (n + 2) * sum(r^2 / (n - seq_len(H)))
  df <- H - fitdf
  c(Q = Q, df = df, p = pchisq(Q, df, lower.tail = FALSE))
}

# Moyenne mobile centree de longueur impaire k : sert a isoler la tendance
# locale avant d'estimer les coefficients saisonniers (NA aux bords).
mm_centree <- function(x, k) {
  stopifnot(k %% 2 == 1)
  as.numeric(stats::filter(x, rep(1 / k, k), sides = 2))
}

# Dickey-Fuller augmente (hors cours), avec constante et k retards, pour
# completer l'inspection graphique de la stationnarite.
adf <- function(z, k = 5) {
  dz <- diff(z)
  M <- embed(dz, k + 1)
  niveau <- z[(k + 1):(length(z) - 1)]
  reg <- lm(M[, 1] ~ niveau + M[, -1])
  unname(coef(summary(reg))["niveau", "t value"])
}

# -- Estimation et selection ARMA

# Estimateurs AR(p) de Yule-Walker et MCO (avec constante) : utilises comme
# controle croise face au maximum de vraisemblance sur un AR(3).
yule_walker <- function(x, p) {
  rho <- acf_emp(x, p)
  solve(toeplitz(rho[1:p]), rho[2:(p + 1)])
}

ar_ols <- function(x, p) {
  M <- embed(x, p + 1)
  X <- cbind(1, M[, -1, drop = FALSE])
  as.numeric(solve(crossprod(X), crossprod(X, M[, 1])))
}

# Encapsule arima() en ML pour renvoyer NULL en cas d'echec numerique sans
# interrompre le balayage de la grille.
ajuste <- function(z, p, q) {
  tryCatch(
    arima(z, order = c(p, 0, q), method = "ML", optim.control = list(maxit = 1000)),
    error = function(e) NULL
  )
}

# Verifie causalite (AR) et inversibilite (MA) ; la marge 1.001 ecarte les
# modeles quasiment sur le cercle unite.
racines_ok <- function(phi, theta) {
  ok_ar <- length(phi) == 0 || all(Mod(polyroot(c(1, -phi))) > 1.001)
  ok_ma <- length(theta) == 0 || all(Mod(polyroot(c(1, theta))) > 1.001)
  ok_ar && ok_ma
}

# Balaye tous les ARMA(p, q) jusqu'a (pmax, qmax), ignore les non-convergences
# et trie par BIC croissant pour preparer la regle de selection.
grille <- function(z, pmax = 4, qmax = 4) {
  res <- list()
  for (p in 0:pmax) {
    for (q in 0:qmax) {
      m <- suppressWarnings(ajuste(z, p, q))
      if (is.null(m) || m$code != 0) next
      co <- coef(m)
      phi <- unname(co[seq_len(p)])
      theta <- unname(co[p + seq_len(q)])
      lb <- if (p + q < 20) unname(ljung_box(residuals(m), 20, p + q)["p"]) else NA
      res[[paste(p, q, sep = "_")]] <- data.frame(
        p = p, q = q, AIC = AIC(m), BIC = BIC(m),
        valide = racines_ok(phi, theta), LB20 = lb
      )
    }
  }
  if (length(res) == 0) stop("Aucun modele ARMA n'a converge.", call. = FALSE)
  out <- do.call(rbind, res)
  rownames(out) <- NULL
  out[order(out$BIC), ]
}

# Garde et arrondit les 5 meilleurs modeles valides d'une grille (export LaTeX).
top <- function(g) {
  g <- head(g[g$valide, ], 5)
  data.frame(
    p = g$p, q = g$q, AIC = round(g$AIC, 1), BIC = round(g$BIC, 1),
    "p-valeur LB(20)" = signif(g$LB20, 2), check.names = FALSE
  )
}

# Retient le modele valide au BIC minimal, le reajuste et range ses parametres
# dans une liste facile a passer aux fonctions de prevision.
choisir <- function(z, g) {
  valides <- g[g$valide, ]
  if (nrow(valides) == 0) stop("Aucun modele causal et inversible trouve.", call. = FALSE)
  b <- valides[1, ]
  m <- ajuste(z, b$p, b$q)
  co <- coef(m)
  list(
    p = b$p, q = b$q, fit = m,
    mu = unname(co["intercept"]),
    phi = unname(co[seq_len(b$p)]),
    theta = unname(co[b$p + seq_len(b$q)])
  )
}

# -- Innovations et previsions

# Reconstruit les innovations d'un ARMA a parametres figes (initialisees a 0)
# afin de calculer les previsions sur le test sans reestimer le modele.
innovations_arma <- function(x, mu, phi, theta) {
  n <- length(x)
  p <- length(phi)
  q <- length(theta)
  z <- x - mu
  e <- numeric(n)
  if (n <= p) return(e)

  for (t in (p + 1):n) {
    ar <- if (p > 0) sum(phi * z[t - seq_len(p)]) else 0
    m <- min(q, t - 1)
    ma <- if (m > 0) sum(theta[seq_len(m)] * e[t - seq_len(m)]) else 0
    e[t] <- z[t] - ar - ma
  }
  e
}

# Prevision recursive a horizon h depuis chaque date origine ; les innovations
# futures sont remplacees par 0.
prevision_arma <- function(x, mu, phi, theta, origines, h) {
  e <- innovations_arma(x, mu, phi, theta)
  z <- x - mu
  p <- length(phi)
  q <- length(theta)

  sapply(origines, function(t0) {
    zz <- c(z[seq_len(t0)], numeric(h))
    ee <- c(e[seq_len(t0)], numeric(h))
    for (k in seq_len(h)) {
      t <- t0 + k
      ar <- if (p > 0) sum(phi * zz[t - seq_len(p)]) else 0
      ma <- if (q > 0) sum(theta * ee[t - seq_len(q)]) else 0
      zz[t] <- ar + ma
    }
    mu + zz[t0 + h]
  })
}

# Coefficients psi_0..psi_{h-1} de la representation MA(infini) : servent a
# calculer la variance de l'erreur de prevision a horizon h.
psi_arma <- function(phi, theta, h) {
  psi <- c(1, numeric(h - 1))
  p <- length(phi)
  q <- length(theta)
  if (h <= 1) return(psi)

  for (j in 1:(h - 1)) {
    ma <- if (j <= q) theta[j] else 0
    m <- min(p, j)
    ar <- if (m > 0) sum(phi[seq_len(m)] * psi[j - seq_len(m) + 1]) else 0
    psi[j + 1] <- ma + ar
  }
  psi
}

# -- Metriques d'erreur, moments et Diebold-Mariano

# Criteres d'erreur (RMSE penalise davantage les gros ecarts que MAE).
rmse <- function(e) sqrt(mean(e^2))
mae  <- function(e) mean(abs(e))

# Moments centres reduits d'ordre 3 et 4 (kurtosis brut = 3 sous normalite)
# pour quantifier l'ecart des residus a la loi gaussienne.
asymetrie <- function(x) { d <- x - mean(x); mean(d^3) / mean(d^2)^1.5 }
kurtosis  <- function(x) { d <- x - mean(x); mean(d^4) / mean(d^2)^2 }

# Test de Diebold-Mariano en perte quadratique, variance de long terme a noyau
# de Bartlett. Stat > 0 : le modele 2 fait mieux que le modele 1.
diebold_mariano <- function(e1, e2, h) {
  d <- e1^2 - e2^2
  n <- length(d)
  L <- max(h - 1, floor(n^(1 / 3)))
  dc <- d - mean(d)
  v <- sum(dc^2) / n

  for (k in seq_len(L)) {
    v <- v + 2 * (1 - k / (L + 1)) * sum(dc[(k + 1):n] * dc[1:(n - k)]) / n
  }
  stat <- mean(d) / sqrt(v / n)
  c(stat = stat, p = 2 * pnorm(-abs(stat)))
}

# -- Exports LaTeX et figures

# Ecrit un tableau LaTeX (booktabs) en echappant _ et % pour eviter d'inserer
# des sorties R brutes dans le rapport.
tableau_tex <- function(df, fichier, out_dir = dir_tables) {
  esc <- function(s) gsub("([_%])", "\\\\\\1", s)
  lignes <- apply(as.matrix(format(df)), 1, function(r) {
    paste(esc(trimws(r)), collapse = " & ")
  })
  writeLines(c(
    sprintf("\\begin{tabular}{l%s}", strrep("r", ncol(df) - 1)),
    "\\toprule",
    paste(paste(esc(names(df)), collapse = " & "), "\\\\"),
    "\\midrule",
    paste(lignes, "\\\\"),
    "\\bottomrule",
    "\\end{tabular}"
  ), file.path(out_dir, fichier))
}

# Ouvre un PDF dans output/figures avec les memes marges pour tout le rapport.
figure <- function(nom, w = 8, h = 4, out_dir = dir_figs) {
  pdf(file.path(out_dir, nom), width = w, height = h)
  par(mar = c(4, 4, 2, 1), cex = 0.9)
}

# Correlogramme en batons avec bande de confiance a 95 % (+/- 1.96 / sqrt(n)).
barres_acf <- function(r, n, titre) {
  lim <- 1.96 / sqrt(n)
  plot(seq_along(r), r, type = "h", xlab = "Retard", ylab = "", main = titre,
       ylim = range(c(r, -lim, lim)))
  abline(h = c(-lim, 0, lim), lty = c(2, 1, 2), col = c("blue", "black", "blue"))
}


# 2. Import, controles et decoupage ----

brut <- read.csv(csv_path, stringsAsFactors = FALSE)
if (!all(c("DATE", "CLOSE") %in% names(brut))) {
  stop("Colonnes 'DATE' et 'CLOSE' attendues dans vix_daily.csv (separateur ',').",
       call. = FALSE)
}
brut$DATE <- as.Date(brut$DATE)

controles <- data.frame(
  Controle = c("Lignes du fichier", "Valeurs manquantes", "Dates en double",
               "Clotures <= 0", "Dates non triees"),
  Resultat = c(nrow(brut), sum(is.na(brut)), sum(duplicated(brut$DATE)),
               sum(brut$CLOSE <= 0, na.rm = TRUE), sum(diff(brut$DATE) <= 0, na.rm = TRUE))
)

# Fenetre d'etude figee (reproductibilite)
d <- brut[!is.na(brut$DATE) &
            brut$DATE >= as.Date("2010-01-01") &
            brut$DATE <= as.Date("2026-12-28"), ]
d <- d[order(d$DATE), ]
d <- d[!duplicated(d$DATE) & !is.na(d$CLOSE), ]
d$x <- log(d$CLOSE)
d$jour <- factor(as.POSIXlt(d$DATE)$wday, levels = 1:5,
                 labels = c("Lun", "Mar", "Mer", "Jeu", "Ven"))
stopifnot(!any(is.na(d$jour)))

# Coupure fixee a priori : apprentissage 2010-2022, test 2023-2026
n <- nrow(d)
n_app <- sum(d$DATE <= as.Date("2022-12-31"))
app <- 1:n_app
test <- (n_app + 1):n
an <- as.integer(format(d$DATE, "%Y"))

controles <- rbind(controles, data.frame(
  Controle = c("Observations retenues", "Apprentissage", "Test", "Ecarts de plus de 4 jours"),
  Resultat = c(n, n_app, n - n_app, sum(diff(d$DATE) > 4))
))
tableau_tex(controles, "controles.tex")


# 3. Exploration et desaisonnalisation ----

figure("series.pdf", 8, 5)
par(mfrow = c(2, 1))
plot(d$DATE, d$CLOSE, type = "l", xlab = "", ylab = "VIX", main = "Cloture du VIX")
abline(v = d$DATE[n_app], col = "red", lty = 2)
plot(d$DATE, d$x, type = "l", xlab = "", ylab = "log VIX", main = "Logarithme du VIX")
abline(v = d$DATE[n_app], col = "red", lty = 2)
dev.off()

# Moyenne vs ecart-type par mois : verifie si le log stabilise la variance
mois <- format(d$DATE, "%Y-%m")
m1 <- tapply(d$CLOSE, mois, mean); s1 <- tapply(d$CLOSE, mois, sd)
m2 <- tapply(d$x, mois, mean);     s2 <- tapply(d$x, mois, sd)

figure("variance.pdf")
par(mfrow = c(1, 2))
plot(m1, s1, xlab = "Moyenne mensuelle", ylab = "Ecart-type", main = "VIX")
abline(lm(s1 ~ m1), col = "red")
plot(m2, s2, xlab = "Moyenne mensuelle", ylab = "Ecart-type", main = "log VIX")
abline(lm(s2 ~ m2), col = "red")
dev.off()

cor_var <- c(niveau = cor(m1, s1), log = cor(m2, s2))
tableau_tex(data.frame(Serie = c("VIX", "log VIX"), Correlation = round(cor_var, 2)),
            "variance.tex")

# Statistiques par sous-periode
per <- cut(an, c(2009, 2013, 2017, 2021, 2026),
           labels = c("2010-2013", "2014-2017", "2018-2021", "2022-2026"))
tableau_tex(data.frame(
  Periode = levels(per),
  Moyenne = round(as.numeric(tapply(d$x, per, mean)), 3),
  Variance = round(as.numeric(tapply(d$x, per, var)), 3),
  "rho(1)" = round(sapply(split(d$x, per), function(z) acf_emp(z, 1)[2]), 3),
  check.names = FALSE
), "sous_periodes.tex")

# Tendance lineaire descriptive sur l'apprentissage
t_app <- app / 252
reg <- lm(d$x[app] ~ t_app)
pente <- coef(reg)[2]
r2_tendance <- summary(reg)$r.squared

# ACF / PACF sur le niveau et les differences premieres
dx <- diff(d$x[app])
figure("acf_niveau.pdf", 8, 5)
par(mfrow = c(2, 2))
barres_acf(acf_emp(d$x[app], 100)[-1], n_app, "ACF log VIX")
barres_acf(pacf_dl(d$x[app], 30), n_app, "PACF log VIX")
barres_acf(acf_emp(dx, 30)[-1], length(dx), "ACF des differences")
barres_acf(pacf_dl(dx, 30), length(dx), "PACF des differences")
dev.off()

# Effet jour de semaine (variations moyennes sur l'apprentissage)
j_dx <- d$jour[app][-1]
moy_j <- tapply(dx, j_dx, mean)
se_j <- tapply(dx, j_dx, sd) / sqrt(tapply(dx, j_dx, length))
tableau_tex(data.frame(
  Jour = names(moy_j),
  "Variation moyenne (%)" = round(100 * as.numeric(moy_j), 2),
  "t" = round(as.numeric(moy_j / se_j), 1),
  check.names = FALSE
), "jours.tex")

# Decomposition du cours : MM(5), puis effet jour centre estime sur l'apprentissage seul
ecart <- d$x[app] - mm_centree(d$x[app], 5)
s_jour <- tapply(ecart, d$jour[app], mean, na.rm = TRUE)
s_jour <- s_jour - mean(s_jour)
d$s <- as.numeric(s_jour[as.integer(d$jour)])
d$y <- d$x - d$s

figure("saisonnalite.pdf")
par(mfrow = c(1, 2))
barplot(100 * s_jour, main = "Coefficients saisonniers (%)")
barres_acf(acf_emp(diff(d$y[app]), 30)[-1], n_app - 1, "ACF diff. desaisonnalisees")
dev.off()

# Saisonnalite annuelle : moyennes mensuelles centrees annee par annee
m_an <- tapply(d$x[app], list(an[app], as.integer(format(d$DATE[app], "%m"))), mean)
figure("mensuel.pdf")
boxplot(sweep(m_an, 1, rowMeans(m_an)), xlab = "Mois",
        main = "log VIX mensuel, centre par annee (2010-2022)")
abline(h = 0, lty = 2)
dev.off()


# 4. Selection ARMA(p, q) et diagnostic ----

y <- d$y[app]
gr_niveau <- grille(y)
gr_diff <- grille(diff(y))
print(head(gr_niveau, 8), row.names = FALSE)
print(head(gr_diff, 8), row.names = FALSE)

tableau_tex(top(gr_niveau), "grille_niveau.tex")
tableau_tex(top(gr_diff), "grille_diff.tex")

# Regle fixee a priori : BIC minimal parmi les modeles causaux et inversibles
M  <- choisir(y, gr_niveau)
MD <- choisir(diff(y), gr_diff)

se <- sqrt(diag(M$fit$var.coef))
tableau_tex(data.frame(
  Parametre = names(coef(M$fit)),
  Estimation = round(unname(coef(M$fit)), 4),
  "Ecart-type" = round(unname(se), 4),
  check.names = FALSE
), "coefficients.tex")

# Controle croise des estimateurs sur un AR(3)
yw  <- yule_walker(y, 3)
ols <- ar_ols(y, 3)[-1]
ml  <- unname(coef(ajuste(y, 3, 0))[1:3])
tableau_tex(data.frame(
  Coefficient = paste0("phi", 1:3),
  "Yule-Walker" = round(yw, 4),
  MCO = round(ols, 4),
  "Max. vraisemblance" = round(ml, 4),
  check.names = FALSE
), "estimateurs.tex")

# Diagnostic des residus
res <- as.numeric(residuals(M$fit))
figure("residus.pdf", 8, 6)
par(mfrow = c(2, 2))
plot(d$DATE[app], res, type = "l", xlab = "", ylab = "", main = "Residus")
barres_acf(acf_emp(res, 30)[-1], n_app, "ACF des residus")
barres_acf(acf_emp(res^2, 30)[-1], n_app, "ACF des residus au carre")
qqnorm(res, main = "QQ-plot gaussien")
qqline(res, col = "red")
dev.off()

lb <- rbind(
  ljung_box(res, 10, M$p + M$q),
  ljung_box(res, 20, M$p + M$q),
  ljung_box(res^2, 10),
  ljung_box(res^2, 20)
)
tableau_tex(data.frame(
  Serie = c("Residus", "Residus", "Carres", "Carres"),
  H = c(10, 20, 10, 20), Q = round(lb[, "Q"], 1),
  "p-valeur" = signif(lb[, "p"], 2), check.names = FALSE
), "ljung_box.tex")
forme <- c(asymetrie = asymetrie(res), kurtosis = kurtosis(res))


# 5. Previsions hors echantillon ----

# Parametres figes sur l'apprentissage, origines glissantes sur la periode de test
horizons <- c(1, 5, 21)
dy <- diff(d$y)
res_list <- list()
dm_list <- list()
couv_list <- list()

for (h in horizons) {
  orig <- n_app:(n - h)
  cible <- d$x[orig + h]
  s_cible <- d$s[orig + h] # calendrier connu

  p_arma <- prevision_arma(d$y, M$mu, M$phi, M$theta, orig, h) + s_cible

  # En differences : y[t0+h] = y[t0] + somme des variations prevues
  cumul <- 0
  for (k in 1:h) cumul <- cumul + prevision_arma(dy, MD$mu, MD$phi, MD$theta, orig - 1, k)
  p_diff <- d$y[orig] + cumul + s_cible

  preds <- list(
    "Marche aleatoire"      = d$x[orig],
    "Moyenne apprentissage" = rep(mean(d$x[app]), length(orig)),
    "ARMA niveau"           = p_arma,
    "ARMA differences"      = p_diff
  )
  err <- lapply(preds, function(p) cible - p)
  rmses <- sapply(err, rmse)

  res_list[[as.character(h)]] <- data.frame(
    h = h, Modele = names(err), RMSE = rmses, MAE = sapply(err, mae),
    "Ratio RMSE / MA" = rmses / rmses[1], check.names = FALSE, row.names = NULL
  )

  for (nom in c("ARMA niveau", "ARMA differences")) {
    t_dm <- diebold_mariano(err[["Marche aleatoire"]], err[[nom]], h)
    dm_list[[paste(h, nom)]] <- data.frame(
      h = h, Modele = nom, DM = unname(t_dm["stat"]), p = unname(t_dm["p"]),
      row.names = NULL
    )
  }

  # Intervalle gaussien a 95 % du modele en niveau
  sd_h <- sqrt(M$fit$sigma2 * sum(psi_arma(M$phi, M$theta, h)^2))
  seuil <- 1.96 * sd_h
  e_niv <- err[["ARMA niveau"]]
  haut <- e_niv > seuil
  bas <- e_niv < -seuil

  couv_list[[as.character(h)]] <- data.frame(
    h = h, couverture = mean(!haut & !bas),
    au_dessus = mean(haut), en_dessous = mean(bas),
    demi_largeur = seuil, row.names = NULL
  )

  if (h == 1) {
    k <- which(an[orig + h] == 2025)
    if (length(k) > 0) {
      figure("prevision.pdf")
      dt <- d$DATE[orig + h][k]
      plot(dt, exp(cible[k]), type = "l", xlab = "", ylab = "VIX",
           main = "Prevision a 1 jour et intervalle a 95 %, annee 2025",
           ylim = range(exp(c(p_arma[k] - seuil, p_arma[k] + seuil, cible[k]))))
      lines(dt, exp(p_arma[k]), col = "red")
      lines(dt, exp(p_arma[k] - seuil), col = "grey50", lty = 2)
      lines(dt, exp(p_arma[k] + seuil), col = "grey50", lty = 2)
      legend("topright", c("Observe", "Prevision", "IC 95 %"),
             col = c("black", "red", "grey50"), lty = c(1, 1, 2), bty = "n")
      dev.off()
    }
  }
}

resultats  <- do.call(rbind, unname(res_list))
dm         <- do.call(rbind, unname(dm_list))
couverture <- do.call(rbind, unname(couv_list))

fmt <- resultats
fmt[, 3:5] <- round(fmt[, 3:5], 4)
tableau_tex(fmt, "previsions.tex")
tableau_tex(data.frame(h = dm$h, Modele = dm$Modele, DM = round(dm$DM, 2),
                       "p-valeur" = signif(dm$p, 2), check.names = FALSE), "dm.tex")
tableau_tex(data.frame(
  h = couverture$h,
  "Couverture (%)" = round(100 * couverture$couverture, 1),
  "Sorties hautes (%)" = round(100 * couverture$au_dessus, 1),
  "Sorties basses (%)" = round(100 * couverture$en_dessous, 1),
  "Demi-largeur (log)" = round(couverture$demi_largeur, 3),
  check.names = FALSE
), "couverture.tex")

print(resultats, row.names = FALSE)
print(dm, row.names = FALSE)
print(couverture)


# 6. Verifications complementaires ----

# 1. Racine unitaire (ADF)
stat_adf <- adf(y)

# 2. Persistance : inverse des racines AR et demi-vie dominante
rac <- sort(Mod(1 / polyroot(c(1, -M$phi))), decreasing = TRUE)
demi_vie <- log(0.5) / log(rac[1])

tableau_tex(data.frame(
  Quantite = c("Statistique ADF", "Racine AR dominante",
               "Seconde racine AR", "Demi-vie (seances)"),
  Valeur = round(c(stat_adf, rac[1], rac[2], demi_vie), 3)
), "persistance.tex")

# 3. Ablation : apport de la desaisonnalisation en prevision
m_brut <- ajuste(d$x[app], M$p, M$q)
co_brut <- coef(m_brut)
abl_list <- list()

for (h in horizons) {
  orig <- n_app:(n - h)
  cible <- d$x[orig + h]
  p_brut <- prevision_arma(d$x, unname(co_brut["intercept"]),
                           unname(co_brut[seq_len(M$p)]),
                           unname(co_brut[M$p + seq_len(M$q)]), orig, h)
  p_sais <- prevision_arma(d$y, M$mu, M$phi, M$theta, orig, h) + d$s[orig + h]
  abl_list[[as.character(h)]] <- data.frame(
    h = h, "Sans saisonnalite" = rmse(cible - p_brut),
    "Avec saisonnalite" = rmse(cible - p_sais),
    DM = unname(diebold_mariano(cible - p_brut, cible - p_sais, h)["stat"]),
    check.names = FALSE, row.names = NULL
  )
}

abl <- do.call(rbind, unname(abl_list))
abl[, 2:4] <- round(abl[, 2:4], 4)
tableau_tex(abl, "ablation.tex")

# 4. Persistance de l'effet jour sur le test
jours_test <- tapply(diff(d$x[test]), d$jour[test][-1], mean)

print(abl)
print(c(adf = stat_adf, r1 = rac[1], r2 = rac[2], demi_vie = demi_vie))
print(100 * jours_test)
print(100 * s_jour)
print(c(pente = unname(pente), r2 = r2_tendance))
print(forme)
print(d$DATE[which(diff(d$DATE) > 4)])

message("Termine. Sorties dans : ", file.path(dossier, "output"))
