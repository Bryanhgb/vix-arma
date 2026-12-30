# Previsions hors echantillon a parametres figes, origines glissantes sur le test
horizons <- c(1, 5, 21)
resultats <- NULL; couverture <- NULL; dm <- NULL
dy <- diff(d$y)

for (h in horizons) {
  orig <- n_app:(n - h)                 # information disponible jusqu'a t0
  cible <- d$x[orig + h]
  s_cible <- d$s[orig + h]              # saisonnalite : calendrier connu

  p_arma <- prevision_arma(d$y, M$mu, M$phi, M$theta, orig, h) + s_cible
  # Modele en differences : y[t0+h] = y[t0] + somme des differences prevues
  cumul <- 0
  for (k in 1:h) cumul <- cumul +
    prevision_arma(dy, MD$mu, MD$phi, MD$theta, orig - 1, k)
  p_diff <- d$y[orig] + cumul + s_cible

  preds <- list("Marche aleatoire" = d$x[orig],
                "Moyenne apprentissage" = rep(mean(d$x[app]), length(orig)),
                "ARMA niveau" = p_arma,
                "ARMA differences" = p_diff)
  err <- lapply(preds, function(p) cible - p)
  resultats <- rbind(resultats, data.frame(h = h, Modele = names(err),
    RMSE = sapply(err, rmse), MAE = sapply(err, mae),
    "Ratio RMSE / MA" = sapply(err, rmse) / rmse(err[[1]]), check.names = FALSE))
  for (nom in c("ARMA niveau", "ARMA differences")) {
    t_dm <- diebold_mariano(err[["Marche aleatoire"]], err[[nom]], h)
    dm <- rbind(dm, data.frame(h = h, Modele = nom, DM = t_dm["stat"], p = t_dm["p"]))
  }

  # Intervalle gaussien a 95 % du modele en niveau
  sd_h <- sqrt(M$fit$sigma2 * sum(psi_arma(M$phi, M$theta, h)^2))
  dedans <- abs(err[["ARMA niveau"]]) <= 1.96 * sd_h
  au_dessus <- err[["ARMA niveau"]] > 1.96 * sd_h
  couverture <- rbind(couverture, data.frame(h = h, couverture = mean(dedans),
    au_dessus = mean(au_dessus), en_dessous = mean(!dedans & !au_dessus),
    demi_largeur = 1.96 * sd_h))

  if (h == 1) {
    figure("prevision.pdf")
    k <- which(format(d$DATE[orig + h], "%Y") == "2025")
    plot(d$DATE[orig + h][k], exp(cible[k]), type = "l", xlab = "", ylab = "VIX",
         main = "Prevision a 1 jour et intervalle a 95 %, annee 2025",
         ylim = range(exp(c(p_arma[k] - 1.96 * sd_h, p_arma[k] + 1.96 * sd_h, cible[k]))))
    lines(d$DATE[orig + h][k], exp(p_arma[k]), col = "red")
    lines(d$DATE[orig + h][k], exp(p_arma[k] - 1.96 * sd_h), col = "grey50", lty = 2)
    lines(d$DATE[orig + h][k], exp(p_arma[k] + 1.96 * sd_h), col = "grey50", lty = 2)
    legend("topright", c("Observe", "Prevision", "IC 95 %"),
           col = c("black", "red", "grey50"), lty = c(1, 1, 2), bty = "n")
    dev.off()
  }
}

fmt <- resultats
fmt[, 3:5] <- round(fmt[, 3:5], 4)
tableau_tex(fmt, "previsions.tex")
tableau_tex(data.frame(h = dm$h, Modele = dm$Modele, DM = round(dm$DM, 2),
                       "p-valeur" = signif(dm$p, 2), check.names = FALSE), "dm.tex")
tableau_tex(data.frame(h = couverture$h,
  "Couverture (%)" = round(100 * couverture$couverture, 1),
  "Sorties hautes (%)" = round(100 * couverture$au_dessus, 1),
  "Sorties basses (%)" = round(100 * couverture$en_dessous, 1),
  "Demi-largeur (log)" = round(couverture$demi_largeur, 3), check.names = FALSE),
  "couverture.tex")
print(resultats, row.names = FALSE); print(dm, row.names = FALSE); print(couverture)
