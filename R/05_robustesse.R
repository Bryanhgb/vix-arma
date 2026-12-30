# 1. Racine unitaire : Dickey-Fuller augmente (HORS COURS), avec constante, k = 5
adf <- function(z, k = 5) {
  dz <- diff(z); M <- embed(dz, k + 1)
  niveau <- z[(k + 1):(length(z) - 1)]
  reg <- lm(M[, 1] ~ niveau + M[, -1])
  unname(coef(summary(reg))["niveau", "t value"])
}
stat_adf <- adf(y)

# 2. Persistance : racines du polynome AR et demi-vie de la composante dominante
rac <- sort(Mod(1 / polyroot(c(1, -M$phi))), decreasing = TRUE)
demi_vie <- log(0.5) / log(rac[1])

# 3. Ablation : la desaisonnalisation ameliore-t-elle la prevision ?
m_brut <- ajuste(d$x[app], M$p, M$q); co <- coef(m_brut)
abl <- NULL
for (h in horizons) {
  orig <- n_app:(n - h); cible <- d$x[orig + h]
  p_brut <- prevision_arma(d$x, co["intercept"], co[seq_len(M$p)],
                           co[M$p + seq_len(M$q)], orig, h)
  p_sais <- prevision_arma(d$y, M$mu, M$phi, M$theta, orig, h) + d$s[orig + h]
  abl <- rbind(abl, data.frame(h = h, "Sans saisonnalite" = rmse(cible - p_brut),
    "Avec saisonnalite" = rmse(cible - p_sais),
    DM = unname(diebold_mariano(cible - p_brut, cible - p_sais, h)["stat"]),
    check.names = FALSE))
}
abl[, 2:4] <- round(abl[, 2:4], 4)
tableau_tex(abl, "ablation.tex")

# 4. L'effet jour de semaine persiste-t-il sur la periode de test ?
jours_test <- tapply(diff(d$x[test]), d$jour[test][-1], mean)

tableau_tex(data.frame(Quantite = c("Statistique ADF", "Racine AR dominante",
    "Seconde racine AR", "Demi-vie (seances)"),
  Valeur = round(c(stat_adf, rac[1], rac[2], demi_vie), 3)), "persistance.tex")
print(abl); print(c(adf = stat_adf, r1 = rac[1], r2 = rac[2], demi_vie = demi_vie))
print(100 * jours_test); print(100 * s_jour); print(c(pente = unname(pente), r2 = r2_tendance)); print(forme)
print(d$DATE[which(diff(d$DATE) > 4)])
