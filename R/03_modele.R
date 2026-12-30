# Selection ARMA(p,q) sur la serie desaisonnalisee (apprentissage seulement)
y <- d$y[app]

ajuste <- function(z, p, q) {
  tryCatch(arima(z, order = c(p, 0, q), method = "ML",
                 optim.control = list(maxit = 1000)), error = function(e) NULL)
}
racines_ok <- function(phi, theta) {
  ok_ar <- length(phi) == 0 || all(Mod(polyroot(c(1, -phi))) > 1.001)
  ok_ma <- length(theta) == 0 || all(Mod(polyroot(c(1, theta))) > 1.001)
  ok_ar && ok_ma
}
grille <- function(z, pmax = 4, qmax = 4) {
  res <- NULL
  for (p in 0:pmax) for (q in 0:qmax) {
    m <- suppressWarnings(ajuste(z, p, q))
    if (is.null(m) || m$code != 0) next
    co <- coef(m)
    phi <- unname(co[seq_len(p)]); theta <- unname(co[p + seq_len(q)])
    res <- rbind(res, data.frame(p = p, q = q, AIC = AIC(m), BIC = BIC(m),
                 valide = racines_ok(phi, theta),
                 LB20 = if (p + q < 20) ljung_box(residuals(m), 20, p + q)["p"] else NA))
  }
  res[order(res$BIC), ]
}

gr_niveau <- grille(y)
gr_diff   <- grille(diff(y))
print(head(gr_niveau, 8), row.names = FALSE); print(head(gr_diff, 8), row.names = FALSE)

top <- function(g) {
  g <- head(g[g$valide, ], 5)
  data.frame(p = g$p, q = g$q, AIC = round(g$AIC, 1), BIC = round(g$BIC, 1),
             "p-valeur LB(20)" = signif(g$LB20, 2), check.names = FALSE)
}
tableau_tex(top(gr_niveau), "grille_niveau.tex")
tableau_tex(top(gr_diff), "grille_diff.tex")

# Regle fixee a priori : BIC minimal parmi les modeles causaux et inversibles
choisir <- function(z, g) {
  b <- g[g$valide, ][1, ]
  m <- ajuste(z, b$p, b$q); co <- coef(m)
  list(p = b$p, q = b$q, fit = m, mu = unname(co["intercept"]),
       phi = unname(co[seq_len(b$p)]), theta = unname(co[b$p + seq_len(b$q)]))
}
M  <- choisir(y, gr_niveau)          # modele sur le niveau
MD <- choisir(diff(y), gr_diff)      # modele sur les differences

se <- sqrt(diag(M$fit$var.coef))
tableau_tex(data.frame(Parametre = names(coef(M$fit)),
  Estimation = round(unname(coef(M$fit)), 4),
  "Ecart-type" = round(unname(se), 4), check.names = FALSE), "coefficients.tex")

# Controle croise des estimateurs sur un AR(3)
yw <- yule_walker(y, 3); ols <- ar_ols(y, 3)[-1]
ml <- unname(coef(ajuste(y, 3, 0))[1:3])
tableau_tex(data.frame(Coefficient = paste0("phi", 1:3), "Yule-Walker" = round(yw, 4),
  MCO = round(ols, 4), "Max. vraisemblance" = round(ml, 4), check.names = FALSE),
  "estimateurs.tex")

# Diagnostic des residus
res <- as.numeric(residuals(M$fit))
figure("residus.pdf", 8, 6); par(mfrow = c(2, 2))
plot(d$DATE[app], res, type = "l", xlab = "", ylab = "", main = "Residus")
barres_acf(acf_emp(res, 30)[-1], n_app, "ACF des residus")
barres_acf(acf_emp(res^2, 30)[-1], n_app, "ACF des residus au carre")
qqnorm(res, main = "QQ-plot gaussien"); qqline(res, col = "red")
dev.off()

lb <- rbind(ljung_box(res, 10, M$p + M$q), ljung_box(res, 20, M$p + M$q),
            ljung_box(res^2, 10), ljung_box(res^2, 20))
tableau_tex(data.frame(Serie = c("Residus", "Residus", "Carres", "Carres"),
  H = c(10, 20, 10, 20), Q = round(lb[, "Q"], 1),
  "p-valeur" = signif(lb[, "p"], 2), check.names = FALSE), "ljung_box.tex")
forme <- c(asymetrie = asymetrie(res), kurtosis = kurtosis(res))
