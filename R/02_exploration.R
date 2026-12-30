# Niveau, transformation, tendance, saisonnalite, stationnarite
figure("series.pdf", 8, 5); par(mfrow = c(2, 1))
plot(d$DATE, d$CLOSE, type = "l", xlab = "", ylab = "VIX", main = "Cloture du VIX")
abline(v = d$DATE[n_app], col = "red", lty = 2)
plot(d$DATE, d$x, type = "l", xlab = "", ylab = "log VIX", main = "Logarithme du VIX")
abline(v = d$DATE[n_app], col = "red", lty = 2)
dev.off()

# Moyenne / ecart-type par mois : le log stabilise-t-il la variance ?
mois <- format(d$DATE, "%Y-%m")
m1 <- tapply(d$CLOSE, mois, mean); s1 <- tapply(d$CLOSE, mois, sd)
m2 <- tapply(d$x, mois, mean);     s2 <- tapply(d$x, mois, sd)
figure("variance.pdf"); par(mfrow = c(1, 2))
plot(m1, s1, xlab = "Moyenne mensuelle", ylab = "Ecart-type", main = "VIX")
abline(lm(s1 ~ m1), col = "red")
plot(m2, s2, xlab = "Moyenne mensuelle", ylab = "Ecart-type", main = "log VIX")
abline(lm(s2 ~ m2), col = "red")
dev.off()
cor_var <- c(niveau = cor(m1, s1), log = cor(m2, s2))
tableau_tex(data.frame(Serie = c("VIX", "log VIX"), Correlation = round(cor_var, 2)),
            "variance.tex")

# Sous-periodes
an <- as.integer(format(d$DATE, "%Y"))
per <- cut(an, c(2009, 2013, 2017, 2021, 2026),
           labels = c("2010-2013", "2014-2017", "2018-2021", "2022-2026"))
tableau_tex(data.frame(Periode = levels(per),
  Moyenne = round(as.numeric(tapply(d$x, per, mean)), 3),
  Variance = round(as.numeric(tapply(d$x, per, var)), 3),
  "rho(1)" = round(sapply(split(d$x, per), function(z) acf_emp(z, 1)[2]), 3),
  check.names = FALSE), "sous_periodes.tex")

# Tendance lineaire (estimee sur l'apprentissage, descriptive uniquement)
t_app <- app / 252
reg <- lm(d$x[app] ~ t_app)
pente <- coef(reg)[2]
r2_tendance <- summary(reg)$r.squared

# ACF / PACF
figure("acf_niveau.pdf", 8, 5); par(mfrow = c(2, 2))
dx <- diff(d$x[app])
barres_acf(acf_emp(d$x[app], 100)[-1], n_app, "ACF log VIX")
barres_acf(pacf_dl(d$x[app], 30), n_app, "PACF log VIX")
barres_acf(acf_emp(dx, 30)[-1], length(dx), "ACF des differences")
barres_acf(pacf_dl(dx, 30), length(dx), "PACF des differences")
dev.off()

# Saisonnalite hebdomadaire : moyenne des variations par jour (apprentissage)
j_dx <- d$jour[app][-1]
moy_j <- tapply(dx, j_dx, mean)
se_j  <- tapply(dx, j_dx, sd) / sqrt(tapply(dx, j_dx, length))
tableau_tex(data.frame(Jour = names(moy_j),
  "Variation moyenne (%)" = round(100 * as.numeric(moy_j), 2),
  "t" = round(as.numeric(moy_j / se_j), 1), check.names = FALSE), "jours.tex")

# Decomposition du cours : tendance par moyenne mobile (k = 5), puis coefficients
# saisonniers par jour de semaine, centres. Estimation sur l'apprentissage seul.
ecart <- d$x[app] - mm_centree(d$x[app], 5)
s_jour <- tapply(ecart, d$jour[app], mean, na.rm = TRUE)
s_jour <- s_jour - mean(s_jour)
d$s <- as.numeric(s_jour[as.integer(d$jour)])
d$y <- d$x - d$s      # serie desaisonnalisee, modelisee ensuite

figure("saisonnalite.pdf"); par(mfrow = c(1, 2))
barplot(100 * s_jour, main = "Coefficients saisonniers (%)")
barres_acf(acf_emp(diff(d$y[app]), 30)[-1], n_app - 1, "ACF diff. desaisonnalisees")
dev.off()

# Saisonnalite annuelle : moyennes par mois calendaire, annee par annee
m_an <- tapply(d$x[app], list(an[app], as.integer(format(d$DATE[app], "%m"))), mean)
figure("mensuel.pdf")
boxplot(sweep(m_an, 1, rowMeans(m_an)), xlab = "Mois",
        main = "log VIX mensuel, centre par annee (2010-2022)")
abline(h = 0, lty = 2)
dev.off()
