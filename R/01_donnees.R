# Import, controles de qualite, transformation log, decoupage apprentissage/test
brut <- read.csv("data/vix_daily.csv")
brut$DATE <- as.Date(brut$DATE)
controles <- data.frame(
  Controle = c("Lignes du fichier", "Valeurs manquantes", "Dates en double",
               "Clotures <= 0", "Dates non triees"),
  Resultat = c(nrow(brut), sum(is.na(brut)), sum(duplicated(brut$DATE)),
               sum(brut$CLOSE <= 0, na.rm = TRUE), sum(diff(brut$DATE) <= 0)))

# Fenetre d'etude figee (reproductibilite)
d <- brut[brut$DATE >= as.Date("2010-01-01") & brut$DATE <= as.Date("2026-12-28"), ]
d <- d[order(d$DATE), ]
d <- d[!duplicated(d$DATE) & !is.na(d$CLOSE), ]
d$x <- log(d$CLOSE)
d$jour <- factor(as.POSIXlt(d$DATE)$wday, levels = 1:5,
                 labels = c("Lun", "Mar", "Mer", "Jeu", "Ven"))
stopifnot(!any(is.na(d$jour)))

# Apprentissage : 2010-2022 ; test : 2023-2026. Coupure fixee a priori.
n <- nrow(d)
n_app <- sum(d$DATE <= as.Date("2022-12-31"))
app <- 1:n_app; test <- (n_app + 1):n

controles <- rbind(controles, data.frame(
  Controle = c("Observations retenues", "Apprentissage", "Test", "Ecarts de plus de 4 jours"),
  Resultat = c(n, n_app, n - n_app, sum(diff(d$DATE) > 4))))
tableau_tex(controles, "controles.tex")
