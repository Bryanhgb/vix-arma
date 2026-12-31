# Données

`vix_daily.csv` : DATE, OPEN, HIGH, LOW, CLOSE du VIX depuis 1990. Seul CLOSE est utilisé.

- Source primaire : Cboe, https://cdn.cboe.com/api/global/us_indices/daily_prices/VIX_History.csv
- Copie utilisée : https://github.com/datasets/finance-vix (récupérée le 30/12/2026).
- Copie figée pour la reproductibilité. `Rscript scripts/telecharger_donnees.R` la remplace
  par la version courante (l'analyse reste bornée au 28/12/2026).
