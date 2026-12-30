# Point d'entree unique : Rscript run_all.R  (depuis la racine du depot)
for (dossier in c("output/figures", "output/tables"))
  dir.create(dossier, recursive = TRUE, showWarnings = FALSE)
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
  cat("==>", f, "\n"); source(f)
}
