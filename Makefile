all: test analyse rapport
test:
	Rscript tests/test_fonctions.R
analyse:
	Rscript run_all.R
rapport: analyse
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=report report/rapport.tex
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=report report/rapport.tex
.PHONY: all test analyse rapport
