# Compila la dispensa del progetto.
# Figure da ../fig/ e tabelle da ../relazione/tabelle/: prima si esegue
# main.m del progetto e genera_tabelle.py (vedi LEGGIMI.md).
all: dispensa.pdf

dispensa.pdf: dispensa.tex capitoli/*.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error dispensa.tex

pulisci:
	latexmk -c dispensa.tex

.PHONY: all pulisci
