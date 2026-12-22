# From  https://tex.stackexchange.com/questions/40738/how-to-properly-make-a-latex-project
# -----------------------------------------------------------------------------
# You want latexmk to *always* run, because make does not have all the info.
# Also, include non-file targets in .PHONY so they are run regardless of any
# file of the given name existing.
.PHONY: clean all article

# The first rule in a Makefile is the one executed by default ("make"). It
# should always be the "all" rule, so that "make" and "make all" are identical.

all: article
article: article.pdf


# CUSTOM BUILD RULES
# -----------------------------------------------------------------------------
# The system Python (with python3-yaml), not an active virtual environment.
SYSPY ?= /usr/bin/python3

metadata.tex: metadata.yaml
	$(SYSPY) yaml-to-latex.py -i $< -o $@

figures/fig_method.pdf: figures/fig_method.tex
	cd figures && xelatex -interaction=nonstopmode fig_method.tex && rm -f fig_method.aux fig_method.log


# MAIN LATEXMK RULE
# -----------------------------------------------------------------------------
# -pdf tells latexmk to generate PDF directly (instead of DVI).
# -pdflatex="" tells latexmk to call a specific backend with specific options.
# -use-make tells latexmk to call make for generating missing files.
# -interaction=nonstopmode keeps the pdflatex backend from stopping at a
# missing file reference and interactively asking you for an alternative.

FIGURES = figures/fig_maps.png figures/fig_fom_forest_built.png figures/fig_agreement_forest_built.png

article.pdf: article.tex content.tex header.tex bibliography.bib metadata.tex rescience.cls figures/fig_method.pdf $(FIGURES)
	latexmk -pdf -pdflatex="xelatex -interaction=nonstopmode" -use-make article.tex

clean:
	@latexmk -CA
	@rm -f *.bbl
	@rm -f *.run.xml
