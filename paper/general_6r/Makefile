# make        the figures, then main.pdf, with pdflatex and BibTeX
# make arxiv  main-arxiv.tar.gz, holding main.tex, numbers.tex, main.bbl and
#             the figure PDFs and nothing else; then unpacks it into an empty
#             directory and compiles it there with pdflatex alone
# make data   runs the measurements again (minutes), then numbers.tex
#
# The figures read data/*.dat through pgfplots here, once; arXiv receives
# them as PDFs and never sees the data.

FIGURES := figures/cuts.pdf figures/times.pdf figures/counts.pdf figures/accuracy.pdf
LATEX := pdflatex -interaction=nonstopmode -halt-on-error
STAGE := build-arxiv
CHECK := /tmp/varietas-arxiv-check-general_6r

all: main.pdf

figures/%.pdf: figures/%.tex figures/style.tex $(wildcard data/*.dat)
	cd figures && $(LATEX) $*.tex >/dev/null && rm -f $*.aux $*.log

numbers.tex: data/numbers.py $(wildcard data/*.dat)
	python3 data/numbers.py

main.pdf: main.tex refs.bib numbers.tex $(FIGURES)
	$(LATEX) main >/dev/null
	bibtex main >/dev/null
	$(LATEX) main >/dev/null
	$(LATEX) main >/dev/null
	@! grep -n "undefined" main.log

data:
	data/export.sh
	python3 data/numbers.py

arxiv: main.pdf
	rm -rf $(STAGE) $(CHECK)
	mkdir -p $(STAGE)/figures $(CHECK)
	cp main.tex numbers.tex main.bbl $(STAGE)/
	cp $(FIGURES) $(STAGE)/figures/
	tar -C $(STAGE) -czf main-arxiv.tar.gz main.tex numbers.tex main.bbl figures
	rm -rf $(STAGE)
	tar -C $(CHECK) -xzf main-arxiv.tar.gz
	cd $(CHECK) && $(LATEX) main >/dev/null && $(LATEX) main >/dev/null
	@! grep -n "undefined\|not found" $(CHECK)/main.log
	@echo "compiled from the tarball alone in $(CHECK):" && pdfinfo $(CHECK)/main.pdf | grep Pages
	@tar -tzf main-arxiv.tar.gz
	rm -rf $(CHECK)

clean:
	rm -f main.aux main.log main.out main.blg main.bbl figures/*.aux figures/*.log

.PHONY: all arxiv data clean
