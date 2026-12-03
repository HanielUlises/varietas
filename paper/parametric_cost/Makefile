# make        figures/gcd.pdf, then parametric_cost.pdf, with pdflatex
# make arxiv  parametric_cost-arxiv.tar.gz, holding parametric_cost.tex and
#             figures/gcd.pdf and nothing else; then unpacks it into an empty
#             directory and compiles it there with pdflatex alone
#
# The bibliography is written inline, as thebibliography, so there is no
# BibTeX step and no .bbl to send. The figure's points are those of Table 2
# and Section 8, written into figures/gcd.tex.

LATEX := pdflatex -interaction=nonstopmode -halt-on-error
STAGE := build-arxiv
CHECK := /tmp/varietas-arxiv-check-parametric_cost

all: parametric_cost.pdf

figures/gcd.pdf: figures/gcd.tex
	cd figures && $(LATEX) gcd.tex >/dev/null && rm -f gcd.aux gcd.log

parametric_cost.pdf: parametric_cost.tex figures/gcd.pdf
	$(LATEX) parametric_cost >/dev/null
	$(LATEX) parametric_cost >/dev/null
	@! grep -n "undefined" parametric_cost.log

arxiv: parametric_cost.pdf
	rm -rf $(STAGE) $(CHECK)
	mkdir -p $(STAGE)/figures $(CHECK)
	cp parametric_cost.tex $(STAGE)/
	cp figures/gcd.pdf $(STAGE)/figures/
	tar -C $(STAGE) -czf parametric_cost-arxiv.tar.gz parametric_cost.tex figures
	rm -rf $(STAGE)
	tar -C $(CHECK) -xzf parametric_cost-arxiv.tar.gz
	cd $(CHECK) && $(LATEX) parametric_cost >/dev/null && $(LATEX) parametric_cost >/dev/null
	@! grep -n "undefined\|not found" $(CHECK)/parametric_cost.log
	@echo "compiled from the tarball alone in $(CHECK):" && pdfinfo $(CHECK)/parametric_cost.pdf | grep Pages
	@tar -tzf parametric_cost-arxiv.tar.gz
	rm -rf $(CHECK)

clean:
	rm -f parametric_cost.aux parametric_cost.log parametric_cost.out figures/*.aux figures/*.log

.PHONY: all arxiv clean
