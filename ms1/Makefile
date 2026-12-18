OUT := ../build/docs/quasse1
PDFLATEX := pdflatex -interaction=nonstopmode -halt-on-error -output-directory=$(OUT)

.DELETE_ON_ERROR:

quasse1.pdf: $(OUT)/quasse1.pdf
	cp $< $@

$(OUT)/quasse1.pdf: quasse1.tex quasse1.bib sysbio.cls sysbio.bst Makefile
	mkdir -p $(OUT)
	$(PDFLATEX) quasse1.tex
	# Run BibTeX beside the auxiliary file, with the bibliography and style in ms1.
	cd $(OUT) && BIBINPUTS="$(CURDIR):$$BIBINPUTS" BSTINPUTS="$(CURDIR):$$BSTINPUTS" bibtex quasse1
	$(PDFLATEX) quasse1.tex
	$(PDFLATEX) quasse1.tex
