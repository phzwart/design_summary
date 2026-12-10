all: main.pdf supplement.pdf

main.pdf: main.tex references.bib
	pdflatex -interaction=nonstopmode main.tex
	bibtex main
	pdflatex -interaction=nonstopmode main.tex
	pdflatex -interaction=nonstopmode main.tex

supplement.pdf: supplement.tex
	pdflatex -interaction=nonstopmode supplement.tex
	pdflatex -interaction=nonstopmode supplement.tex

clean:
	rm -f *.aux *.log *.out *.blg *.bbl
