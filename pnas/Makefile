# Makefile for the PNAS version of the paper.
#
# Builds two documents that share references.bib:
#   main.pdf         the research article (pnas-new class)
#   si-appendix.pdf  the supporting information appendix
# latexmk drives pdflatex and bibtex, rerunning as needed to settle
# cross-references and citations.
#
# Usage:
#   make            build both main.pdf and si-appendix.pdf (default)
#   make main       build only main.pdf
#   make si         build only si-appendix.pdf
#   make final      build main-clean.pdf and si-appendix-clean.pdf, with revision
#                   marks removed, for the revised manuscript files
#   make both       build the marked and the clean version of each document
#   make clean      remove auxiliary files, keep the PDFs
#   make cleanall   remove auxiliary files and the PDFs
#
# The default build marks every revised passage by the reviewer who prompted it; see
# revision-marks.tex. The `final` target compiles the same sources with \cleanversion
# defined, which strips the colours and drops the struck-out passages, so the marked and
# revised files cannot disagree about content.
#
# Requires: latexmk, pdflatex, bibtex.

BIB     := references.bib
CLASS   := pnas-new.cls pnasresearcharticle.sty
MARKS   := revision-marks.tex
LATEXMK := latexmk -pdf -interaction=nonstopmode
CLEAN   := -usepretex="\\def\\cleanversion{}"

.PHONY: all main si final both clean cleanall

all: main.pdf si-appendix.pdf

main: main.pdf
si:   si-appendix.pdf
final: main-clean.pdf si-appendix-clean.pdf
both: all final

# main.tex imports si-appendix.aux via xr-hyper (\externaldocument), so the SI
# is compiled first in this recipe; its .aux then supplies the S-numbers that
# main.tex references. latexmk is a no-op when the SI is already current, and
# rebuilds it when needed (e.g. after make clean removes its database).
main.pdf: main.tex $(BIB) $(CLASS) $(MARKS) si-appendix.tex
	$(LATEXMK) si-appendix.tex
	$(LATEXMK) main.tex

si-appendix.pdf: si-appendix.tex $(BIB) $(MARKS)
	$(LATEXMK) si-appendix.tex

# The clean build of main.tex still reads si-appendix.aux for its S-numbers, so the marked
# SI is compiled first. Both versions carry the same labels, because \cleanversion only
# removes colour and struck-out text.
main-clean.pdf: main.tex $(BIB) $(CLASS) $(MARKS) si-appendix.tex
	$(LATEXMK) si-appendix.tex
	$(LATEXMK) -jobname=main-clean $(CLEAN) main.tex

si-appendix-clean.pdf: si-appendix.tex $(BIB) $(MARKS)
	$(LATEXMK) -jobname=si-appendix-clean $(CLEAN) si-appendix.tex

clean:
	latexmk -c main.tex si-appendix.tex
	latexmk -c -jobname=main-clean main.tex
	latexmk -c -jobname=si-appendix-clean si-appendix.tex

cleanall:
	latexmk -C main.tex si-appendix.tex
	latexmk -C -jobname=main-clean main.tex
	latexmk -C -jobname=si-appendix-clean si-appendix.tex
