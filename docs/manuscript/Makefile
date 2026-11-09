# Run on a workstation or within a compute-node allocation.
XELATEX ?= xelatex
BIBTEX ?= bibtex
DOCUMENT := plasmasim_models
BUILD := build
SOURCES := $(DOCUMENT).tex references.bib $(wildcard sections/*.tex figures/*.tex figures/generated/*.pdf)

.DELETE_ON_ERROR:
.PHONY: all clean
all: $(BUILD)/$(DOCUMENT).pdf

$(BUILD)/$(DOCUMENT).pdf: $(SOURCES)
	mkdir -p $(BUILD)
	$(XELATEX) -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=$(BUILD) $(DOCUMENT).tex
	cd $(BUILD) && BIBINPUTS=..: $(BIBTEX) $(DOCUMENT)
	$(XELATEX) -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=$(BUILD) $(DOCUMENT).tex
	$(XELATEX) -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=$(BUILD) $(DOCUMENT).tex

clean:
	rm -f $(addprefix $(BUILD)/$(DOCUMENT).,aux bbl blg log out toc lof lot pdf)
