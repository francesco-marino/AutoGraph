SPHINXBUILD ?= sphinx-build
DOXYGEN ?= doxygen
SOURCEDIR = .
BUILDDIR = _build

.PHONY: clean doxygen html

html: doxygen
	$(SPHINXBUILD) -W --keep-going -b html $(SOURCEDIR) $(BUILDDIR)/html

doxygen:
	mkdir -p $(BUILDDIR)
	$(DOXYGEN) Doxyfile

clean:
	rm -rf $(BUILDDIR)
