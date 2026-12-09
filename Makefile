# Paper A -- abc triples and Frey--Hellegouarch curves (32 < c <= 16384)
PY ?= python3

.PHONY: all data verify ranks beyond numbers figures pdf clean

all: data numbers figures pdf

data:            ## regenerate both CSV files and check the frozen SHA-256
	$(PY) -B scripts/reproduce_data.py

verify:          ## independent cross-check with PARI/GP (needs cypari2)
	$(PY) -B scripts/verify_pari.py

ranks:           ## Mordell-Weil ranks with PARI/GP (needs cypari2)
	$(PY) -B scripts/ranks_pari.py

beyond:          ## identities on six triples beyond the shell (needs cypari2, mpmath)
	$(PY) -B scripts/beyond_shell.py

numbers:         ## paper/gen/numbers.tex and tables
	$(PY) -B paper/scripts/make_numbers.py

figures:         ## paper/figures/*.pdf
	$(PY) -B paper/scripts/make_figures.py

pdf:
	cd paper && latexmk -pdf -interaction=nonstopmode main.tex

clean:
	cd paper && latexmk -C
