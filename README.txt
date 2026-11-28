Ternary Legendre pairs of lengths 35, 38, 41 and 44
Mike Cannon

Extract the archive and run the commands below in the directory containing
pairs35-44.tex and lakefile.lean. Both checks run on a CPU.

1. Verify the manuscript with Python 3.8 or newer.

    python check_note.py

Use python3 if that is the name of your Python interpreter. The checker
uses only the standard library. It reads the eight exponent words and the
count table from the TeX source. A successful run prints four lines,
covering 34, 37, 40 and 43 nonzero shifts, and exits with status zero.

2. Verify the proofs with Lean.

Install Git and the Lean toolchain manager elan. From the extracted
directory run the following commands, allowing internet access for the
initial toolchain, dependency and mathlib cache downloads.

    lake exe cache get
    lake build

The lean-toolchain file selects Lean 4.33.1. The Lake manifest pins mathlib
and its dependencies. Legendre.lean defines complex periodic autocorrelation
and proves the integer check sound. The four Length*Witness.lean files prove
Legendre.found35, Legendre.found38, Legendre.found41 and Legendre.found44.
A successful build exits with status zero. Each witness file also prints
its theorem's axioms: propext, Classical.choice and Quot.sound.

3. Typeset the manuscript (optional).

    pdflatex pairs35-44.tex
    pdflatex pairs35-44.tex

The reference list is included in the TeX file.
