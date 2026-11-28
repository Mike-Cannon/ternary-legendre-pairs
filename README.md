# Ternary Legendre pairs of lengths 35, 38, 41 and 44

Mike Cannon exhibits a ternary Legendre pair at each of the four lengths.
With the earlier results of Kotsireas, Liu and Winterhof, these certificates
establish existence for every admissible length through 44.

[Read the paper](pairs35-44.pdf) or [inspect the TeX source](pairs35-44.tex).

## Verify the certificates

Run these commands from the repository root on a CPU.

```sh
python check_note.py
lake build
```

Python 3.8 or newer checks all 154 nonzero shifts directly from the printed
exponent words. For Lean, install Git and elan and run `lake exe cache get`
before the first build to fetch the pinned mathlib cache. The four witness
theorems are `Legendre.found35`, `Legendre.found38`, `Legendre.found41`
and `Legendre.found44`. See [verification instructions](README.txt).

## Licensing

[CC BY 4.0](LICENSE-MANUSCRIPT) covers the manuscript.
[MIT](LICENSE-CODE) covers the Python and Lean code.
