# Ternary Legendre pairs of lengths 35, 38, 41 and 44

Mike Cannon exhibits a ternary Legendre pair at each of the four lengths.
With the earlier results of Kotsireas, Liu and Winterhof, these certificates
establish existence for every admissible length through 44.

[Read the paper](pairs35-44.pdf) or [inspect the TeX source](pairs35-44.tex).

## How the pairs were found

An RTX 4090 searched for words with complementary periodic autocorrelations. At lengths 35, 38 and 44, grouping positions into columns made it possible to reject incompatible pairs before trying the orderings within each column. At length 41, reflection symmetry reduced the search to counting agreements at each shift.

| Length | Search method and code | Successful run | Lean proof |
|---|---|---|---|
| 35 | [Sample balanced words in seven columns of height five](search/search35_pool.py), then [test the compatible column pairs](search/benchmark35.py) in order of increasing cost. | The 250th of 1,803 [queued classes](runs/35/queue.txt) yielded the pair. [Run ledger](runs/35/completed.jsonl#L250) · [Witness](runs/35/witness35.json) | [`found35`](Length35Witness.lean) |
| 38 | [Enumerate arrangements](search/affine38.py) of 19 columns of height two with the [CUDA generator](search/affine38.cu). [Match the orderings](search/content38.py) within compatible columns. | The returned words have eight and four equal columns, respectively. [Search progress](runs/38/affine-coverage.jsonl) · [Returned witness](runs/38/witness.json) · [Lean run log](runs/38/lean.log) | [`found38`](Length38Witness.lean) |
| 41 | [Enumerate reflection-symmetric words](search/pilot35.py) with exponent zero at position zero. Reflection pairs the two nonzero difference counts, so the search can match agreement counts alone. | The GPU processed 133,024,320 words and flagged 60 candidate words by fingerprint. An exact check recovered the pair. [Run log](runs/41/rtx4090-41-reflection.log) · [Witness](runs/41/witness41.json) | [`found41`](Length41Witness.lean) |
| 44 | [Generate 22-column arrangements](search/compressed_frontier.py) starting from templates fixed by multiplication by 3 modulo 22, then allow up to two column swaps per word. | The search generated 282,688 arrangements. The first compatible column pair tested yielded the witness. [Run summary](runs/44/compressed-44-3-2.json) · [Witness](runs/44/witness44.json) | [`found44`](Length44Witness.lean) |

To explore the searches, use NumPy and a CUDA-compatible CuPy installation. Build the Lean project from the repository root first, then run the commands below from `search/`. The programs write new results in their working directory. The archived runs are in `runs/`.

| Length | Command from `search/` |
|---|---|
| 35 | `python search35_pool.py` |
| 38 | `python affine38.py --order 4 --until TIMESTAMP` (replace `TIMESTAMP` with a future Unix timestamp; 4 selects the four/eight equal-column split) |
| 41 | `python -c "from pilot35 import reflection; reflection(41)"` |
| 44 | `python compressed_frontier.py 44 3 --swaps 2` |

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
