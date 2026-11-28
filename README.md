# Ternary Legendre pairs of lengths 35, 38, 41 and 44

Mike Cannon · Corrected version 1.1.0 · 28 November 2026 · [Original Zenodo record with correction](https://doi.org/10.5281/zenodo.24630538) · [PDF](pairs35-44.pdf) · [TeX](pairs35-44.tex)

## Abstract

We give computational rediscoveries of ternary Legendre pairs at lengths 35, 38, 41 and 44, along with search records, an integer-counting check and Lean proofs for the displayed words. Earlier public constructions already established existence at all four lengths.

## Priority correction

Version 1.0 omitted earlier public constructions. Kotsireas, Liu and Winterhof listed 35 and 38 as open on 23 November 2026 [1]. On 25 November, Moreno-Mejía and Jiménez-Hernández deposited pairs at 35, 41 and 44 [2], and Wu deposited a length-35 pair with a Lean certificate [3]. A further length-35 witness appeared in a public GitHub issue on 26 November [4]. Hamor's 27 November census release includes explicit length-38 representatives [5]. Together with the examples through 32 in [1], these results already established existence at every admissible length through 44 before this paper appeared on 28 November.

Let $n\ge 2$ and $\omega=e^{2\pi i/3}$. Write a ternary word as $(\omega^{a_j})_{j=0}^{n-1}$, with exponents in $\{0,1,2\}$ and indices taken modulo $n$. Its periodic autocorrelation at shift $s$ is

$$
P_a(s)=\sum_{j=0}^{n-1}\omega^{a_j-a_{j+s}}.
$$

A ternary Legendre pair satisfies $P_a(s)+P_b(s)=-2$ for every $s=1,\ldots,n-1$. Kotsireas, Liu and Winterhof showed that $n\equiv 2\pmod 3$ is necessary and gave examples at every admissible length through 32 [1].

## Theorem

Ternary Legendre pairs exist at lengths 35, 38, 41 and 44.

## Proof

Take the following exponent words, read from left to right starting at index zero.

```text
35  A  12010012202010101121022101122022210
35  B  10211002120110111002222002022201112
38  A  00102212221220110010010112201110221202
38  B  02020211120001201000211210221202211121
41  A  00001221102221012102112012101222011221000
41  B  00101202201210022121111212200121022021010
44  A  00021101102011112102110001220220102222120122
44  B  00200110212122201012110010022012121110202122
```

For each $r=0,1,2$, count the indices satisfying $w_j-w_{j+s}\equiv r\pmod 3$ in each word and add the two counts. The displayed words give the following triples.

| Length | Nonzero shifts | Combined counts $(N_0,N_1,N_2)$ |
|---|---|---|
| 35 | 1–34 | (22, 24, 24) |
| 38 | 1–37 | (24, 26, 26) |
| 41 | 1–40 | (26, 28, 28) |
| 44 | 1–43 | (28, 30, 30) |

In every row $N_1=N_2=N_0+2$. Since $\omega+\omega^2=-1$, the weighted sum $N_0+N_1\omega+N_2\omega^2$ equals $-2$ at every indicated shift. This proves the claim.

## Comparison with earlier words

Write $A,B$ for the displayed exponent words, with cyclic indices and exponents modulo three. Hamor's class 5 at length 38 is $(B(23j+17),-A(15j+1))$. In the data accompanying [2], the first length-41 row is $(A(j),-B(-j))$ and the 24th length-44 row is $(A(5j+18),B(5j+25))$, counting data rows from one. At 35, comparison with the 120 rows in [2] and the exhibited pairs in [3] and [4] found no match under word exchange, a common index multiplier coprime to the length, independent cyclic shifts and phases, simultaneous conjugation, and independent conjugate reversals. Whether the length-35 pair represents a previously unreported class remains undetermined.

## Discovery

We used the compression described in [1, Sec. 4.3]. At lengths 35, 38 and 44 we grouped positions by residue modulo $d$, using $d=7,19,22$, respectively. Summing the complex entries in each column eliminates its internal ordering. Expanding the column products shows that the compressed autocorrelation at shift $t$ is the sum of the original autocorrelations over shifts congruent to $t$ modulo $d$. Thus the two compressed autocorrelations must sum to $-2n/d$ at every nonzero shift modulo $d$. We used this test to match column arrangements before restoring their internal orderings.

At length 35 we sampled balanced words and tried the compatible arrangements with the fewest orderings first. At length 38 we enumerated arrangements for selected column contents. At length 44 we started with arrangements invariant under multiplication by 3 modulo 22 and allowed up to two swaps of whole columns in each word. At each length a GPU matched the autocorrelation profiles of the resulting words.

At length 41 both displayed words satisfy $w_j=w_{-j}$. They have exponent zero at the center. Among the twenty pairs of reflected positions, six carry exponent zero, seven carry one and seven carry two. Enumerating the $\binom{20}{6}\binom{14}{7}=133{,}024{,}320$ such words and matching complementary agreement counts gave the displayed pair. Reflection makes the counts of differences one and two equal at every shift, so the agreement counts suffice for this search.

## Verification

Run `python check_note.py` alongside this TeX file to recompute the table from the eight printed words. In the Lean project, run `lake build`. The four theorems in the `Legendre` namespace are `found35`, `found38`, `found41` and `found44`. Both checks run on a CPU.

## References

[1] I. S. Kotsireas, H. Liu and A. Winterhof, *k-ary Legendre pairs* (23 November 2026). [Source](https://arxiv.org/abs/2611.31067v1)

[2] Erik-Josué Moreno-Mejía and Hugo Jiménez-Hernández, *Ternary Legendre pairs of lengths 35, 41 and 44* (25 November 2026). [Source](https://doi.org/10.5281/zenodo.24526883)

[3] Qianghao Wu, *A ternary Legendre pair of length 35* (25 November 2026). [Source](https://doi.org/10.5281/zenodo.24531165)

[4] the-omega-institute/trureturing, *Length-35 witness, GitHub issue 34543* (26 November 2026). [Source](https://github.com/the-omega-institute/trureturing/issues/34543)

[5] Michael Hamor, *Length-38 census and certificates, version 1.2* (27 November 2026). [Source](https://doi.org/10.5281/zenodo.24601263)

---

## How the pairs were found

I chose ternary Legendre pairs for this project because a proposed solution can be checked exactly. Before searching at length 38, I required the verifier to prove the published length-32 example in Lean and the search to recover a pair at that length. At length 38, I chose to relax the symmetry restrictions on the 19-column arrangements and use the RTX 4090 to exhaust the orderings within each candidate's columns. I then extended the investigation beyond lengths 35 and 38. I used AI assistance to implement the searches and formalize the verification.

At lengths 35, 38 and 44, grouping positions into columns made it possible to reject incompatible pairs before trying the orderings within each column. At length 41, reflection symmetry reduced the search to counting agreements at each shift.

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

The [Python checker](check_note.py) reads the words and count table from the TeX source. The [Lean verifier](Legendre.lean) defines periodic autocorrelation over the complex numbers and proves that its integer check implies the complex identity. Each witness file then applies that theorem to its two explicit words. Both verification paths work independently of the GPU search.

## Licensing

[CC BY 4.0](LICENSE-MANUSCRIPT) covers the manuscript.
[MIT](LICENSE-CODE) covers the Python and Lean code.
