# The complex strong Atiyah conjecture for graphs of locally indicable groups with arbitrary injective edge maps

Qian Peng and Peiwei Wu  
Preprint · v1.0.0 · December 28, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

## Result and scope

Theorem 1.1 gives integral von Neumann ranks for every finite rectangular matrix over the complex group algebra of the fundamental group of a graph of locally indicable groups. The edge maps may be arbitrary injections. Section 9 applies the result to Higman's four-generator group and computes the rank of a two-row matrix.

Corollary 1.2 recovers the characteristic-zero zero-divisor conclusion. Fisher and Sánchez-Peralta already obtained abstract division-ring embeddings in this setting. See their [Corollaries 3.11 and 3.12 and Proposition 3.14](https://doi.org/10.4171/JCA/89). The paper proves integrality for the rank defined by the group von Neumann algebra.

The paper makes no claims about units, idempotents, positive characteristic or unrestricted torsion-free groups. Section 1.1 distinguishes the comparison literature from the proof inputs. All arguments needed from preprints are included in the paper.

## Reading guide

- Sections 2 and 3 introduce the division closure and the greatest rational subspace maximizing a dimension functional.
- Section 4 uses subgroup compatibility, Theorem 3.5, to prove the rank formula and Theorem 1.1.
- Sections 5 through 8 prove Theorem 3.5. Proposition 7.2 bounds the weight of individual homogeneous terms. Lemma 8.2 descends a single finite denominator.
- Section 9 verifies the amalgam decomposition of Higman's group and evaluates the example using only vertex and edge division rings.

## Build

The source includes the bibliography. It requires no external figures, bibliography processor or shell escape. Run the commands from this directory. The release PDF was built with Tectonic 0.17.0. For a separate rebuild, run

```sh
mkdir -p build
tectonic --keep-logs --outdir build main.tex
```

Tectonic may download TeX packages on its first run. A current TeX Live installation with Latin Modern, the AMS packages, geometry, microtype, fancyhdr and hyperref also supports

```sh
mkdir -p build
latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir=build main.tex
```

The output is `build/main.pdf`. Engine settings, font packages and PDF timestamps can change the binary digest of a rebuild.

## Finite checks

Use Python 3.9 or later. The script uses only the standard library, exact arithmetic, and fixed inputs or seeds. It needs no network or external data.

```sh
python3 -I -B verify.py
```

The expected exit status is 0. The last line reads `PASS: exact finite checks only`.

| Calculation | Recorded checks |
| --- | --- |
| Rational subspaces, Section 3 | 252 multisets, 366 ties, 468 strict rank savings |
| Tree minimum and crossings, Section 4 | 126 systems, 1,524 scalar masks, 42 crossing reductions |
| Coset symmetries, Section 5 | 187 dyadic affine elements, 176 moved |
| Skew truncations, Section 6 | 216 products, 65 sharp positive bounds, 20 block reductions |
| Expression weights, Section 7 | 3,249 products of degree lists, 350 inverse partial sums |
| Denominator descent, Section 8 | 750 rows with an involution and 900 rows with an order-six automorphism |
| Supplementary arithmetic | 4,950 fractions with multiplicity, 39,600 integer slack identities |

The order-six test constructs products with left coefficients independently of the right-coefficient formula (19). On 660 vanishing tail rows the correct formula preserves every zero. Intentionally reversing the exponent breaks 594 rows, and using the wrong linearity breaks 660. The reported failures are negative controls. The final arithmetic test checks a fractional-part estimate independently of the proof.

These computations test finite identities. They do not certify the infinite-dimensional arguments, the ordinal induction or priority.

## Citation and integrity

`CITATION.cff` and `.zenodo.json` contain the citation and preprint deposit metadata. The citation file uses `type: article` both at the top level and in `preferred-citation`. The [CFF 1.2.0 schema](https://github.com/citation-file-format/citation-file-format/blob/1.2.0/schema.json) restricts the top-level type to software or dataset. Strict validators will flag that field. The preferred citation identifies the article.

Verify the released files on macOS with

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU coreutils use `sha256sum -c SHA256SUMS.txt`. The manifest covers all six other release files, including the hidden Zenodo metadata file.
