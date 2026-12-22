# Andrews and Hopkins's excedance parity prediction: a counterexample and joint counting identity

Haobo Ma and Wenlin Zhang. CC BY 4.0.

- Build the self-contained LaTeX with `tectonic note.tex` (Tectonic 0.17.0), or with two passes of `pdflatex note.tex` in a standard LaTeX installation. The bibliography is included in `note.tex`.
- Reproduce the finite counts with `python3 verify.py` (standard library only). The expected output is `counts.txt`. The script compares rectangle coefficients and joint counts by Durfee size, excedances and deficiencies with direct enumeration at each integer from 0 to 28. It also compares the signed deficiency counts at each Durfee size with self-conjugate partition counts.
- The rectangle identity is a written proof. The least-counterexample assertion is supported by the finite counts for 12 through 28. The pinned [`AndrewsHopkinsExcedanceParityRefutation.result`](https://github.com/the-omega-institute/trureturing/blob/b004f338e0135068e9be077ee3abb86442fc248c/D5/S3/Combinatorics/Partitions/AndrewsHopkinsExcedanceParityRefutation.lean) proves the universal prediction false using the counts at 28.
- The joint generating function, recurrence, diagonal and antidiagonal sums, unimodal composition identity and deficiency parity identity have written proofs in the note. The script checks the signed identity separately for each vector of combined multiplicities. The counts at 28 agree with Heinz's tables in OEIS A353318 and A229706 after the shift in Corollary 2.
