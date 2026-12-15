# tancons test: accuracy and time on synthetic arrays

A test of **tancons** on synthetic tandem arrays with known unit sequences, for accuracy and time.  It was used to choose how tancons aligns the consensus to the copies: the choices tried, and since dropped from tancons, are in the earlier results below.  Unlike `TEST/microhet` it is an experiment, not a pass/fail test, and its data are not in git: everything it makes goes in `data/`, about 150 Mb for the sequence file.

```
./run.sh
```

needs `FAtoGDB`, `FasTAN` and `ONEview` on the PATH and `tancons` built in the top directory.  It takes about a minute to make the data and run FasTAN, about 5 minutes for the tancons runs, each done three times to take the fastest, and a few seconds to score them.  `REPS=1 ./run.sh` runs each once, in about 2 minutes.  It does not remake `data/grid.fa` or `data/grid.1ano` if they are there.

## The data: make-data.py

There is a cell for each combination of

- unit size: 20, 100, 500 bp
- number of copies: 10, 100, 1000
- divergence of each copy from the template: 2.5% to 25% in steps of 2.5%

so 90 cells.  Each cell has several independent arrays, each from its own random template: enough to give 1.2 Mb of array, but at least 10 and at most 500, so 19,660 arrays in all.  An array is copies of its template, each mutated independently at the given rate of events per template base, where an event is a substitution (80%), a single-base insertion (10%) or a single-base deletion (10%).  Each array is a sequence of its own, named `u<unit>_n<copies>_d<divergence>_r<replicate>`, with 500 bp of random sequence on each side.  The templates are in `data/grid.truth.tsv`.  The same options always give the same files; `make-data.py -h` lists them.

## The runs: run.sh

`FAtoGDB`, then `FasTAN -mp`, then tancons with `-iter` 1, 2, 3, 4, 6 and 10 (`iter1` ... `iter10`), and with `-caThresh 10 -iter` 1, 3 and 10 (`ca1`, `ca3`, `ca10`), which aligns every array copy by copy with `computeAlignment()` rather than all together with `computeTracePTS()`.  `data/times.tsv` has the user and elapsed time of each, and the stderr of the `-iter 10` run (`data/cons.iter10.err`) says how many arrays were still changing at each round.

## The scoring: score.py

FasTAN can report several arrays for one synthetic array, and a unit that is not the true one.  Each synthetic array is scored on its best record, the one with the longest span.  A consensus is compared to the template as a circle, since the phase of FasTAN's parse is arbitrary: its errors are the fewest edits that make it a substring of repeated copies of the template.  Errors are only counted for best records with the true unit size.  `data/cells.tsv` has a line for each cell and run, and `data/summary.txt` the same by divergence, by unit, by copies, and overall.  The columns are:

| column | meaning |
|---|---|
| `arrays` | synthetic arrays |
| `found` | those with a best record in this output |
| `unitOK` | those whose best record has the true unit size; the later columns are over these |
| `cover` | mean span of the best record as a fraction of the array |
| `match` | mean of the match percentage that tancons reports |
| `perfect` | percentage of consensus sequences with no error |
| `err` | errors per 100 bases of consensus |
| `errEnd`, `errMid` | the same in the outer 10% of the unit at each end, next to the parse boundary, and in the middle 80% |
| `sub`, `ins`, `del` | `err` split into substitutions, extra bases in the consensus, and bases missing from it |

## The parse: parse-check.py

`parse-check.py` makes the arrays again, keeping the template position of every base, and compares the FasTAN parse of each array (its best record, if that has the true unit size) with the true copy boundaries.  Each parse position is at some position of the template, its phase; the jitter of a parse position is its phase minus the commonest phase of its record.  `data/parse.tsv` has a line for each unit size and divergence, with the percentage of parse positions with no jitter (`exact`) and with at most 1, 2 and 5 bases of it, the mean size of the jitter, the percentage of FasTAN copies that are exactly one unit long (`exactLen`, the copies round 1 of tancons uses), the percentage of those whose two ends have the same phase (`inFrame`), and the number of FasTAN copies per 1000 that are not one unit of the template (`miscount`).  It also writes `data/grid.true.1ano`, with one record for each synthetic array and a parse position at each true copy boundary; `run.sh` runs tancons on that as well, with `-iter` 1 and 10, giving `data/cells-true.tsv` and `data/summary-true.txt` (over all the arrays, so not directly comparable with `summary.txt`, which has only those where FasTAN gave the true unit size).

## Earlier results

The next three sections are from before tancons was simplified on 15 December 2026.  Then the alignment round was an option, with `computeTracePTS()` (`-pts`) or `computeTraceMID()` (`-mid`), and so was the swapping of columns (`-indel`); `r1` is the starting consensus alone, with no alignment round, and a label starting `i` has `-indel`.  Now tancons always does what was `-pts -indel`, so `ipts1` ... `ipts10` below are the present `iter1` ... `iter10`, and the other runs can no longer be made.

## Results, 14 December 2026

Times in user seconds for the whole 147.5 Mb file, 35,016 FasTAN arrays (round 1 only takes 0.2 s):

| `-iter` | 1 | 2 | 3 | 4 | 6 | 10 |
|---|---|---|---|---|---|---|
| `-pts` | 5.0 | 7.4 | 9.0 | 9.7 | 10.1 | 10.2 |
| `-mid` | 9.5 | 14.0 | 17.0 | 18.5 | 19.5 | 19.6 |

Arrays whose consensus changed in each round: with `-pts` 18920, 8049, 2445, 727, 209, 53, 14, 3, 0; with `-mid` 18916, 8726, 2655, 810, 255, 85, 39, 27, 24, 24, so 24 arrays had not settled after 10 rounds.

Errors per 100 bases over all cells (12,536 arrays whose best record has the true unit; round 1 only has 12,188 of them):

| run | `err` | `errEnd` | `errMid` | `sub` | `ins` | `del` | `perfect` |
|---|---|---|---|---|---|---|---|
| r1 | 11.22 | 7.70 | 12.10 | 9.32 | 1.05 | 0.85 | 68.7 |
| pts1 | 4.61 | 3.38 | 4.91 | 2.23 | 1.25 | 1.13 | 73.7 |
| mid1 | 4.60 | 3.37 | 4.91 | 2.22 | 1.25 | 1.13 | 73.7 |
| pts10 | 4.16 | 3.18 | 4.41 | 1.77 | 1.26 | 1.14 | 73.8 |
| mid10 | 4.15 | 3.14 | 4.40 | 1.76 | 1.25 | 1.14 | 73.9 |

- `-mid` takes twice as long as `-pts` and is no more accurate in the middle of the unit; next to the parse boundaries it has about 1.5% fewer errors after iterating (3.14 against 3.18 per 100 bases), and no fewer after one round.
- Iterating removes about a fifth of the substitution errors, nearly all of it in rounds 2 and 3, for about as much time again as the first round.
- The errors that are left are mostly not from the choice of aligner.  The alignment round only votes on the base in each column of the consensus it starts from, so it cannot add or remove a column, and the insertions and deletions in the round 1 consensus stay: `ins` and `del` do not fall.  Round 1 makes them because copies of exactly the unit length often hold an insertion and a deletion, so are out of frame between the two.  For example `u500_n1000_d5_r0`, 998 copies at 5%, ends with 12 errors, in pairs: an extra base at 207 and a missing one at 229, a missing one at 232 and an extra one at 237, and three pairs of neighbouring substitutions.  Units of 100 bp at 5% with 100 or more copies are all perfect; of 500 bp none are.
- FasTAN finds nearly all the arrays up to 17.5% divergence; beyond that it breaks the long ones into pieces (`cover` 0.72 at 20%, 0.37 at 25%) and misses more of the 10-copy ones.

## Results, 15 December 2026: the parse, and indels in the consensus

The FasTAN parse (`data/parse.tsv`): no FasTAN copy was a miscount.  At 10% divergence 97.4%, 88.6% and 85.7% of the parse positions of 20, 100 and 500 bp units are exactly in phase, and 99.9%, 98.3% and 95.8% within one base.  But of the copies exactly one unit long, which round 1 stacks, only 97.3%, 78.2% and 67.8% have both ends in the same phase.

Errors per 100 bases with the FasTAN parse and with the true parse, on the same arrays (those where FasTAN gave the true unit size), for `-pts -iter 10`; `-mid` is within 0.03 of `-pts` throughout, with either parse:

| unit | divergence | arrays | FasTAN: all | subs | indels | true parse: all | subs | indels |
|---|---|---|---|---|---|---|---|---|
| 20 | to 10% | 3890 | 0.02 | 0.01 | 0.02 | 0.00 | 0.00 | 0.00 |
| 20 | 12.5-17.5% | 2307 | 0.40 | 0.21 | 0.19 | 0.03 | 0.03 | 0.00 |
| 100 | to 10% | 2204 | 0.94 | 0.32 | 0.62 | 0.65 | 0.21 | 0.44 |
| 100 | 12.5-17.5% | 1105 | 4.79 | 1.89 | 2.90 | 3.26 | 1.20 | 2.06 |
| 500 | to 10% | 584 | 3.18 | 0.91 | 2.27 | 3.02 | 0.84 | 2.18 |
| 500 | 12.5-17.5% | 276 | 7.02 | 2.22 | 4.79 | 6.70 | 2.05 | 4.65 |

- For 20 bp units nearly all the errors come from the parse: with the true parse they go.  For 100 bp units the true parse removes about a third, and for 500 bp units about a twentieth.
- `-mid` does not make up for the parse: with the FasTAN parse it is no better than `-pts`.  The parse does its harm in round 1, where a copy that is one unit long but out of phase at one end puts an insertion or deletion in the starting consensus, which no alignment round removes.
- The consensus sequences do have insertions and deletions.  For 500 bp units at 7.5 to 10% divergence after `-pts`, the best ungapped match to the template, over all rotations, has 34 mismatches per 100 bases, and the gapped one 5 errors per 100; 99% of them need an insertion or deletion, 16 on average.  A copy at 10% has about 10, and most of these arrays have 10 copies, of which one or two are exactly a unit long, so the starting consensus is little more than one copy.  For 20 bp units up to 10% divergence fewer than 1% do.

## Results, 15 December 2026: -indel

`-indel` lets each alignment round swap consensus columns that many copies delete for new ones where many insert a base.  Times in user seconds (one run each), which are as without it:

| `-iter` | 1 | 2 | 3 | 4 | 6 | 10 |
|---|---|---|---|---|---|---|
| `-pts -indel` | 5.2 | 7.1 | 8.4 | 9.2 | 9.9 | 10.1 |
| `-mid -indel` | 9.5 | 13.0 | 15.5 | 17.0 | 18.1 | 18.6 |

Errors per 100 bases over all cells (12,536 arrays), and the percentage of consensus sequences with none:

| run | `err` | `errEnd` | `errMid` | `sub` | `ins` | `del` | `perfect` |
|---|---|---|---|---|---|---|---|
| pts10 | 4.16 | 3.18 | 4.41 | 1.77 | 1.26 | 1.14 | 73.8 |
| ipts1 | 2.61 | 2.07 | 2.75 | 1.54 | 0.59 | 0.48 | 80.6 |
| ipts2 | 1.74 | 1.57 | 1.78 | 1.06 | 0.39 | 0.29 | 83.9 |
| ipts3 | 1.54 | 1.47 | 1.56 | 0.97 | 0.33 | 0.24 | 84.9 |
| ipts10 | 1.46 | 1.41 | 1.47 | 0.93 | 0.31 | 0.22 | 85.2 |
| imid10 | 1.43 | 1.31 | 1.46 | 0.93 | 0.29 | 0.22 | 85.8 |

`err` by divergence, and by unit size:

| | 2.5% | 5% | 7.5% | 10% | 12.5% | 15% | 17.5% | 20% | 22.5% | 25% | 20 bp | 100 bp | 500 bp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pts10 | 0.78 | 1.63 | 2.50 | 3.26 | 4.18 | 5.12 | 6.42 | 8.16 | 11.64 | 15.25 | 0.51 | 3.74 | 5.64 |
| ipts10 | 0.00 | 0.01 | 0.05 | 0.23 | 0.49 | 0.98 | 1.79 | 3.84 | 8.82 | 13.53 | 0.45 | 1.60 | 1.67 |
| imid10 | 0.00 | 0.01 | 0.05 | 0.22 | 0.43 | 0.93 | 1.76 | 3.78 | 8.72 | 13.46 | 0.42 | 1.54 | 1.66 |

- `-indel` removes about two thirds of the errors overall, and nearly all of them up to 10% divergence.  The 500 bp units at 5% and 10% with 100 or 1000 copies, none of which was right before, are all perfect.
- It needs iterating more than before: about three rounds.
- It does little for 20 bp units, where the errors come from the parse.
- `-mid` is now a little better than `-pts`, mostly next to the parse boundaries (`errEnd` 1.31 against 1.41), for nearly twice the time.
- Not every array settles: with `-pts -indel` the consensus of 236 arrays was still changing at round 10 (159 with `-mid -indel`), where without `-indel` all had stopped by round 9.

## Results, 15 December 2026: computeAlignment()

With `-caThresh 10` every array is aligned copy by copy with `computeAlignment()`.  User seconds (fastest of three) and errors per 100 bases over all cells (12,536 arrays):

| `-iter` | default: time | `err` | `perfect` | `-caThresh 10`: time | `err` | `perfect` |
|---|---|---|---|---|---|---|
| 1 | 5.1 | 2.61 | 80.6 | 12.3 | 2.63 | 80.7 |
| 3 | 8.3 | 1.54 | 84.9 | 20.8 | 1.54 | 84.9 |
| 10 | 9.9 | 1.46 | 85.2 | 25.2 | 1.44 | 85.4 |

- `computeAlignment()` takes about two and a half times as long and is no more accurate: at 10 rounds it has 1.5% fewer errors, at one round 0.7% more.  By unit size at 10 rounds the two are 0.45 and 0.45 for 20 bp, 1.60 and 1.57 for 100 bp, and 1.67 and 1.64 for 500 bp.
- Both find a best alignment of the consensus to each copy between the same parse positions, so they can only differ in which of several equally good alignments they give: 64% of the 35,016 consensus sequences are the same at 10 rounds.
- With `-caThresh 10` the consensus of 147 arrays was still changing at round 10, against 236 by default.
