# microhet test

A small synthetic test of `microhet`, with known answers.

## The data

Three scaffolds, each with 40 (CA)n repeats (n from 8 to 30), separated by 900 bp of random sequence and flanked by GG so that the repeat boundaries are exact. B is a copy of A in which:

- about 45% of the repeats change length, mostly by a few units, but some by +40 or +80 units, which breaks the FastGA alignment into two overlapping pieces;
- scaffold s1 has a 200 bp N gap, so it is two contigs;
- scaffold s2 is reverse-complemented.

FasTAN finds 95 of the 120 repeats in A exactly, and microhet counts all 95 in B. FasTAN also finds 91 of them in B; the other 4 have B repeats (8 to 12 units) too short for FasTAN, which microhet counts from the B sequence. Of the 25 repeats FasTAN does not find in A, it finds 4 in B, and microhet counts these from B, in its B pass.

## Files

| File | What it is |
|---|---|
| `make-data.py` | generator: writes `A.fa`, `B.fa` and `truth.tsv` (fixed random seed) |
| `A.fa`, `B.fa` | the two haplotypes |
| `truth.tsv` | one row per repeat: scaffold, index, A units, B units, A start, B start (forward coordinates in the scaffold) |
| `A-tan.1aln`, `B-tan.1aln` | FasTAN output for A and B |
| `A-B.1aln` | FastGA alignment of A to B |
| `A-B-shuf.1aln` | `A-B.1aln` with its alignments in a random order, since microhet must not rely on them being sorted (ALNchain output, for example, is not) |
| `shuffle-aln.py` | makes `A-B-shuf.1aln`; the commands are in its header |
| `expected.py` | computes the expected microhet output from `truth.tsv` and the FasTAN records, without using microhet |
| `expected-table.tsv` | expected output of `microhet A-tan B-tan A-B.1aln` (ground truth) |
| `expected-matrix.tsv` | expected output of `microhet -m A-tan B-tan A-B.1aln` (ground truth) |
| `run.sh` | runs `../../microhet -sa A.fa -sb B.fa` in both modes, and on the unsorted alignments, and diffs against the expected files |

## Running the test

Build microhet in the top directory, then:

```bash
bash TEST/microhet/run.sh
```

It prints `microhet table OK`, `microhet -m matrix OK` and `microhet unsorted alignments OK`, or `FAILED` with a diff, and exits non-zero on failure.

## Regenerating the data

This needs FasTAN and FastGA. Run in this directory:

```bash
python3 make-data.py && FasTAN -oA-tan -a A.fa && FasTAN -oB-tan -a B.fa && FastGA -1:A-B A.fa B.fa
python3 expected.py > expected-table.tsv && python3 expected.py -m > expected-matrix.tsv
```
