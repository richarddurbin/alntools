#!/bin/bash
# Synthetic test of microhet: 3 scaffolds with 120 (CA)n repeats, B differing in some lengths,
# some by +40 or +80 units, which splits the FastGA alignment; one N gap; scaffold s2 is
# reverse-complemented in B. The expected outputs come from expected.py, not from microhet.
# To regenerate the data (needs FasTAN and FastGA):
#   python3 make-data.py && FasTAN -oA-tan -a A.fa && FasTAN -oB-tan -a B.fa && FastGA -1:A-B A.fa B.fa
#   python3 expected.py > expected-table.tsv && python3 expected.py -m > expected-matrix.tsv
cd "$(dirname "$0")"
M="../../microhet -sa A.fa -sb B.fa"   # the tan files' sequence references point to where they were made
status=0
if diff <($M A-tan B-tan A-B.1aln 2>/dev/null) expected-table.tsv ; then echo "microhet table OK"
else echo "microhet table FAILED" ; status=1 ; fi
if diff <($M -m A-tan B-tan A-B.1aln 2>/dev/null) expected-matrix.tsv ; then echo "microhet -m matrix OK"
else echo "microhet -m matrix FAILED" ; status=1 ; fi
if diff <($M A-tan B-tan A-B-shuf.1aln 2>/dev/null) expected-table.tsv ; then echo "microhet unsorted alignments OK"
else echo "microhet unsorted alignments FAILED" ; status=1 ; fi
exit $status
