#!/bin/bash
# Runs tancons on the synthetic arrays from make-data.py with 1 to 10 alignment rounds (-iter),
# and with every array aligned copy by copy (-caThresh 10), and on the true parse: see README.md.
# Needs FAtoGDB, FasTAN and ONEview on the PATH, and tancons built in ../..  Everything is written
# to data/, which is not in git.
#   data/times.tsv    label, user and elapsed seconds: the fastest of REPS (default 3) runs
#   data/cells.tsv    accuracy for each cell and label, from score.py
#   data/summary.txt  accuracy by divergence, by unit, by copies and overall
#   data/cons.<label>.fa and .err   the tancons output; the .err of iter10 shows the convergence
#   data/parse.tsv    the FasTAN parse against the true copy boundaries, from parse-check.py
#   data/cells-true.tsv, data/summary-true.txt   accuracy when tancons is given the true parse
cd "$(dirname "$0")" && mkdir -p data && cd data || exit 1
TANCONS=../../../tancons
REPS=${REPS:-3}
[ -f grid.fa ] || python3 ../make-data.py -o grid || exit 1
[ -f grid.1ano ] || { FAtoGDB grid.fa && FasTAN -mp grid ; } || exit 1

printf 'label\tuser\telapsed\n' > times.tsv
labels=""
run () {	# label, then the tancons options
  local label=$1 ; shift
  for r in $(seq $REPS) ; do
    $TANCONS "$@" -o cons.$label.fa grid.1ano 2> cons.$label.err || { cat cons.$label.err ; exit 1 ; }
    grep '^user' cons.$label.err | tail -1 | sed 's/elapsed /elapsed	/' | cut -f 2,6
  done | sort -n | head -1 | sed "s/^/$label	/" >> times.tsv
  labels="$labels $label=cons.$label.fa"
}
for i in 1 2 3 4 6 10 ; do run iter$i -iter $i ; done
for i in 1 3 10 ; do run ca$i -caThresh 10 -iter $i ; done	# all by computeAlignment()
cat times.tsv
python3 ../score.py grid.truth.tsv $labels > cells.tsv 2> summary.txt
cat summary.txt

# the FasTAN parse against the true copy boundaries, and tancons on the true parse
python3 ../parse-check.py -o grid > parse.tsv || exit 1
cat parse.tsv
labels=""
for i in 1 10 ; do
  $TANCONS -iter $i -o cons.true-iter$i.fa grid.true.1ano 2> cons.true-iter$i.err || { cat cons.true-iter$i.err ; exit 1 ; }
  labels="$labels iter$i=cons.true-iter$i.fa"
done
python3 ../score.py grid.truth.tsv $labels > cells-true.tsv 2> summary-true.txt
cat summary-true.txt
