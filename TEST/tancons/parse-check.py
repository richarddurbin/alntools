#!/usr/bin/env python3
# Compares the FasTAN parse of the synthetic arrays from make-data.py with their true copy
# boundaries, and writes a .1ano file with the true parse, to run tancons on.
#
#   parse-check.py [the options given to make-data.py] > parse.tsv
#
# It makes the arrays again as make-data.py did, keeping the template position of every base, and
# reads <prefix>.1ano with ONEview.  As in score.py, each synthetic array is looked at through its
# best FasTAN record, the one with the longest span, if that has the true unit size.  Each parse
# position inside the array is at some position of the template, its phase.  The phase of the
# record is its commonest one, and the jitter of a parse position is its phase minus that, in
# (-unit/2, unit/2].  A FasTAN copy, from one parse position to the next, should advance one unit
# along the template: one that advances none or two or more (to the nearest unit) is a miscount.
#
# Writes to stdout a line for each unit size and divergence:
#   arrays    synthetic arrays whose best record has the true unit size
#   bounds    their parse positions
#   exact     percentage of those with no jitter
#   in1 in2 in5   percentage with jitter of at most 1, 2 and 5 bases
#   meanAbs   mean size of the jitter, in bases
#   exactLen  percentage of FasTAN copies exactly one unit long, as round 1 of tancons uses
#   inFrame   percentage of those whose two ends have the same phase
#   miscount  FasTAN copies that are not one unit of the template, per 1000
# and <prefix>.true.1ano, a copy of the .1ano with one record for each synthetic array, with a
# parse position at each true copy boundary (needs ONEview on the PATH).

import importlib.util, os, subprocess, sys
from bisect import bisect_right
from collections import Counter
from multiprocessing import get_context

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('makedata', os.path.join(here, 'make-data.py'))
md = importlib.util.module_from_spec(spec) ; spec.loader.exec_module(md)

records = {}	# sequence name -> its best record (start, unit, parse positions in the sequence)
seqIndex = {}	# sequence name -> index in the .1ano

def readAno(fileName):	# fills records and seqIndex; returns the header lines up to the first M
    out = subprocess.run(['ONEview', fileName], capture_output=True, text=True, check=True).stdout
    head, names, isHead = [], [], True
    m = unit = None
    for line in out.split('\n'):
        t = line[:1]
        if t == 'M': isHead = False ; f = line.split() ; m = (int(f[1]), int(f[2]), int(f[3]))
        elif isHead:
            if t not in '#@+%!': head.append(line)	# not the counts, nor FasTAN's provenance
            if t == 'S': names.append(line.split()[2])
        elif t == 'L': unit = int(line.split()[2])
        elif t == 'P':
            name = names[m[0]]
            old = records.get(name)
            if not old or m[2] - m[1] > old[3]:
                records[name] = (m[1], unit, [m[1] + int(x) for x in line.split()[2:]], m[2] - m[1])
    for i, name in enumerate(names): seqIndex[name] = i
    return head

def checkCell(job):
    unit, flank = job[0], job[4]
    half = unit // 2
    s = [0] * 11	# arrays bounds exact in1 in2 in5 sumAbs copies miscount exactLen inFrame
    trueLines = []
    for name, template, units, seq, coords in md.cellArrays(job, True):
        starts = [flank]			# of the true copies in the sequence
        for c in units: starts.append(starts[-1] + len(c))
        trueLines.append('M %d %d %d\nL %d %d\nP %d %s\n'
                         % (seqIndex[name], flank, starts[-1], len(str(unit)), unit, len(starts),
                            ' '.join(str(x - flank) for x in starts)))
        rec = records.get(name)
        if not rec or rec[1] != unit: continue
        where = []			# (copy, template position) of each parse position in the array
        for p in rec[2]:
            if p < flank or p >= starts[-1]: where.append(None) ; continue
            j = bisect_right(starts, p) - 1
            where.append((j, coords[j][p - starts[j]]))
        inside = [w for w in where if w]
        if not inside: continue
        phase = Counter(t for j, t in inside).most_common(1)[0][0]
        s[0] += 1
        for j, t in inside:
            d = (t - phase + half) % unit - half
            s[1] += 1 ; s[2] += (d == 0) ; s[3] += (abs(d) <= 1) ; s[4] += (abs(d) <= 2)
            s[5] += (abs(d) <= 5) ; s[6] += abs(d)
        for i in range(len(where) - 1):
            a, b = where[i], where[i+1]
            if not a or not b: continue
            s[7] += 1
            if round(((b[0] - a[0]) * unit + b[1] - a[1]) / unit) != 1: s[8] += 1
            if rec[2][i+1] - rec[2][i] == unit: s[9] += 1 ; s[10] += (a[1] == b[1])
    return job[0], float(job[2]), s, ''.join(trueLines)

def main():
    a = md.parseArgs()
    head = readAno(a.prefix + '.1ano')
    sums = {}
    with get_context('fork').Pool(a.threads) as pool, open(a.prefix + '.true.txt', 'w') as f:
        f.write('\n'.join(head) + '\n')
        for unit, div, s, trueLines in pool.imap(checkCell, md.cellJobs(a)):	# in sequence order
            f.write(trueLines)
            t = sums.setdefault((unit, div), [0] * len(s))
            for i, x in enumerate(s): t[i] += x
    subprocess.run(['ONEview', '-b', '-o', a.prefix + '.true.1ano', a.prefix + '.true.txt'], check=True)
    os.remove(a.prefix + '.true.txt')
    print('unit\tdiv\tarrays\tbounds\texact\tin1\tin2\tin5\tmeanAbs\texactLen\tinFrame\tmiscount')
    for (unit, div), s in sorted(sums.items()):
        if not s[1] or not s[7]: print('%d\t%g\t%d\t0' % (unit, div, s[0]) + '\t.' * 8) ; continue
        print('%d\t%g\t%d\t%d\t%.1f\t%.1f\t%.1f\t%.1f\t%.2f\t%.1f\t%s\t%.2f'
              % (unit, div, s[0], s[1], 100.0*s[2]/s[1], 100.0*s[3]/s[1], 100.0*s[4]/s[1],
                 100.0*s[5]/s[1], s[6]/s[1], 100.0*s[9]/s[7],
                 '%.1f' % (100.0*s[10]/s[9]) if s[9] else '.', 1000.0*s[8]/s[7]))

if __name__ == '__main__':
    main()
