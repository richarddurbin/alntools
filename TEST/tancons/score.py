#!/usr/bin/env python3
# Scores tancons consensus sequences against the templates of the synthetic arrays from make-data.py.
#
#   score.py <truth.tsv> <label>=<cons.fa> [<label>=<cons.fa> ...] > cells.tsv
#
# FasTAN can report several arrays for one synthetic array, and with a unit that is not the true
# one.  Each synthetic array is scored on its "best" record, the one with the longest span, which
# is the same record in every tancons output from one .1ano file (a round 1 only output lacks the
# arrays with no exact-unit copy).  A consensus is compared to the template as a circle, since the
# phase of the FasTAN parse is arbitrary: its errors are the fewest edits (substitutions and single
# base indels) that turn it into a substring of repeated copies of the template.  Errors are only
# counted for best records with the true unit size.
#
# Writes one line per cell (divergence, unit, copies) and label to stdout:
#   arrays    synthetic arrays in the cell
#   found     those with a best record in this output
#   unitOK    those whose best record has the true unit size; the columns after this are over these
#   cover     mean span of the best record / length of the array
#   match     mean of the match percentage tancons reports
#   perfect   percentage of consensus sequences with no error
#   err       errors per 100 bases of consensus
#   errEnd    the same within the outer 10% of the unit at each end, next to the parse boundary
#   errMid    the same in the remaining 80%
#   sub, ins, del   err split into substitutions, extra bases in the consensus and bases missing from it
# and summaries by divergence and by unit to stderr.

import sys
from multiprocessing import Pool

def myers(pat, text):	# best semi-global match of pat in text: (edits, end in text), leftmost end
    m = len(pat)
    peq = {}
    for i, c in enumerate(pat): peq[c] = peq.get(c, 0) | (1 << i)
    mask = (1 << m) - 1 ; high = 1 << (m - 1)
    pv, mv, score = mask, 0, m
    best, bestEnd = m, 0
    for j, c in enumerate(text):
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & mask)
        mh = pv & xh
        if ph & high: score += 1
        elif mh & high: score -= 1
        ph = (ph << 1) & mask
        mh = (mh << 1) & mask
        pv = mh | (~(xv | ph) & mask)
        mv = ph & xv
        if score < best: best, bestEnd = score, j + 1
    return best, bestEnd

def errorPositions(cons, template):
    # the fewest edits that make cons a substring of repeated copies of template, as (position in
    # cons, kind), the kind being S substitution, I extra base in cons, D base missing from cons
    m, u = len(cons), len(template)
    text = template * (m // u + 3)
    if cons in text: return []
    k, end = myers(cons, text)
    # align backwards from the end, within k of the diagonal, to find where the edits are
    a = cons[::-1] ; b = text[:end][::-1]
    if len(b) > m + k: b = b[:m + k]
    n = len(b) ; INF = 1 << 30 ; w = 2 * k + 1
    rows = [[c - k if c >= k else INF for c in range(w)]]	# row 0: only b positions 0..k are in the band
    for i in range(1, m + 1):				# cell [i][c] is b position j = i - k + c
        prev = rows[-1] ; cur = [INF] * w ; ai = a[i-1]
        for c in range(w):
            j = i - k + c
            if j < 0 or j > n: continue
            x = prev[c+1] + 1 if c + 1 < w else INF	# a[i-1] against nothing: extra base in cons
            if j > 0:
                y = prev[c] + (ai != b[j-1])		# diagonal
                if y < x: x = y
                if c > 0 and cur[c-1] + 1 < x: x = cur[c-1] + 1 # b[j-1] against nothing: base missing
            cur[c] = x
        rows.append(cur)
    c = min(range(w), key = lambda c: rows[m][c])
    if rows[m][c] != k: raise RuntimeError('banded alignment %d does not match %d' % (rows[m][c], k))
    errs = [] ; i = m
    while i > 0 or i - k + c > 0:
        j = i - k + c ; d = rows[i][c]
        if i > 0 and j > 0 and d == rows[i-1][c] + (a[i-1] != b[j-1]):
            if a[i-1] != b[j-1]: errs.append((m - i, 'S'))	# position in cons of a[i-1]
            i -= 1
        elif i > 0 and c + 1 < w and d == rows[i-1][c+1] + 1:
            errs.append((m - i, 'I')) ; i -= 1 ; c += 1
        else:
            errs.append((min(m - i, m - 1), 'D')) ; c -= 1
    return errs

def scoreRecord(job):
    return job, errorPositions(job[0], job[1])

def readCons(fileName):	# (seq, start, end, unit) -> (count, match, consensus)
    recs = {}
    with open(fileName) as f:
        for line in f:
            if not line.startswith('>'): continue
            unit, loc, count, match = line[1:].strip().split('#')
            seq, coords = loc.rsplit(':', 1)
            start, end = coords.split('-')
            recs[(seq, int(start), int(end), int(unit[4:]))] = (int(count), float(match),
                                                                f.readline().strip())
    return recs

def main():
    if len(sys.argv) < 3: sys.exit('usage: score.py <truth.tsv> <label>=<cons.fa> ...')
    truth = {}		# seq -> (unit, copies, div, start, end, template)
    cellArrays = {}	# (div, unit, copies) -> [seq]
    for line in open(sys.argv[1]):
        name, unit, copies, div, start, end, template = line.split()
        truth[name] = (int(unit), int(copies), div, int(start), int(end), template)
        cellArrays.setdefault((float(div), int(unit), int(copies)), []).append(name)
    labels, outputs = [], {}
    for arg in sys.argv[2:]:
        label, fileName = arg.split('=', 1)
        labels.append(label) ; outputs[label] = readCons(fileName)

    best = {}		# seq -> key of its best record, from the output with most records
    for key in max(outputs.values(), key = len):
        if key[0] in truth and (key[0] not in best or key[2] - key[1] > best[key[0]][2] - best[key[0]][1]):
            best[key[0]] = key

    jobs = set((outputs[label][key][2], truth[seq][5])	# many are the same in several outputs
               for label in labels for seq, key in best.items()
               if key[3] == truth[seq][0] and key in outputs[label])
    with Pool(8) as pool:
        errs = dict(pool.imap_unordered(scoreRecord, jobs, chunksize = 64))

    cols = 'arrays found unitOK cover match perfect err errEnd errMid sub ins del'.split()
    print('div\tunit\tcopies\tlabel\t' + '\t'.join(cols))
    groups = {}		# for the summaries: (what, value, label) -> sums
    def add(what, value, label, stats):
        g = groups.setdefault((what, value, label), [0] * len(stats))
        for i, x in enumerate(stats): g[i] += x
    def rates(s):	# from the sums: arrays found unitOK span/length match perfect err errEnd errMid bases endBases
        nOK = s[2]
        if not nOK: return [s[0], s[1], 0] + ['.'] * 9
        return [s[0], s[1], nOK, '%.2f' % (s[3]/nOK), '%.1f' % (s[4]/nOK), '%.1f' % (100.0*s[5]/nOK),
                '%.3f' % (100.0*s[6]/s[9]), '%.3f' % (100.0*s[7]/s[10]), '%.3f' % (100.0*s[8]/(s[9]-s[10])),
                '%.3f' % (100.0*s[11]/s[9]), '%.3f' % (100.0*s[12]/s[9]), '%.3f' % (100.0*s[13]/s[9])]
    for cell in sorted(cellArrays):
        div, unit, copies = cell
        edge = max(1, unit // 10)
        for label in labels:
            out = outputs[label]
            s = [len(cellArrays[cell])] + [0] * 13
            for seq in cellArrays[cell]:
                key = best.get(seq)
                if not key or key not in out: continue
                s[1] += 1
                if key[3] != unit: continue
                t = truth[seq] ; e = errs[(out[key][2], t[5])]
                nEnd = sum(1 for p, kind in e if p < edge or p >= unit - edge)
                s[2] += 1
                s[3] += (key[2] - key[1]) / (t[4] - t[3])
                s[4] += out[key][1]
                s[5] += (not e)
                s[6] += len(e) ; s[7] += nEnd ; s[8] += len(e) - nEnd
                s[9] += unit ; s[10] += 2 * edge
                for p, kind in e: s[11 + 'SID'.index(kind)] += 1
            print('%g\t%d\t%d\t%s\t' % (div, unit, copies, label) + '\t'.join(str(x) for x in rates(s)))
            add('div', div, label, s) ; add('unit', unit, label, s) ; add('copies', copies, label, s)
            add('all', 0, label, s)
    for what in ['div', 'unit', 'copies', 'all']:
        sys.stderr.write('\nby %s\tlabel\t' % what + '\t'.join(cols) + '\n')
        for value in sorted(set(g[1] for g in groups if g[0] == what)):
            for label in labels:
                sys.stderr.write('%g\t%s\t' % (value, label)
                                 + '\t'.join(str(x) for x in rates(groups[(what, value, label)])) + '\n')

if __name__ == '__main__':
    main()
