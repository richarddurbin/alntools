#!/usr/bin/env python3
# Makes synthetic tandem arrays with known unit sequences, to test tancons.
#
# There is a cell for each combination of unit size, number of copies and divergence.  Each cell
# has several independent arrays, each from its own random template: the array is nCopies copies
# of the template, each mutated independently at a rate of 'divergence' events per template base,
# an event being a substitution (80%), a single base insertion (10%) or a single base deletion
# (10%).  Each array is a sequence of its own, named u<unit>_n<copies>_d<divergence%>_r<replicate>,
# with random flanking sequence on each side.
#
# Writes <prefix>.fa and <prefix>.truth.tsv, the latter with columns: sequence name, unit, copies,
# divergence (%), array start and end in the sequence, template.
# The same arguments always give the same files: each cell has its own seed.

import argparse, random, sys
from multiprocessing import Pool

def parseArgs():
    p = argparse.ArgumentParser(description='make synthetic tandem arrays to test tancons')
    p.add_argument('-o', '--prefix', default='data/grid', help='output prefix [data/grid]')
    p.add_argument('--units', default='20,100,500', help='unit sizes [20,100,500]')
    p.add_argument('--copies', default='10,100,1000', help='numbers of copies [10,100,1000]')
    p.add_argument('--divs', default='2.5,5,7.5,10,12.5,15,17.5,20,22.5,25',
                   help='divergences from the template in percent [2.5,5,...,25]')
    p.add_argument('--target', type=int, default=1200000,
                   help='array bases per cell, which sets the number of replicates [1200000]')
    p.add_argument('--minReps', type=int, default=10, help='minimum replicates per cell [10]')
    p.add_argument('--maxReps', type=int, default=500, help='maximum replicates per cell [500]')
    p.add_argument('--flank', type=int, default=500, help='random flank each side of an array [500]')
    p.add_argument('--sub', type=float, default=0.8, help='fraction of events that are substitutions [0.8]')
    p.add_argument('--ins', type=float, default=0.1, help='fraction that are insertions [0.1]')
    p.add_argument('--seed', type=int, default=1, help='random seed [1]')
    p.add_argument('-T', '--threads', type=int, default=8, help='processes [8]')
    return p.parse_args()

BASES = 'acgt'
OTHER = {b: [c for c in BASES if c != b] for b in BASES}

def randSeq(rng, n):
    return ''.join(rng.choices(BASES, k=n))

def mutate(rng, template, div, pSub, pIns, coord = None):
    # if coord is a list, the template position of each base of the copy is added to it; an
    # inserted base has the position of the template base it is before
    out = []
    for i, b in enumerate(template):
        if rng.random() < div:
            x = rng.random()
            if x < pSub: out.append(rng.choice(OTHER[b]))		# substitution
            elif x < pSub + pIns: out.append(rng.choice(BASES)) ; out.append(b) # insertion before b
            # else deletion
        else:
            out.append(b)
        if coord is not None: coord.extend([i] * (len(out) - len(coord)))
    return ''.join(out)

def cellArrays(job, isCoord = False):
    # yields (name, template, the copies, the sequence) for each array of a cell, and if isCoord
    # also a list for each copy of the template position of each of its bases
    unit, copies, divPct, reps, flank, pSub, pIns, seed = job
    rng = random.Random('%d:%d:%d:%s' % (seed, unit, copies, divPct))
    div = float(divPct) / 100.0
    for r in range(reps):
        name = 'u%d_n%d_d%s_r%d' % (unit, copies, divPct, r)
        template = randSeq(rng, unit)
        coords = [[] for i in range(copies)] if isCoord else [None] * copies
        units = [mutate(rng, template, div, pSub, pIns, coords[i]) for i in range(copies)]
        seq = randSeq(rng, flank) + ''.join(units) + randSeq(rng, flank)
        yield (name, template, units, seq, coords) if isCoord else (name, template, units, seq)

def makeCell(job):
    unit, copies, divPct, reps, flank, pSub, pIns, seed = job
    fa, truth = [], []
    for name, template, units, seq in cellArrays(job):
        array = ''.join(units)
        fa.append('>%s\n' % name)
        fa.extend(seq[i:i+100] + '\n' for i in range(0, len(seq), 100))
        truth.append('%s\t%d\t%d\t%s\t%d\t%d\t%s\n'
                     % (name, unit, copies, divPct, flank, flank + len(array), template))
    return ''.join(fa), ''.join(truth)

def cellJobs(a):		# the cells, in the order they are written
    jobs = []
    for divPct in a.divs.split(','):
        for unit in [int(x) for x in a.units.split(',')]:
            for copies in [int(x) for x in a.copies.split(',')]:
                reps = max(a.minReps, min(a.maxReps, a.target // (unit * copies)))
                jobs.append((unit, copies, divPct, reps, a.flank, a.sub, a.ins, a.seed))
    return jobs

def main():
    a = parseArgs()
    jobs = cellJobs(a)
    nSeq = nBase = 0
    with Pool(a.threads) as pool, open(a.prefix + '.fa', 'w') as fa, \
         open(a.prefix + '.truth.tsv', 'w') as truth:
        for f, t in pool.imap(makeCell, jobs):	# in order, so the files are reproducible
            fa.write(f) ; truth.write(t)
            nSeq += t.count('\n') ; nBase += len(f)
    sys.stderr.write('wrote %d arrays in %d cells, about %.1f Mb, to %s.fa\n'
                     % (nSeq, len(jobs), nBase / 1e6, a.prefix))

if __name__ == '__main__':
    main()
