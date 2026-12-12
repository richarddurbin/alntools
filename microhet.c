/*  File: microhet.c
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2026
 *-------------------------------------------------------------------
 * Description: find microsatellite heterozygosity from A-tan.1aln, B-tan.1aln and A-B.1aln
 * Exported functions:
 * HISTORY:
 * Last edited: Dec 12 22:04 2026 (claude)
 * Created: Fri Dec 11 12:31:40 2026 (rd109)
 *-------------------------------------------------------------------
 */

#include "ONElib.h"
#include "alntools.h"

static char* usage = "Usage: microhet <options>* <A-tan>[.1aln] <B-tan>[.1aln] <A-B>[.1aln]\n"
  "  Finds exact dinucleotide repeats in <A-tan> and <B-tan> that align in <A-B>\n"
  "  and scores heterozygosity as a function of repeat length, that of the longer of the pair.\n"
  "  Options are:\n"
  "    -k <n>               kmer [2]\n"
  "    -e <x>               max error rate [0.]\n"
  "    -t <n>               tolerance in bp when matching mapped A repeats to B repeats [20]\n"
  "    -m                   write a matrix of counts by longer and shorter length instead of the het table\n"
  "                           each row is: longer_units nHet <n with shorter_units = longer, longer-1, ...>+\n"
  "  Example usage:\n"
  "    FastGA -k -1:A-B A B // NB can be A.fa or A.fa.gz or A.1seq\n"
  "    FasTAN -o A-tan -a A\n"
  "    FasTAN -o B-tan -a B\n"
  "    microhet A-tan B-tan A-B > A-B.microhet\n" ;

// returns the TanLines with unit k and error rate <= eMax, in contig coordinates: seq is the contig;
// from here on score is the length in units, i.e. (end-start)/k
static Array readTanLines (OneFile *of, int k, double eMax)
{
  Array a = arrayCreate (1024, TanLine) ;

  if (!oneGoto (of, 'A', 1) || !oneReadLine (of)) // oneGoto() doesn't read the line
    die ("failed to find an A line in %s", of->fileName) ;
  while (of->lineType == 'A')
    { TanLine *b = arrayp(a, arrayMax(a), TanLine) ;
      b->seq = oneInt(of,0) ;
      if (b->seq != oneInt(of,3))
	die ("target mismatch line %lld - not a TAN file?", (long long)of->line) ;
      b->start = oneInt(of,4) ;
      b->end   = oneInt(of,2) ;
      b->unit = 0 ; b->score = 0. ; b->count = 0 ;
      double len = oneInt(of,2) - oneInt(of,4) ;
      while (oneReadLine(of) && of->lineType != 'A')
	if (of->lineType == 'D') b->score = (int)(1000*(1.0 - oneInt(of,0)/len)) ;
	else if (of->lineType == 'U') b->unit = oneInt(of,0) ;
      if (b->unit != k || b->score < 1000*(1.0 - eMax)) --arrayMax(a) ;
      else b->score = (b->end - b->start) / k ;
    }

  return a ;
}

static I64 maxTanLen (Array a)
{
  I64 i, max = 0 ;
  for (i = 0 ; i < arrayMax(a) ; ++i)
    { TanLine *x = arrp(a,i,TanLine) ;
      if (x->end - x->start > max) max = x->end - x->start ;
    }
  return max ;
}

// crude map of position x in [aStart,aEnd] into b, by linear interpolation within its trace
// interval; bCum[i] is the b position at the start of interval i, bCum[nt] the end of the last
static I64 traceMap (I64 x, I64 aStart, I64 aEnd, int tSpace, I64 *bCum, I64 nt)
{
  I64 i = x/tSpace - aStart/tSpace ;
  if (i >= nt) i = nt-1 ;	// x == aEnd and aEnd is a multiple of tSpace
  I64 a0 = i ? (aStart/tSpace + i) * tSpace : aStart ;
  I64 a1 = (i < nt-1) ? (aStart/tSpace + i + 1) * tSpace : aEnd ;
  return bCum[i] + ((x - a0) * (bCum[i+1] - bCum[i]) + (a1 - a0)/2) / (a1 - a0) ;
}

// where the ends of an aTan record map in B: [0] for start, [1] for end
// When a length difference breaks the alignment, FastGA's two pieces can overlap in A across the
// whole repeat, so each end lies in both. Then the start is best mapped by the piece that extends
// further left, and the end by the one that extends further right, since those contain the flanks.
typedef struct {
  int  n[2] ;		// number of alignments containing this end
  int  bCtg[2] ;
  I64  bPos[2] ;	// position in forward coordinates of contig bCtg
  bool isRC[2] ;
  I64  aln[2] ;		// index of the alignment that mapped this end
  I64  aFlank[2] ;	// aStart for start, aEnd for end, of that alignment
  bool isConflict[2] ;	// alignments containing this end differ in contig or orientation
} TanMap ;

// to visit the alignments in order of (a, aStart): n is the alignment's object number for oneGoto()
typedef struct {
  I64 a, aStart, n ;
} AlnIndex ;

static int alnIndexCompare (const void *x, const void *y)
{
  AlnIndex *ax = (AlnIndex*)x, *ay = (AlnIndex*)y ;
  if (ax->a != ay->a) return ax->a < ay->a ? -1 : 1 ;
  if (ax->aStart != ay->aStart) return ax->aStart < ay->aStart ? -1 : 1 ;
  return ax->n < ay->n ? -1 : (ax->n > ay->n) ;
}

#define N_OFFSET_BINS 8
static int offsetBin[N_OFFSET_BINS] = { 0, 2, 5, 10, 20, 50, 100, INT_MAX } ;

static void reportOffsets (char *label, I64 *count)
{
  int i ;
  fprintf (stderr, "  max(start,end) offsets for %s pairs:", label) ;
  for (i = 0 ; i < N_OFFSET_BINS ; ++i)
    if (count[i])
      { if (offsetBin[i] == INT_MAX) fprintf (stderr, " >%d: %lld", offsetBin[i-1], count[i]) ;
	else fprintf (stderr, " <=%d: %lld", offsetBin[i], count[i]) ;
      }
  fputc ('\n', stderr) ;
}

int main (int argc, char *argv[])
{
  timeUpdate (0) ;
  storeCommandLine (argc, argv) ;
  --argc ; ++argv ;
  if (!argc) { fprintf (stderr, "%s", usage) ; exit (1) ; }

  static int k = 2 ;
  static double eMax = 0. ;
  static int tolerance = 20 ;
  static bool isMatrix = false ;

  while (argc > 3 && **argv == '-')
    { if (!strcmp (*argv, "-k") && argc > 1)
        { argc-- ; ++argv ;
	  if (!(k = atoi (*argv)) || k < 1)
            { fprintf (stderr, "k value %s must be > 0\n", *argv) ;
              exit (1) ;
            }
        }
      else if (!strcmp (*argv, "-e") && argc > 1)
        { argc-- ; ++argv ;
	  eMax = atof (*argv) ;
	  if (eMax < 0. || eMax >= 1.)
            { fprintf (stderr, "e value %s must be in [0.,1.)\n", *argv) ;
              exit (1) ;
            }
	}
      else if (!strcmp (*argv, "-t") && argc > 1)
        { argc-- ; ++argv ;
	  tolerance = atoi (*argv) ;
	  if (tolerance < 0)
            { fprintf (stderr, "t value %s must be >= 0\n", *argv) ;
              exit (1) ;
            }
	}
      else if (!strcmp (*argv, "-m")) isMatrix = true ;
      else die ("unknown option: %s\n%s", *argv, usage) ;
      argc-- ; argv++ ;
    }

  if (argc != 3) die ("number of arguments %d != 3 - run without arguments for usage", argc) ;

  OneSchema *schema = oneSchemaCreateFromText(schemaText) ;

  OneFile   *ofA    = oneFileOpenRead (argv[0], schema, "aln", 1) ;
  if (!ofA)   die ("failed to open aln file %s", argv[0]) ;
  Gdb       *gdbA   = readGdb (ofA, 1, stderr) ;
  if (!gdbA)  die ("failed to read scaffold info (Gdb) for %s", argv[0]) ;
  Array aTan = readTanLines (ofA, k, eMax) ;
  arraySort (aTan, tanLineCompareSeq) ; // FasTAN with several threads writes contigs out of order
  oneFileClose (ofA) ;

  OneFile   *ofB    = oneFileOpenRead (argv[1], schema, "aln", 1) ;
  if (!ofB)   die ("failed to open aln file %s", argv[1]) ;
  Gdb       *gdbB   = readGdb (ofB, 1, stderr) ;
  if (!gdbB)  die ("failed to read scaffold info (Gdb) for %s", argv[1]) ;
  Array bTan = readTanLines (ofB, k, eMax) ;
  arraySort (bTan, tanLineCompareSeq) ;
  oneFileClose (ofB) ;
  fprintf (stderr, "read %lld A and %lld B tandem repeats with unit %d and error <= %.3f\n",
	   (long long)arrayMax(aTan), (long long)arrayMax(bTan), k, eMax) ;

  OneFile   *ofAB   = oneFileOpenRead (argv[2], schema, "aln", 1) ;
  if (!ofAB)   die ("failed to open aln file %s", argv[2]) ;
  int tSpace = 0 ;		// the global t line comes before the GDB skeletons and alignments
  while (oneReadLine (ofAB) && ofAB->lineType != 'g' && ofAB->lineType != 'A')
    if (ofAB->lineType == 't') tSpace = oneInt(ofAB,0) ;
  if (tSpace <= 0) die ("failed to find trace spacing (t line) in %s", argv[2]) ;
  Gdb       *gdbA2   = readGdb (ofAB, 1, 0) ;
  if (!gdbA2)  die ("failed to read scaffold info (Gdb) for A in %s", argv[2]) ;
  if (!gdbMatch (gdbA, gdbA2)) die ("scaffolds in %s and %s do not match", argv[0], argv[2]) ;
  gdbDestroy (gdbA2) ;
  Gdb       *gdbB2   = readGdb (ofAB, 2, 0) ;
  if (!gdbB2)  die ("failed to read scaffold info (Gdb) for B in %s", argv[2]) ;
  if (!gdbMatch (gdbB, gdbB2)) die ("scaffolds in %s and %s do not match", argv[1], argv[2]) ;
  gdbDestroy (gdbB2) ;

  // Map the ends of the aTan records into B, crudely through the trace points.
  // The two ends are mapped separately, because a length difference in the repeat can break
  // the alignment into two, so that no single alignment spans the repeat.
  // The alignments are visited in order of (a, aStart), so iLow, the lowest aTan record that can
  // have an end in the current alignment, only moves forwards.
  I64 nTan = arrayMax(aTan) ;
  TanLine *aTan0 = arrp(aTan,0,TanLine) ;
  TanMap *map = new0 (nTan, TanMap) ;
  I64 maxLenA = maxTanLen (aTan) ;
  Array bCumArray = arrayCreate (1024, I64) ;
  I64 i, iLow = 0 ;

  // ofAB need not be sorted on (a, aStart), e.g. after ALNchain, so first index the alignments
  // and sort the index; oneGoto() is then only needed when the next alignment in the index is
  // not the next one in the file
  Array alnIndex = arrayCreate (4096, AlnIndex) ;
  if (!oneGoto (ofAB, 'A', 1) || !oneReadLine (ofAB))
    die ("failed to find an A line in %s", ofAB->fileName) ;
  while (ofAB->lineType == 'A')
    { AlnIndex *ai = arrayp(alnIndex, arrayMax(alnIndex), AlnIndex) ;
      ai->a = oneInt(ofAB,0) ; ai->aStart = oneInt(ofAB,1) ;
      ai->n = arrayMax(alnIndex) ;	// oneGoto() counts objects from 1
      while (oneReadLine(ofAB) && ofAB->lineType != 'A') ;
    }
  arraySort (alnIndex, alnIndexCompare) ;
  I64 ia, nAln = arrayMax(alnIndex), nGoto = 0, nextN = 0 ; // nextN: number of the A line just read
  for (ia = 0 ; ia < nAln ; ++ia)
    { AlnIndex *ai = arrp(alnIndex, ia, AlnIndex) ;
      I64 nAlnObj = ai->n ;
      if (nAlnObj != nextN)
	{ if (!oneGoto (ofAB, 'A', nAlnObj) || !oneReadLine (ofAB))
	    die ("failed to go to alignment %lld in %s", (long long)nAlnObj, argv[2]) ;
	  ++nGoto ;
	}
      if (ofAB->lineType != 'A' || oneInt(ofAB,0) != ai->a || oneInt(ofAB,1) != ai->aStart)
	die ("alignment %lld in %s is not where the index says", (long long)nAlnObj, argv[2]) ;
      I64 a = oneInt(ofAB,0), aStart = oneInt(ofAB,1), aEnd = oneInt(ofAB,2) ;
      I64 b = oneInt(ofAB,3), bStart = oneInt(ofAB,4), bEnd = oneInt(ofAB,5) ;
      bool isRC = false ;
      I64 nt = 0, *t = 0 ;
      // t stays valid after reading later lines, because ONElib keeps a buffer per line type
      while (oneReadLine(ofAB) && ofAB->lineType != 'A')
	if (ofAB->lineType == 'R') isRC = true ;
	else if (ofAB->lineType == 'T') { nt = oneLen(ofAB) ; t = oneIntList(ofAB) ; }
      nextN = (ofAB->lineType == 'A') ? nAlnObj + 1 : 0 ;

      if (nt != (aEnd-1)/tSpace - aStart/tSpace + 1)
	die ("alignment %lld has %lld trace points for a %lld-%lld with spacing %d",
	     (long long)nAlnObj, (long long)nt, (long long)aStart, (long long)aEnd, tSpace) ;
      array(bCumArray, nt, I64) = 0 ;	// make sure there is space
      I64 *bCum = arrp(bCumArray,0,I64) ;
      bCum[0] = bStart ;		// in the frame of b, i.e. reverse complemented if isRC
      for (i = 0 ; i < nt ; ++i) bCum[i+1] = bCum[i] + t[i] ;
      if (bCum[nt] != bEnd)
	die ("trace points for alignment %lld sum to %lld not %lld",
	     (long long)nAlnObj, (long long)(bCum[nt]-bStart), (long long)(bEnd-bStart)) ;
      I64 bLen = gdbB->ctgLen[b] ;

      while (iLow < nTan && (aTan0[iLow].seq < a ||
			     (aTan0[iLow].seq == a && aTan0[iLow].start < aStart - maxLenA)))
	++iLow ;
      for (i = iLow ; i < nTan && aTan0[i].seq == a && aTan0[i].start < aEnd ; ++i)
	{ TanLine *x = &aTan0[i] ;
	  TanMap  *m = &map[i] ;
	  int j ;
	  for (j = 0 ; j < 2 ; ++j)
	    { I64 pos = j ? x->end : x->start ;
	      if (j ? (pos <= aStart || pos > aEnd) : (pos < aStart)) continue ;
	      if (m->n[j]++ && (m->bCtg[j] != b || m->isRC[j] != isRC)) m->isConflict[j] = true ;
	      if (m->n[j] > 1 && (j ? aEnd <= m->aFlank[j] : aStart >= m->aFlank[j])) continue ;
	      I64 p = traceMap (pos, aStart, aEnd, tSpace, bCum, nt) ;
	      m->bCtg[j] = b ;
	      m->bPos[j] = isRC ? bLen - p : p ;
	      m->isRC[j] = isRC ;
	      m->aln[j] = nAlnObj ;
	      m->aFlank[j] = j ? aEnd : aStart ;
	    }
	}
    }
  oneFileClose (ofAB) ;
  arrayDestroy (bCumArray) ;
  arrayDestroy (alnIndex) ;
  fprintf (stderr, "read %lld alignments from %s, in order of (a, aStart) with %lld seeks\n",
	   (long long)nAln, argv[2], (long long)nGoto) ;

  // keep the aTan records whose ends each map consistently into B, converting them to B
  // coordinates; under reverse complement the start of A maps to the end in B
  I64 maxLenB = maxTanLen (bTan) ;
  I64 nUnmapped = 0, nConflict = 0, nDiscordant = 0, nTooLong = 0 ;
  I64 nSpanned = 0, nSplit = 0, nOverlap = 0, nInverted = 0 ;
  I64 n = 0 ;
  for (i = 0 ; i < nTan ; ++i)
    { TanLine *x = &aTan0[i] ;
      TanMap  *m = &map[i] ;
      if (!m->n[0] || !m->n[1]) { ++nUnmapped ; continue ; }
      if (m->isConflict[0] || m->isConflict[1]) { ++nConflict ; continue ; }
      if (m->bCtg[0] != m->bCtg[1] || m->isRC[0] != m->isRC[1]) { ++nDiscordant ; continue ; }
      I64 s = m->isRC[0] ? m->bPos[1] : m->bPos[0] ;
      I64 e = m->isRC[0] ? m->bPos[0] : m->bPos[1] ;
      if (s > e)	// possible when the ends map through overlapping alignments
	{ I64 z = s ; s = e ; e = z ; ++nInverted ; }
      if (e - s > maxLenB + 2*tolerance) { ++nTooLong ; continue ; }
      if (m->aln[0] == m->aln[1]) ++nSpanned ; else ++nSplit ;
      if (m->n[0] > 1 || m->n[1] > 1) ++nOverlap ;
      x->seq = m->bCtg[0] ; x->start = s ; x->end = e ;
      aTan0[n++] = *x ;
    }
  arrayMax(aTan) = n ;
  newFree (map, nTan, TanMap) ;
  fprintf (stderr, "mapped %lld A repeats into B: %lld by a spanning alignment, %lld split across two",
	   (long long)n, (long long)nSpanned, (long long)nSplit) ;
  if (nOverlap) fprintf (stderr, ", %lld with an end in overlapping alignments", (long long)nOverlap) ;
  if (nInverted) fprintf (stderr, ", %lld with ends inverted", (long long)nInverted) ;
  fprintf (stderr, "\n  not mapped %lld unaligned, %lld aligned to different places, %lld ends discordant,"
	   " %lld longer than any B repeat\n", (long long)nUnmapped, (long long)nConflict,
	   (long long)nDiscordant, (long long)nTooLong) ;
  arraySort (aTan, tanLineCompareSeq) ;  // now we have a clean set of records in b space

  // Match the mapped aTan records to bTan records that overlap them, within tolerance.
  // First find the candidates, storing the unique one's index in x->count and counting in y->count
  // how many aTan records chose each bTan record; then score the pairs that are one-to-one.
  I64 nB = arrayMax(bTan) ;
  TanLine *bTan0 = arrp(bTan,0,TanLine) ;
  I64 nNoPartner = 0, nAmbiguous = 0, nShared = 0, nPaired = 0 ;
  iLow = 0 ;
  for (i = 0 ; i < n ; ++i)
    { TanLine *x = &aTan0[i] ;
      while (iLow < nB && (bTan0[iLow].seq < x->seq ||
			   (bTan0[iLow].seq == x->seq && bTan0[iLow].start < x->start - tolerance - maxLenB)))
	++iLow ;
      I64 j, jMatch = -1, nCand = 0 ;
      for (j = iLow ; j < nB && bTan0[j].seq == x->seq && bTan0[j].start < x->end + tolerance ; ++j)
	if (bTan0[j].end > x->start - tolerance) { ++nCand ; jMatch = j ; }
      if (nCand == 1) { x->count = jMatch ; ++bTan0[jMatch].count ; }
      else { x->count = -1 ; if (nCand) ++nAmbiguous ; else ++nNoPartner ; }
    }

  Array nHet = arrayCreate (256,int), nHom = arrayCreate (256,int) ;
  Array nAB = arrayCreate (256,Array) ;	// nAB[longer] is an Array of int indexed by shorter, in units
  I64 offsetHom[N_OFFSET_BINS], offsetHet[N_OFFSET_BINS] ;
  memset (offsetHom, 0, sizeof(offsetHom)) ; memset (offsetHet, 0, sizeof(offsetHet)) ;
  for (i = 0 ; i < n ; ++i)
    { TanLine *x = &aTan0[i] ;
      if (x->count < 0) continue ;
      TanLine *y = &bTan0[x->count] ;
      if (y->count > 1) { ++nShared ; continue ; }
      ++nPaired ;
      I64 dStart = y->start - x->start, dEnd = y->end - x->end ;
      if (dStart < 0) dStart = -dStart ;
      if (dEnd < 0) dEnd = -dEnd ;
      I64 d = dStart > dEnd ? dStart : dEnd ;
      int bin = 0 ; while (d > offsetBin[bin]) ++bin ;
      // bin by the longer, since FasTAN's minimum length truncates the shorter
      int longer  = x->score > y->score ? x->score : y->score ;
      int shorter = x->score > y->score ? y->score : x->score ;
      if (longer == shorter) { ++array(nHom, longer, int) ; ++offsetHom[bin] ; }
      else                   { ++array(nHet, longer, int) ; ++offsetHet[bin] ; }
      Array *row = arrayp(nAB, longer, Array) ;
      if (!*row) *row = arrayCreate (64, int) ;
      ++array(*row, shorter, int) ;
    }
  fprintf (stderr, "paired %lld mapped A repeats with B repeats within %d bp; not paired %lld with no"
	   " B partner, %lld with several, %lld sharing a B partner\n", (long long)nPaired, tolerance,
	   (long long)nNoPartner, (long long)nAmbiguous, (long long)nShared) ;
  reportOffsets ("hom", offsetHom) ;
  reportOffsets ("het", offsetHet) ;

  // finally the table, indexed by the length of the longer repeat in units, or the matrix
  if (isMatrix)
    for (i = 0 ; i < arrayMax(nAB) ; ++i)
      { Array row = arr(nAB, i, Array) ;	// indexed by shorter <= i, so arrayMax(row) <= i+1
	if (!row) continue ;
	I64 j, jMin = 0 ;
	while (!arr(row, jMin, int)) ++jMin ;	// row has at least one count, at arrayMax(row)-1
	int het = i < arrayMax(nHet) ? arr(nHet, i, int) : 0 ;
	printf ("%lld\t%d", (long long)i, het) ;
	for (j = i ; j >= jMin ; --j) printf ("\t%d", j < arrayMax(row) ? arr(row, j, int) : 0) ;
	putchar ('\n') ;
      }
  else
    { printf ("units\tnHet\tnTotal\tpctHet\n") ;
      I64 max = arrayMax(nHet) > arrayMax(nHom) ? arrayMax(nHet) : arrayMax(nHom) ;
      for (i = 0 ; i < max ; ++i)
	{ int het = i < arrayMax(nHet) ? arr(nHet,i,int) : 0 ;
	  int hom = i < arrayMax(nHom) ? arr(nHom,i,int) : 0 ;
	  if (het + hom)
	    printf ("%lld\t%d\t%d\t%.1f\n", (long long)i, het, het+hom, (100.0*het)/(het+hom)) ;
	}
    }

  for (i = 0 ; i < arrayMax(nAB) ; ++i)
    if (arr(nAB, i, Array)) arrayDestroy (arr(nAB, i, Array)) ;
  arrayDestroy (nAB) ;
  arrayDestroy (nHet) ; arrayDestroy (nHom) ;
  arrayDestroy (aTan) ; arrayDestroy (bTan) ;
  gdbDestroy (gdbA) ; gdbDestroy (gdbB) ;
  oneSchemaDestroy (schema) ;
  timeTotal (stderr) ;
  return 0 ; // success
}
