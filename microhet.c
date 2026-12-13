/*  File: microhet.c
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2026
 *-------------------------------------------------------------------
 * Description: find microsatellite heterozygosity from A-tan.1aln, B-tan.1aln and A-B.1aln
 * Exported functions:
 * HISTORY:
 * Last edited: Dec 13 22:41 2026 (claude)
 * Created: Fri Dec 11 12:31:40 2026 (rd109)
 *-------------------------------------------------------------------
 */

#include "ONElib.h"
#include "alntools.h"
#include "align.h"

static char* usage = "Usage: microhet <options>* <A-tan>[.1aln] <B-tan>[.1aln] <A-B>[.1aln]\n"
  "  Maps the exact dinucleotide repeats in <A-tan> into B through <A-B>, counts the copies of\n"
  "  the same unit there, down to 2, and scores heterozygosity as a function of repeat length,\n"
  "  that of the longer of the pair.  <B-tan> gives B's scaffolds, and is used for checking.\n"
  "  Options are:\n"
  "    -k <n>               kmer [2]\n"
  "    -e <x>               max error rate [0.]\n"
  "    -m                   write a matrix of counts by longer and shorter length instead of the het table\n"
  "                           each row is: longer_units nHet <n with shorter_units = longer, longer-1, ...>+\n"
  "    -sa <file>           sequence file for A, if not found through the reference in <A-tan>\n"
  "    -sb <file>           sequence file for B, if not found through the reference in <B-tan>\n"
  "                           either can be .fa[.gz], .1seq, or a .1gdb that references the sequence\n"
  "  Example usage:\n"
  "    FastGA -k -1:A-B A B // NB can be A.fa or A.fa.gz or A.1seq\n"
  "    FasTAN -oA-tan -a A\n"
  "    FasTAN -oB-tan -a B\n"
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

// Exact mapping of the ends of a repeat in A into B: realign the A and B sequences from a trace
// point before the repeat to one after it, and follow the alignment to the end.  The trace points
// inside the repeat are ignored, since FastGA's path through them need not keep an indel within
// the repeat, e.g. it can place part of a large deletion in the flank.
typedef struct {
  Gdb       *gdbA, *gdbB ;	// with their sequences loaded by gdbLoadSeq()
  int        tSpace ;
  Work_Data *work ;
  char      *aBuf, *bBuf, *runBuf ;	// for gdbCtgPiece()
  I64        aBufSize, bBufSize, runBufSize ;
  I64        nAligned ;		// number of stretches aligned
} ExactMapper ;

static char *pieceBuf (char **buf, I64 *size, I64 len) // space for a piece of len, with sentinels
{
  if (len + 2 > *size)
    { if (*buf) newFree (*buf, *size, char) ;
      *size = 2*(len + 2) ;
      *buf = new (*size, char) ;
    }
  return *buf ;
}

#define FLANK 10	// minimum flank in A between the repeat and the ends of the realigned stretch

// Returns the position in b, in the frame of b (i.e. reverse complemented if isRC), that the
// alignment passes through at the start of the repeat [rStart,rEnd) in a if !isEnd, or at its end
// if isEnd, which must be in [aStart,aEnd].  bCum[i] is the b position at the start of trace
// interval i, bCum[nt] that at the end of the last, and xDiff[i] (if not 0) the number of
// differences in interval i.
// The copies in B are counted outwards from the mapped interval, so it should not reach outside
// the B repeat, but it can lie inside it.  Indels in a repeat can be placed anywhere along it,
// and when the flank resembles the repeat, partly outside it.  So the stretch is aligned twice,
// with indels as far left (UPPERMOST for insertions, LOWERMOST for deletions) and as far right as
// they go, and the innermost result is returned: for the start the later B position, after any
// B insertions there, and for the end the earlier one, before any.
static I64 exactMap (ExactMapper *em, I64 rStart, I64 rEnd, bool isEnd, I64 a, I64 aStart,
		     I64 aEnd, I64 b, bool isRC, I64 *bCum, I64 *xDiff, I64 nt)
{
  I64 pos = isEnd ? rEnd : rStart ;
  if (!isEnd && pos == aStart) return bCum[0] ;
  if (isEnd && pos == aEnd) return bCum[nt] ;

  // the stretch [a0,a1) to align runs between trace points i0 and i1, at least FLANK outside
  // the repeat, or to the ends of the alignment; trace point i is at the start of interval i
  int tSpace = em->tSpace ;
  I64 i0 = (rStart - FLANK <= aStart) ? 0 : (rStart - FLANK)/tSpace - aStart/tSpace ;
  I64 i1 = (rEnd + FLANK >= aEnd) ? nt : (rEnd + FLANK - 1)/tSpace - aStart/tSpace + 1 ;
  I64 a0 = i0 ? (aStart/tSpace + i0) * tSpace : aStart ;
  I64 a1 = (i1 < nt) ? (aStart/tSpace + i1) * tSpace : aEnd ;
  I64 b0 = bCum[i0], b1 = bCum[i1] ;
  I64 aLen = a1 - a0, bLen = b1 - b0 ;
  // the maximum number of differences only sizes the work space; FastGA's own path through the
  // trace points has sum(xDiff) of them, so the optimal alignment of the stretch has no more
  I64 i, dMax = 0 ;
  if (xDiff) { for (i = i0 ; i < i1 ; ++i) dMax += xDiff[i] ; dMax += 2 ; }
  else dMax = aLen + bLen ;
  if (dMax < aLen - bLen) dMax = aLen - bLen ;
  if (dMax < bLen - aLen) dMax = bLen - aLen ;
  if (bLen > 0xffff || dMax > 0xffff)
    die ("stretch too long to realign: %lld in a, %lld in b, up to %lld differences",
	 (long long)aLen, (long long)bLen, (long long)dMax) ;

  char *aSeq = gdbCtgPiece (em->gdbA, a, a0, a1, false,
			    pieceBuf (&em->aBuf, &em->aBufSize, aLen)) ;
  char *bSeq = gdbCtgPiece (em->gdbB, b, b0, b1, isRC, // [b0,b1) is in the frame of b
			    pieceBuf (&em->bBuf, &em->bBufSize, bLen)) ;

  int mode, t = pos - a0, best = isEnd ? bLen : 0 ;
  for (mode = LOWERMOST ; mode <= UPPERMOST ; mode += UPPERMOST - LOWERMOST)
    { // one trace interval for the whole stretch, so the trace spacing passed is its length
      U16 points[2] = { dMax, bLen } ;
      Path path = { points, 2, 0, 0, 0, aLen, bLen } ; // trace, tlen, diffs, abpos, bbpos, aepos, bepos
      Alignment align = { &path, 0, aSeq, bSeq, aLen, bLen } ;
      Compute_Trace_PTS (&align, em->work, aLen, mode, 1, 0) ; // dlow > dhgh: no band
      ++em->nAligned ;

      // Follow the exact trace (see align.h): -p is a B insertion before A base p, +p a deletion
      // of an A base before B base p, counting from 1; x and y are the positions reached in a and b.
      int *trace = (int*) path.trace ;
      int k, x = 0, y = 0 ;
      for (k = 0 ; k < path.tlen ; ++k)
	{ int p = trace[k] ;
	  if (p < 0)		// insertion in B at x = -p-1, after a diagonal run to it
	    { int xNext = -p - 1 ;
	      if (t < xNext || (t == xNext && isEnd)) break ; // the end stops before insertions
	      y += xNext - x + 1 ; x = xNext ;
	    }
	  else			// deletion of the A base at x = xNext, after a diagonal run to y = p-1
	    { int xNext = x + (p - 1 - y) ;
	      if (t <= xNext) break ;
	      x = xNext + 1 ; y = p - 1 ;
	    }
	}
      y += t - x ;
      if (isEnd ? y < best : y > best) best = y ;
    }
  return b0 + best ;
}

// Counting copies: true if s[0..k) is a rotation of unit u
static bool isRotation (char *s, char *u, int k)
{
  int r, j ;
  for (r = 0 ; r < k ; ++r)
    { for (j = 0 ; j < k ; ++j) if (s[j] != u[(j+r) % k]) break ;
      if (j == k) return true ;
    }
  return false ;
}

// If bases [p,p+k) of contig ctg, in the frame given by isRC, are a rotation of unit u, returns
// true and sets [*lo,*hi) to the maximal exact run of period k through them; else returns false.
// The run is extended in a window around p that grows until the run ends inside it.
static bool unitRun (ExactMapper *em, Gdb *gdb, int ctg, bool isRC, I64 p, char *u, int k,
		     I64 *lo, I64 *hi)
{
  I64 len = gdb->ctgLen[ctg], w ;
  if (p < 0 || p + k > len) return false ;
  for (w = 64 ; ; w *= 4)
    { I64 w0 = p > w ? p - w : 0, w1 = p + k + w < len ? p + k + w : len ;
      char *s = gdbCtgPiece (gdb, ctg, w0, w1, isRC,
			     pieceBuf (&em->runBuf, &em->runBufSize, w1 - w0)) ;
      I64 l = p - w0, h = p + k - w0 ;
      if (w == 64 && !isRotation (s + l, u, k)) return false ;
      while (l > 0 && s[l-1] == s[l-1+k]) --l ;
      while (h < w1 - w0 && s[h] == s[h-k]) ++h ;
      if ((l > 0 || w0 == 0) && (h < w1 - w0 || w1 == len))
	{ *lo = w0 + l ; *hi = w0 + h ; return true ; }
    }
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

int main (int argc, char *argv[])
{
  timeUpdate (0) ;
  storeCommandLine (argc, argv) ;
  --argc ; ++argv ;
  if (!argc) { fprintf (stderr, "%s", usage) ; exit (1) ; }

  static int k = 2 ;
  static double eMax = 0. ;
  static bool isMatrix = false ;
  static char *seqFileA = 0, *seqFileB = 0 ;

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
      else if (!strcmp (*argv, "-m")) isMatrix = true ;
      else if (!strcmp (*argv, "-sa") && argc > 1) { argc-- ; ++argv ; seqFileA = *argv ; }
      else if (!strcmp (*argv, "-sb") && argc > 1) { argc-- ; ++argv ; seqFileB = *argv ; }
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
  gdbLoadSeq (gdbA, seqFileA, "-sa") ;	// before closing ofA, which holds the reference
  oneFileClose (ofA) ;

  OneFile   *ofB    = oneFileOpenRead (argv[1], schema, "aln", 1) ;
  if (!ofB)   die ("failed to open aln file %s", argv[1]) ;
  Gdb       *gdbB   = readGdb (ofB, 1, stderr) ;
  if (!gdbB)  die ("failed to read scaffold info (Gdb) for %s", argv[1]) ;
  Array bTan = readTanLines (ofB, k, eMax) ;
  arraySort (bTan, tanLineCompareSeq) ;
  gdbLoadSeq (gdbB, seqFileB, "-sb") ;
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

  // Map the ends of the aTan records into B, exactly, by aligning the trace interval each is in.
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
  ExactMapper em = { gdbA, gdbB, tSpace, New_Work_Data(), 0, 0, 0, 0, 0, 0, 0 } ;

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
      I64 nt = 0, *t = 0, nx = 0, *xDiff = 0 ;
      // t stays valid after reading later lines, because ONElib keeps a buffer per line type
      while (oneReadLine(ofAB) && ofAB->lineType != 'A')
	if (ofAB->lineType == 'R') isRC = true ;
	else if (ofAB->lineType == 'T') { nt = oneLen(ofAB) ; t = oneIntList(ofAB) ; }
	else if (ofAB->lineType == 'X') { nx = oneLen(ofAB) ; xDiff = oneIntList(ofAB) ; }
      nextN = (ofAB->lineType == 'A') ? nAlnObj + 1 : 0 ;

      if (nx != nt) xDiff = 0 ;	// no usable X line: exactMap() then allows the most differences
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
			     (aTan0[iLow].seq == a && aTan0[iLow].start + maxLenA < aStart)))
	++iLow ;
      for (i = iLow ; i < nTan && aTan0[i].seq == a && aTan0[i].start < aEnd ; ++i)
	{ TanLine *x = &aTan0[i] ; // = arrp(aTan,i,TanLine)
	  TanMap  *m = &map[i] ;
	  int j ;
	  for (j = 0 ; j < 2 ; ++j)
	    { I64 pos = j ? x->end : x->start ;
	      if (j ? (pos <= aStart || pos > aEnd) : (pos < aStart)) continue ;
	      if (m->n[j]++ && (m->bCtg[j] != b || m->isRC[j] != isRC)) m->isConflict[j] = true ;
	      if (m->n[j] > 1 && (j ? aEnd <= m->aFlank[j] : aStart >= m->aFlank[j])) continue ;
	      I64 p = exactMap (&em, x->start, x->end, j == 1, a, aStart, aEnd, b, isRC, bCum, xDiff, nt) ;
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
  fprintf (stderr, "read %lld alignments from %s, in order of (a, aStart) with %lld seeks,"
	   " realigning %lld stretches to map repeat ends\n",
	   (long long)nAln, argv[2], (long long)nGoto, (long long)em.nAligned) ;
  // Count the copies of each A repeat's unit, in A and at the place it maps to in B.
  // The unit u is the first k bases of the A repeat. In B it must be found as u or a rotation of
  // it, so that B has the same repeat sequence as A, within k-1 bases of either end of the mapped
  // interval, and the exact run of it there must cover the interval, to within k-1 at each end.  A and B are
  // both counted as the maximal exact run of period k through the unit, in whole units, and kept
  // if B has at least 2.  Under reverse complement B is read in the frame of the alignment, in
  // which the A start maps to bPos[0] and so u reads the same.
  I64 nUnmapped = 0, nConflict = 0, nDiscordant = 0, nInverted = 0 ;
  I64 nSpanned = 0, nSplit = 0, nOverlap = 0 ;
  I64 nFew = 0, nDiffSeq = 0, nInterrupted = 0, nNotFasTAN = 0 ;
  char *uBuf = new (k+2, char) ;
  I64 n = 0 ;
  for (i = 0 ; i < nTan ; ++i)
    { TanLine *x = &aTan0[i] ;
      TanMap  *m = &map[i] ;
      if (!m->n[0] || !m->n[1]) { ++nUnmapped ; continue ; }
      if (m->isConflict[0] || m->isConflict[1]) { ++nConflict ; continue ; }
      if (m->bCtg[0] != m->bCtg[1] || m->isRC[0] != m->isRC[1]) { ++nDiscordant ; continue ; }
      int  b    = m->bCtg[0] ;
      bool isRC = m->isRC[0] ;
      I64  bLen = gdbB->ctgLen[b] ;
      I64  bs   = isRC ? bLen - m->bPos[0] : m->bPos[0] ; // in the frame of b
      I64  be   = isRC ? bLen - m->bPos[1] : m->bPos[1] ;
      if (bs > be)	// possible when the ends map through overlapping alignments
	{ I64 z = bs ; bs = be ; be = z ; ++nInverted ; }

      char *u = gdbCtgPiece (gdbA, x->seq, x->start, x->start + k, false, uBuf) ;
      I64 aLo, aHi, bLo = 0, bHi = 0, p ;
      unitRun (&em, gdbA, x->seq, false, x->start, u, k, &aLo, &aHi) ; // u is its own rotation
      int nA = (aHi - aLo) / k ;
      if (nA != x->score) ++nNotFasTAN ;

      // seeds: the first k positions from the start of [bs,be), then the last k from its end
      bool isUnit = false, isCovered = false ;
      int  iSeed ;
      for (iSeed = 0 ; iSeed < 2*k && !isCovered ; ++iSeed)
	{ p = (iSeed < k) ? bs + iSeed : be - k - (iSeed - k) ;
	  if (p < bs || p + k > be) continue ;
	  if (!unitRun (&em, gdbB, b, isRC, p, u, k, &bLo, &bHi)) continue ;
	  isUnit = true ;
	  if (bLo <= bs + (k-1) && bHi >= be - (k-1)) isCovered = true ;
	}
      if (!isCovered)
	{ if (be - bs < k) ++nFew ; else if (!isUnit) ++nDiffSeq ; else ++nInterrupted ;
	  continue ;
	}
      int nB = (bHi - bLo) / k ;
      if (nB < 2) { ++nFew ; continue ; }

      if (m->aln[0] == m->aln[1]) ++nSpanned ; else ++nSplit ;
      if (m->n[0] > 1 || m->n[1] > 1) ++nOverlap ;
      x->seq   = b ;	// from here on x is the B run, in forward coordinates
      x->start = isRC ? bLen - bHi : bLo ;
      x->end   = isRC ? bLen - bLo : bHi ;
      x->score = nA ;
      x->count = nB ;
      aTan0[n++] = *x ;
    }
  arrayMax(aTan) = n ;
  newFree (map, nTan, TanMap) ;
  newFree (uBuf, k+2, char) ;
  Free_Work_Data (em.work) ;
  if (em.aBuf) newFree (em.aBuf, em.aBufSize, char) ;
  if (em.bBuf) newFree (em.bBuf, em.bBufSize, char) ;
  if (em.runBuf) newFree (em.runBuf, em.runBufSize, char) ;
  fprintf (stderr, "counted %lld A repeats in B: %lld mapped by a spanning alignment, %lld split across two",
	   (long long)n, (long long)nSpanned, (long long)nSplit) ;
  if (nOverlap) fprintf (stderr, ", %lld with an end in overlapping alignments", (long long)nOverlap) ;
  if (nInverted) fprintf (stderr, ", %lld with ends inverted", (long long)nInverted) ;
  fprintf (stderr, "\n  not mapped %lld unaligned, %lld aligned to different places, %lld ends discordant\n",
	   (long long)nUnmapped, (long long)nConflict, (long long)nDiscordant) ;
  fprintf (stderr, "  not counted %lld with fewer than 2 copies in B, %lld with a different sequence,"
	   " %lld with the B run interrupted\n",
	   (long long)nFew, (long long)nDiffSeq, (long long)nInterrupted) ;
  if (nNotFasTAN)
    fprintf (stderr, "  %lld A repeats with a different number of units from FasTAN's\n",
	     (long long)nNotFasTAN) ;

  // Check the B counts against the bTan records that overlap the B runs: a B run should match a
  // bTan record when it is long enough for FasTAN to have found it.
  arraySort (aTan, tanLineCompareSeq) ;
  I64 nB = arrayMax(bTan), maxLenB = maxTanLen (bTan) ;
  TanLine *bTan0 = arrp(bTan,0,TanLine) ;
  int minUnitsB = INT_MAX ;
  for (i = 0 ; i < nB ; ++i) if (bTan0[i].score < minUnitsB) minUnitsB = bTan0[i].score ;
  I64 nAgree = 0, nDisagree = 0, nSeveral = 0, nNone = 0, nNoneLong = 0 ;
  iLow = 0 ;
  for (i = 0 ; i < n ; ++i)
    { TanLine *x = &aTan0[i] ;
      while (iLow < nB && (bTan0[iLow].seq < x->seq ||
			   (bTan0[iLow].seq == x->seq && bTan0[iLow].start + maxLenB < x->start)))
	++iLow ;
      I64 j, jMatch = -1, nCand = 0 ;
      for (j = iLow ; j < nB && bTan0[j].seq == x->seq && bTan0[j].start < x->end ; ++j)
	if (bTan0[j].end > x->start) { ++nCand ; jMatch = j ; }
      if (nCand > 1) ++nSeveral ;
      else if (nCand == 1) { if (bTan0[jMatch].score == x->count) ++nAgree ; else ++nDisagree ; }
      else { ++nNone ; if (x->count >= minUnitsB) ++nNoneLong ; }
    }
  fprintf (stderr, "  B FasTAN records overlapping the B runs: %lld with the same units, %lld different,"
	   " %lld several, %lld none (%lld of these runs have >= %d units, FasTAN's minimum in B)\n",
	   (long long)nAgree, (long long)nDisagree, (long long)nSeveral, (long long)nNone,
	   (long long)nNoneLong, minUnitsB) ;

  Array nHet = arrayCreate (256,int), nHom = arrayCreate (256,int) ;
  Array nAB = arrayCreate (256,Array) ;	// nAB[longer] is an Array of int indexed by shorter, in units
  for (i = 0 ; i < n ; ++i)
    { TanLine *x = &aTan0[i] ;
      // bin by the longer, since FasTAN's minimum length truncates which A repeats we see
      int longer  = x->score > x->count ? x->score : x->count ;
      int shorter = x->score > x->count ? x->count : x->score ;
      if (longer == shorter) ++array(nHom, longer, int) ;
      else                   ++array(nHet, longer, int) ;
      Array *row = arrayp(nAB, longer, Array) ;
      if (!*row) *row = arrayCreate (64, int) ;
      ++array(*row, shorter, int) ;
    }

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
