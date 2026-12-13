/*  File: microhet.c
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2026
 *-------------------------------------------------------------------
 * Description: find microsatellite heterozygosity from A-tan.1aln, B-tan.1aln and A-B.1aln
 * Exported functions:
 * HISTORY:
 * Last edited: Dec 13 22:56 2026 (claude)
 * Created: Fri Dec 11 12:31:40 2026 (rd109)
 *-------------------------------------------------------------------
 */

#include "ONElib.h"
#include "alntools.h"
#include "align.h"

static char* usage = "Usage: microhet <options>* <A-tan>[.1aln] <B-tan>[.1aln] <A-B>[.1aln]\n"
  "  Maps the exact dinucleotide repeats in <A-tan> into B through <A-B>, and counts the copies\n"
  "  of the same unit there, down to 2; then does the same from B for the repeats in <B-tan> at\n"
  "  places not already examined from A.  Scores heterozygosity as a function of repeat length,\n"
  "  that of the longer of the pair.\n"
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

/************* exact mapping of repeat ends through the alignments **************/

// Exact mapping of the ends of a repeat on one side (the primary side) to the other (secondary)
// side: realign the two sequences from a trace point before the repeat to one after it, and follow
// the alignment to the end.  The trace points inside the repeat are ignored, since FastGA's path
// through them need not keep an indel within the repeat, e.g. it can place part of a large deletion
// in the flank.  Positions are in the frame of each side in the alignment: A is always forward, and
// B is reverse complemented if the alignment has the R flag.
typedef struct {
  int        tSpace ;
  Work_Data *work ;
  char      *pBuf, *sBuf, *runBuf ;	// for gdbCtgPiece()
  I64        pBufSize, sBufSize, runBufSize ;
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

#define FLANK 10	// minimum primary flank between the repeat and the ends of the realigned stretch

// Returns the position on the secondary side that the alignment passes through at the start of
// the repeat [rStart,rEnd) on the primary side if !isEnd, or at its end if isEnd.  pCum[i] and
// sCum[i] are the primary and secondary positions of trace point i, for i in [0,nt], and xDiff[i]
// (if not 0) the number of differences in trace interval i.
// The copies on the secondary side are counted outwards from the mapped interval, so it should not
// reach outside the secondary repeat, but it can lie inside it.  Indels in a repeat can be placed
// anywhere along it, and when the flank resembles the repeat, partly outside it.  So the stretch is
// aligned twice, with indels as far left (UPPERMOST for insertions, LOWERMOST for deletions) and as
// far right as they go, and the innermost result is returned: for the start the later secondary
// position, after any secondary insertions there, and for the end the earlier one, before any.
static I64 exactMap (ExactMapper *em, Gdb *gdbP, int pCtg, bool isRCp, Gdb *gdbS, int sCtg,
		     bool isRCs, I64 rStart, I64 rEnd, bool isEnd,
		     I64 *pCum, I64 *sCum, I64 *xDiff, I64 nt)
{
  I64 pos = isEnd ? rEnd : rStart ;

  // the stretch to align runs from i0, the last trace point at least FLANK before the repeat, to
  // i1, the first at least FLANK after it, or to the ends of the alignment; pCum is sorted
  I64 lo = 0, hi = nt, mid ;
  if (pCum[0] > rStart - FLANK) lo = 0 ;
  else while (lo < hi) // invariant: pCum[lo] <= rStart - FLANK, and i0 <= hi
	 { mid = (lo + hi + 1) / 2 ; if (pCum[mid] <= rStart - FLANK) lo = mid ; else hi = mid - 1 ; }
  I64 i0 = lo ;
  lo = i0 ; hi = nt ;
  if (pCum[nt] < rEnd + FLANK) lo = nt ;
  else while (lo < hi) // invariant: pCum[hi] >= rEnd + FLANK
	 { mid = (lo + hi) / 2 ; if (pCum[mid] >= rEnd + FLANK) hi = mid ; else lo = mid + 1 ; }
  I64 i1 = lo ;
  I64 p0 = pCum[i0], s0 = sCum[i0] ;
  I64 pLen = pCum[i1] - p0, sLen = sCum[i1] - s0 ;

  // the maximum number of differences only sizes the work space; FastGA's own path through the
  // trace points has sum(xDiff) of them, so the optimal alignment of the stretch has no more
  I64 i, dMax = 0 ;
  if (xDiff) { for (i = i0 ; i < i1 ; ++i) dMax += xDiff[i] ; dMax += 2 ; }
  else dMax = pLen + sLen ;
  if (dMax < pLen - sLen) dMax = pLen - sLen ;
  if (dMax < sLen - pLen) dMax = sLen - pLen ;
  if (sLen > 0xffff || dMax > 0xffff)
    die ("stretch too long to realign: %lld and %lld bp, up to %lld differences",
	 (long long)pLen, (long long)sLen, (long long)dMax) ;

  char *pSeq = gdbCtgPiece (gdbP, pCtg, p0, p0 + pLen, isRCp,
			    pieceBuf (&em->pBuf, &em->pBufSize, pLen)) ;
  char *sSeq = gdbCtgPiece (gdbS, sCtg, s0, s0 + sLen, isRCs,
			    pieceBuf (&em->sBuf, &em->sBufSize, sLen)) ;

  int mode, t = pos - p0, best = isEnd ? sLen : 0 ;
  for (mode = LOWERMOST ; mode <= UPPERMOST ; mode += UPPERMOST - LOWERMOST)
    { // one trace interval for the whole stretch, so the trace spacing passed is its length
      U16 points[2] = { dMax, sLen } ;
      Path path = { points, 2, 0, 0, 0, pLen, sLen } ; // trace, tlen, diffs, abpos, bbpos, aepos, bepos
      Alignment align = { &path, 0, pSeq, sSeq, pLen, sLen } ;
      Compute_Trace_PTS (&align, em->work, pLen, mode, 1, 0) ; // dlow > dhgh: no band
      ++em->nAligned ;

      // Follow the exact trace (see align.h): -p is an insertion in the secondary before primary
      // base p, +p a deletion of a primary base before secondary base p, counting from 1; x and y
      // are the positions reached on the primary and secondary sides.
      int *trace = (int*) path.trace ;
      int k, x = 0, y = 0 ;
      for (k = 0 ; k < path.tlen ; ++k)
	{ int p = trace[k] ;
	  if (p < 0)		// insertion at x = -p-1, after a diagonal run to it
	    { int xNext = -p - 1 ;
	      if (t < xNext || (t == xNext && isEnd)) break ; // the end stops before insertions
	      y += xNext - x + 1 ; x = xNext ;
	    }
	  else			// deletion of the primary base at x = xNext, after a diagonal run to y = p-1
	    { int xNext = x + (p - 1 - y) ;
	      if (t <= xNext) break ;
	      x = xNext + 1 ; y = p - 1 ;
	    }
	}
      y += t - x ;
      if (isEnd ? y < best : y > best) best = y ;
    }
  return s0 + best ;
}

/******************************** counting copies *******************************/

// true if s[0..k) is a rotation of unit u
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

/*********************************** loci **************************************/

// A locus is a repeat examined at corresponding places in A and B, in forward coordinates.  If it
// was counted, [aLo,aHi) and [bLo,bHi) are the exact runs counted, with nA and nB copies; if not,
// they are the primary repeat and the interval it mapped to on the secondary side.
typedef struct {
  int  aCtg, bCtg ;
  I64  aLo, aHi, bLo, bHi ;
  int  nA, nB ;
  bool isCounted ;
  bool isExcluded ;	// counted, but shared with another locus, or owned by the A pass
} Locus ;

// Two intervals are taken to be at the same locus if the midpoint of either is inside the other.
// Unlike overlap, this keeps apart adjacent repeats with different units, whose exact runs can
// share a base or two where they meet.
typedef struct {
  int  ctg ;
  I64  lo, hi ;
  I64  id ;		// index in the array it was made from
} Interval ;

static int intervalCompare (const void *x, const void *y)
{
  Interval *ix = (Interval*)x, *iy = (Interval*)y ;
  if (ix->ctg != iy->ctg) return ix->ctg < iy->ctg ? -1 : 1 ;
  if (ix->lo != iy->lo) return ix->lo < iy->lo ? -1 : 1 ;
  if (ix->hi != iy->hi) return ix->hi < iy->hi ? -1 : 1 ;
  return ix->id < iy->id ? -1 : (ix->id > iy->id) ;
}

static bool isSameLocus (Interval *x, Interval *y) // 2*midpoint avoids rounding
{
  return (2*y->lo <= x->lo + x->hi && x->lo + x->hi < 2*y->hi) ||
         (2*x->lo <= y->lo + y->hi && y->lo + y->hi < 2*x->hi) ;
}

// For each query interval, the number of target intervals at the same locus, and the id of the
// last of them.  The results are indexed by query id; both arrays are sorted here.
static void matchLoci (Array query, Array target, I64 *nMatch, I64 *match)
{
  arraySort (query, intervalCompare) ;
  arraySort (target, intervalCompare) ;
  I64 i, j, iLow = 0, nT = arrayMax(target), maxLen = 0 ;
  Interval *t0 = arrp(target, 0, Interval) ;
  for (j = 0 ; j < nT ; ++j) if (t0[j].hi - t0[j].lo > maxLen) maxLen = t0[j].hi - t0[j].lo ;
  for (i = 0 ; i < arrayMax(query) ; ++i)
    { Interval *q = arrp(query, i, Interval) ;
      nMatch[q->id] = 0 ; match[q->id] = -1 ;
      while (iLow < nT && (t0[iLow].ctg < q->ctg || (t0[iLow].ctg == q->ctg && t0[iLow].lo + maxLen < q->lo)))
	++iLow ;
      for (j = iLow ; j < nT && t0[j].ctg == q->ctg && t0[j].lo <= q->hi ; ++j)
	if (isSameLocus (q, &t0[j])) { ++nMatch[q->id] ; match[q->id] = t0[j].id ; }
    }
}

static Array tanIntervals (Array tan)
{
  I64 i ;
  Array a = arrayCreate (arrayMax(tan), Interval) ;
  for (i = 0 ; i < arrayMax(tan) ; ++i)
    { TanLine *x = arrp(tan, i, TanLine) ;
      Interval *v = arrayp(a, i, Interval) ;
      v->ctg = x->seq ; v->lo = x->start ; v->hi = x->end ; v->id = i ;
    }
  return a ;
}

static Array locusIntervals (Array loc, bool isB, bool isCountedOnly) // ids index loc
{
  I64 i ;
  Array a = arrayCreate (arrayMax(loc), Interval) ;
  for (i = 0 ; i < arrayMax(loc) ; ++i)
    { Locus *l = arrp(loc, i, Locus) ;
      if (isCountedOnly && (!l->isCounted || l->isExcluded)) continue ;
      Interval *v = arrayp(a, arrayMax(a), Interval) ;
      if (isB) { v->ctg = l->bCtg ; v->lo = l->bLo ; v->hi = l->bHi ; }
      else     { v->ctg = l->aCtg ; v->lo = l->aLo ; v->hi = l->aHi ; }
      v->id = i ;
    }
  return a ;
}

// exclude counted loci whose runs on the given side are at the same locus as another's: two
// repeats on the primary side then claim the same run on the secondary side
static I64 excludeShared (Array loc, bool isB)
{
  I64 i, n = 0, nLoc = arrayMax(loc) ;
  Array v = locusIntervals (loc, isB, true) ;
  I64 *nMatch = new0 (nLoc, I64), *match = new0 (nLoc, I64) ;
  Array v2 = arrayCopy (v) ;
  matchLoci (v, v2, nMatch, match) ;	// each matches itself
  for (i = 0 ; i < nLoc ; ++i)
    if (nMatch[i] > 1) { arrp(loc, i, Locus)->isExcluded = true ; ++n ; }
  newFree (nMatch, nLoc, I64) ; newFree (match, nLoc, I64) ;
  arrayDestroy (v) ; arrayDestroy (v2) ;
  return n ;
}

/********************************** a pass **************************************/

// where the ends of a primary repeat map: [0] for its start, [1] for its end, in forward
// coordinates on the primary side.  When a length difference breaks the alignment, FastGA's two
// pieces can overlap across the whole repeat, so each end lies in both.  Then the start is best
// mapped by the piece that extends further left, and the end by the one that extends further
// right, since those contain the flanks.
typedef struct {
  int  n[2] ;		// number of alignments containing this end
  int  ctg[2] ;		// secondary contig
  I64  fPos[2] ;	// mapped position, in the secondary frame of the alignment
  bool isRC[2] ;
  I64  aln[2] ;		// the alignment that mapped this end
  I64  flank[2] ;	// the primary start of that alignment for [0], its end for [1]
  bool isConflict[2] ;	// alignments containing this end differ in contig or orientation
} TanMap ;

// the alignments, to be visited in order of the primary side: n is the object number for oneGoto()
typedef struct {
  int ctg ;
  I64 start, n ;	// forward coordinates on the primary side
} AlnIndex ;

static int alnIndexCompare (const void *x, const void *y)
{
  AlnIndex *ax = (AlnIndex*)x, *ay = (AlnIndex*)y ;
  if (ax->ctg != ay->ctg) return ax->ctg < ay->ctg ? -1 : 1 ;
  if (ax->start != ay->start) return ax->start < ay->start ? -1 : 1 ;
  return ax->n < ay->n ? -1 : (ax->n > ay->n) ;
}

typedef struct {
  bool  isB ;		// the primary repeats are in B, mapped into A; else in A, mapped into B
  Gdb  *gdbA, *gdbB ;
  int   k ;
  I64   nRepeats, nGoto ;
  I64   nUnmapped, nConflict, nDiscordant, nInverted, nSpanned, nSplit, nOverlap ;
  I64   nFew, nDiffSeq, nInterrupted, nNotFasTAN, nCounted ;
} Pass ;

// Maps the primary repeats in tan (sorted, contig coordinates) through the alignments in of, in
// the order of index (sorted on the primary side), then counts the copies of each one's unit on
// both sides.  Returns the loci examined: those counted, and those that mapped but were not.
//   The unit u is the first k bases of the primary repeat, in the frame of the alignment.  On the
// secondary side it must be found as u or a rotation of it, so that it has the same repeat
// sequence, within k-1 bases of either end of the mapped interval, and the exact run of it there
// must cover the interval to within k-1 at each end.  Both sides are counted as the maximal exact
// run of period k through the unit, in whole units, and the locus is kept if the secondary side
// has at least 2.
static Array runPass (Pass *ps, ExactMapper *em, OneFile *of, Array index, Array tan)
{
  int k = ps->k ;
  Gdb *gdbP = ps->isB ? ps->gdbB : ps->gdbA, *gdbS = ps->isB ? ps->gdbA : ps->gdbB ;
  I64 nTan = arrayMax(tan) ;
  ps->nRepeats = nTan ;
  if (!nTan) return arrayCreate (1, Locus) ;
  TanLine *tan0 = arrp(tan, 0, TanLine) ;
  TanMap *map = new0 (nTan, TanMap) ;
  I64 maxLen = maxTanLen (tan) ;
  Array aCumArray = arrayCreate (1024, I64), bCumArray = arrayCreate (1024, I64) ;
  I64 i, iLow = 0, ia, nAln = arrayMax(index), nextN = 0 ; // nextN: number of the A line just read
  int tSpace = em->tSpace ;

  for (ia = 0 ; ia < nAln ; ++ia)
    { AlnIndex *ai = arrp(index, ia, AlnIndex) ;
      I64 nAlnObj = ai->n ;
      if (nAlnObj != nextN)
	{ if (!oneGoto (of, 'A', nAlnObj) || !oneReadLine (of))
	    die ("failed to go to alignment %lld in %s", (long long)nAlnObj, of->fileName) ;
	  ++ps->nGoto ;
	}
      if (of->lineType != 'A') die ("alignment %lld in %s is not where the index says",
				    (long long)nAlnObj, of->fileName) ;
      I64 a = oneInt(of,0), aStart = oneInt(of,1), aEnd = oneInt(of,2) ;
      I64 b = oneInt(of,3), bStart = oneInt(of,4), bEnd = oneInt(of,5) ;
      bool isRC = false ;
      I64 nt = 0, *t = 0, nx = 0, *xDiff = 0 ;
      // t stays valid after reading later lines, because ONElib keeps a buffer per line type
      while (oneReadLine(of) && of->lineType != 'A')
	if (of->lineType == 'R') isRC = true ;
	else if (of->lineType == 'T') { nt = oneLen(of) ; t = oneIntList(of) ; }
	else if (of->lineType == 'X') { nx = oneLen(of) ; xDiff = oneIntList(of) ; }
      nextN = (of->lineType == 'A') ? nAlnObj + 1 : 0 ;

      if (nx != nt) xDiff = 0 ;	// no usable X line: exactMap() then allows the most differences
      if (nt != (aEnd-1)/tSpace - aStart/tSpace + 1)
	die ("alignment %lld has %lld trace points for a %lld-%lld with spacing %d",
	     (long long)nAlnObj, (long long)nt, (long long)aStart, (long long)aEnd, tSpace) ;
      array(aCumArray, nt, I64) = 0 ; array(bCumArray, nt, I64) = 0 ;	// make space
      I64 *aCum = arrp(aCumArray,0,I64), *bCum = arrp(bCumArray,0,I64) ;
      aCum[0] = aStart ; bCum[0] = bStart ;	// bCum is in the frame of b
      for (i = 1 ; i < nt ; ++i) aCum[i] = (aStart/tSpace + i) * tSpace ;
      aCum[nt] = aEnd ;
      for (i = 0 ; i < nt ; ++i) bCum[i+1] = bCum[i] + t[i] ;
      if (bCum[nt] != bEnd)
	die ("trace points for alignment %lld sum to %lld not %lld",
	     (long long)nAlnObj, (long long)(bCum[nt]-bStart), (long long)(bEnd-bStart)) ;

      // the primary side: its contig, forward extent [pStart,pEnd], and whether it is reversed
      int  pCtg  = ps->isB ? b : a, sCtg = ps->isB ? a : b ;
      bool isRCp = ps->isB && isRC, isRCs = !ps->isB && isRC ;
      I64  pLen  = gdbP->ctgLen[pCtg] ;
      I64  pStart = ps->isB ? (isRC ? pLen - bEnd : bStart) : aStart ;
      I64  pEnd   = ps->isB ? (isRC ? pLen - bStart : bEnd) : aEnd ;
      if (pCtg != ai->ctg || pStart != ai->start)
	die ("alignment %lld in %s is not where the index says", (long long)nAlnObj, of->fileName) ;
      I64 *pCum = ps->isB ? bCum : aCum, *sCum = ps->isB ? aCum : bCum ;

      while (iLow < nTan && (tan0[iLow].seq < pCtg ||
			     (tan0[iLow].seq == pCtg && tan0[iLow].start + maxLen < pStart)))
	++iLow ;
      for (i = iLow ; i < nTan && tan0[i].seq == pCtg && tan0[i].start < pEnd ; ++i)
	{ TanLine *x = &tan0[i] ;
	  TanMap  *m = &map[i] ;
	  int j ;
	  for (j = 0 ; j < 2 ; ++j)
	    { I64 pos = j ? x->end : x->start ;
	      if (j ? (pos <= pStart || pos > pEnd) : (pos < pStart)) continue ;
	      if (m->n[j]++ && (m->ctg[j] != sCtg || m->isRC[j] != isRC)) m->isConflict[j] = true ;
	      if (m->n[j] > 1 && (j ? pEnd <= m->flank[j] : pStart >= m->flank[j])) continue ;
	      // in the primary frame a reversed repeat runs from pLen-end to pLen-start
	      I64 rStart = isRCp ? pLen - x->end : x->start ;
	      I64 rEnd   = isRCp ? pLen - x->start : x->end ;
	      m->fPos[j] = exactMap (em, gdbP, pCtg, isRCp, gdbS, sCtg, isRCs, rStart, rEnd,
				     (j == 1) != isRCp, pCum, sCum, xDiff, nt) ;
	      m->ctg[j] = sCtg ;
	      m->isRC[j] = isRC ;
	      m->aln[j] = nAlnObj ;
	      m->flank[j] = j ? pEnd : pStart ;
	    }
	}
    }
  arrayDestroy (aCumArray) ; arrayDestroy (bCumArray) ;

  Array loc = arrayCreate (nTan, Locus) ;
  char *uBuf = new (k+2, char) ;
  for (i = 0 ; i < nTan ; ++i)
    { TanLine *x = &tan0[i] ;
      TanMap  *m = &map[i] ;
      if (!m->n[0] || !m->n[1]) { ++ps->nUnmapped ; continue ; }
      if (m->isConflict[0] || m->isConflict[1]) { ++ps->nConflict ; continue ; }
      if (m->ctg[0] != m->ctg[1] || m->isRC[0] != m->isRC[1]) { ++ps->nDiscordant ; continue ; }
      int  pCtg = x->seq, sCtg = m->ctg[0] ;
      bool isRC = m->isRC[0], isRCp = ps->isB && isRC, isRCs = !ps->isB && isRC ;
      I64  pLen = gdbP->ctgLen[pCtg], sLen = gdbS->ctgLen[sCtg] ;
      // in the frame of the alignment: the primary repeat [ps0,pe0), and the interval [ss,se) it
      // maps to, where the primary start is the mapped end [1] if the primary side is reversed
      I64  ps0  = isRCp ? pLen - x->end : x->start ;
      I64  ss   = m->fPos[isRCp ? 1 : 0], se = m->fPos[isRCp ? 0 : 1] ;
      if (ss > se)	// possible when the ends map through overlapping alignments
	{ I64 z = ss ; ss = se ; se = z ; ++ps->nInverted ; }

      char *u = gdbCtgPiece (gdbP, pCtg, ps0, ps0 + k, isRCp, uBuf) ;
      I64 pLo, pHi, sLo = 0, sHi = 0, p ;
      unitRun (em, gdbP, pCtg, isRCp, ps0, u, k, &pLo, &pHi) ; // u is its own rotation
      int nP = (pHi - pLo) / k ;
      if (nP != x->score) ++ps->nNotFasTAN ;

      // seeds: the first k positions from the start of [ss,se), then the last k from its end
      bool isUnit = false, isCovered = false ;
      int  iSeed ;
      for (iSeed = 0 ; iSeed < 2*k && !isCovered ; ++iSeed)
	{ p = (iSeed < k) ? ss + iSeed : se - k - (iSeed - k) ;
	  if (p < ss || p + k > se) continue ;
	  if (!unitRun (em, gdbS, sCtg, isRCs, p, u, k, &sLo, &sHi)) continue ;
	  isUnit = true ;
	  if (sLo <= ss + (k-1) && sHi >= se - (k-1)) isCovered = true ;
	}
      int nS = isCovered ? (sHi - sLo) / k : 0 ;
      if (!isCovered)
	{ if (se - ss < k) ++ps->nFew ; else if (!isUnit) ++ps->nDiffSeq ; else ++ps->nInterrupted ;
	  pLo = ps0 ; pHi = ps0 + (x->end - x->start) ; sLo = ss ; sHi = se ;
	}
      else if (nS < 2) ++ps->nFew ;
      else
	{ ++ps->nCounted ;
	  if (m->aln[0] == m->aln[1]) ++ps->nSpanned ; else ++ps->nSplit ;
	  if (m->n[0] > 1 || m->n[1] > 1) ++ps->nOverlap ;
	}

      Locus *l = arrayp(loc, arrayMax(loc), Locus) ;	// back to forward coordinates
      I64 fpLo = isRCp ? pLen - pHi : pLo, fpHi = isRCp ? pLen - pLo : pHi ;
      I64 fsLo = isRCs ? sLen - sHi : sLo, fsHi = isRCs ? sLen - sLo : sHi ;
      l->isCounted = isCovered && nS >= 2 ;
      l->isExcluded = false ;
      if (ps->isB)
	{ l->aCtg = sCtg ; l->aLo = fsLo ; l->aHi = fsHi ; l->nA = nS ;
	  l->bCtg = pCtg ; l->bLo = fpLo ; l->bHi = fpHi ; l->nB = nP ;
	}
      else
	{ l->aCtg = pCtg ; l->aLo = fpLo ; l->aHi = fpHi ; l->nA = nP ;
	  l->bCtg = sCtg ; l->bLo = fsLo ; l->bHi = fsHi ; l->nB = nS ;
	}
    }
  newFree (map, nTan, TanMap) ;
  newFree (uBuf, k+2, char) ;
  return loc ;
}

static void reportPass (Pass *ps, I64 nShared)
{
  char *p = ps->isB ? "B" : "A", *s = ps->isB ? "A" : "B" ;
  fprintf (stderr, "%s pass: counted %lld of %lld %s repeats in %s: %lld mapped by a spanning"
	   " alignment, %lld split across two", p, (long long)ps->nCounted, (long long)ps->nRepeats,
	   p, s, (long long)ps->nSpanned, (long long)ps->nSplit) ;
  if (ps->nOverlap) fprintf (stderr, ", %lld with an end in overlapping alignments", (long long)ps->nOverlap) ;
  if (ps->nInverted) fprintf (stderr, ", %lld with ends inverted", (long long)ps->nInverted) ;
  fprintf (stderr, "\n  not mapped %lld unaligned, %lld aligned to different places, %lld ends discordant\n",
	   (long long)ps->nUnmapped, (long long)ps->nConflict, (long long)ps->nDiscordant) ;
  fprintf (stderr, "  not counted %lld with fewer than 2 copies in %s, %lld with a different sequence,"
	   " %lld with the %s run interrupted\n", (long long)ps->nFew, s, (long long)ps->nDiffSeq,
	   (long long)ps->nInterrupted, s) ;
  if (nShared)
    fprintf (stderr, "  excluded %lld counted repeats that share their %s run with another\n",
	     (long long)nShared, s) ;
  if (ps->nNotFasTAN)
    fprintf (stderr, "  %lld %s repeats with a different number of units from FasTAN's\n",
	     (long long)ps->nNotFasTAN, p) ;
}

/********************************** main ***************************************/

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

  // Index the alignments by their A and by their B positions, since ofAB need not be sorted,
  // e.g. after ALNchain; oneGoto() is then only needed when the next alignment in an index is not
  // the next one in the file.
  Array indexA = arrayCreate (4096, AlnIndex), indexB = arrayCreate (4096, AlnIndex) ;
  if (!oneGoto (ofAB, 'A', 1) || !oneReadLine (ofAB))
    die ("failed to find an A line in %s", ofAB->fileName) ;
  I64 i, nAln = 0 ;
  while (ofAB->lineType == 'A')
    { ++nAln ;			// oneGoto() counts objects from 1
      int  a = oneInt(ofAB,0), b = oneInt(ofAB,3) ;
      I64  aStart = oneInt(ofAB,1), bStart = oneInt(ofAB,4), bEnd = oneInt(ofAB,5) ;
      bool isRC = false ;
      while (oneReadLine(ofAB) && ofAB->lineType != 'A') if (ofAB->lineType == 'R') isRC = true ;
      AlnIndex *ai = arrayp(indexA, arrayMax(indexA), AlnIndex) ;
      ai->ctg = a ; ai->start = aStart ; ai->n = nAln ;
      ai = arrayp(indexB, arrayMax(indexB), AlnIndex) ;
      ai->ctg = b ; ai->start = isRC ? gdbB->ctgLen[b] - bEnd : bStart ; ai->n = nAln ;
    }
  arraySort (indexA, alnIndexCompare) ;
  arraySort (indexB, alnIndexCompare) ;

  ExactMapper em ; memset (&em, 0, sizeof(em)) ;
  em.tSpace = tSpace ; em.work = New_Work_Data () ;

  // The A pass maps the A repeats into B and counts them there.
  Pass passA ; memset (&passA, 0, sizeof(Pass)) ;
  passA.isB = false ; passA.gdbA = gdbA ; passA.gdbB = gdbB ; passA.k = k ;
  Array locA = runPass (&passA, &em, ofAB, indexA, aTan) ;
  I64 nSharedA = excludeShared (locA, true) ;

  // The B pass does the same from B, for the B repeats at loci the A pass did not examine, so
  // that each locus is counted once, from A if A has the repeat.  A B repeat is left out if it is
  // at the same locus (by the midpoint rule) as the B side of any A pass locus, counted or not,
  // so that a locus rejected from A is not then counted from B.
  I64 nB = arrayMax(bTan), *nMatch = new (nB, I64), *match = new (nB, I64) ;
  Array vQuery = tanIntervals (bTan), vTarget = locusIntervals (locA, true, false) ;
  matchLoci (vQuery, vTarget, nMatch, match) ;
  arrayDestroy (vQuery) ; arrayDestroy (vTarget) ;
  Array bTanNew = arrayCreate (nB, TanLine) ;
  for (i = 0 ; i < nB ; ++i)
    if (!nMatch[i]) array(bTanNew, arrayMax(bTanNew), TanLine) = arr(bTan, i, TanLine) ;
  newFree (nMatch, nB, I64) ; newFree (match, nB, I64) ;
  Pass passB ; memset (&passB, 0, sizeof(Pass)) ;
  passB.isB = true ; passB.gdbA = gdbA ; passB.gdbB = gdbB ; passB.k = k ;
  Array locB = runPass (&passB, &em, ofAB, indexB, bTanNew) ;
  I64 nSharedB = excludeShared (locB, false) ;
  // and as a safeguard, a B pass locus is left out if its A run is at the same locus as an A
  // repeat, which can happen if the A pass failed to map that repeat
  I64 nLocB = arrayMax(locB), nOwnedByA = 0 ;
  nMatch = new (nLocB, I64) ; match = new (nLocB, I64) ;
  vQuery = locusIntervals (locB, false, true) ; vTarget = tanIntervals (aTan) ;
  matchLoci (vQuery, vTarget, nMatch, match) ;
  for (i = 0 ; i < arrayMax(vQuery) ; ++i)
    { I64 id = arrp(vQuery, i, Interval)->id ;
      if (nMatch[id]) { arrp(locB, id, Locus)->isExcluded = true ; ++nOwnedByA ; }
    }
  arrayDestroy (vQuery) ; arrayDestroy (vTarget) ;
  newFree (nMatch, nLocB, I64) ; newFree (match, nLocB, I64) ;

  oneFileClose (ofAB) ;
  arrayDestroy (indexA) ; arrayDestroy (indexB) ;
  Free_Work_Data (em.work) ;
  if (em.pBuf) newFree (em.pBuf, em.pBufSize, char) ;
  if (em.sBuf) newFree (em.sBuf, em.sBufSize, char) ;
  if (em.runBuf) newFree (em.runBuf, em.runBufSize, char) ;

  fprintf (stderr, "read %lld alignments from %s, with %lld seeks, realigning %lld stretches"
	   " to map repeat ends\n", (long long)nAln, argv[2], (long long)(passA.nGoto + passB.nGoto),
	   (long long)em.nAligned) ;
  reportPass (&passA, nSharedA) ;

  // Check the A pass's B counts against the B FasTAN records at the same locus: a B run should
  // match one when it is long enough for FasTAN to have found it.
  { I64 nLocA = arrayMax(locA) ;
    nMatch = new (nLocA, I64) ; match = new (nLocA, I64) ;
    vQuery = locusIntervals (locA, true, true) ; vTarget = tanIntervals (bTan) ;
    int minUnitsB = INT_MAX ;
    for (i = 0 ; i < nB ; ++i) if (arrp(bTan,i,TanLine)->score < minUnitsB) minUnitsB = arrp(bTan,i,TanLine)->score ;
    matchLoci (vQuery, vTarget, nMatch, match) ;
    I64 nAgree = 0, nDisagree = 0, nSeveral = 0, nNone = 0, nNoneLong = 0 ;
    for (i = 0 ; i < arrayMax(vQuery) ; ++i)
      { I64 id = arrp(vQuery, i, Interval)->id ;
	Locus *l = arrp(locA, id, Locus) ;
	if (nMatch[id] > 1) ++nSeveral ;
	else if (nMatch[id] == 1)
	  { if (arrp(bTan, match[id], TanLine)->score == l->nB) ++nAgree ; else ++nDisagree ; }
	else { ++nNone ; if (l->nB >= minUnitsB) ++nNoneLong ; }
      }
    fprintf (stderr, "  B FasTAN records at the B runs: %lld with the same units, %lld different,"
	     " %lld several, %lld none (%lld of these runs have >= %d units, FasTAN's minimum in B)\n",
	     (long long)nAgree, (long long)nDisagree, (long long)nSeveral, (long long)nNone,
	     (long long)nNoneLong, minUnitsB) ;
    arrayDestroy (vQuery) ; arrayDestroy (vTarget) ;
    newFree (nMatch, nLocA, I64) ; newFree (match, nLocA, I64) ;
  }

  fprintf (stderr, "B pass: %lld of %lld B repeats are at loci the A pass examined\n",
	   (long long)(nB - arrayMax(bTanNew)), (long long)nB) ;
  reportPass (&passB, nSharedB) ;
  if (nOwnedByA)
    fprintf (stderr, "  excluded %lld counted repeats whose A run is at an A repeat\n",
	     (long long)nOwnedByA) ;

  // the counted loci from both passes, binned by the longer of A and B
  Array nHet = arrayCreate (256,int), nHom = arrayCreate (256,int) ;
  Array nAB = arrayCreate (256,Array) ;	// nAB[longer] is an Array of int indexed by shorter, in units
  I64 nTotal[2] = { 0, 0 } ;
  int iPass ;
  for (iPass = 0 ; iPass < 2 ; ++iPass)
    { Array loc = iPass ? locB : locA ;
      for (i = 0 ; i < arrayMax(loc) ; ++i)
	{ Locus *l = arrp(loc, i, Locus) ;
	  if (!l->isCounted || l->isExcluded) continue ;
	  ++nTotal[iPass] ;
	  int longer  = l->nA > l->nB ? l->nA : l->nB ;
	  int shorter = l->nA > l->nB ? l->nB : l->nA ;
	  if (longer == shorter) ++array(nHom, longer, int) ;
	  else                   ++array(nHet, longer, int) ;
	  Array *row = arrayp(nAB, longer, Array) ;
	  if (!*row) *row = arrayCreate (64, int) ;
	  ++array(*row, shorter, int) ;
	}
    }
  fprintf (stderr, "counted %lld loci: %lld from the A pass and %lld from the B pass\n",
	   (long long)(nTotal[0] + nTotal[1]), (long long)nTotal[0], (long long)nTotal[1]) ;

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
  arrayDestroy (locA) ; arrayDestroy (locB) ;
  arrayDestroy (aTan) ; arrayDestroy (bTan) ; arrayDestroy (bTanNew) ;
  gdbDestroy (gdbA) ; gdbDestroy (gdbB) ;
  oneSchemaDestroy (schema) ;
  timeTotal (stderr) ;
  return 0 ; // success
}
