/*  File: tancons.c
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2025
 *-------------------------------------------------------------------
 * Description: make a consensus for at least one tandem array in a FasTAN .1ano file
 * Exported functions:
 * HISTORY:
 * Last edited: Dec 15 10:43 2026 (claude)
 * Created: Thu Aug 7 02:48:43 2026 (rd109)
 *-------------------------------------------------------------------
 */

#include "alntools.h"
#include "seqio.h"
#include "align.h"

// An array from the .1ano file, with the FasTAN parse.  The parse positions are copy boundaries,
// as offsets from t.start: copy i is [parse[i], parse[i+1]) for i in [0,nParse-1), and the pieces
// before parse[0] and after parse[nParse-1] are partial copies, which are not used.
typedef struct {
  TanLine t ;		// first, so that tanLineCompareSeq() and tanLineCompareCount() apply
  int     nParse ;
  I64    *parse ;
} Ano ;

static int tanLineCompareCount (const void *a, const void *b)
{ TanLine *ta = (TanLine*)a, *tb = (TanLine*)b ; return tb->count - ta->count ; }

void parseCoord (char *s, I64 *start, I64 *end)
{
  char *text = s, *t = s ; *start = 0 ; *end = 0 ;
  while (*s && *s != ':')
    { if (*s == '\\' && s[1]) ++s ; // backslash escapes the next character, e.g. a ':' in the name
      *t++ = *s++ ;                 // copy down in place, so the identifier loses its backslashes
    }
  bool hasCoord = (*s == ':') ;
  *t = 0 ; // terminate the identifier
  if (!hasCoord) return ; // just the identifier given
  ++s ; // skip the ':'
  if (*s == '-') die ("must have start coord after ':' in %s", text) ;
  *start = strtoll(s, &s, 10) ;
  if (*s++ != '-') die ("must have '-' after start coord in %s", text) ;
  *end = strtoll(s, &s, 10) ;
  if (*s) die ("bad end in %s", text) ;
  if (*end && *start > *end) die ("start %llu > end %llu in %s", *start, *end, text) ;
}

// Fills a, with a->t.count the number of exact-unit copies, i.e. consecutive parse positions one unit
// apart.  Keeps the array, returning true with a copy of the parse in a->parse, only if it has a unit
// of at least minUnit, a length (end - start) of at least minLen, and at least minCount copies, and at
// least 1: exact-unit copies, or if isAllCopies all the copies in the parse.
bool readAnoBlock (OneFile *of, Ano *a, int minCount, int minUnit, I64 minLen, bool isAllCopies)
{
  if (of->lineType != 'M') die ("bad call to readAnoBlock - at line type %c", of->lineType) ;
  TanLine *tl = &a->t ;
  tl->seq = oneInt(of,0) ;
  tl->start = oneInt(of,1) ;
  tl->end = oneInt(of,2) ;
  tl->unit = 0 ;	// in case there is no L line, although FasTAN always writes one
  tl->count = 0 ;
  a->nParse = 0 ; a->parse = 0 ;
  bool retVal = false ;
  while (oneReadLine(of))
    if (of->lineType == 'L') tl->unit = atoi(oneString(of)) ;
    else if (of->lineType == 'P' && tl->unit >= minUnit && tl->end - tl->start >= minLen)
      { I64 n = oneLen(of) ;
	I64 *parse = oneIntList(of) ;
	for (int i = 0 ; i < n-1 ; ++i) if (parse[i+1] - parse[i] == tl->unit) ++tl->count ;
	int nCopies = isAllCopies ? n-1 : tl->count ;
	if (nCopies && nCopies >= minCount)
	  { a->nParse = n ;
	    a->parse = new (n, I64) ;
	    memcpy (a->parse, parse, n*sizeof(I64)) ;
	    retVal = true ;
	  }
      }
    else if (of->lineType == 'M') break ; // standard end of loop
  return retVal ;
}

void printAno (Ano *a, Gdb *gdb, bool showParse)
{
  TanLine *tl = &a->t ;
  fprintf (stderr, "seq=%s start=%lld end=%lld unit=%d count=%d\n",
           dictName(gdb->seqDict, tl->seq), (long long)tl->start, (long long)tl->end,
           tl->unit, tl->count) ;
  if (showParse)
    { fprintf (stderr, "parse:") ;
      for (int i = 0 ; i < a->nParse ; ++i) fprintf (stderr, " %lld", (long long)a->parse[i]) ;
      fprintf (stderr, "\n") ;
    }
}

/**************** alignment rounds: align the consensus to each copy ****************/

// The starting consensus is aligned to every copy in the parse, either all together, with
// computeTracePTS() on copies of the consensus against the array, the parse giving the trace points
// every unit, or one copy at a time with computeAlignment().  The new consensus is the commonest
// base at each position of the old one, over the copies' bases aligned to it, after which
// swapColumns() swaps positions that many copies delete for new ones where many copies insert a
// base, so its length stays the unit size.  Ns are ignored.

typedef struct {
  int       caThresh ;	// align copy by copy if the unit or a copy is longer than this
  WorkData *work ;
  char     *aBuf, *bBuf ;
  I64       aBufSize, bBufSize ;
  U16      *points ;
  I64       pointsSize ;
  I64       nWhole, nByCopy ;	// arrays aligned all together, and copy by copy
} Aligner ;

static char *growBuf (char **buf, I64 *size, I64 len) // space for len, with a sentinel at each end
{
  if (len + 2 > *size)
    { if (*buf) newFree (*buf, *size, char) ;
      *size = 2*(len + 2) ;
      *buf = new (*size, char) ;
    }
  return *buf + 1 ;
}

// Adds the bases of B aligned to A (not insertions, deletions or Ns) to accum[5*(x % unit) + base],
// for x the position in A, following the exact trace (see align.h): -p is an insertion in B before
// A base p, and +p a deletion of the A base before B base p, counting from 1.
// Also counts the deletions of each A position in accum[5*(x % unit) + 4], and the bases inserted
// before each in ins[5*(x % unit) + base], only the first of a run of inserted bases.
// An insertion or deletion in a run of one base, where it could equally be anywhere in the run, is
// put at the start of the part of the run that is aligned without it, so that copies agree.
static void accumTrace (int *trace, int tlen, char *aSeq, int aLen, char *bSeq, int bLen,
			int unit, int *accum, int *ins)
{
  int  i, k, x = 0, y = 0, xNext, xRun, s ;
  bool wasIns = false ;		// the event before this one was an insertion
  for (k = 0 ; k <= tlen ; ++k)
    { if (k == tlen) xNext = aLen ;			// to the end
      else if (trace[k] < 0) xNext = -trace[k] - 1 ;	// to the insertion
      else xNext = x + (trace[k] - 1 - y) ;		// to the deletion
      if (xNext < x || y + xNext - x > bLen) die ("bad trace in accumTrace") ;
      xRun = x ;				// A[xRun,xNext) is aligned to B without gaps
      for (i = x ; i < xNext ; ++i, ++y)
	if (bSeq[y] < 4) ++accum[5*(i % unit) + bSeq[y]] ;
      x = xNext ;
      if (k == tlen) break ;
      if (trace[k] < 0)				// B[y] is inserted before A[x]
	{ char b = bSeq[y] ;
	  if (b < 4 && !(wasIns && x == xRun))
	    { for (s = x ; s > xRun && aSeq[s-1] == b && bSeq[y-(x-s)-1] == b ; --s) ;
	      ++ins[5*(s % unit) + b] ;
	    }
	  ++y ; wasIns = true ;
	}
      else					// A[x] is deleted
	{ char a = aSeq[x] ;
	  s = x ;
	  if (a < 4)
	    { while (s > xRun && aSeq[s-1] == a && bSeq[y-(x-s)-1] == a) --s ;
	      if (s < x) { --accum[5*(s % unit) + a] ; ++accum[5*(x % unit) + a] ; }
	    }
	  ++accum[5*(s % unit) + 4] ;
	  ++x ; wasIns = false ;
	}
    }
  if (x != aLen || y != bLen) die ("trace ends at %d %d not %d %d", x, y, aLen, bLen) ;
}

// Accumulates the bases of the copies of array a aligned to cons (unit bases 0..3) into accum, with
// the deletions, and into ins the insertions, as for accumTrace().
// Returns true if they were aligned all together, false if copy by copy.
static bool alignCopies (Aligner *al, Ano *a, char *seq, char *cons, int *accum, int *ins)
{
  int   u = a->t.unit, m = a->nParse - 1, i ;
  I64  *parse = a->parse ;
  char *arr = seq + a->t.start ;
  I64   maxCopy = 0 ;
  for (i = 0 ; i < m ; ++i) if (parse[i+1] - parse[i] > maxCopy) maxCopy = parse[i+1] - parse[i] ;

  if (u <= al->caThresh && maxCopy <= al->caThresh) // all together, through the parse
    { I64   aLen = (I64)m * u, bLen = parse[m] - parse[0] ;
      if (aLen > INT_MAX || bLen > INT_MAX) die ("array too long to align: %lld", (long long)bLen) ;
      char *aSeq = growBuf (&al->aBuf, &al->aBufSize, aLen) ;
      char *bSeq = growBuf (&al->bBuf, &al->bBufSize, bLen) ;
      for (i = 0 ; i < m ; ++i) memcpy (aSeq + (I64)i*u, cons, u) ;
      memcpy (bSeq, arr + parse[0], bLen) ;
      aSeq[-1] = aSeq[aLen] = bSeq[-1] = bSeq[bLen] = 4 ;
      if (2*m > al->pointsSize)
	{ if (al->points) newFree (al->points, al->pointsSize, U16) ;
	  al->pointsSize = 4*m ;
	  al->points = new (al->pointsSize, U16) ;
	}
      // the most differences possible, then the B advance: with caThresh <= 7000 the work space,
      // which grows with the square of the differences, fits in the int size in align.c
      for (i = 0 ; i < m ; ++i)
	{ I64 b = parse[i+1] - parse[i] ;
	  al->points[2*i]   = b > u ? b : u ;
	  al->points[2*i+1] = b ;
	}
      Path path = { al->points, 2*m, 0, 0, 0, aLen, bLen } ; // trace, tlen, diffs, abpos, bbpos, aepos, bepos
      Alignment align = { &path, 0, aSeq, bSeq, aLen, bLen } ;
      if (computeTracePTS (&align, al->work, u, GREEDIEST, 1, 0)) die ("failed to align the copies of an array") ;
      accumTrace ((int*)path.trace, path.tlen, aSeq, aLen, bSeq, bLen, u, accum, ins) ;
      return true ;
    }
  else				// copy by copy
    { char *aSeq = growBuf (&al->aBuf, &al->aBufSize, u) ;
      memcpy (aSeq, cons, u) ;
      aSeq[-1] = aSeq[u] = 4 ;
      for (i = 0 ; i < m ; ++i)
	{ I64 bLen = parse[i+1] - parse[i] ;
	  if (bLen > INT_MAX) die ("copy too long to align: %lld", (long long)bLen) ;
	  char *bSeq = growBuf (&al->bBuf, &al->bBufSize, bLen) ;
	  memcpy (bSeq, arr + parse[i], bLen) ;
	  bSeq[-1] = bSeq[bLen] = 4 ;
	  Path path = { 0, 0, 0, 0, 0, u, bLen } ;
	  Alignment align = { &path, 0, aSeq, bSeq, u, bLen } ;
	  computeAlignment (&align, al->work, DIFF_ALIGN, u) ;
	  accumTrace ((int*)path.trace, path.tlen, aSeq, u, bSeq, bLen, u, accum, ins) ;
	}
      return false ;
    }
}

// sets cons[k] to the commonest base in accum at position k, keeping it if there are none there, and
// returns the number of bases agreeing with the consensus
static I64 consFromAccum (int *accum, int unit, char *cons)
{
  I64 sum = 0 ;
  for (int k = 0 ; k < unit ; ++k)
    { int max = 0 ;
      for (int b = 0 ; b < 4 ; ++b)
	if (accum[5*k + b] > max) { max = accum[5*k + b] ; cons[k] = b ; }
      sum += max ;
    }
  return sum ;
}

// After consFromAccum(): swaps columns of the consensus that many copies delete for new
// columns at sites where many copies insert a base, so that the consensus keeps its length.  With
// the alignment's unit costs each column counts on its own: one with a base in nBase copies, nBest
// of them its commonest base, costs (nBase - nBest) + (nCopy - nBase) if kept and nBase if not, so
// keeping it gains nBest - (nCopy - nBase), the copies with the commonest base less the copies with
// no base there.  The same holds for a possible new column, of the first bases inserted at a site.
// While the best new column gains more than the worst column kept, they are swapped, up to
// 1 + unit/10 times.  buf, isAdd and isDrop are work space of size unit.  Returns the number of
// swaps, and adds to *sum the change in the number of bases agreeing with the consensus.
static int swapColumns (int *accum, int *ins, int unit, int nCopy, char *cons,
			char *buf, char *isAdd, char *isDrop, I64 *sum)
{
  int k, b, n, nSwap = 0 ;
  memset (isAdd, 0, unit) ; memset (isDrop, 0, unit) ;
  while (nSwap < 1 + unit/10)
    { int bestAdd = -1, worstKeep = -1, gainAdd = 0, gainKeep = 0 ;
      for (k = 0 ; k < unit ; ++k)
	{ if (!isAdd[k])
	    { int max = 0, tot = 0 ;
	      for (b = 0 ; b < 4 ; ++b) { n = ins[5*k + b] ; tot += n ; if (n > max) max = n ; }
	      int gain = max - (nCopy - tot) ;
	      if (bestAdd < 0 || gain > gainAdd) { bestAdd = k ; gainAdd = gain ; }
	    }
	  if (!isDrop[k])
	    { int max = 0 ;
	      for (b = 0 ; b < 4 ; ++b) if (accum[5*k + b] > max) max = accum[5*k + b] ;
	      int gain = max - accum[5*k + 4] ;
	      if (worstKeep < 0 || gain < gainKeep) { worstKeep = k ; gainKeep = gain ; }
	    }
	}
      if (bestAdd < 0 || worstKeep < 0 || gainAdd <= gainKeep) break ;
      isAdd[bestAdd] = 1 ; isDrop[worstKeep] = 1 ; ++nSwap ;
    }
  if (!nSwap) return 0 ;
  for (k = 0, n = 0 ; k < unit ; ++k)
    { if (isAdd[k])
	{ int max = 0 ;
	  for (b = 0 ; b < 4 ; ++b) if (ins[5*k + b] > max) { max = ins[5*k + b] ; buf[n] = b ; }
	  ++n ; *sum += max ;
	}
      if (!isDrop[k]) buf[n++] = cons[k] ;
      else
	{ int max = 0 ;
	  for (b = 0 ; b < 4 ; ++b) if (accum[5*k + b] > max) max = accum[5*k + b] ;
	  *sum -= max ;
	}
    }
  if (n != unit) die ("swapColumns made a consensus of %d not %d", n, unit) ;
  memcpy (cons, buf, unit) ;
  return nSwap ;
}

/************************************* main ************************************/

int main (int argc, char *argv[])
{
  timeUpdate (0) ;
  storeCommandLine (argc, argv) ;
  --argc ; ++argv ;

  static char *usage = "Usage: tancons [options]* <file[.1ano]>\n"
    "  Options:\n"
    "    -o <file_name>          output fasta file [standard output]\n"
    "    -u <n>                  report only the array of unit size n with the most exact-unit copies\n"
    "    -c <seq>:<start>-<end>  report only the array in seq starting at start (and ending at end, if not 0)\n"
    "    -m <n>                  minimum number of copies, if not -u or -c [1]\n"
    "    -umin <n>               minimum unit size, if not -u or -c [10]\n"
    "    -minlen <n>             minimum length of the whole array, if not -u or -c [0]\n"
    "    -s <file_name>          sequence file, if not found from the .1ano header\n"
    "    -iter <n>               align the consensus to the copies up to n times, each from the\n"
    "                              consensus of the one before, stopping when it does not change [10]\n"
    "    -caThresh <n>           align copy by copy with computeAlignment(), not computeTracePTS(),\n"
    "                              if the unit or a copy is longer than n, at most 7000 [2000]\n" ;
  if (!argc) { fprintf (stderr, "%s", usage) ; exit(1) ; }

  FILE *outFile  = stdout ;
  int   unit     = 0 ;
  char *seqFile  = 0 ;
  char *seqId    = 0 ;
  int   minCount = 1 ;
  int   minUnit  = 10 ;
  I64   minLen   = 0 ;
  int   caThresh = 2000 ;
  int   nIter    = 10 ;

  Array atl = arrayCreate (1024, Ano) ;
  while (argc > 0 && **argv == '-')
    { if (!strcmp (*argv, "-o") && argc > 1)
        { if (!(outFile = fopen (*++argv, "w"))) die ("failed to open output file %s", *argv) ;
          --argc ;
        }
      else if (!strcmp (*argv, "-u") && argc > 1)
        { unit = atoi(*++argv) ;
          if (unit <= 0) die ("bad unit size %s", *argv) ;
          --argc ;
        }
      else if (!strcmp (*argv, "-m") && argc > 1)
	{ minCount = atoi(*++argv) ;
	  if (minCount < 1) die ("min count %d must be at least 1", minCount) ;
	  --argc ;
	}
      else if (!strcmp (*argv, "-umin") && argc > 1)
	{ minUnit = atoi(*++argv) ;
	  if (minUnit < 1) die ("min unit size %s must be at least 1", *argv) ;
	  --argc ;
	}
      else if (!strcmp (*argv, "-minlen") && argc > 1)
	{ minLen = atoll(*++argv) ;
	  if (minLen < 0) die ("min array length %s must be non-negative", *argv) ;
	  --argc ;
	}
      else if (!strcmp (*argv, "-s") && argc > 1)
        { seqFile = *++argv ; --argc ; }
      else if (!strcmp (*argv, "-c") && argc > 1)
        { Ano *a = arrayp(atl,0,Ano) ;
	  seqId = *++argv ; parseCoord (seqId, &a->t.start, &a->t.end) ;
	  --argc ;
	}
      else if (!strcmp (*argv, "-iter") && argc > 1)
	{ nIter = atoi(*++argv) ;
	  if (nIter < 1) die ("iter %s must be at least 1", *argv) ;
	  --argc ;
	}
      else if (!strcmp (*argv, "-caThresh") && argc > 1)
	{ caThresh = atoi(*++argv) ;
	  if (caThresh < 1 || caThresh > 7000) die ("caThresh %s must be in 1..7000", *argv) ;
	  --argc ;
	}
      else die ("unknown option %s\n%s", *argv, usage) ;
      --argc ; ++argv ;
    }

  if (argc != 1) die (usage) ;
  if (seqId && unit) die ("can not give both -c and -u") ;

  OneSchema *schema = oneSchemaCreateFromText (schemaText) ;
  OneFile *of = oneFileOpenRead (*argv, schema, "ano", 1) ;
  if (!of) die ("failed to open .1ano file %s", *argv) ;
  oneSchemaDestroy (schema) ; // no longer needed
  Gdb *gdb = readGdb (of, 1, 0) ;
  if (!oneGoto (of,'M', 1) || !oneReadLine (of)) // locate onto first M line
    die ("failed to find M line in .1ano file") ;

  if (!seqFile) seqFile = gdb->seqFileName ;
  if (!seqFile) die ("no sequence file name in the .1ano header - give one with -s") ;
  SeqIO *sio = seqIOopenRead (seqFile, dna2index5Conv, "r") ;
  if (!sio) die ("failed to open sequence file %s", seqFile) ;

  if (seqId) // find it and put the full entry into atl[0]
    { Ano *a0 = arrp(atl,0,Ano) ; // this starts by holding start and end
      if (!dictFind (gdb->seqDict, seqId, &a0->t.seq))
        die ("failed to find %s in sequence names for %s", seqId, *argv) ;
      Ano a ;
      while (of->lineType == 'M')
	if (readAnoBlock(of, &a, 0, 1, 0, true)) // -umin and -minlen do not apply with -c
	  { if (a.t.seq == a0->t.seq && a.t.start == a0->t.start && (!a0->t.end || a.t.end == a0->t.end))
	      { *a0 = a ;
		break ; // we are done
	      }
	    else newFree (a.parse, a.nParse, I64) ; // not the one we want
	  }
      if (!a0->parse)
	die ("failed to find a tandem repeat in %s starting at %lld in .1ano file",
	     seqId, (long long)a0->t.start) ;
    }
  else if (unit) // find the unit-sized repeat with most exact-length copies and place in atl[0]
    { int maxCount = 0 ;
      Ano a ;
      while (of->lineType == 'M')
	if (readAnoBlock(of, &a, maxCount, 1, 0, false)) // nor with -u
	  { if (a.t.unit == unit && a.t.count > maxCount)
	      { maxCount = a.t.count ;
		if (arrayMax(atl))
		  { Ano *a0 = arrp(atl,0,Ano) ;
		    newFree (a0->parse, a0->nParse, I64) ;
		  }
		array(atl,0,Ano) = a ;
	      }
	    else newFree (a.parse, a.nParse, I64) ;
	  }
      if (!arrayMax(atl)) die ("failed to find any tandem repeat of unit %d in .1ano file", unit) ;
      Ano *a0 = arrp(atl,0,Ano) ;
      fprintf (stderr,"tandem repeat of unit %d with most exact copies (%d) is %s:%lld-%lld\n",
               unit, maxCount, dictName (gdb->seqDict, a0->t.seq),
	       (long long)a0->t.start, (long long)a0->t.end) ;
    }
  else // place in atl all arrays with at least minCount copies
    { while (of->lineType == 'M')
	if (!readAnoBlock(of, arrayp(atl,arrayMax(atl),Ano), minCount, minUnit, minLen, true))
	  --arrayMax(atl) ;
      if (!arrayMax(atl))
	die ("failed to find any tandem repeat with at least %d copies in .1ano file", minCount) ;
    }

  // sort atl and build an index from seq -> first entry with that seq
  if (arrayMax(atl) > 1) arraySort (atl, tanLineCompareSeq) ;
  int *atlIndex = new (gdb->nSeq, int) ;
  memset (atlIndex, 0xff, gdb->nSeq*sizeof(int)) ; // sets to -1
  for (int i = arrayMax(atl) ; i-- ;) atlIndex[arrp(atl,i,Ano)->t.seq] = i ;

  // now find the arrays in the sequence file and build the consensus
  int i, j, k ;
  U32 seq ;
  int maxUnit = 0 ;
  for (i = 0 ; i < arrayMax(atl) ; ++i)
    if (arrp(atl,i,Ano)->t.unit > maxUnit) maxUnit = arrp(atl,i,Ano)->t.unit ;
  int  *accum = new(5*(size_t)maxUnit, int) ;
  char *cons = new(maxUnit, char) ;	// as base indices 0..3
  char *prevCons = new(maxUnit, char) ;	// to see whether an alignment round changed it
  I64  *nAligned = new0 (nIter, I64) ;	// arrays aligned in each alignment round
  I64  *nChanged = new0 (nIter, I64) ;	// and of those, the ones whose consensus changed
  int  *ins = new (5*(size_t)maxUnit, int) ;	// the bases inserted at each position
  char *swapBuf = new (3*(size_t)maxUnit, char) ; // work space for swapColumns()
  I64   nSwap = 0, nSwapArray = 0 ;	// columns swapped, and arrays with any
  bool *isSeqRead = new0 (gdb->nSeq, bool) ;
  I64   nSeeded = 0 ;
  Aligner al ; memset (&al, 0, sizeof(Aligner)) ;
  al.caThresh = caThresh ;
  al.work = newWorkData () ;
  while (seqIOread(sio))
    if (dictFind (gdb->seqDict, sqioId(sio), &seq))
      for (isSeqRead[seq] = true, i = atlIndex[seq] ;
	   i >= 0 && i < arrayMax(atl) && arrp(atl,i,Ano)->t.seq == seq ; ++i)
	{ Ano *a = arrp(atl,i,Ano) ;
	  TanLine *tl = &a->t ;
	  int  u = tl->unit ;
	  I64 *parse = a->parse ;
	  // printAno (a, gdb, true) ;
	  if (tl->start + parse[a->nParse-1] > sio->seqLen || tl->start + parse[0] + u > sio->seqLen)
	    die ("array %s:%lld-%lld with unit %d and last copy at %lld exceeds sequence length %lld",
		 sqioId(sio), (long long)tl->start, (long long)tl->end, u,
		 (long long)parse[a->nParse-1], (long long)sio->seqLen) ;
	  char *s = sqioSeq(sio) + tl->start ;

	  // the starting consensus: from the exact-unit copies, or if there are none the first copy
	  if (tl->count)
	    { memset (accum, 0, u*5*sizeof(int)) ;
	      for (j = 0 ; j < a->nParse-1 ; ++j)
		if (parse[j+1] - parse[j] == u)
		  for (k = 0 ; k < u ; ++k)
		    ++accum[5*k + s[parse[j] + k]] ;
	      for (k = 0 ; k < u ; ++k) cons[k] = 4 ; // shows as 'n' if there are only Ns
	      consFromAccum (accum, u, cons) ;
	    }
	  else
	    { for (k = 0 ; k < u ; ++k) cons[k] = s[parse[0] + k] ;
	      ++nSeeded ;
	    }

	  // align it to all the copies, up to nIter times, until it does not change
	  tl->count = a->nParse - 1 ;
	  bool isSwapped = false ;
	  for (j = 0 ; j < nIter ; ++j)
	    { memset (accum, 0, u*5*sizeof(int)) ;
	      memset (ins, 0, u*5*sizeof(int)) ;
	      bool isWhole = alignCopies (&al, a, sqioSeq(sio), cons, accum, ins) ;
	      if (!j) { if (isWhole) ++al.nWhole ; else ++al.nByCopy ; }
	      memcpy (prevCons, cons, u) ;
	      I64 sum = consFromAccum (accum, u, cons) ;
	      int n = swapColumns (accum, ins, u, tl->count, cons,
				   swapBuf, swapBuf + u, swapBuf + 2*u, &sum) ;
	      if (n) { nSwap += n ; if (!isSwapped) { isSwapped = true ; ++nSwapArray ; } }
	      tl->score = (1000 * sum) / ((I64)u * tl->count) ;
	      ++nAligned[j] ;
	      if (!memcmp (prevCons, cons, u)) break ; // the next round would give the same again
	      ++nChanged[j] ;
	    }

	  newFree (a->parse, a->nParse, I64) ;
	  tl->consensus = new (u+1, char) ;
	  for (k = 0 ; k < u ; ++k) tl->consensus[k] = index2char[(int)cons[k]] ;
	  tl->consensus[u] = 0 ;
	}
    else die ("failed to find %s in GDB directory from .1ano file", sqioId(sio)) ;
  seqIOclose (sio) ;
  for (i = 0 ; i < arrayMax(atl) ; ++i) // else the array would have no consensus
    if (!isSeqRead[arrp(atl,i,Ano)->t.seq])
      die ("sequence %s is not in sequence file %s",
	   dictName (gdb->seqDict, arrp(atl,i,Ano)->t.seq), seqFile) ;
  newFree (isSeqRead, gdb->nSeq, bool) ;
  fprintf (stderr, "aligned the consensus to the copies of %lld arrays all together with"
	   " computeTracePTS(), and of %lld arrays copy by copy with computeAlignment()\n",
	   (long long)al.nWhole, (long long)al.nByCopy) ;
  fprintf (stderr, "%lld arrays had no exact-unit copy, so started from the first copy\n",
	   (long long)nSeeded) ;
  fprintf (stderr, "%lld consensus columns swapped in %lld arrays\n",
	   (long long)nSwap, (long long)nSwapArray) ;
  if (nIter > 1)
    for (i = 0 ; i < nIter && nAligned[i] ; ++i)
      fprintf (stderr, "alignment round %d: %lld arrays aligned, the consensus of %lld changed\n",
	       i+1, (long long)nAligned[i], (long long)nChanged[i]) ;

  // now sort on count and output
  arraySort (atl, tanLineCompareCount) ;
  for (i = 0 ; i < arrayMax(atl) ; ++i)
    { TanLine *tl = &arrp(atl,i,Ano)->t ;
      fprintf (outFile, ">cons%d#%s:%lld-%lld#%d#%.1f\n%s\n", tl->unit,
	       dictName(gdb->seqDict,tl->seq), tl->start, tl->end, tl->count, tl->score*0.1,
	       tl->consensus) ;
    }
  if (outFile != stdout) fclose (outFile) ;

  // finally free up memory used
  newFree (accum, 5*(size_t)maxUnit, int) ;
  newFree (cons, maxUnit, char) ;
  newFree (prevCons, maxUnit, char) ;
  newFree (nAligned, nIter, I64) ;
  newFree (nChanged, nIter, I64) ;
  newFree (ins, 5*(size_t)maxUnit, int) ;
  newFree (swapBuf, 3*(size_t)maxUnit, char) ;
  freeWorkData (al.work) ;
  if (al.aBuf) newFree (al.aBuf, al.aBufSize, char) ;
  if (al.bBuf) newFree (al.bBuf, al.bBufSize, char) ;
  if (al.points) newFree (al.points, al.pointsSize, U16) ;
  for (i = 0 ; i < arrayMax(atl) ; ++i)
    { TanLine *tl = &arrp(atl,i,Ano)->t ;
      newFree (tl->consensus, tl->unit+1, char) ;
    }
  arrayDestroy (atl) ;
  newFree (atlIndex, gdb->nSeq, int) ;
  gdbDestroy (gdb) ;
  oneFileClose (of) ;

  timeTotal (stderr) ;
}

/*************** end of file *****************/
