/*  File: satmatch.c
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2026
 *-------------------------------------------------------------------
 * Description:
 * Pairwise DNA sequence alignment - a simple implementation
 *
 * Usage: satmatch <seqfile> [-o outfile] [-u unit] [-s seqfile] [-c coord]
 *
 * Exports functions:
 *   - loadSequences(): loads all sequences from a file
 *   - pairwiseAlign(): performs pairwise alignment between two sequences
 *   - satmatch(): main alignment routine
 *
 * HISTORY:
 * Last edited: Dec 17 21:56 2026 (claude)
 * Created: Tue Aug 11 08:32:53 2026 (rd109)
 *-------------------------------------------------------------------
 */

#include "alntools.h" // for VERSION
#include "onerep.h"   // for the .1lib schema
#include "satscore.h" // satscan's scoring, used to link representatives
#include "array.h"
#include "seqio.h"
#include <string.h>
#include <pthread.h>

typedef struct {
  int   len ;
  char *name ;
  char *seq ;
  char *rSeq ;
  int   level ;	// the least strict satscan scheme safe for its composition, MAX_SCHEME if none is
} Seq ;

typedef struct {
  int transition ;      /* A<->G, C<->T */
  int transversion ;    /* A<->C, A<->T, G<->C, G<->T */
  int gap ;             /* gap penalty per position */
} ScoreParams ;

static inline int min (int x, int y) { return x < y ? x : y ; }

#define NO_THRESHOLD (1 << 30)

// The best (lowest) cost of aligning all of the longer sequence against the shorter one as a circle. All
// costs are non-negative, so the lowest cost in a row can only rise in later rows: once it is above
// threshold the alignment stops, returning that lowest cost, a lower bound above threshold, not the score.
int needlemanWunsch (Seq *s1, Seq *s2, ScoreParams *sp, int threshold, int *jMax)
{
  if (s2->len > s1->len) { Seq *s = s1 ; s1 = s2 ; s2 = s ; } // swap
  int len1 = s1->len ;
  int len2 = s2->len ;
  
  // Build 4x4 cost table: index encoding a=0,c=1,g=2,t=3
  int cost[4][4] ;
  int i, j ;
  for (i = 0 ; i < 4 ; i++)
    for (j = 0 ; j < 4 ; j++)
      cost[i][j] = sp->transversion ;
  cost[0][0] = cost[1][1] = cost[2][2] = cost[3][3] = 0 ;  // Diagonal = match
  cost[0][2] = cost[2][0] = cost[1][3] = cost[3][1] = sp->transition ;  // A<>G (0^2), C<>T (1^3)

  // Allocate two rows; the first is 0, so the alignment can start at any rotation of s2
  int *prev = new0 (len2+1, int) ;
  int *row = new (len2+1, int) ;

  // Fill DP
  //  for (j = 0 ; j < len1 ; ++j) printf ("  %c", s2->seq[j]) ; putchar ('\n') ;
  for (i = 1 ; i <= len1 ; i++)
    { // s2 is circular: column 0 continues from the end of s2, so the shorter s2 can wrap many times
      row[0] = min (prev[len2-1]+cost[s1->seq[i-1]][s2->seq[len2-1]], sp->gap+prev[len2]) ;
      int rowMin = row[0] ;
      // printf ("%c %2d", index2char[s1->seq[i-1]], row[0]) ;
      for (j = 1 ; j <= len2 ; j++)
        { int d = prev[j-1] + cost[s1->seq[i-1]][s2->seq[j-1]] ;  // diagonal: match/mismatch
          int g = sp->gap + min (prev[j], row[j-1]) ;             // up or left + gap
          row[j] = min (d, g) ;
	  if (row[j] < rowMin) rowMin = row[j] ;
	  // printf (" %2d", row[j]) ;
        }
      // putchar ('\n') ;
      int *tmp = prev ; prev = row ; row = tmp ; // swap rows
      if (rowMin > threshold) // no alignment can now end at or below threshold
	{ newFree (prev, len2+1, int) ; newFree (row, len2+1, int) ;
	  return rowMin ;
	}
    }
  
  int score = 3 * len1 ; // the best end, at any position in s2
  for (j = 0 ; j < len2 ; ++j)
    if (prev[j] < score) { score = prev[j] ; if (jMax) *jMax = j ; }
  
  newFree (prev, len2+1, int) ;
  newFree (row, len2+1, int) ;

  return score ;
}

// Single-cycle alignment, used by the greedy clustering: the best cost of aligning all of the shorter
// sequence S against exactly one cycle of the longer one R, starting at any rotation of R, so with no
// multiple copies. R is on the columns, as a circle, and S on the rows. Each cell holds the cost in its upper
// 32 bits and, in its lower 32 bits, the column of R at which its least-cost path started, plus L each time
// the path crossed from the last column to the first, carried along by taking the minimum of the packed
// values. A path starting at column 0 begins from the cell for column L-1, so every single cycle crosses
// exactly once. On the last row, a cell whose start is the column after it, having crossed once, has gone
// exactly once round R (one that has not crossed has consumed no column of R), so its cost is that of a real single-cycle alignment: the least of these is an
// upper bound UB on the best. The least cost of the whole row, ending anywhere, is a lower bound LB, as the
// paths it allows include all single-cycle ones. So if LB > threshold the pair cannot link, and if
// UB <= threshold it can. Otherwise, rarely, R is aligned globally from each of the starts of the cheapest
// last-row cells. All costs are non-negative, so once a row's least cost is above threshold the alignment
// stops, returning it, a bound above threshold.

#define NTRY 64 // the most last-row cells whose starts are tried when the bounds leave a pair undecided
typedef struct { I64 aligned, earlyExit, lowerBound, upperBound, ambiguous, resolved ; } CyclicStats ; // counts of alignments, kept atomically
static CyclicStats cyclicStats ;

static void costTable (ScoreParams *sp, int cost[4][4])
{
  for (int i = 0 ; i < 4 ; i++) for (int j = 0 ; j < 4 ; j++) cost[i][j] = sp->transversion ;
  cost[0][0] = cost[1][1] = cost[2][2] = cost[3][3] = 0 ;
  cost[0][2] = cost[2][0] = cost[1][3] = cost[3][1] = sp->transition ;
}

// an ordinary global alignment of all of S against all of R, starting at column start of R
static int rotatedCost (char *s, int n, char *r, int L, int start, ScoreParams *sp, int threshold)
{
  int cost[4][4] ; costTable (sp, cost) ;
  int *prev = new (L+1, int), *cur = new (L+1, int) ;
  for (int j = 0 ; j <= L ; ++j) prev[j] = j * sp->gap ;
  int result = 0 ;
  for (int i = 0 ; i < n ; ++i)
    { cur[0] = (i+1) * sp->gap ;
      int rowMin = cur[0] ;
      for (int j = 1, k = start ; j <= L ; ++j, k = (k+1 == L) ? 0 : k+1)
	{ int d = prev[j-1] + cost[(int)s[i]][(int)r[k]], g = sp->gap + min (prev[j], cur[j-1]) ;
	  cur[j] = min (d, g) ;
	  if (cur[j] < rowMin) rowMin = cur[j] ;
	}
      int *t = prev ; prev = cur ; cur = t ;
      if (rowMin > threshold) { result = rowMin ; break ; }
      result = prev[L] ;
    }
  newFree (prev, L+1, int) ; newFree (cur, L+1, int) ;
  return result ;
}

// cyclicCostRS() with rs on the columns, and if start is given it is set to the column of rs at which the
// cycle whose cost is returned starts; cyclicCost() puts the longer of a and b on the columns.
static int cyclicCostRS (Seq *rs, Seq *ss, ScoreParams *sp, int threshold, int *start)
{
  char *r = rs->seq, *s = ss->seq ;
  int L = rs->len, n = ss->len ;
  int cost[4][4] ; costTable (sp, cost) ;
  I64 G = (I64)sp->gap << 32 ;
  I64 WRAP = L ; // added to the start label on crossing from column L-1 to 0, so labels count cycles
  I64 *prev = new (L, I64), *cur = new (L, I64) ;
  for (int j = 0 ; j < L ; ++j) prev[j] = (j+1 == L) ? 0 : j+1 ; // cost 0, starting at the next column
  __atomic_fetch_add (&cyclicStats.aligned, 1, __ATOMIC_RELAXED) ;
  for (int i = 0 ; i < n ; ++i)
    { int c = s[i] ;
      I64 rowMin ;
      for (int j = 0 ; j < L ; ++j) // diagonal from column j-1, and a gap in R (S[i] alone) from above
	{ I64 d = (j ? prev[j-1] : prev[L-1] + WRAP) + ((I64)cost[c][(int)r[j]] << 32), v = prev[j] + G ;
	  cur[j] = d < v ? d : v ;
	}
      // gaps in S along the row (R[j] alone), round the circle: a first pass from column 0, entering from
      // column L-1, then on round while it still improves cells
      I64 h = cur[L-1] + G + WRAP ;
      for (int j = 0 ; j < L ; ++j) { if (h < cur[j]) cur[j] = h ; h = cur[j] + G ; }
      h += WRAP ; // round again
      for (int j = 0 ; j < L && h < cur[j] ; ++j) { cur[j] = h ; h += G ; }
      rowMin = cur[0] ;
      for (int j = 1 ; j < L ; ++j) if (cur[j] < rowMin) rowMin = cur[j] ;
      I64 *t = prev ; prev = cur ; cur = t ;
      if ((rowMin >> 32) > threshold) // LB > threshold: no alignment can now end at or below it
	{ __atomic_fetch_add (&cyclicStats.earlyExit, 1, __ATOMIC_RELAXED) ;
	  newFree (prev, L, I64) ; newFree (cur, L, I64) ;
	  return rowMin >> 32 ;
	}
    }
  int lb = NO_THRESHOLD, ub = NO_THRESHOLD, ubStart = 0 ;
  for (int j = 0 ; j < L ; ++j)
    { int c = prev[j] >> 32, label = prev[j] & 0xffffffff, st = label % L, wraps = label / L ;
      if (c < lb) lb = c ;
      if (st == ((j+1 == L) ? 0 : j+1) && wraps == 1 && c < ub) { ub = c ; ubStart = st ; } // exactly once round R
    }
  int result = ub ;
  if (start) *start = ubStart ;
  if (lb > threshold) __atomic_fetch_add (&cyclicStats.lowerBound, 1, __ATOMIC_RELAXED) ;
  else if (ub <= threshold) __atomic_fetch_add (&cyclicStats.upperBound, 1, __ATOMIC_RELAXED) ;
  if (lb <= threshold && ub > threshold) // undecided: align from the starts suggested by the cheapest cells
    { __atomic_fetch_add (&cyclicStats.ambiguous, 1, __ATOMIC_RELAXED) ;
      // Paths from neighbouring starts merge within a few rows, so a cell often holds a neighbour's start.
      // For each of the cheapest cells, at column j, in order, try the start j+1 that would complete a cycle
      // there, and the start it holds, until the pair links or the cells are above threshold: the cost of a
      // cycle ending at a cell is at least the cell's.
      int tried[2*NTRY], nTried = 0 ;
      for (int k = 0 ; k < NTRY && result > threshold ; ++k)
	{ int bj = -1 ; // the cheapest cell not yet used
	  for (int j = 0 ; j < L ; ++j) if ((prev[j] >> 32) < NO_THRESHOLD && (bj < 0 || prev[j] < prev[bj])) bj = j ;
	  if (bj < 0 || (prev[bj] >> 32) > threshold) break ;
	  int starts[2] = { (bj+1) % L, (prev[bj] & 0xffffffff) % L } ;
	  prev[bj] = (I64)NO_THRESHOLD << 32 ; // used
	  for (int q = 0 ; q < 2 && result > threshold ; ++q)
	    { int t ; for (t = 0 ; t < nTried ; ++t) if (tried[t] == starts[q]) break ;
	      if (t < nTried) continue ;
	      tried[nTried++] = starts[q] ;
	      int x = rotatedCost (s, n, r, L, starts[q], sp, threshold) ;
	      if (x < result) { result = x ; if (start) *start = starts[q] ; }
	    }
	}
      if (result <= threshold) __atomic_fetch_add (&cyclicStats.resolved, 1, __ATOMIC_RELAXED) ;
    }
  newFree (prev, L, I64) ; newFree (cur, L, I64) ;
  return result ;
}

static int cyclicCost (Seq *a, Seq *b, ScoreParams *sp, int threshold)
{ return a->len >= b->len ? cyclicCostRS (a, b, sp, threshold, 0) : cyclicCostRS (b, a, sp, threshold, 0) ; }

Array randomSeqs (int n, int len)
{
  Array a = arrayCreate (n, Seq) ;
  for (int i = 0 ; i < n ; ++i)
    { Seq *s = arrayp (a, arrayMax(a), Seq) ;
      s->len = len ;
      s->name = new(32,char) ; sprintf (s->name, "random%d-%d", len, i+1) ;
      s->seq = new (s->len, char) ; for (int j = 0 ; j < len ; ++j) s->seq[j] = rand()&0x3 ;
      s->rSeq = seqRevComp (s->seq, s->len) ;
      s->level = satSchemeLevel (s->seq, s->len) ;
    }
  return a ;
}

// All pairs are scored by nThread threads, each taking the next unscored row i and scoring (i,j) for all
// j > i, before the pairs are linked into clusters in order, so the results do not depend on nThread.
typedef struct {
  Array aSeq ;
  ScoreParams *sp ;
  int nSeq ;
  int *scoreij ;	// nSeq*nSeq: the better score of (i,j) over both orientations of j, for j > i
  int *offsetij ;	// if not 0, the end offset of that alignment, as -(offset+1) if j was reverse complemented
  double threshFac ;	// if > 0, alignments stop once they cannot link, i.e. are above pairThreshold()
  int nextRow ;
  pthread_mutex_t lock ;
} PairJob ;

// two sequences are linked if their score is at most this
static inline int pairThreshold (double threshFac, Seq *a, Seq *b)
{ return threshFac * (a->len < b->len ? b->len : a->len) - 10 ; }

// the better score of i against j in either orientation, or a bound above threshold if both are above it;
// *offset as for offsetij. The second orientation only needs to beat the first.
static int pairScore (Array aSeq, ScoreParams *sp, int i, int j, int threshold, int *offset)
{
  Seq *si = arrp(aSeq,i,Seq), *sj = arrp(aSeq,j,Seq) ;
  Seq sjRC = *sj ; sjRC.seq = sj->rSeq ; // so sj itself is never changed while other threads read it
  int jMax1 = 0, jMax2 = 0 ;
  int score1 = needlemanWunsch (si, sj, sp, threshold, &jMax1) ;
  int score2 = needlemanWunsch (si, &sjRC, sp, min (threshold, score1), &jMax2) ;
  if (offset) *offset = (score1 <= score2) ? jMax1 : -(jMax2+1) ;
  return min (score1, score2) ;
}

// the better single-cycle cost of i against j in either orientation, or a bound above threshold
static int cyclicPairScore (Array aSeq, ScoreParams *sp, int i, int j, int threshold)
{
  Seq *si = arrp(aSeq,i,Seq), *sj = arrp(aSeq,j,Seq) ;
  Seq sjRC = *sj ; sjRC.seq = sj->rSeq ;
  int score1 = cyclicCost (si, sj, sp, threshold) ;
  int score2 = cyclicCost (si, &sjRC, sp, min (threshold, score1)) ;
  return min (score1, score2) ;
}

// the better single-cycle cost of member against other in either orientation of member, with member (at least
// as long as other) on the columns; sets *orient (1 if member is reverse complemented) and *start, the column of
// the member, in that orientation, at which the cycle starts, i.e. the base aligned to the start of other
static int memberPairScore (Array aSeq, ScoreParams *sp, int member, int other, int threshold, int *orient, int *start)
{
  Seq *m = arrp(aSeq,member,Seq), *o = arrp(aSeq,other,Seq) ;
  Seq mRC = *m ; mRC.seq = m->rSeq ;
  int start1 = 0, start2 = 0 ;
  int score1 = cyclicCostRS (m, o, sp, threshold, &start1) ;
  int score2 = cyclicCostRS (&mRC, o, sp, min (threshold, score1), &start2) ;
  if (score1 <= score2) { *orient = 0 ; *start = start1 ; return score1 ; }
  *orient = 1 ; *start = start2 ; return score2 ;
}

static void scorePair (PairJob *pj, int i, int j)
{
  size_t k = (size_t)i*pj->nSeq + j ;
  int threshold = pj->threshFac > 0 ?
    pairThreshold (pj->threshFac, arrp(pj->aSeq,i,Seq), arrp(pj->aSeq,j,Seq)) : NO_THRESHOLD ;
  pj->scoreij[k] = pairScore (pj->aSeq, pj->sp, i, j, threshold, pj->offsetij ? &pj->offsetij[k] : 0) ;
}

static void *pairThread (void *arg)
{
  PairJob *pj = (PairJob*) arg ;
  while (true)
    { pthread_mutex_lock (&pj->lock) ;
      int i = pj->nextRow++ ;
      pthread_mutex_unlock (&pj->lock) ;
      if (i >= pj->nSeq) break ;
      for (int j = i+1 ; j < pj->nSeq ; ++j) scorePair (pj, i, j) ;
    }
  return 0 ;
}

static void runThreads (void *(*f)(void*), void *arg, int nThread)
{
  if (nThread == 1) { f (arg) ; return ; }
  pthread_t *thread = new (nThread, pthread_t) ;
  for (int t = 0 ; t < nThread ; ++t)
    if (pthread_create (&thread[t], 0, f, arg)) die ("failed to create thread %d", t) ;
  for (int t = 0 ; t < nThread ; ++t) pthread_join (thread[t], 0) ;
  newFree (thread, nThread, pthread_t) ;
}

// a list of pairs to score in parallel, each with i < j as in the all-pairs scoring; only pairs whose
// score is UNSCORED are scored, each with its own threshold: with satscan's scheme level if level >= 0,
// by satPairScore(), else with satmatch's costs, by single-cycle alignment if level is CYCLIC, else
// with the shorter sequence wrapping round any number of times
#define UNSCORED (-(1 << 30))
#define CYCLIC (-2)
typedef struct { int i, j, threshold, score, offset, level, member, orient ; } Pair ; // member: see greedyPair()

// the best satscan score of a single-cycle alignment of i and j, from any rotation of the longer but with no
// multiple copies, in either orientation, using scheme level; a bound at most threshold if it cannot be above
static int satPairScore (Array aSeq, int i, int j, int level, int threshold)
{
  Seq *a = arrp(aSeq,i,Seq), *b = arrp(aSeq,j,Seq) ;
  const SatScheme *sp = &satScheme[level] ;
  int score1 = satCyclicScore (a->seq, a->len, b->seq, b->len, sp, threshold) ;
  int score2 = satCyclicScore (a->seq, a->len, b->rSeq, b->len, sp, score1 > threshold ? score1 : threshold) ;
  return score1 > score2 ? score1 : score2 ;
}

typedef struct {
  Array aSeq ;
  ScoreParams *sp ;
  Pair *pair ;
  I64 nPair, next ;
  pthread_mutex_t lock ;
} PairListJob ;

static void *pairListThread (void *arg)
{
  PairListJob *pl = (PairListJob*) arg ;
  static const int CHUNK = 16 ;
  while (true)
    { pthread_mutex_lock (&pl->lock) ;
      I64 k0 = pl->next ; pl->next += CHUNK ;
      pthread_mutex_unlock (&pl->lock) ;
      if (k0 >= pl->nPair) break ;
      for (I64 k = k0 ; k < k0 + CHUNK && k < pl->nPair ; ++k)
	{ Pair *p = &pl->pair[k] ;
	  if (p->score == UNSCORED)
	    p->score = p->level >= 0 ? satPairScore (pl->aSeq, p->i, p->j, p->level, p->threshold)
	      : p->level == CYCLIC ? (p->member >= 0 ? memberPairScore (pl->aSeq, pl->sp, p->member, p->member == p->i ? p->j : p->i,
								  p->threshold, &p->orient, &p->offset)
				       : cyclicPairScore (pl->aSeq, pl->sp, p->i, p->j, p->threshold))
	      : pairScore (pl->aSeq, pl->sp, p->i, p->j, p->threshold, &p->offset) ;
	}
    }
  return 0 ;
}

static void scorePairs (Array aSeq, ScoreParams *sp, Array aPair, int nThread)
{
  PairListJob pl = { aSeq, sp, arrp(aPair,0,Pair), arrayMax(aPair), 0 } ;
  pthread_mutex_init (&pl.lock, 0) ;
  runThreads (pairListThread, &pl, nThread) ;
  pthread_mutex_destroy (&pl.lock) ;
}

static inline Pair *addPair (Array aPair, int i, int j, int threshold)
{ Pair *p = arrayp(aPair, arrayMax(aPair), Pair) ;
  if (i < j) { p->i = i ; p->j = j ; } else { p->i = j ; p->j = i ; }
  p->threshold = threshold ; p->score = UNSCORED ; p->offset = 0 ; p->level = -1 ; p->member = -1 ; p->orient = 0 ;
  return p ;
}

// A pair for the greedy clustering, scored by single-cycle alignment unless its lengths alone show that it
// cannot link: every alignment has at least |lengthDifference| gap positions, and all costs are
// non-negative, so its cost is at least gap * |lengthDifference|.
static I64 nLengthReject = 0 ;
static void greedyPair (Array aSeq, ScoreParams *sp, Array aPair, int i, int j, int threshold)
{
  Pair *p = addPair (aPair, i, j, threshold) ;
  p->member = i ; // i is at least as long as j, so is on the columns, and its start and orientation are kept
  int bound = sp->gap * abs (arrp(aSeq,i,Seq)->len - arrp(aSeq,j,Seq)->len) ;
  if (bound > threshold) { p->score = bound ; ++nLengthReject ; } // not aligned
  else p->level = CYCLIC ;
}

static Array lengthOrderSeqs ; // for lengthOrder(), which sorts sequence indices by length, then index
static int lengthOrder (const void *a, const void *b)
{ int x = *(const int*)a, y = *(const int*)b ;
  int lx = arrp(lengthOrderSeqs,x,Seq)->len, ly = arrp(lengthOrderSeqs,y,Seq)->len ;
  return lx != ly ? (lx < ly ? -1 : 1) : (x < y ? -1 : x > y) ;
}

// Greedy clustering: the sequences are taken from shortest to longest, and each joins the
// cluster of the representative it scores best against by single-cycle alignment, cyclicCost(), if that
// is within the threshold for its length,
// else becomes the representative of a new cluster. So each representative is the shortest member of its
// cluster. To use threads, a batch of sequences is scored against all the representatives found before
// the batch and against all the earlier sequences in the batch, and the batch is then resolved in order,
// which gives the same clusters as taking the sequences one at a time. These representatives have all
// been compared with each other already, so linkRepresentatives() uses the ones chosen at the end. Sets
// orient[i] and start[i] for each sequence i: its orientation, and the base of it in that orientation aligned to
// the start of its representative, for building the cluster's consensus.
static int clusterGreedy (Array aSeq, ScoreParams *sp, double threshFac, int nThread, int *cluster,
			  int *orient, int *start, int **founder)
{
  int nSeq = arrayMax(aSeq) ;
  int *order = new (nSeq, int) ;
  for (int i = 0 ; i < nSeq ; ++i) order[i] = i ;
  lengthOrderSeqs = aSeq ; qsort (order, nSeq, sizeof(int), lengthOrder) ;
  Array aRep = arrayCreate (1024, int) ; // representatives, in order of cluster number - 1
  Array aPair = arrayCreate (1024, Pair) ;
  int batch = 32 * nThread ;
  for (int b0 = 0, b1 ; b0 < nSeq ; b0 = b1)
    { b1 = b0 + batch ; if (b1 > nSeq) b1 = nSeq ;
      int nRep0 = arrayMax(aRep) ;
      arrayMax(aPair) = 0 ;
      for (int k = b0 ; k < b1 ; ++k)
	{ Seq *s = arrp(aSeq,order[k],Seq) ;
	  int threshold = threshFac * s->len - 10 ; // s is at least as long as any representative
	  for (int r = 0 ; r < nRep0 ; ++r) greedyPair (aSeq, sp, aPair, order[k], arr(aRep,r,int), threshold) ;
	  for (int k2 = b0 ; k2 < k ; ++k2) greedyPair (aSeq, sp, aPair, order[k], order[k2], threshold) ;
	}
      scorePairs (aSeq, sp, aPair, nThread) ;
      Pair *p = arrp(aPair,0,Pair) ;
      for (int k = b0 ; k < b1 ; ++k)
	{ int i = order[k] ; Seq *s = arrp(aSeq,i,Seq) ;
	  int threshold = p->threshold ; // the same for all of i's pairs
	  int best = 1 << 30, bestCluster = 0, bestRep = -1 ; Pair *bestPair = 0 ;
	  for (int r = 0 ; r < nRep0 ; ++r, ++p)
	    if (p->score <= threshold && p->score < best)
	      { best = p->score ; bestCluster = r+1 ; bestRep = arr(aRep,r,int) ; bestPair = p ; }
	  for (int k2 = b0 ; k2 < k ; ++k2, ++p) // later clusters, so a tie keeps the earlier one
	    if (cluster[order[k2]] > nRep0 && arr(aRep,cluster[order[k2]]-1,int) == order[k2]
		&& p->score <= threshold && p->score < best)
	      { best = p->score ; bestCluster = cluster[order[k2]] ; bestRep = order[k2] ; bestPair = p ; }
	  if (bestCluster)
	    { cluster[i] = bestCluster ; orient[i] = bestPair->orient ; start[i] = bestPair->offset ;
	      printf ("  link cluster %d: %d (%d) to representative %d (%d) score %d thresh %d\n",
		      bestCluster, i, s->len, bestRep, arrp(aSeq,bestRep,Seq)->len, best, threshold) ;
	    }
	  else
	    { array(aRep, arrayMax(aRep), int) = i ;
	      cluster[i] = arrayMax(aRep) ; orient[i] = 0 ; start[i] = 0 ;
	      printf ("  new cluster %d: %d (%d)\n", cluster[i], i, s->len) ;
	    }
	}
    }
  int nCluster = arrayMax(aRep) ;
  fprintf (stderr, "greedy clustering: %d clusters; %lld pairs rejected by length, %lld alignments: rejected early %lld, by lower bound %lld, accepted by upper bound %lld, undecided %lld of which %lld linked by rotated alignment\t",
	   nCluster, (long long)nLengthReject, (long long)cyclicStats.aligned, (long long)cyclicStats.earlyExit, (long long)cyclicStats.lowerBound,
	   (long long)cyclicStats.upperBound, (long long)cyclicStats.ambiguous, (long long)cyclicStats.resolved) ;
  timeUpdate (stderr) ;

  *founder = new (nCluster+1, int) ; // the representative each cluster started from
  (*founder)[0] = -1 ;
  for (int k = 0 ; k < nCluster ; ++k) (*founder)[k+1] = arr(aRep,k,int) ;
  arrayDestroy (aPair) ; arrayDestroy (aRep) ; newFree (order, nSeq, int) ;
  return nCluster ;
}

/************ cluster consensus ************/

// A consensus is built with affine costs: substitutions as in ScoreParams, and a gap of n bases costs
// CONS_GAP_OPEN + (n-1) * CONS_GAP_EXTEND.
#define CONS_GAP_OPEN 5
#define CONS_GAP_EXTEND 1

// Global alignment of all of a against all of b with these costs, and its path. With a on the rows, the path
// is written to op[] as 'M' (a base of each), 'A' (a base of a only) or 'B' (a base of b only). A cell has
// three states, by its last step: 0 'M', 1 'A', 2 'B'. Up to BLOCK rows, the costs are kept a row at a time and,
// for each cell and state, the state it came from, in 2 bits each, and the path traced back through those.
// Beyond that, one pass over the rows carries in each cell and state the cost in its upper 32 bits and, in its
// lower 32, 3*column+state at which its best path crossed the last row that is a multiple of BLOCK; at each
// such row these are saved, and reset to the cell's own. Tracing these back from the end gives the corners at
// which the best path crosses each such row, with its state there, and the path within each block of BLOCK
// rows between corners is found by the first method, starting and ending in those states. Returns the cost,
// and sets *nOp.

#define BLOCK 1000
#define INF (1 << 29)

// the best of three costs, as v, and which, as f; the first on ties
#define BEST3(x0,x1,x2,v,f) { v = (x0) ; f = 0 ; if ((x1) < v) { v = (x1) ; f = 1 ; } if ((x2) < v) { v = (x2) ; f = 2 ; } }

// from (0,0) in state s0 to (na,nb) in state s1, or in the best state if s1 < 0
static int alignBlock (const char *a, int na, const char *b, int nb, int cost[4][4], int s0, int s1, char *op, int *nOp)
{
  const int go = CONS_GAP_OPEN, ge = CONS_GAP_EXTEND ;
  size_t w = nb + 1 ;
  U8 *from = new ((na+1)*w, U8) ; // bits 0-1 the state 'M' came from, 2-3 that 'A' came from, 4-5 'B'
  int *prev = new (3*w, int), *cur = new (3*w, int) ; // [3*j+s] the cost of state s in column j
  int v, f ;
  for (int s = 0 ; s < 3 ; ++s) prev[s] = (s == s0) ? 0 : INF ;
  from[0] = 0 ;
  for (int j = 1 ; j <= nb ; ++j)
    { int *l = prev + 3*(j-1), *q = prev + 3*j ;
      q[0] = q[1] = INF ;
      BEST3 (l[0]+go, l[1]+go, l[2]+ge, v, f) ; q[2] = v ; from[j] = f << 4 ;
    }
  for (int i = 1 ; i <= na ; ++i)
    { int c = a[i-1] ; U8 *fr = from + i*w ;
      cur[0] = cur[2] = INF ;
      BEST3 (prev[0]+go, prev[1]+ge, prev[2]+go, v, f) ; cur[1] = v ; fr[0] = f << 2 ;
      for (int j = 1 ; j <= nb ; ++j)
	{ int *d = prev + 3*(j-1), *u = prev + 3*j, *l = cur + 3*(j-1), *q = cur + 3*j, bits ;
	  BEST3 (d[0], d[1], d[2], v, f) ; q[0] = v + cost[c][(int)b[j-1]] ; bits = f ;
	  BEST3 (u[0]+go, u[1]+ge, u[2]+go, v, f) ; q[1] = v ; bits |= f << 2 ;
	  BEST3 (l[0]+go, l[1]+go, l[2]+ge, v, f) ; q[2] = v ; bits |= f << 4 ;
	  fr[j] = bits ;
	}
      int *t = prev ; prev = cur ; cur = t ;
    }
  int s = s1 ;
  if (s < 0) BEST3 (prev[3*nb], prev[3*nb+1], prev[3*nb+2], v, s) ;
  int result = prev[3*nb+s], k = 0 ;
  for (int i = na, j = nb ; i > 0 || j > 0 ; ) // trace back, filling op[] from the end
    { int bits = from[i*w+j] ;
      if (s == 0) { op[k++] = 'M' ; s = bits & 3 ; --i ; --j ; }
      else if (s == 1) { op[k++] = 'A' ; s = (bits >> 2) & 3 ; --i ; }
      else { op[k++] = 'B' ; s = (bits >> 4) & 3 ; --j ; }
    }
  for (int x = 0 ; x < k/2 ; ++x) { char t = op[x] ; op[x] = op[k-1-x] ; op[k-1-x] = t ; }
  *nOp = k ;
  newFree (from, (na+1)*w, U8) ; newFree (prev, 3*w, int) ; newFree (cur, 3*w, int) ;
  return result ;
}

static int alignTrace (const char *a, int na, const char *b, int nb, ScoreParams *sp, char *op, int *nOp)
{
  int cost[4][4] ; costTable (sp, cost) ;
  if (na <= BLOCK) return alignBlock (a, na, b, nb, cost, 0, -1, op, nOp) ;
  int nBound = (na - 1) / BLOCK ; // the rows BLOCK, 2*BLOCK, ... below na
  size_t w = nb + 1 ;
  int *bound = new ((size_t)nBound * 3 * w, int) ; // at each, for each cell and state, 3*column+state at the one before
  const I64 BIG = (I64)INF << 32, GO = (I64)CONS_GAP_OPEN << 32, GE = (I64)CONS_GAP_EXTEND << 32 ;
  I64 *prev = new (3*w, I64), *cur = new (3*w, I64), v ;
  int f ;
  for (int j = 0 ; j <= nb ; ++j) // row 0: its labels are not used, as the path starts at (0,0)
    { prev[3*j] = j ? BIG : 0 ; prev[3*j+1] = BIG ;
      if (j) BEST3 (prev[3*j-3]+GO, prev[3*j-2]+GO, prev[3*j-1]+GE, v, f) else v = BIG ;
      prev[3*j+2] = v ;
    }
  for (int i = 1 ; i <= na ; ++i)
    { int c = a[i-1] ;
      cur[0] = cur[2] = BIG ;
      BEST3 (prev[0]+GO, prev[1]+GE, prev[2]+GO, v, f) ; cur[1] = v ;
      for (int j = 1 ; j <= nb ; ++j)
	{ I64 *d = prev + 3*(j-1), *u = prev + 3*j, *l = cur + 3*(j-1), *q = cur + 3*j ;
	  BEST3 (d[0], d[1], d[2], v, f) ; q[0] = v + ((I64)cost[c][(int)b[j-1]] << 32) ;
	  BEST3 (u[0]+GO, u[1]+GE, u[2]+GO, v, f) ; q[1] = v ;
	  BEST3 (l[0]+GO, l[1]+GO, l[2]+GE, v, f) ; q[2] = v ;
	}
      if (i % BLOCK == 0 && i < na)
	{ int *bd = bound + (size_t)(i/BLOCK - 1) * 3 * w ;
	  for (size_t x = 0 ; x < 3*w ; ++x)
	    { bd[x] = cur[x] & 0xffffffff ; cur[x] = (cur[x] & ~(I64)0xffffffff) | x ; }
	}
      I64 *t = prev ; prev = cur ; cur = t ;
    }
  int s ; BEST3 (prev[3*nb], prev[3*nb+1], prev[3*nb+2], v, s) ;
  int result = v >> 32 ;
  int *col = new (nBound+2, int), *st = new (nBound+2, int) ; // where and in which state the path crosses each row
  col[nBound+1] = nb ; st[nBound+1] = s ;
  int lab = v & 0xffffffff ;
  col[nBound] = lab / 3 ; st[nBound] = lab % 3 ;
  for (int q = nBound ; q > 0 ; --q)
    { lab = bound[(size_t)(q-1) * 3 * w + 3*col[q] + st[q]] ; col[q-1] = lab / 3 ; st[q-1] = lab % 3 ; }
  col[0] = 0 ; st[0] = 0 ; // the path starts at (0,0)
  int k = 0 ;
  for (int q = 0 ; q <= nBound ; ++q) // the blocks between corners, in order
    { int i0 = q * BLOCK, i1 = (q == nBound) ? na : (q+1) * BLOCK, m ;
      alignBlock (a + i0, i1 - i0, b + col[q], col[q+1] - col[q], cost, st[q], st[q+1], op + k, &m) ;
      k += m ;
    }
  *nOp = k ;
  newFree (bound, (size_t)nBound * 3 * w, int) ; newFree (prev, 3*w, I64) ; newFree (cur, 3*w, I64) ;
  newFree (col, nBound+2, int) ; newFree (st, nBound+2, int) ;
  return result ;
}

// The consensus of a cluster: starting from a seed, each member, in its recorded orientation and rotated to
// start at its recorded start, is aligned globally to the consensus. This gives each member's base at each
// site of the consensus (or a gap), and the bases it inserts after each site; bases it inserts before the
// first site are moved to after the last, by moving its start. These make a multiple alignment of the
// members, once the bases inserted at each site are put in columns: the most frequent inserted string there
// is taken as a template, and each member's inserted string aligned to it, giving a column for each base of
// the template (bases not aligned to it stay inserted). Given this alignment, the new consensus is the subset
// of its columns, and a base for each, for which the members' summed cost, of the alignment the subset
// induces, is least: with affine gaps this is found exactly by dynamic programming over the columns (the
// construction of a profile HMM's match states from a multiple alignment), in which the cost of keeping
// column c after column i depends only on i and c. A column can only be worth keeping if more than
// CONS_GAP_EXTEND/(CONS_GAP_OPEN+CONS_GAP_EXTEND) of the members have a base in it, so only those are
// considered, and the previous column kept must be within CONS_WINDOW columns, plus the longest template.
// The members are then aligned to the new consensus, which can only lower their summed cost, and this
// repeated until it no longer falls, keeping the consensus with the least. The new consensus starts at the
// first column kept, so each member's start is moved by the number of its bases before that.

#define MAX_ROUND 20 // the most rounds of building a consensus
#define CONS_WINDOW 128

typedef struct {
  Array aSeq ; ScoreParams *sp ;
  int *mem, nMem ;		// the members
  int *orient, *start ;	// of each sequence
  char *cons ; int consLen ;	// the current consensus
  int *memCost ;		// the cost of each member, by place in mem
  char **mBuf ;		// each member, oriented and rotated, with bases inserted before site 0 moved to the end
  int *lead ;			// the number of those bases moved, by which its start moves
  char *site ;			// consLen per member: its base at each site, 0..3, or 4 if deleted
  int *insOff, *insLen ;	// consLen per member: the bases it inserts after each site, in mBuf
  int nThread, next ;
  pthread_mutex_t lock ;
} ConsJob ;

static void *consThread (void *arg)
{
  ConsJob *cj = (ConsJob*) arg ;
  int L = cj->consLen, maxLen = 0, maxOp = 0 ; char *buf = 0, *op = 0 ;
  while (true)
    { pthread_mutex_lock (&cj->lock) ;
      int a = cj->next++ ;
      pthread_mutex_unlock (&cj->lock) ;
      if (a >= cj->nMem) break ;
      int i = cj->mem[a] ;
      Seq *s = arrp(cj->aSeq,i,Seq) ;
      int n = s->len ;
      if (n > maxLen) { if (buf) newFree (buf, maxLen, char) ; maxLen = n ; buf = new (maxLen, char) ; }
      char *src = cj->orient[i] ? s->rSeq : s->seq ;
      for (int k = 0 ; k < n ; ++k) buf[k] = src[(cj->start[i] + k) % n] ; // rotated to start at its start
      if (n + L > maxOp) { if (op) newFree (op, maxOp, char) ; maxOp = n + L ; op = new (maxOp, char) ; }
      int nOp ; // the shorter on the rows
      bool isMemRow = n <= L ;
      cj->memCost[a] = isMemRow ? alignTrace (buf, n, cj->cons, L, cj->sp, op, &nOp)
	                        : alignTrace (cj->cons, L, buf, n, cj->sp, op, &nOp) ;
      char memOnly = isMemRow ? 'A' : 'B' ;
      char *site = cj->site + (size_t)a * L ;
      int *insOff = cj->insOff + (size_t)a * L, *insLen = cj->insLen + (size_t)a * L ;
      memset (insLen, 0, L * sizeof(int)) ;
      int j = 0, x = 0, nLead = 0 ; // j the next consensus site, x the next member base
      for (int k = 0 ; k < nOp ; ++k)
	if (op[k] == memOnly) // a member base inserted after site j-1
	  { if (j == 0) ++nLead ;
	    else { if (!insLen[j-1]) insOff[j-1] = x ; ++insLen[j-1] ; }
	    ++x ;
	  }
	else site[j++] = (op[k] == 'M') ? buf[x++] : 4 ; // aligned, or the site deleted
      char *mb = new (n, char) ; // rotated on by nLead, so the bases inserted before site 0 come last
      for (int k = 0 ; k < n ; ++k) mb[k] = buf[(k + nLead) % n] ;
      for (int k = 0 ; k < L ; ++k) insOff[k] -= nLead ;
      if (nLead) { if (!insLen[L-1]) insOff[L-1] = n - nLead ; insLen[L-1] += nLead ; }
      cj->mBuf[a] = mb ; cj->lead[a] = nLead ;
    }
  if (buf) newFree (buf, maxLen, char) ;
  if (op) newFree (op, maxOp, char) ;
  return 0 ;
}

// one round: align the members to the consensus, filling in cj; returns the summed cost
static I64 consAlign (ConsJob *cj)
{
  cj->next = 0 ;
  pthread_mutex_init (&cj->lock, 0) ;
  runThreads (consThread, cj, cj->nThread) ;
  pthread_mutex_destroy (&cj->lock) ;
  I64 sum = 0 ;
  for (int a = 0 ; a < cj->nMem ; ++a) sum += cj->memCost[a] ;
  return sum ;
}

static ConsJob *sortJob ; static int sortSite ; // for insCompare, ordering members by what they insert at a site
static int insCompare (const void *x, const void *y)
{ int a = *(const int*)x, b = *(const int*)y, L = sortJob->consLen ;
  int la = sortJob->insLen[(size_t)a*L + sortSite], lb = sortJob->insLen[(size_t)b*L + sortSite] ;
  if (la != lb) return la < lb ? -1 : 1 ;
  return memcmp (sortJob->mBuf[a] + sortJob->insOff[(size_t)a*L + sortSite],
		 sortJob->mBuf[b] + sortJob->insOff[(size_t)b*L + sortSite], la) ;
}

// The columns of the members' multiple alignment, appended one at a time
typedef struct { int nMem, n, max ; char *base ; int *extra ; char *isTemplate ; } Cols ; // base and extra: nMem per column
static void colAdd (Cols *c, char *base, int *pending, bool isTemplate) // a column of these bases, after the pending inserted bases
{ if (c->n == c->max)
    { int m = c->max ? 2*c->max : 64 ;
      c->base = newResize (c->base, (size_t)c->max * c->nMem, (size_t)m * c->nMem, char) ;
      c->extra = newResize (c->extra, (size_t)c->max * c->nMem, (size_t)m * c->nMem, int) ;
      c->isTemplate = newResize (c->isTemplate, c->max, m, char) ;
      c->max = m ;
    }
  c->isTemplate[c->n] = isTemplate ;
  memcpy (c->base + (size_t)c->n * c->nMem, base, c->nMem) ;
  memcpy (c->extra + (size_t)c->n * c->nMem, pending, c->nMem * sizeof(int)) ;
  memset (pending, 0, c->nMem * sizeof(int)) ;
  ++c->n ;
}

static inline int insCost (int n) { return n ? CONS_GAP_OPEN + (n-1) * CONS_GAP_EXTEND : 0 ; }

// the number of bases of each member before column first, by which its start moves if the consensus starts there
static void colShift (ConsJob *cj, Cols *cols, int first, int *shift)
{ int N = cj->nMem ;
  for (int a = 0 ; a < N ; ++a)
    { int x = cj->lead[a] ;
      for (int c = 0 ; c <= first ; ++c) x += cols->extra[(size_t)c*N + a] + (c < first && cols->base[(size_t)c*N + a] < 4) ;
      shift[a] = x ;
    }
}

// The new consensus from the alignments in cj, as above: returns it, with its length in *len and its cost
// under the induced alignment in *dpCost, and the number of bases by which each member's start moves in
// shift[]; or 0 if no column is kept. If some template columns were not kept, or some columns kept that so
// many members delete that deleting them could be worth it, *e is a trial consensus with the first added and
// the second left out, of length *eLen, with its shifts in eShift[]; else *e is 0.
static char *consUpdate (ConsJob *cj, int cost[4][4], int *len, I64 *dpCost, int *shift,
			 char **e, int *eLen, int *eShift)
{
  const int go = CONS_GAP_OPEN, ge = CONS_GAP_EXTEND ;
  int L = cj->consLen, N = cj->nMem ;
  Cols cols = { N, 0, 0, 0, 0, 0 } ;
  int *pending = new0 (N, int) ; // each member's bases since the last column, not in a column
  char *base = new (N, char) ;
  int *ins = new (N, int), *rank = new (N, int), maxTemplate = 0 ;
  char *op = 0 ; int maxOp = 0 ;
#define WORTH(nBase) ((I64)(nBase) * go > (I64)(N - (nBase)) * ge) // a column can only be worth keeping if so
  for (int j = 0 ; j < L ; ++j)
    { int nBase = 0 ;
      for (int a = 0 ; a < N ; ++a) { base[a] = cj->site[(size_t)a*L + j] ; if (base[a] < 4) ++nBase ; }
      if (WORTH (nBase)) colAdd (&cols, base, pending, false) ;
      else for (int a = 0 ; a < N ; ++a) if (base[a] < 4) ++pending[a] ;
      // the bases inserted after site j
      int nIns = 0 ;
      for (int a = 0 ; a < N ; ++a) if (cj->insLen[(size_t)a*L + j]) ins[nIns++] = a ;
      if (!WORTH (nIns)) // no column of them can be worth keeping
	{ for (int a = 0 ; a < N ; ++a) pending[a] += cj->insLen[(size_t)a*L + j] ; continue ; }
      sortJob = cj ; sortSite = j ; // the template is the most frequent, of those the nearest the median length
      qsort (ins, nIns, sizeof(int), insCompare) ;
      int medLen = cj->insLen[(size_t)ins[nIns/2]*L + j], tBest = -1, nBest = 0, dBest = 0 ;
      for (int r = 0 ; r < nIns ; )
	{ int q = r + 1 ;
	  while (q < nIns && !insCompare (&ins[r], &ins[q])) ++q ;
	  int d = abs (cj->insLen[(size_t)ins[r]*L + j] - medLen) ;
	  if (q - r > nBest || (q - r == nBest && d < dBest)) { tBest = ins[r] ; nBest = q - r ; dBest = d ; }
	  r = q ;
	}
      int tLen = cj->insLen[(size_t)tBest*L + j] ;
      char *tSeq = cj->mBuf[tBest] + cj->insOff[(size_t)tBest*L + j] ;
      if (tLen > maxTemplate) maxTemplate = tLen ;
      // each inserting member's base, or 4, at each template position, and its bases before it not aligned
      char *tBase = new ((size_t)nIns * tLen, char) ; int *tExtra = new ((size_t)nIns * (tLen+1), int) ;
      int *nAt = new0 (tLen, int) ;
      for (int r = 0 ; r < nIns ; ++r)
	{ int a = ins[r], n = cj->insLen[(size_t)a*L + j], nOp, t = 0, e = 0 ;
	  char *s = cj->mBuf[a] + cj->insOff[(size_t)a*L + j] ;
	  rank[a] = r ;
	  if (n + tLen > maxOp) { if (op) newFree (op, maxOp, char) ; maxOp = n + tLen ; op = new (maxOp, char) ; }
	  alignTrace (s, n, tSeq, tLen, cj->sp, op, &nOp) ;
	  for (int k = 0, x = 0 ; k < nOp ; ++k)
	    if (op[k] == 'A') { ++e ; ++x ; }
	    else
	      { tBase[(size_t)r*tLen + t] = (op[k] == 'M') ? s[x++] : 4 ;
		if (op[k] == 'M') ++nAt[t] ;
		tExtra[(size_t)r*(tLen+1) + t++] = e ; e = 0 ;
	      }
	  tExtra[(size_t)r*(tLen+1) + tLen] = e ;
	}
      for (int a = 0 ; a < N ; ++a) if (!cj->insLen[(size_t)a*L + j]) rank[a] = -1 ;
      for (int t = 0 ; t < tLen ; ++t)
	{ for (int a = 0 ; a < N ; ++a)
	    if (rank[a] < 0) base[a] = 4 ;
	    else { pending[a] += tExtra[(size_t)rank[a]*(tLen+1) + t] ; base[a] = tBase[(size_t)rank[a]*tLen + t] ; }
	  if (WORTH (nAt[t])) colAdd (&cols, base, pending, true) ;
	  else for (int a = 0 ; a < N ; ++a) if (base[a] < 4) ++pending[a] ;
	}
      for (int a = 0 ; a < N ; ++a) if (rank[a] >= 0) pending[a] += tExtra[(size_t)rank[a]*(tLen+1) + tLen] ;
      newFree (tBase, (size_t)nIns * tLen, char) ; newFree (tExtra, (size_t)nIns * (tLen+1), int) ;
      newFree (nAt, tLen, int) ;
    }
#undef WORTH
  int C = cols.n, W = CONS_WINDOW + maxTemplate ;
  // the best base for each column, and its cost
  char *cBase = new (C+1, char) ; I64 *cCost = new (C+1, I64) ;
  char *isGappy = new (C+1, char) ; // so many members delete it that deleting it could be worth it
  for (int c = 0 ; c < C ; ++c)
    { int n[5] = {0,0,0,0,0} ;
      for (int a = 0 ; a < N ; ++a) ++n[(int)cols.base[(size_t)c*N + a]] ;
      isGappy[c] = (I64)n[4] * go > (I64)(N - n[4]) * ge ;
      cCost[c] = (I64)1 << 62 ;
      for (int b = 0 ; b < 4 ; ++b)
	{ I64 x = 0 ; for (int y = 0 ; y < 4 ; ++y) x += (I64)n[y] * cost[b][y] ;
	  if (x < cCost[c]) { cCost[c] = x ; cBase[c] = b ; }
	}
    }
  cCost[C] = 0 ;
  // S[c+1] the least cost with column c kept, the last kept before it back[c+1]; S[0] the start, S[C+1] the end
  I64 *S = new (C+2, I64) ; int *back = new (C+2, int), *cnt = new (N, int) ;
  S[0] = 0 ;
  for (int c = 0 ; c <= C ; ++c)
    { const char *bc = cols.base + (size_t)c*N ;
      const int *ec = (c < C) ? cols.extra + (size_t)c*N : pending ;
      I64 insTot = 0 ;
      for (int a = 0 ; a < N ; ++a) { cnt[a] = ec[a] ; insTot += insCost (cnt[a]) ; }
      S[c+1] = (I64)1 << 62 ; back[c+1] = -1 ;
      for (int i = c-1 ; i >= -1 && i >= c - W ; --i) // i the previous column kept, -1 for none
	{ if (i < c-1) // column i+1 is no longer kept: its bases, and those before it, are inserted
	    { const char *bi = cols.base + (size_t)(i+1)*N ; const int *ei = cols.extra + (size_t)(i+1)*N ;
	      for (int a = 0 ; a < N ; ++a)
		{ int add = ei[a] + (bi[a] < 4) ;
		  if (add) { insTot += cnt[a] ? (I64)add * ge : insCost (add) ; cnt[a] += add ; }
		}
	    }
	  if (S[i+1] >= ((I64)1 << 62)) continue ;
	  I64 x = S[i+1] + insTot + cCost[c] ;
	  if (c < C) // the members deleting column c
	    { const char *bi = (i >= 0) ? cols.base + (size_t)i*N : 0 ;
	      for (int a = 0 ; a < N ; ++a)
		if (bc[a] == 4) x += (bi && bi[a] == 4 && !cnt[a]) ? ge : go ;
	    }
	  if (x < S[c+1]) { S[c+1] = x ; back[c+1] = i ; }
	}
    }
  *dpCost = S[C+1] ;
  // the columns kept, traced back from the end
  char *isKept = new0 (C+1, char), *isTrial = new0 (C+1, char) ;
  int n = 0, nE = 0, first = -1, firstE = -1 ;
  bool isDiff = false ;
  for (int c = back[C+1] ; c >= 0 ; c = back[c+1]) isKept[c] = 1 ;
  for (int c = 0 ; c < C ; ++c) // the trial adds template columns not kept, and leaves out gappy ones kept
    { isTrial[c] = isKept[c] ? !isGappy[c] : cols.isTemplate[c] ;
      if (isTrial[c] != isKept[c]) isDiff = true ;
      if (isKept[c]) { ++n ; if (first < 0) first = c ; }
      if (isTrial[c]) { ++nE ; if (firstE < 0) firstE = c ; }
    }
  char *cons = 0 ; *e = 0 ; *eLen = 0 ;
  if (n)
    { cons = new (n, char) ;
      for (int c = 0, k = 0 ; c < C ; ++c) if (isKept[c]) cons[k++] = cBase[c] ;
      colShift (cj, &cols, first, shift) ;
    }
  if (isDiff && nE)
    { *e = new (nE, char) ; *eLen = nE ;
      for (int c = 0, k = 0 ; c < C ; ++c) if (isTrial[c]) (*e)[k++] = cBase[c] ;
      colShift (cj, &cols, firstE, eShift) ;
    }
  newFree (isKept, C+1, char) ; newFree (isTrial, C+1, char) ; newFree (isGappy, C+1, char) ;
  *len = n ;
  newFree (S, C+2, I64) ; newFree (back, C+2, int) ; newFree (cnt, N, int) ;
  newFree (cBase, C+1, char) ; newFree (cCost, C+1, I64) ;
  if (cols.max)
    { newFree (cols.base, (size_t)cols.max * N, char) ; newFree (cols.extra, (size_t)cols.max * N, int) ;
      newFree (cols.isTemplate, cols.max, char) ;
    }
  newFree (pending, N, int) ; newFree (base, N, char) ; newFree (ins, N, int) ; newFree (rank, N, int) ;
  if (op) newFree (op, maxOp, char) ;
  return cons ;
}

// The orientation and start of each member against a consensus, by single-cycle alignment with the member on
// the columns, for members not already aligned to it.
typedef struct { Array aSeq ; ScoreParams *sp ; Seq *cons ; int *mem, nMem, *orient, *start, next ; pthread_mutex_t lock ; } StartJob ;
static void *startThread (void *arg)
{
  StartJob *sj = (StartJob*) arg ;
  while (true)
    { pthread_mutex_lock (&sj->lock) ; int a = sj->next++ ; pthread_mutex_unlock (&sj->lock) ;
      if (a >= sj->nMem) break ;
      int i = sj->mem[a] ;
      Seq *m = arrp(sj->aSeq,i,Seq), mRC = *m ; mRC.seq = m->rSeq ;
      int s1 = 0, s2 = 0 ;
      int c1 = cyclicCostRS (m, sj->cons, sj->sp, NO_THRESHOLD - 1, &s1) ;
      int c2 = cyclicCostRS (&mRC, sj->cons, sj->sp, NO_THRESHOLD - 1, &s2) ;
      if (c1 <= c2) { sj->orient[i] = 0 ; sj->start[i] = s1 ; } else { sj->orient[i] = 1 ; sj->start[i] = s2 ; }
    }
  return 0 ;
}
static void consensusStarts (Array aSeq, ScoreParams *sp, int nThread, Seq *cons, int *mem, int nMem, int *orient, int *start)
{
  StartJob sj = { aSeq, sp, cons, mem, nMem, orient, start, 0 } ;
  pthread_mutex_init (&sj.lock, 0) ;
  runThreads (startThread, &sj, nThread) ;
  pthread_mutex_destroy (&sj.lock) ;
}

// Builds the consensus of the members mem[0..nMem-1], starting from cons0, and returns it (length *consLen),
// setting memCost[a], the cost of each member to it; orient[] and start[] are used, and start[] left as they
// are against the consensus returned. Each round aligns the members to a consensus and builds the next from
// that alignment, until the members' summed cost no longer falls. Equally good alignments can scatter a base
// that most members insert over several sites, so that it is in too few at any one to be kept; aligned to a
// consensus that has it, they agree; and likewise for a base that most delete. So when the next consensus
// leaves out some template columns, or keeps columns with many deletions, a round first aligns the members
// to a trial consensus with those added or left out, and the next is built from that alignment.
static char *buildConsensus (Array aSeq, ScoreParams *sp, int nThread, int *mem, int nMem, int *orient, int *start,
			     const char *cons0, int len0, int *consLen, int *memCost, int *nIter)
{
  int cost[4][4] ; costTable (sp, cost) ;
  ConsJob cj = { aSeq, sp, mem, nMem, orient, start, 0, 0, new (nMem, int), new0 (nMem, char*), new (nMem, int) } ;
  cj.nThread = nThread ;
  char *x = new (len0, char) ; int xLen = len0 ; // the consensus to align to
  memcpy (x, cons0, len0) ;
  char *best = 0 ; int bestLen = 0 ; I64 bestSum = (I64)1 << 62 ;
  int *bestStart = new (nMem, int), *shift = new (nMem, int), *eShift = new (nMem, int) ;
  bool isTrial = false ; // x is a trial consensus
  bool isConverged = false ; // set on every way out of the loop but running out of rounds
  *nIter = 0 ;
  while (*nIter < MAX_ROUND)
    { int L = xLen ;
      cj.cons = x ; cj.consLen = L ;
      cj.site = new ((size_t)nMem * L, char) ;
      cj.insOff = new ((size_t)nMem * L, int) ; cj.insLen = new ((size_t)nMem * L, int) ;
      I64 sum = consAlign (&cj) ;
      ++*nIter ;
      bool isBetter = sum < bestSum ;
      if (isBetter)
	{ if (best) newFree (best, bestLen, char) ;
	  best = x ; bestLen = L ; bestSum = sum ;
	  memcpy (memCost, cj.memCost, nMem * sizeof(int)) ;
	  for (int a = 0 ; a < nMem ; ++a) bestStart[a] = start[mem[a]] ;
	}
      char *next = 0, *e = 0 ; int n = 0, eLen = 0 ; I64 dpCost = 0 ;
      if (isBetter || isTrial)
	{ next = consUpdate (&cj, cost, &n, &dpCost, shift, &e, &eLen, eShift) ;
	  if (dpCost > sum) fprintf (stderr, "  consensus: induced cost %lld above aligned cost %lld\n", dpCost, sum) ;
	}
      for (int a = 0 ; a < nMem ; ++a) newFree (cj.mBuf[a], arrp(aSeq,mem[a],Seq)->len, char) ;
      newFree (cj.site, (size_t)nMem * L, char) ;
      newFree (cj.insOff, (size_t)nMem * L, int) ; newFree (cj.insLen, (size_t)nMem * L, int) ;
      if (x != best) newFree (x, L, char) ;
      x = 0 ;
      if (next && e && !isTrial) // align to the trial consensus first
	{ newFree (next, n, char) ; next = e ; n = eLen ;
	  memcpy (shift, eShift, nMem * sizeof(int)) ;
	  isTrial = true ;
	}
      else
	{ if (e) newFree (e, eLen, char) ;
	  isTrial = false ;
	}
      if (!next) { isConverged = true ; break ; } // no better, or nothing kept: keep the best
      for (int a = 0 ; a < nMem ; ++a)
	{ int i = mem[a], len = arrp(aSeq,i,Seq)->len ;
	  start[i] = (start[i] + shift[a]) % len ;
	}
      x = next ; xLen = n ;
    }
  if (!isConverged)
    fprintf (stderr, "  consensus of %d members still improving after %d rounds: kept the best, %d bp\n", nMem, MAX_ROUND, bestLen) ;
  if (x && x != best) newFree (x, xLen, char) ;
  for (int a = 0 ; a < nMem ; ++a) start[mem[a]] = bestStart[a] ;
  newFree (cj.memCost, nMem, int) ; newFree (cj.mBuf, nMem, char*) ; newFree (cj.lead, nMem, int) ;
  newFree (bestStart, nMem, int) ; newFree (shift, nMem, int) ; newFree (eShift, nMem, int) ;
  *consLen = bestLen ;
  return best ;
}

// The representative of each cluster is the member with the lowest total score to all the members,
// among those at most 1.1 times as long as the shortest member, the candidates. (Taking the lowest
// overall, and only if that is too long the lowest among the candidates, gives the same choice.) So
// only the candidates need scoring against all the members. This chooses rep[k] for each cluster k
// with isDo[k] (all if isDo is 0), and sets minLen[k] and, for its members, repScore[i], the score of
// i to rep[k]. With -allPairs, scoreij has the scores of all pairs, exact if isExact, else exact only
// within the threshold.
static void chooseRepresentatives (Array aSeq, ScoreParams *sp, int nThread, int *cluster, int nCluster,
				   bool *isDo, int *scoreij, bool isExact, double threshFac,
				   int *minLen, int *rep, int *repScore)
{
  int nSeq = arrayMax(aSeq) ;
  for (int k = 0 ; k <= nCluster ; ++k) if (!isDo || isDo[k]) { minLen[k] = 1 << 30 ; rep[k] = -1 ; }
  for (int i = 0 ; i < nSeq ; ++i)
    if (cluster[i] && (!isDo || isDo[cluster[i]]) && arrp(aSeq,i,Seq)->len < minLen[cluster[i]])
      minLen[cluster[i]] = arrp(aSeq,i,Seq)->len ;
  bool *isCand = new0 (nSeq, bool) ;
  Array *member = new0 (nCluster+1, Array) ; // the members of each cluster, in input order
  for (int i = 0 ; i < nSeq ; ++i)
    if (cluster[i] && (!isDo || isDo[cluster[i]]))
      { if (arrp(aSeq,i,Seq)->len <= 1.1*minLen[cluster[i]]) isCand[i] = true ;
	if (!member[cluster[i]]) member[cluster[i]] = arrayCreate (8, int) ;
	array(member[cluster[i]], arrayMax(member[cluster[i]]), int) = i ;
      }
  Array aPair = arrayCreate (1024, Pair) ;
  for (int k = 1 ; k <= nCluster ; ++k)
    if (member[k])
      for (int a = 0 ; a < arrayMax(member[k]) ; ++a)
	for (int b = a+1 ; b < arrayMax(member[k]) ; ++b)
	  { int i = arr(member[k],a,int), j = arr(member[k],b,int) ;
	    if (!isCand[i] && !isCand[j]) continue ;
	    Pair *p = addPair (aPair, i, j, NO_THRESHOLD) ;
	    if (scoreij)
	      { int score = scoreij[(size_t)p->i*nSeq+p->j] ;
		if (isExact || score <= pairThreshold (threshFac, arrp(aSeq,i,Seq), arrp(aSeq,j,Seq)))
		  p->score = score ; // else it may be a bound, so it is rescored
	      }
	  }
  scorePairs (aSeq, sp, aPair, nThread) ; // the pairs not yet scored exactly
  int *sumScore = new0 (nSeq, int) ;
  for (I64 k = 0 ; k < arrayMax(aPair) ; ++k)
    { Pair *p = arrp(aPair,k,Pair) ;
      if (isCand[p->i]) sumScore[p->i] += p->score ;
      if (isCand[p->j]) sumScore[p->j] += p->score ;
    }
  for (int k = 1 ; k <= nCluster ; ++k)
    if (member[k])
      for (int a = 0 ; a < arrayMax(member[k]) ; ++a)
	{ int i = arr(member[k],a,int) ;
	  if (isCand[i] && (rep[k] < 0 || sumScore[i] < sumScore[rep[k]])) rep[k] = i ;
	}
  for (I64 k = 0 ; k < arrayMax(aPair) ; ++k)
    { Pair *p = arrp(aPair,k,Pair) ;
      if (rep[cluster[p->i]] == p->i) repScore[p->j] = p->score ;
      else if (rep[cluster[p->j]] == p->j) repScore[p->i] = p->score ;
    }
  for (int k = 1 ; k <= nCluster ; ++k)
    if (member[k]) { repScore[rep[k]] = 0 ; arrayDestroy (member[k]) ; }
  fprintf (stderr, "choosing representatives: %lld pairs scored\t", (long long)arrayMax(aPair)) ; timeUpdate (stderr) ;
  newFree (member, nCluster+1, Array) ; newFree (isCand, nSeq, bool) ; newFree (sumScore, nSeq, int) ;
  arrayDestroy (aPair) ;
}

// Single linkage of the clusters over all pairs of their representatives, in cluster order, keeping the
// lower cluster number, so that e.g. subfamilies of a satellite are joined. Pairs are scored as satscan
// would, more sensitively than by satmatch's costs: a single-cycle alignment, from any rotation of the
// longer representative but with no multiple copies of the shorter, with the stricter of the two schemes
// safe for their compositions, and are linked if the score is above minScore. Satscan's gaps are cheap, so
// that a unit of two or three copies would score well against one copy; to keep clusters to a single copy,
// a pair whose lengths differ by more than LINK_MAX_DIFF of the longer is not linked. Nor is a pair whose
// lengths alone show it cannot score above minScore, satCyclicBound(); neither is aligned. Representatives
// safe for no scheme are not linked. Sets isMerged[k] for
// each cluster k that others are merged into, and returns the number of merges. The representative of cluster k
// is rep[k] in aRepSeq, and cluster[] holds the clusters of the nSeq sequences.
#define LINK_MAX_DIFF 0.2

static int linkRepresentatives (Array aRepSeq, int nSeq, ScoreParams *sp, int minScore, int nThread,
				int *cluster, int nCluster, int *rep, bool *isMerged)
{
  Array aK = arrayCreate (nCluster, int) ; // the clusters with members
  bool *isUsed = new0 (nCluster+1, bool) ;
  for (int i = 0 ; i < nSeq ; ++i) if (cluster[i]) isUsed[cluster[i]] = true ;
  for (int k = 1 ; k <= nCluster ; ++k) if (isUsed[k]) array(aK, arrayMax(aK), int) = k ;
  int nK = arrayMax(aK) ;
  Array aPair = arrayCreate (1024, Pair) ;
  int nBound = 0 ;
  long long aligned0 = satCyclicAligned, undecided0 = satCyclicUndecided, resolved0 = satCyclicResolved ;
  long long early0 = satCyclicEarly, upper0 = satCyclicUpper, lower0 = satCyclicLower ;
  for (int a = 0 ; a < nK ; ++a)
    for (int b = a+1 ; b < nK ; ++b)
      { int i = rep[arr(aK,a,int)], j = rep[arr(aK,b,int)] ;
	int li = arrp(aRepSeq,i,Seq)->level, lj = arrp(aRepSeq,j,Seq)->level ;
	Pair *p = addPair (aPair, i, j, minScore) ;
	int leni = arrp(aRepSeq,i,Seq)->len, lenj = arrp(aRepSeq,j,Seq)->len ;
	if (li == MAX_SCHEME || lj == MAX_SCHEME) p->score = minScore ; // not linked, and not aligned
	else if (abs (leni - lenj) > LINK_MAX_DIFF * (leni > lenj ? leni : lenj))
	  { p->score = minScore ; ++nBound ; } // lengths too different: not linked, and not aligned
	else
	  { int level = li > lj ? li : lj ;
	    int bound = satCyclicBound (arrp(aRepSeq,i,Seq)->len, arrp(aRepSeq,j,Seq)->len, &satScheme[level]) ;
	    if (bound <= minScore) { p->score = bound ; ++nBound ; } // can't link: not aligned
	    else p->level = level ;
	  }
      }
  scorePairs (aRepSeq, sp, aPair, nThread) ;
  int *map = new (nCluster+1, int) ; // the cluster each cluster is merged into
  for (int k = 0 ; k <= nCluster ; ++k) map[k] = k ;
  int nMerge = 0 ;
  Pair *p = arrp(aPair,0,Pair) ;
  for (int a = 0 ; a < nK ; ++a)
    for (int b = a+1 ; b < nK ; ++b, ++p)
      { int ka = arr(aK,a,int), kb = arr(aK,b,int) ;
	if (p->score > minScore && map[ka] != map[kb])
	  { int to = min (map[ka], map[kb]), from = map[ka] + map[kb] - to ;
	    printf ("  merge cluster %d to %d via representatives %d (%d) and %d (%d) score %d scheme %c minScore %d\n",
		    from, to, rep[ka], arrp(aRepSeq,rep[ka],Seq)->len, rep[kb], arrp(aRepSeq,rep[kb],Seq)->len,
		    p->score, satSchemeChar[p->level], minScore) ;
	    for (int k = 1 ; k <= nCluster ; ++k) if (map[k] == from) map[k] = to ;
	    isMerged[to] = true ; isMerged[from] = false ; // from may have been merged into earlier, and is now empty
	    ++nMerge ;
	  }
      }
  for (int i = 0 ; i < nSeq ; ++i) cluster[i] = map[cluster[i]] ;
  fprintf (stderr, "linking representatives: %d merges, %d clusters; %d pairs rejected by length, %lld alignments: rejected early %lld, by upper bound %lld, accepted by lower bound %lld, undecided %lld of which %lld linked by rotated alignment\t",
	   nMerge, nK - nMerge, nBound, satCyclicAligned - aligned0, satCyclicEarly - early0, satCyclicUpper - upper0, satCyclicLower - lower0,
	   satCyclicUndecided - undecided0, satCyclicResolved - resolved0) ;
  timeUpdate (stderr) ;
  newFree (map, nCluster+1, int) ; newFree (isUsed, nCluster+1, bool) ;
  arrayDestroy (aPair) ; arrayDestroy (aK) ;
  return nMerge ;
}

// The number of copies of the unit in the array a sequence came from, as int(array length / unit length),
// with the array read from a tancons name, cons<unit>#<seq>:<start>-<end>#<count>#<identity>; else 0.
static int arrayCopies (Seq *s)
{
  char *a = strchr (s->name, '#') ;
  if (!a || strncmp (s->name, "cons", 4)) return 0 ;
  int unit = atoi (s->name + 4) ;
  char *b = strchr (a+1, '#') ;
  if (!b || unit <= 0) return 0 ;
  char *c = b ; while (c > a && *c != ':') --c ; // the last ':' before the second '#', as seq may contain ':'
  long long start, end ;
  if (*c != ':' || sscanf (c+1, "%lld-%lld", &start, &end) != 2 || end <= start) return 0 ;
  return (end - start) / unit ;
}

static int intDecreasing (const void *a, const void *b)
{ int x = *(const int*)a, y = *(const int*)b ; return x > y ? -1 : x < y ; }

// the N50 of the array copy numbers of the members of a cluster: the copy number at which the members
// taken from the most copies down first include half of all their copies
static int n50Copies (Array aSeq, Array members)
{
  int n = arrayMax(members), *c = new (n, int) ;
  long long total = 0, sum = 0 ;
  for (int a = 0 ; a < n ; ++a) total += (c[a] = arrayCopies (arrp(aSeq, arr(members,a,int), Seq))) ;
  qsort (c, n, sizeof(int), intDecreasing) ;
  int x = 0 ;
  for (int a = 0 ; a < n && 2*sum < total ; ++a) { sum += c[a] ; x = c[a] ; }
  newFree (c, n, int) ;
  return x ;
}

void seqArrayDestroy (Array a)
{
  for (int i = 0 ; i < arrayMax(a) ; ++i)
    { Seq *s = arrp(a,i,Seq) ;
      newFree (s->seq, s->len, char) ;
      if (s->rSeq) newFree (s->rSeq, s->len, char) ;
      newFree (s->name, strlen(s->name)+1, char) ;
    }
  arrayDestroy (a) ;
}

int main (int argc, char *argv[])
{
  timeUpdate (0) ;
  storeCommandLine (argc, argv) ;
  --argc ; ++argv ;

  static char *usage = "Usage: satmatch [options]* <seqfile>\n"
    "  Clusters candidate repeat unit sequences by alignment, in both orientations, of each sequence\n"
    "  against the shorter one of the pair as a circle, which can wrap round any number of times, and\n"
    "  picks a representative for each cluster. By default sequences are taken from the shortest, and\n"
    "  each joins the cluster of the representative so far that it matches best, or starts a new one;\n"
    "  then clusters whose representatives score above -minScore against each other, aligned globally with\n"
    "  satscan's scoring, are merged by single linkage, if their lengths differ by at most 20%.\n"
    "  Options:\n"
    "    -fa <file_name>         write the representative of each cluster to this fasta file\n"
    "    -1 <file_name>          write the representative of each cluster of more than one sequence to\n"
    "                            this binary ONEcode .1lib file, with type (Y) Satellite\n"
    "    -sf <file_name>         write the score of each pair of sequences to this tab-separated file,\n"
    "                            only with -allPairs\n"
    "    -ti <n>                 transition penalty [1]\n"
    "    -tv <n>                 transversion penalty [2]\n"
    "    -gap <n>                gap penalty per position [3]\n"
    "    -minlen <n>             only use sequences at least this long [0]\n"
    "    -random <n> <len>       use n random sequences of length len instead of <seqfile>\n"
    "    -allPairs               cluster by single linkage over all pairs of sequences\n"
    "    -minScore <n>           link representatives whose satscan score is above this [0]\n"
    "    -T <n>                  number of threads [8]\n" ;
  if (!argc) { fprintf (stderr, "%s", usage) ; exit(1) ; }

  FILE *scoreFile = 0, *fastaFile = 0 ;
  char *libFileName = 0, *seqFileName = 0 ;
  ScoreParams scoreParams = {1,2,3} ;
  int nRandom = 0, lenRandom = 0 ;
  int minSeqLen = 0 ;
  int nThread = 8 ;
  int minScore = 0 ;
  bool isAllPairs = false ;

  /* Process command line options */
  while (argc > 1 && **argv == '-')
    { if (!strcmp (*argv, "-sf") && argc > 1)
        { if (!(scoreFile = fopen (*++argv, "w")))
            { fprintf (stderr, "failed to open output file %s\n", *argv) ;
              exit (1) ;
            }
          argc-- ;
        }
      else if (!strcmp (*argv, "-ti") && argc > 1)
        { scoreParams.transition = atoi (*++argv) ;
          if (scoreParams.transition <= 0) die ("bad transition score %s\n%s", *argv, usage) ;
          argc-- ;
        }
      else if (!strcmp (*argv, "-tv") && argc > 1)
        { scoreParams.transversion = atoi (*++argv) ;
          if (scoreParams.transversion <= 0) die ("bad transversion score %s\n%s", *argv, usage) ;
          argc-- ;
        }
      else if (!strcmp (*argv, "-gap") && argc > 1)
        { scoreParams.gap = atoi (*++argv) ;
          if (scoreParams.gap <= 0) die ("bad gap score %s\n%s", *argv, usage) ;
          argc-- ;
        }
      else if (!strcmp (*argv, "-minlen") && argc > 1)
        { minSeqLen = atoi (*++argv) ;
          if (minSeqLen < 0) die ("bad minlen %s - must be non-negative\n%s", *argv, usage) ;
          argc-- ;
        }
      else if (!strcmp (*argv, "-minScore") && argc > 1)
        { minScore = atoi (*++argv) ; argc-- ; }
      else if (!strcmp (*argv, "-allPairs"))
	isAllPairs = true ;
      else if (!strcmp (*argv, "-T") && argc > 1)
        { nThread = atoi (*++argv) ;
          if (nThread < 1) die ("bad number of threads %s - must be at least 1\n%s", *argv, usage) ;
          argc-- ;
        }
      else if (!strcmp(*argv, "-random") && argc > 2)
	{ nRandom = atoi (*++argv) ;
	  lenRandom = atoi (*++argv) ;
	  argc -= 2 ;
	}
      else if (!strcmp (*argv, "-1") && argc > 2)
	{ libFileName = *++argv ; argc-- ; }
      else if (!strcmp (*argv, "-fa") && argc > 2)
	{ fastaFile = fopen (*++argv, "w") ;
	  if (!fastaFile) die ("failed to open fasta file %s to write", *--argv) ;
	  argc-- ;
	}
      else die ("unknown option: %s\n%s", *argv, usage) ;
      argc-- ; argv++ ;
    }
  
  if (!(argc == 1 || (nRandom > 0 && argc == 0))) die (usage) ;
  if (scoreFile && !isAllPairs) die ("-sf needs -allPairs\n%s", usage) ;
   
  Array aSeq ; 
  int totSeq = 0, nShort = 0 ;
  if (nRandom > 0)
    { aSeq = randomSeqs (nRandom, lenRandom) ;
      totSeq = nRandom * lenRandom ;
    }
  else
    { seqFileName = *argv ;
      SeqIO *sio = seqIOopenRead (*argv, dna2index4Conv, "r") ;
      if (!sio) die ("failed to open sequence file %s", *argv) ;
      aSeq = arrayCreate (256, Seq) ;
      while (seqIOread (sio))
	{ if (sio->seqLen < minSeqLen) { ++nShort ; continue ; }
	  Seq *s = arrayp (aSeq, arrayMax(aSeq), Seq) ;
	  s->len = sio->seqLen ;
	  s->name = strdup (sqioId(sio)) ;
	  s->seq = new (s->len, char) ; memcpy (s->seq, sqioSeq(sio), s->len) ;
	  s->rSeq = seqRevComp (s->seq, s->len) ;
	  s->level = satSchemeLevel (s->seq, s->len) ;
	  totSeq += s->len ;
	}
      seqIOclose (sio) ;
    }
  fprintf (stderr, "%d sequences, total length %d", (int)arrayMax(aSeq), totSeq) ;
  if (nShort) fprintf (stderr, ", after skipping %d shorter than %d", nShort, minSeqLen) ;
  fputc ('\n', stderr) ;
  int nSeq = arrayMax(aSeq) ;

  // estimate significance threshold
  double threshFac ;
  { static int NSEQ = 40, LEN = 100 ;
    Array a = randomSeqs (NSEQ, LEN) ;
    int sum = 0 ;
    for (int i = 0 ; i < NSEQ ; ++i)
      for (int j = i+1 ; j < NSEQ ; ++j)
	sum += needlemanWunsch (arrp(a,i,Seq), arrp(a,j,Seq), &scoreParams, NO_THRESHOLD, 0) ;
    seqArrayDestroy (a) ;
    threshFac = 0.75 * 0.01 * sum * 2.0 / (NSEQ*(NSEQ-1)) ; // a hack, but seems good
    fprintf (stderr, "threshold %.3f\n", threshFac) ;
  }
  
  int *cluster = new0 (nSeq, int) ; // 1-based cluster number of each sequence
  int nCluster = 0 ;
  int *scoreij = 0 ;	  // with -allPairs, the scores of all pairs i < j
  if (scoreFile) fprintf (scoreFile, "#seq1\tlen1\tseq2\tlen2\tscore\torientation\toffset\n") ;
  if (isAllPairs)
    { // score all the pairs, in parallel
      scoreij = new0 ((size_t)nSeq*nSeq, int) ;
      PairJob pj = { aSeq, &scoreParams, nSeq, scoreij, scoreFile ? new0 ((size_t)nSeq*nSeq, int) : 0,
		     scoreFile ? 0 : threshFac, 0 } ; // with -sf the scores of all pairs are wanted
      pthread_mutex_init (&pj.lock, 0) ;
      runThreads (pairThread, &pj, nThread) ;
      pthread_mutex_destroy (&pj.lock) ;
      fprintf (stderr, "scoring all pairs\t") ; timeUpdate (stderr) ;

      // now go through the pairs in order, linking them into clusters by single linkage
      for (int i = 0 ; i < nSeq ; i++)
	for (int j = i+1 ; j < nSeq ; j++)
	  { Seq *si = arrp(aSeq,i,Seq) ;
	    Seq *sj = arrp(aSeq,j,Seq) ;
	    int score = scoreij[(size_t)i*nSeq+j] ;
	    if (scoreFile)
	      { int offset = pj.offsetij[(size_t)i*nSeq+j] ;
		fprintf (scoreFile, "%s\t%d\t%s\t%d\t%d\t%c\t%d\n", si->name, si->len, sj->name, sj->len,
			 score, offset >= 0 ? '+' : '-', offset >= 0 ? offset : -offset-1) ;
	      }
	    int threshold = threshFac * (si->len < sj->len ? sj->len : si->len) - 10 ;
	    if (score <= threshold) // link it
	      { if (cluster[i] && cluster[j])
		  { if (cluster[i] != cluster[j])
		      { int from, to ; to = min (cluster[i], cluster[j]) ; from = cluster[i]+cluster[j] - to ;
			printf ("  merge mark %d to %d via %d (%d) to %d (%d) score %d thresh %d\n",
				from, to, i, si->len, j, sj->len, score, threshold) ;
			for (int k = 0 ; k < nSeq ; ++k) if (cluster[k] == from) cluster[k] = to ;
		      }
		  }
		else if (!cluster[i] && !cluster[j])
		  { cluster[i] = cluster[j] = ++nCluster ;
		    printf ("  new mark %d: %d (%d) to %d (%d) score %d thresh %d\n",
			    nCluster, i, si->len, j, sj->len, score, threshold) ;
		  }
		else if (cluster[i] && !cluster[j])
		  { cluster[j] = cluster[i] ;
		    printf ("  link mark %d: %d (%d) to %d (%d) score %d thresh %d\n",
			    cluster[i], i, si->len, j, sj->len, score, threshold) ;
		  }
		else if (!cluster[i] && cluster[j])
		  { cluster[i] = cluster[j] ;
		    printf ("  link mark %d: %d (%d) to %d (%d) score %d thresh %d\n",
			    cluster[j], j, sj->len, i, si->len, score, threshold) ;
		  }
	      }
	  }
      if (pj.offsetij) newFree (pj.offsetij, (size_t)nSeq*nSeq, int) ;
    }
  int *orient = 0, *start = 0, *founder = 0 ;
  if (!isAllPairs)
    { orient = new0 (nSeq, int) ; start = new0 (nSeq, int) ;
      nCluster = clusterGreedy (aSeq, &scoreParams, threshFac, nThread, cluster, orient, start, &founder) ;
    }

  int *minLen = new (nCluster+1, int), *rep = new (nCluster+1, int) ;
  int *repScore = new0 (nSeq, int) ; // score of each sequence to the representative of its cluster
  Array aRepSeq = arrayCreate (nCluster+1, Seq) ; // the representative of each cluster, by cluster number
  if (isAllPairs) // representatives are members
    { chooseRepresentatives (aSeq, &scoreParams, nThread, cluster, nCluster, 0, scoreij, scoreFile != 0,
			     threshFac, minLen, rep, repScore) ;
      for (int k = 1 ; k <= nCluster ; ++k) if (rep[k] >= 0) array(aRepSeq, k, Seq) = *arrp(aSeq, rep[k], Seq) ;
    }
  else // representatives are consensuses, built from the greedy clusters, which are then linked
    { Array *mem = new0 (nCluster+1, Array) ;
      for (int i = 0 ; i < nSeq ; ++i)
	if (cluster[i]) { if (!mem[cluster[i]]) mem[cluster[i]] = arrayCreate (8, int) ; array(mem[cluster[i]], arrayMax(mem[cluster[i]]), int) = i ; }
      int *memCost = new (nSeq, int), nIter, totIter = 0 ;
      for (int k = 1 ; k <= nCluster ; ++k)
	{ Seq *c = arrayp(aRepSeq, k, Seq) ;
	  int n = arrayMax(mem[k]), *m = arrp(mem[k],0,int) ;
	  // the seed is the member from the array with most copies (the founder unless another has more),
	  // in its recorded orientation and rotation, so that the other members' are still right against it
	  int s = founder[k] ;
	  for (int a = 0 ; a < n ; ++a) if (arrayCopies (arrp(aSeq,m[a],Seq)) > arrayCopies (arrp(aSeq,s,Seq))) s = m[a] ;
	  Seq *f = arrp(aSeq, s, Seq) ;
	  char *src = orient[s] ? f->rSeq : f->seq, *seed = new (f->len, char) ;
	  for (int j = 0 ; j < f->len ; ++j) seed[j] = src[(start[s] + j) % f->len] ;
	  c->seq = buildConsensus (aSeq, &scoreParams, nThread, m, n, orient, start, seed, f->len, &c->len, memCost, &nIter) ;
	  newFree (seed, f->len, char) ;
	  totIter += nIter ;
	  for (int a = 0 ; a < n ; ++a) repScore[m[a]] = memCost[a] ;
	  c->rSeq = seqRevComp (c->seq, c->len) ; c->level = satSchemeLevel (c->seq, c->len) ; c->name = "consensus" ;
	  rep[k] = k ;
	}
      fprintf (stderr, "consensus of %d greedy clusters: %d rounds of alignment\t", nCluster, totIter) ; timeUpdate (stderr) ;
      int *before = new (nSeq, int) ; memcpy (before, cluster, nSeq * sizeof(int)) ;
      bool *isMerged = new0 (nCluster+1, bool) ;
      if (linkRepresentatives (aRepSeq, nSeq, &scoreParams, minScore, nThread, cluster, nCluster, rep, isMerged))
	{ int nMerged = 0 ; totIter = 0 ;
	  for (int k = 1 ; k <= nCluster ; ++k)
	    { if (!isMerged[k]) continue ;
	      ++nMerged ;
	      int big = k ; // the largest of the greedy clusters merged into k: its consensus is the start
	      for (int q = 1 ; q <= nCluster ; ++q)
		if (mem[q] && cluster[arr(mem[q],0,int)] == k && arrayMax(mem[q]) > arrayMax(mem[big])) big = q ;
	      Array aMem = arrayCreate (64, int), aOther = arrayCreate (64, int) ;
	      for (int i = 0 ; i < nSeq ; ++i)
		if (cluster[i] == k)
		  { array(aMem, arrayMax(aMem), int) = i ;
		    if (before[i] != big) array(aOther, arrayMax(aOther), int) = i ;
		  }
	      Seq *c = arrp(aRepSeq, big, Seq) ;
	      consensusStarts (aSeq, &scoreParams, nThread, c, arrp(aOther,0,int), arrayMax(aOther), orient, start) ;
	      int n = arrayMax(aMem), *m = arrp(aMem,0,int), len ;
	      char *cons = buildConsensus (aSeq, &scoreParams, nThread, m, n, orient, start, c->seq, c->len, &len, memCost, &nIter) ;
	      totIter += nIter ;
	      for (int a = 0 ; a < n ; ++a) repScore[m[a]] = memCost[a] ;
	      for (int q = 1 ; q <= nCluster ; ++q) // free the consensuses of the clusters merged into k
		if (mem[q] && cluster[arr(mem[q],0,int)] == k)
		  { Seq *x = arrp(aRepSeq, q, Seq) ;
		    if (x->seq) { newFree (x->seq, x->len, char) ; newFree (x->rSeq, x->len, char) ; x->seq = x->rSeq = 0 ; }
		  }
	      Seq *x = arrp(aRepSeq, k, Seq) ;
	      x->seq = cons ; x->len = len ; x->rSeq = seqRevComp (cons, len) ; x->level = satSchemeLevel (cons, len) ;
	      arrayDestroy (aMem) ; arrayDestroy (aOther) ;
	    }
	  fprintf (stderr, "consensus of %d merged clusters: %d rounds of alignment\t", nMerged, totIter) ; timeUpdate (stderr) ;
	}
      for (int k = 0 ; k <= nCluster ; ++k) minLen[k] = 1 << 30 ;
      for (int i = 0 ; i < nSeq ; ++i)
	if (cluster[i] && arrp(aSeq,i,Seq)->len < minLen[cluster[i]]) minLen[cluster[i]] = arrp(aSeq,i,Seq)->len ;
      for (int k = 1 ; k <= nCluster ; ++k) if (mem[k]) arrayDestroy (mem[k]) ;
      newFree (mem, nCluster+1, Array) ; newFree (memCost, nSeq, int) ; newFree (before, nSeq, int) ;
      newFree (isMerged, nCluster+1, bool) ; newFree (founder, nCluster+1, int) ;
      newFree (orient, nSeq, int) ; newFree (start, nSeq, int) ;
    }
  Array *member = new0 (nCluster+1, Array) ; // the members of each cluster, in input order
  for (int i = 0 ; i < nSeq ; ++i)
    if (cluster[i])
      { if (!member[cluster[i]]) member[cluster[i]] = arrayCreate (8, int) ;
	array(member[cluster[i]], arrayMax(member[cluster[i]]), int) = i ;
      }

  int nUnsafe = 0 ; // representatives safe for no scheme, left out of -fa and -1
  OneFile *ofLib = 0 ;
  OneSchema *schema = 0 ;
  char *libSeq = 0 ; int libSeqMax = 0 ;
  if (libFileName)
    { schema = oneSchemaCreateFromText (repeatSchemaText) ;
      if (!(ofLib = oneFileOpenWriteNew (libFileName, schema, "lib", true, 1)))
	die ("failed to open .1lib file %s to write", libFileName) ;
      oneAddProvenance (ofLib, "satmatch", VERSION, getCommandLine()) ;
      if (!nRandom) oneAddReference (ofLib, seqFileName, 1) ;
    }
  for (int k = 1 ; k <= nCluster ; ++k)
    { if (!member[k]) continue ;
      Seq *s = arrp(aRepSeq, k, Seq) ;
      char id[64] ; sprintf (id, "sat-%d-%d-%d", k, s->len, n50Copies (aSeq, member[k])) ;
      bool isSafe = s->level < MAX_SCHEME ; // else satscan would wall its own arrays off, so it is dropped
      if (!isSafe) { fprintf (stderr, "%s%s", nUnsafe ? " " : "dropped as unsafe for every scheme: ", id) ; ++nUnsafe ; }
      if (ofLib && isSafe && arrayMax(member[k]) > 1)
	{ if (s->len > libSeqMax)
	    { if (libSeq) newFree (libSeq, libSeqMax, char) ;
	      libSeqMax = s->len ; libSeq = new (libSeqMax, char) ;
	    }
	  for (int i = 0 ; i < s->len ; ++i) libSeq[i] = index2char[s->seq[i]] ;
	  oneWriteLine (ofLib, 'S', s->len, libSeq) ;
	  oneWriteLine (ofLib, 'I', strlen(id), id) ;
	  oneWriteLine (ofLib, 'Y', 9, "Satellite") ;
	}
      printf ("cluster %d count %d minLen %d repLen %d name %s ", k, (int)arrayMax(member[k]), minLen[k], s->len, id) ;
      for (int i = 0 ; i < s->len ; ++i) putchar (index2char[s->seq[i]]) ;
      putchar ('\n') ;
      if (fastaFile && isSafe)
	{ fprintf (fastaFile, ">%s\n", id) ;
	  for (int i = 0 ; i < s->len ; ++i) fputc (index2char[s->seq[i]], fastaFile) ;
	  fputc ('\n', fastaFile) ;
	}
      for (int a = 0 ; a < arrayMax(member[k]) ; ++a)
	{ Seq *s = arrp(aSeq, arr(member[k],a,int), Seq) ;
	  printf ("  %s\t%d\t%d\n", s->name, s->len, repScore[arr(member[k],a,int)]) ;
	}
    }

  for (int k = 1 ; k <= nCluster ; ++k) if (member[k]) arrayDestroy (member[k]) ;
  newFree (member, nCluster+1, Array) ;
  newFree (minLen, nCluster+1, int) ; newFree (rep, nCluster+1, int) ;
  newFree (repScore, nSeq, int) ;
  if (!isAllPairs) // the consensuses are owned here; with -allPairs they are members'
    for (int k = 1 ; k <= nCluster ; ++k)
      { Seq *x = arrp(aRepSeq, k, Seq) ;
	if (x->seq) { newFree (x->seq, x->len, char) ; newFree (x->rSeq, x->len, char) ; }
      }
  arrayDestroy (aRepSeq) ;
  newFree (cluster, nSeq, int) ;
  if (scoreij) newFree (scoreij, (size_t)nSeq*nSeq, int) ;
  if (nUnsafe) fputc ('\n', stderr) ;
  if (ofLib) { oneFileClose (ofLib) ; oneSchemaDestroy (schema) ; } // close writes the footer
  if (libSeq) newFree (libSeq, libSeqMax, char) ;
  if (fastaFile) fclose (fastaFile) ;
  if (scoreFile) fclose (scoreFile) ;
  seqArrayDestroy (aSeq) ;
  timeTotal (stderr) ;
  return 0 ;
}

/* Needleman-Wunsch alternative implementation without conditional tests, for fast pipelining
   
  Fixed 1 for transition, 2 for transversion, 3 for gap

  Standard update from row z0[j=0..n-1] to z1[j=0..n-1] is
    z1[j+1] = min (z1[j]+3,z0[j]+v[j+1],z0[j+1]+3) = min (z0[j]+v[j+1], 3+min(z1[j], z0[j+1]))
  Here v[j] is the score for matching x[j] to the character for the current row. We can prebuild
  four vectors v0[], v1[], v2[], v[3] for these depending on the character.

  Alternative is to update a vector of values d1[j] = (3+diff to above)<<3 | (3+diff to left)
  NB diff to left (or above) must be in range -3..3, so (3+diff) is in range 0..6.
  Update is d1[j+1] = f(v[j+1], d1[j] & 0x38, d0[j] & 0x03) = nwMap(w[j] | d1[j]&0x38 | d0[j]|0x03)
  where w[j] = v[j+1]<<6. So we can store nwMap as a table lookup in a 256-dimension U8 table, and
  then progress with DP by updating d1[] without branching.
*/

U8 *nwMapCreate (void)
{
  U8 *map = new (256, U8) ;

  return map ;
}


/***************************** end of file ******************************/
