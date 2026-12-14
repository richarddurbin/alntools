/*  File: align.h
 *  Author: Gene Myers (gene.myers@gmail.com)
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Gene Myers, 2013-2026
 *-------------------------------------------------------------------
 * Description: near-exact copy of https://github.com/thegenemyers/FASTGA/align.h
 *   with Gene's gene_core.h interface replaced by Richard's utils.h
 *   Names in the public interface (those in align.h) have been changed to Richard's standard:
 *   no underscores, types starting with upper case and functions with lower case, e.g.
 *   Work_Data -> WorkData, Compute_Trace_PTS -> computeTracePTS.  Private names in align.c
 *   are as in Gene's original.
 * Exported functions:
 *   types WorkData, AlignSpec, Path, Alignment, Overlap
 *   newWorkData, freeWorkData, newAlignSpec, freeAlignSpec, traceSpacing, averageCorrelation,
 *   baseFrequencies, overlapIfPossible, localAlignment, findExtension, wrapAroundAlignment,
 *   computeTracePTS, computeTraceMID, computeTraceIRR, computeAlignment, gapImprover,
 *   alignmentCartoon, printAlignment, printReference, transmitAlignment, flipAlignment,
 *   complementSeq, readOverlap, readTrace, writeOverlap, printOverlap, compressTraceTo8,
 *   decompressTraceTo16, checkTracePoints
 * HISTORY:
 * Last edited: Dec 14 09:38 2026 (claude)
 * Created: Sat Dec 12 14:55:01 2026 (rd109)
 *-------------------------------------------------------------------
 */
/*******************************************************************************************
 *
 *  Local alignment module.  Routines for finding local alignments given a seed position,
 *    representing such an l.a. with its interval and a set of pass-thru points, so that
 *    a detailed alignment can be efficiently computed on demand.
 *
 *  All routines work on a numeric representation of DNA sequences, i.e. 0 for A, 1 for C,
 *    2 for G, and 3 for T.
 *
 *  Author:  Gene Myers
 *  Date  :  July 2013
 *
 ********************************************************************************************/

#ifndef _A_MODULE

#define _A_MODULE

#include "utils.h" // RD in place of gene_core.h/

#define TRACE_XOVR 125   //  If the trace spacing is not more than this value, then can
                         //    and do compress traces pts to 8-bit unsigned ints

/*** ERROR HANDLING

     Errors are handled with die() and warn() from utils.h.  On a fatal error, e.g. trace points
       that are inconsistent with the sequences, a routine prints a message to stderr and exits,
       and memory allocation failures exit inside the utils.h allocators.  Routines that returned
       an error value in Gene's original keep their int return type for compatibility, but now
       always return 0, except for the overlap I/O routines and checkTracePoints as noted below.

***/


/*** PATH ABSTRACTION:

     Coordinates are *between* characters where 0 is the tick just before the first char,
     1 is the tick between the first and second character, and so on.  Our data structure
     is called a Path refering to its conceptualization in an edit graph.

     A local alignment is specified by the point '(abpos,bbpos)' at which its path in
     the underlying edit graph starts, and the point '(aepos,bepos)' at which it ends.
     In otherwords A[abpos+1..aepos] is aligned to B[bbpos+1..bepos] (assuming X[1] is
     the *first* character of X).

     There are 'diffs' differences in an optimal local alignment between the beginning and
     end points of the alignment (if computed by computeTrace), or nearly so (if computed
     by localAlignment).  

     Optionally, a Path can have additional information about the exact nature of the
     aligned substrings if the field 'trace' is not NULL.  Trace points to either an
     array of integers (if computed by a computeTrace routine), or an array of unsigned
     short integers (if computed by localAlignment).

     If computed by localAlignment 'trace' points at a list of 'tlen' (always even) short
     values:

            d_0, b_0, d_1, b_1, ... d_n-1, b_n-1, d_n, b_n

     to be interpreted as follows.  The alignment from (abpos,bbpos) to (aepos,bepos)
     passes through the n trace points for i in [1,n]:

            (A_i,B_i) where A_i = floor(abpos/TS)*TS + i*TS
                        and B_i = bbpos + (b_0 + b_1 + b_i-1)

     where also let A_0,B_0 = abpos,bbpos and A_(n+1),B_(n+1) = aepos,bepos.  That is, the
     interior (i.e. i != 0 and i != n+1) trace points pass through every TS'th position of
     the aread where TS is the "trace spacing" employed when finding the alignment (see
     newAlignSpec).  Typically TS is 100.  Then d_i is the number of differences in the
     portion of the alignment between (a_i,b_i) and (a_i+1,b_i+1).  These trace points allow
     the computeTrace routines to efficiently compute the exact alignment between the two
     reads by efficiently computing exact alignments between consecutive pairs of trace points.
     Moreover, the diff values give one an idea of the quality of the alignment along every
     segment of TS symbols of the aread.

     If computed by a computeTrace routine, 'trace' points at a list of 'tlen' integers
     < i1, i2, ... in > that encodes an exact alignment as follows.  A negative number j
     indicates that a dash should be placed before A[-j] and a positive number k indicates
     that a dash should be placed before B[k], where A and B are the two sequences of the
     overlap.  The indels occur in the trace in the order in which they occur along the
     alignment.  For a good example of how to "decode" a trace into an alignment, see the
     code for the routine printAlignment.

***/

typedef struct
  { void     *trace;
    int       tlen;
    int       diffs;
    int       abpos, bbpos;
    int       aepos, bepos;
  } Path;


/*** ALIGNMENT ABSTRACTION:

     An alignment is modeled by an Alignment record, which in addition to a *pointer* to a
     'path', gives pointers to the A and B sequences, their lengths, and indicates whether
     the B- or A-sequence needs to be complemented ('comp' non-zero if so).  The 'trace' pointer
     of the 'path' subrecord can be either NULL, a list of trace points, or an exact
     trace depending on what routines have been called on the record.

     One can (1) compute a trace, with computeTrace, either from scratch if 'path.trace' = NULL,
     or using the sequence of trace points in trace, (2) print an ASCII representation
     of an alignment, or (3) reverse the roles of A and B, and (4) complement a sequence
     (which is a reversible process).

     If the alignment record shows the B sequence as complemented, *** THEN IT IS THE
     RESPONSIBILITY OF THE CALLER *** to make sure that bseq points at a complement of
     the sequence before calling computeTrace or printAlignment.  complementSeq complements
     the sequence a of length n.  The operation does the complementation/reversal in place.
     Calling it a second time on a given fragment restores it to its original state.

     With the introduction of the DAMAPPER, we need to code chains of alignments between a
     pair of sequences.  The alignments of a chain are expected to be found in order either on
     a file or in memory, where the START_FLAG marks the first alignment and the NEXT_FLAG all
     subsequent alignmenst in a chain.  A chain of a single LA is marked with the START_FLAG.
     The BEST_FLAG marks one of the best chains for a pair of sequences.  The convention is
     that either every record has either a START- or NEXT-flag, or none of them do (e.g. as
     produced by daligner), so one can always check the flags of the first alignment to see
     whether or not the chain concept applies to a given collection or not.
***/

#define COMP_FLAG  0x1
#define ACOMP_FLAG 0x2   //  A-sequence is complemented, not B !  Only localAlignment notices

#define COMP(x)   ((x) & COMP_FLAG)
#define ACOMP(x)  ((x) & ACOMP_FLAG)

#define START_FLAG 0x4   //  LA is the first of a chain of 1 or more la's
#define NEXT_FLAG  0x8   //  LA is the next segment of a chain.
#define BEST_FLAG  0x10  //  This is the start of the best chain

#define CHAIN_START(x)  ((x) & START_FLAG)
#define CHAIN_NEXT(x)   ((x) & NEXT_FLAG)
#define BEST_CHAIN(x)   ((x) & BEST_FLAG)

#define ELIM_FLAG  0x20  //  This LA should be ignored

#define ELIM(x)  ((x) & ELIM_FLAG)

#define TRACEPT_FLAG 0x40  //  trace is encoded as tracepoints
#define TRACE_FLAG   0x80  //  trace is encoded as a full trace

#define TRACEPT(x)  ((x) & TRACEPT_FLAG)
#define TRACE(x)    ((x) & TRACE_FLAG)

typedef struct
  { Path   *path;
    U32     flags;        /* Pipeline status and complementation flags          */
    char   *aseq;         /* Pointer to A sequence                              */
    char   *bseq;         /* Pointer to B sequence                              */
    int     alen;         /* Length of A sequence                               */
    int     blen;         /* Length of B sequence                               */
  } Alignment;

void complementSeq(char *a, int n);

  /* Many routines like localAlignment, computeTrace, and printAlignment need working
     storage that is more efficiently reused with each call, rather than being allocated anew
     with each call.  Each *thread* can create a WorkData object with newWorkData and this
     object holds and retains the working storage for routines of this module between calls
     to the routines.
     freeWorkData frees a WorkData object and all working storage held by it.
  */

  typedef void WorkData;

  WorkData *newWorkData();

  void       freeWorkData(WorkData *work);

  /* localAlignment seeks local alignments of a quality determined by a number of parameters.
     These are coded in an AlignSpec object that can be created with newAlignSpec and
     freed with freeAlignSpec when no longer needed.  There are 4 essential parameters:

     ave_corr:    the average correlation (1 - 2*error_rate) for the sought alignments.  For Pacbio
                    data we set this to .70 assuming an average of 15% error in each read.
     trace_space: the spacing interval for keeping trace points and segment differences (see
                    description of 'trace' for Paths above)
     freq[4]:     a 4-element vector where afreq[0] = frequency of A, f(A), freq[1] = f(C),
                    freq[2] = f(G), and freq[3] = f(T).  This vector is part of the header
                    of every DAZZ database (see db.h).
     reach:       a boolean, if set alignment extend to the boundary when reasonable, otherwise
                    the terminate only at suffix-positive points.

     If an alignment cannot reach the boundary of the d.p. matrix with this condition (i.e.
     overlap), then the last/first 30 columns of the alignment are guaranteed to be
     suffix/prefix positive at correlation ave_corr * g(freq) where g is an empirically
     measured function that increases from 1 as the entropy of freq decreases.  If the freq
     distribution is more skewed than 80/20 then a warning is given and the bias is capped there.

     You can get back the original parameters used to create an AlignSpec with the simple
     utility functions below.
  */

  typedef void AlignSpec;

  AlignSpec *newAlignSpec(double ave_corr, int trace_space, float *freq, int reach);

  void        freeAlignSpec(AlignSpec *spec);

  int    traceSpacing      (AlignSpec *spec);
  double averageCorrelation(AlignSpec *spec);
  float *baseFrequencies   (AlignSpec *spec);
  int    overlapIfPossible(AlignSpec *spec);

  /* localAlignment finds the longest significant local alignment between the sequences in
     'align' subject to:

       (a) the alignment criterion given by the AlignSpec 'spec',
       (b) it passes through one of the points (anti+k)/2,(anti-k)/2 for k in [low,hgh] within
             the underlying dynamic programming matrix (i.e. the points on diagonals low to hgh
             on anti-diagonal anti or anti-1 (depending on whether the diagonal is odd or even)),
       (c) if lbord >= 0, then the alignment is always above or on diagonal low-lbord, and
       (d) if hbord >= 0, then the alignment is always below or on diagonal hgh+hbord.

     The path record of 'align' has its 'trace' filled from the point of view of an overlap
     between the aread and the bread.  The space for the trace are in the working storage
     supplied by the WorkData packet and this space is reused with each call, so if
     one wants to retain the bread-path and the two trace point sequences, then they must be
     copied to user-allocated storage before calling the routine again.  It returns 0.

     wrapAroundAlignment has the same interface and return conventions as localAlignment.
     The trace spacing is the length of the A sequence and the match is between A* (an infinite
     number of copies of A) and the B-sequence.  It ignores the setting of the reach parameter
     in the alignment spec, as it always tries to explain all of B against A*.

     findExtension is a variant of localAlignment that simply finds a local alignment that
     either ends (if prefix is non-zero) or begins (if prefix is zero) at the point
     (anti+diag)/2,(anti-diag)/2).  All other parameters are as before.  It returns 0.
     Only the path and trace with respect to the aread is returned.  This routine is experimental
     and may not persist in later versions of the code.
  */

  int localAlignment(Alignment *align, WorkData *work, AlignSpec *spec,
                     int low, int hgh, int anti, int lbord, int hbord);

  int findExtension(Alignment *align, WorkData *work, AlignSpec *spec,
                    int diag, int anti, int lbord, int hbord, int prefix);

  int wrapAroundAlignment(Alignment *align, WorkData *work, AlignSpec *spec,
                          int low, int hgh, int anti, int lbord, int hbord);

  /* Given a legitimate Alignment object and associated trace point vector in 'align->path.trace',
     computeTraceX, computes an exact trace for the alignment and resets 'align->path.trace'
     to point at an integer array within the storage of the WorkData packet encoding an
     exact optimal trace from the start to end points.  If the trace is needed beyond the
     next call to a routine that sets it, then it should be copied to an array allocated
     and managed by the caller.

     computeTracePTS computes a trace by computing the trace between successive trace points.
     If dlow <= dhgh then the alignment is restricted to be between diagonals dlow and dhgh,
     inclusive.  Otherwise the alignment is unrestricted.

     It is much, much faster than computeAlignment below but at the tradeoff of not necessarily
     being optimal as trace points are not all perfect.  computeTraceMID computes a trace
     by computing the trace between the mid-points of alignments between two adjacent pairs of trace
     points.  It is generally twice as slow as computeTracePTS, but it produces nearer optimal
     alignments.  Both these routines return 0, and die if the trace points are inconsistent
     with the sequences.
  */

#define LOWERMOST -1   //   Possible modes for "mode" parameter below)
#define GREEDIEST  0
#define UPPERMOST  1

  int computeTracePTS(Alignment *align, WorkData *work, int trace_spacing,
                      int mode, int dlow, int dhgh);
  int computeTraceMID(Alignment *align, WorkData *work, int trace_spacing,
                      int mode, int dlow, int dhgh);

  /* computeTraceIRR (IRR for IRRegular) computes a trace for the given alignment where
     it assumes the spacing between trace points between both the A and B read varies, and
     futher assumes that the A-spacing is given in the short integers normally occupied by
     the differences in the alignment between the trace points.  This routine is experimental
     and may not persist in later versions of the code.
  */

  int computeTraceIRR(Alignment *align, WorkData *work,   //  experimental !!
                      int mode, int dlow, int dhgh);

  /* Compute Alignment determines the best alignment between the substrings specified by align.
     If the task is DIFF_ONLY, then only the difference of this alignment is computed and placed
     in the "diffs" field of align's path.  If the task is PLUS_TRACE or DIFF_TRACE, then
     'path.trace' is set to point at an integer array within the storage of the WorkData packet
     encoding a trace point sequence for an optimal alignment, whereas if the task is PLUS_ALIGN
     or DIFF_ALIGN, then it points to an optimal trace of an optimatl alignment.  The PLUS
     tasks can only be called if the immmediately proceeding call was a DIFF_ONLY on the same
     alignment record and sequences, in which case a little efficiency is gained by avoiding
     the repetition of the top level search for an optimal mid-point.
  */

#define PLUS_ALIGN   0
#define PLUS_TRACE   1
#define DIFF_ONLY    2
#define DIFF_ALIGN   3
#define DIFF_TRACE   4

  int computeAlignment(Alignment *align, WorkData *work, int task, int trace_spacing);

  /* alignmentCartoon prints an ASCII representation of the overlap relationhip between the
     two reads of 'align' to the given 'file' indented by 'indent' space.  Coord controls
     the display width of numbers, it must be not less than the width of any number to be
     displayed.

     If the alignment trace is an exact trace, then one can ask printAlignment to print an
     ASCII representation of the alignment 'align' to the file 'file'.  Indent the display
     by "indent" spaces and put "width" columns per line in the display.  Show "border"
     characters of sequence on each side of the aligned region.  If upper is non-zero then
     display bases in upper case.  If coord is greater than 0, then the positions of the
     first character in A and B in the given row is displayed with a field width given by
     coord's value.

     printReference is like printAlignment but rather than printing exaclty "width" columns
     per segment, it prints "block" characters of the A sequence in each segment.  This results
     in segments of different lengths, but is convenient when looking at two alignments involving
     A as segments are guaranteed to cover the same interval of A in a segment.

     Both Print routines return 0.

     flipAlignment modifies align so the roles of A and B are reversed.  If full is off then
     the trace is ignored, otherwise the trace must be to a full alignment trace and this trace
     is also appropriately inverted.  Similarly, Complement_Alignment switches which sequence
     is complemented when an alignment involves said, and does nothing otherwise.
  */

  void alignmentCartoon(FILE *file, Alignment *align, int indent, int coord);

  int  printAlignment(FILE *file, Alignment *align, WorkData *work,
                      int indent, int width, int border, int upper, int coord, int reverse);

  int  printReference(FILE *file, Alignment *align, WorkData *work,
                      int indent, int block, int border, int upper, int coord, int reverse);

  int  transmitAlignment(void (*reciever)(char *), Alignment *align, WorkData *work,
                         int width, int border, int upper, int coord, int reverse);

  void flipAlignment(Alignment *align, int full);


/*** OVERLAP ABSTRACTION:

     Externally, between modules an Alignment is modeled by an "Overlap" record, which
     (a) replaces the pointers to the two sequences with their ID's in the DAZZ data bases,
     (b) does not contain the length of the 2 sequences (must fetch from DB), and
     (c) contains its path as a subrecord rather than as a pointer (indeed, typically the
     corresponding Alignment record points at the Overlap's path sub-record).  The trace pointer
     is always to a sequence of trace points and can be either compressed (U8) or
     uncompressed (U16).  One can read and write binary records of an "Overlap".
***/

typedef struct {
  Path    path;         /* Path: begin- and end-point of alignment + diffs    */
  U32     flags;        /* Pipeline status and complementation flags          */
  int     aread;        /* Id # of A sequence                                 */
  int     bread;        /* Id # of B sequence                                 */
} Overlap;


  /* readOverlap reads the next Overlap record from stream 'input', not including the trace
     (if any), and without modifying 'ovl's trace pointer.  readTrace reads the ensuing trace
     into the memory pointed at by the trace field of 'ovl'.  It is assumed to be big enough to
     accommodate the trace where each value take 'tbytes' bytes (1 if U8 or 2 if U16).

     writeOverlap write 'ovl' to stream 'output' followed by its trace vector (if any) that
     occupies 'tbytes' bytes per value.  It returns non-zero if there was an error writing.

     printOverlap prints an ASCII version of the contents of 'ovl' to stream 'output'
     where the trace occupes 'tbytes' per value and the print out is indented from the left
     margin by 'indent' spaces.

     compressTraceTo8 converts a trace fo 16-bit values to 8-bit values in place, and
     decompressTraceTo16 does the reverse conversion.  If check is set in a call to Compress
     then it checks whether the values fit in 8-bits, and if not dies with an error message.
     compressTraceTo8 returns 0.

     checkTracePoints checks that the number of trace points is correct and that the sum
     of the b-read displacements equals the b-read alignment interval, assuming the trace
     spacing is 'tspace'.  It returns 1 if there is a problem, and 0 otherwise,
     and if 'verbose' is non-zero it also prints a warning.  The 'ovl' came from the file
     named 'fname'.
  */

  int readOverlap(FILE *input, Overlap *ovl);
  int readTrace(FILE *innput, Overlap *ovl, int tbytes);

  int  writeOverlap(FILE *output, Overlap *ovl, int tbytes);
  void printOverlap(FILE *output, Overlap *ovl, int tbytes, int indent);

  int  compressTraceTo8(Overlap *ovl, int check);
  void decompressTraceTo16(Overlap *ovl);

  int  checkTracePoints(Overlap *ovl, int tspace, int verbose, char *fname);

  /* gapImprover takes an alignment trace and improves it so the alignment has fewer, larger
     gaps as if computed under an affine gap penalty.  It should be called immediately after
     computeTrace(PTS|MID).  The modified trace alignment is guaranteed to have the same
     length as the input alignment.
  */

  int gapImprover(Alignment *align, WorkData *work);

#endif // _A_MODULE
