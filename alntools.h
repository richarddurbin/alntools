/*  File: alntools.h
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2025
 *-------------------------------------------------------------------
 * Description:
 * Exported functions:
 * HISTORY:
 * Last edited: Dec 13 19:41 2026 (claude)
 * Created: Thu Oct 16 02:49:56 2025 (rd109)
 *-------------------------------------------------------------------
 */

#include "dict.h"
#include "utils.h"
#include "ONElib.h"

#define VERSION "0.1"

static char schemaText[] =
  "1 3 def 2 1                 schema for aln and FastGA\n"
  ".\n"
  ".\n"
  "P 3 gdb                             GDB\n"
  "D f 4 4 REAL 4 REAL 4 REAL 4 REAL   global: base frequency vector\n"
  "D u 0                               global: upper case when displayed\n"
  "O S 1 6 STRING                      id for a scaffold\n"
  "D c 1 6 STRING                      chromosome name, e.g. chr1 or mito\n"
  "D G 1 3 INT                         gap of given length\n"
  "D C 1 3 INT                         contig of given length\n"
#ifdef GDB_MASK
  "D M 1 8 INT_LIST                    mask pair list for a contig\n"
#endif
  ".\n"
  "P 3 seq                     SEQUENCE\n"
  "O s 2 3 INT 6 STRING        length and id for group of sequences = a scaffold\n"
  "G S                         scaffolds (s) group sequence objects (S)\n"
  "D n 2 4 CHAR 3 INT          non-acgt chars outside (between) sequences within scaffold\n"
  "O S 1 3 DNA                 sequence\n"
  "D I 1 6 STRING              identifier of sequence\n"
  ".\n"
  "P 3 aln                     ALIGNMENTS\n"
  "D t 1 3 INT                 trace point spacing in a - global\n"
  ".                           GDB skeleton (may not be present)\n"
  "O g 0                       groups scaffolds into a GDB skeleton\n"
  "G S                         collection of scaffolds constituting a GDB\n"
  "O S 1 6 STRING              id for a scaffold\n"
  "D c 1 6 STRING              chromosome name, e.g. chr1 or mito\n"
  "D G 1 3 INT                 gap of given length\n"
  "D C 1 3 INT                 contig of given length\n"
  //"D M 1 8 INT_LIST            mask pair list for a contig\n"
  ".\n"
  "O a 0                       groups A's into a colinear chain\n"
  "G A                         chains (a) group alignment objects (A)\n"
  "D p 2 3 INT 3 INT           spacing in a,b between end of previous alignment and start of next\n"
  ".                           alignment: a_read[beg..end] b_read[beg..end], 0-indexing\n"
  "O A 6 3 INT 3 INT 3 INT 3 INT 3 INT 3 INT\n"
  "D L 2 3 INT 3 INT           lengths of sequences a and b\n"
  "D R 0                       flag: reverse-complement sequence b\n"
  "D D 1 3 INT                 differences: number of diffs = substitions + indels\n"
  "D T 1 8 INT_LIST            trace points in b\n"
  "D X 1 8 INT_LIST            number of differences in alignment per trace interval\n"
  "D Q 1 3 INT                 quality: alignment confidence in phred units (currently unused)\n"
  "D E 1 3 INT                 match: number of equal bases (currently unused)\n"
  "D Z 1 6 STRING              cigar string: encodes precise alignment (currently unused)\n"
  "D U 1 3 INT                 putative unit size of a TR alignment (FASTAN)\n"
  ".\n"
  "P 3 ano                     ANNOTATIONS (like bed files)\n"
  "O g 0                       groups scaffolds into a GDB skeleton\n"
  "G S                         collection of scaffolds constituting a GDB\n"
  "O S 1 6 STRING              id for a scaffold\n"
  "D c 1 6 STRING              chromosome name, e.g. chr1 or mito\n"
  "D G 1 3 INT                 gap of given length\n"
  "D C 1 3 INT                 contig of given length\n"
  ".\n"
  "O M 3 3 INT 3 INT 3 INT     scaffold index, beg,end pair\n"
  "D L 1 6 STRING              optional label for preceeding M\n"
  "D X 1 3 INT                 optional score for the preceeding M\n"
  "D P 1 8 INT_LIST            optional partitioning of the preceeding M\n"
  ".\n"
  "P 4 taco                    TACO MAP\n"
  "O c 2 3 INT 3 INT           sequence: origLen tacoLen\n"
  "D I 1 6 STRING              sequence identifier\n"
  "G L                         sequence (c) groups lift entries (L)\n"
  "O L 4 3 INT 3 INT 3 INT 3 INT  lift event: orig_start orig_end taco_pos unit_len\n"
;

typedef struct {
  char  *seqFileName, *seqPathName ;  // from of->reference - not owned by the Gdb
  double fA, fC, fG, fT ;	// 'f' frequences of A,C,G,T
  bool   isUpper ;	 	// 'u' upper case for non-masked sequence
  int    nSeq, nCtg, nGap ;
  I64    maxSeq, totSeq ;       // max and total length of sequences
  I64    maxCtg, totCtg ;       // max and total length of contigs
  DICT  *seqDict ;       	// names of sequences
  char **chromNames ;		// 'c' chromosome name for each sequence, e.g. chr1 or mito, else 0; 0 if none
  I64   *seqLen ;	 	// lengths of sequences
  I64   *ctgLen ;	 	// contig lengths
  int   *ctgSeq ;	 	// parent sequence for each contig
  I64   *ctgPos ;	 	// offset in parent of each contig
  U8    *ctgBases ;		// 2-bit packed contig bases, 0 until gdbLoadSeq() - use gdbCtgPiece()
  I64   *ctgByteOff ;		// offset of each contig in ctgBases (contigs start on byte boundaries)
  I64    nCtgBytes ;		// size of ctgBases
#ifdef GDB_MASK
  I64    maxMask, totMask ;  // max and total length of masks
  int   *ctgMaskCount ;  	// number of masks in each contig
  int   *ctgMaskStart ;         // start of contigs's mask entries in ->mask
  I64   *mask ;		 	// mask positions (two per masked region)
#endif
} Gdb ;

static inline int ctg2seq (Gdb *gdb, int ctg) { return gdb->ctgSeq[ctg] ; }
static inline I64 ctg2pos (Gdb *gdb, int ctg, I64 x) { return gdb->ctgPos[ctg] + x ; }

/****************** BED file structures ***********************/

typedef struct {
  U32   seq ;          // for bed output need seq
  union {
    int ctg ;          // for masking need contig
    int count ;        // for tancons need count of correct-length units
  } ;
  I64   start, end ;
  int   unit ;
  int   score ;
  union {
    char *consensus ;
    I64  *starts ;
  } ;
} TanLine ;

int tanLineCompareSeq (const void *a, const void *b) ; // in gdb.c: sort by seq, start, end

/************ in gdb.c ************/

Gdb *readGdb (OneFile *of, int k, FILE *report) ;
// read from either a .1gdb file (set k == 1) or the k'th skeleton within of
// writes a summary line if report != NULL
void writeGdb (OneFile *of, Gdb *gdb, int k, FILE *report) ;
bool gdbMatch (Gdb *gdb1, Gdb *gdb2) ;
void gdbDestroy (Gdb *gdb) ;
void gdbMakeChromosomes (Gdb *gdb) ; // sets chromNames from the sequence names, see gdb.c

OneFile *gdbFile (OneFile *ofAln, int number) ;

// to get the DNA of the contigs: first load it into the Gdb, then extract pieces from it
void  gdbLoadSeq (Gdb *gdb, char *fileName, char *option) ;
// fileName opened as given if non-0, else gdb->seqFileName relative to gdb->seqPathName
// a .1gdb file is followed to the sequence file it references
// if the file can't be opened, dies, suggesting the option (e.g. "-sa") to give it, if option != 0
// dies unless sequence names, order and lengths match the Gdb, and all contig bases are acgt
char *gdbCtgPiece (Gdb *gdb, int ctg, I64 beg, I64 end, bool isRC, char *buf) ;
// bases [beg,end) of contig ctg as 0..3 (as align.c wants), with a 4 before and after them;
// if isRC, beg,end are in the reverse complemented contig (as b in an alignment with R set),
// and that reverse complement is returned
// buf needs end-beg+2 chars; returns buf+1, the first base; if buf == 0 allocates
// end-beg+2 chars, which the caller frees with newFree (returnValue-1, end-beg+2, char)

// to build a Gdb from sequences as they are read: create a builder, add each sequence as text
// (contigs break at any character other than ACGTacgt), then gdbFromBuilder() returns the Gdb and
// destroys the builder. seqFileName is not copied: it must last as long as the Gdb.
typedef struct GdbBuilderStruct GdbBuilder ;
GdbBuilder *gdbBuilderCreate (char *seqFileName) ;
void gdbAddSequence (GdbBuilder *gb, char *name, char *seq, I64 len) ;
Gdb *gdbFromBuilder (GdbBuilder *gb) ;
Gdb *gdbMakeFromFile (char *seqFileName, FILE *report) ; // all in one; writes a summary line if report

/************************ end of file *************************/
