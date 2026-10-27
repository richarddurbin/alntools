/*  File: reptools.c
 *  Author: Richard Durbin (rd109@cam.ac.uk)
 *  Copyright (C) Richard Durbin, Cambridge University, 2026
 *-------------------------------------------------------------------
 * Description: tools that act on repeat .1lib (and in future .1rep) files, as subcommands
 *   horlib: mark the entries of a satellite library that are multimers (higher-order repeats) of
 *           other entries, so that satscan no longer scans with them
 * Exported functions: none
 * HISTORY:
 * Last edited: Oct 27 18:04 2026 (claude)
 * Created: Tue Oct 27 16:30:00 2026 (claude)
 *-------------------------------------------------------------------
 */

#include "alntools.h" // for VERSION
#include "onerep.h"   // for the .1lib and .1rep schema
#include "array.h"
#include "dict.h"
#include <string.h>
#include <unistd.h>   // for getpid(), access(), unlink()

/************ horlib ************/

// An entry of the library, with all its lines, so that it can be written back
typedef struct {
  int   len ;
  char *seq ;	// as in the file
  char *id ;	// its I line, or as satscan names it, Satellite-<n>
  char *type ;	// its Y line, or 0
  bool  hasX ; I64 x ;
  char *tsd ;	// its U line, or 0
  bool  isSat ;	// its type is Satellite, so satscan scans with it
  bool  hasId ;	// it has its own I line
} Entry ;

// the best match of query i on the triple of target j: its longest single match, and the union of all of them
typedef struct { int i, j ; I64 longest ; Array aInt ; } Cover ;

static char *horlibUsage =
  "Usage: reptools horlib [options] <XXX.1lib>\n"
  "  Marks the library entries that are multimers, such as higher-order repeats (HORs), of shorter entries,\n"
  "  so that satscan no longer scans with them: their type (Y) Satellite becomes HOR-<n>_x_<id>, where n\n"
  "  is the number of copies of the entry <id> they are made of. Each Satellite entry is written three times\n"
  "  head to tail into a target fasta file, which satscan scans with the library. Entry j is a multimer of a\n"
  "  shorter entry i if a single match of i covers at least two copies of j in j's target, j is at least\n"
  "  1.5 times as long as i, and i is not itself marked; n is the nearest whole number to their ratio.\n"
  "  Entries are taken from shortest to longest, so an entry is only marked if one that stays a Satellite\n"
  "  explains it.\n"
  "  By default the library file is replaced by the new one.\n"
  "  Options:\n"
  "    -o <file_name>   write the new library to this file, leaving the old one\n"
  "    -keep            keep the target fasta file and satscan's .1rep file, named <XXX>.horlib.<pid>.fa\n"
  "                     and .1rep, next to the library [by default they are removed]\n"
  "    -allowSplits     count the union of all the matches of i to j's target, not just the longest\n"
  "    -T <n>           number of threads for satscan [8]\n" ;

// the satscan binary: the one next to this program if there is one, else from PATH
static char *satscanPath (char *argv0)
{
  static char path[4096] ;
  char *slash = strrchr (argv0, '/') ;
  if (slash && slash - argv0 + 8 < (int) sizeof(path))
    { int n = slash - argv0 + 1 ;
      memcpy (path, argv0, n) ; strcpy (path + n, "satscan") ;
      if (!access (path, X_OK)) return path ;
    }
  return "satscan" ;
}

// the length covered by the union of a set of intervals, each a pair of I64 start, end
static I64 unionLength (Array a)
{
  int n = arrayMax(a) / 2 ;
  I64 *x = arrp(a,0,I64) ;
  for (int k = 1 ; k < n ; ++k) // insertion sort by start: there are few
    for (int m = k ; m > 0 && x[2*m] < x[2*m-2] ; --m)
      { I64 s = x[2*m], e = x[2*m+1] ; x[2*m] = x[2*m-2] ; x[2*m+1] = x[2*m-1] ; x[2*m-2] = s ; x[2*m-1] = e ; }
  I64 total = 0, s = -1, e = -1 ;
  for (int k = 0 ; k < n ; ++k)
    if (x[2*k] > e) { if (e > s) total += e - s ; s = x[2*k] ; e = x[2*k+1] ; }
    else if (x[2*k+1] > e) e = x[2*k+1] ;
  if (e > s) total += e - s ;
  return total ;
}

static Array aEntrySort ; // for entryLenCompare(): entries by length, then index
static int entryLenCompare (const void *a, const void *b)
{ int x = *(const int*)a, y = *(const int*)b ;
  int lx = arrp(aEntrySort,x,Entry)->len, ly = arrp(aEntrySort,y,Entry)->len ;
  return lx < ly ? -1 : lx > ly ? 1 : x - y ;
}

static char *strDup (const char *s) { char *t = new (strlen(s)+1, char) ; strcpy (t, s) ; return t ; }

static int horlib (int argc, char *argv[], char *argv0)
{
  char *outFileName = 0 ;
  bool isKeep = false, isAllowSplits = false ;
  int nThread = 8 ;

  while (argc && **argv == '-')
    if (!strcmp (*argv, "-o") && argc > 1) { outFileName = argv[1] ; argc -= 2 ; argv += 2 ; }
    else if (!strcmp (*argv, "-keep")) { isKeep = true ; --argc ; ++argv ; }
    else if (!strcmp (*argv, "-allowSplits")) { isAllowSplits = true ; --argc ; ++argv ; }
    else if (!strcmp (*argv, "-T") && argc > 1)
      { nThread = atoi (argv[1]) ; argc -= 2 ; argv += 2 ;
	if (nThread <= 0) die ("bad number of threads %s\n%s", argv[-1], horlibUsage) ;
      }
    else die ("unknown option %s\n%s", *argv, horlibUsage) ;
  if (argc != 1) { fprintf (stderr, "%s", horlibUsage) ; exit (argc ? 1 : 0) ; }
  char *libFileName = *argv ;

  // read the library
  OneSchema *schema = oneSchemaCreateFromText (repeatSchemaText) ;
  OneFile *ofOld = oneFileOpenRead (libFileName, schema, "lib", 1) ;
  if (!ofOld) die ("failed to open %s as a .1lib file", libFileName) ;
  Array aEntry = arrayCreate (256, Entry) ;
  int nSat = 0 ;
  if (oneGoto (ofOld, 'S', 1))
    { oneReadLine (ofOld) ;
      while (ofOld->lineType == 'S')
	{ Entry *e = arrayp (aEntry, arrayMax(aEntry), Entry) ;
	  e->len = oneLen(ofOld) ;
	  e->seq = new (e->len, char) ; memcpy (e->seq, oneDNAchar(ofOld), e->len) ;
	  while (oneReadLine (ofOld) && ofOld->lineType != 'S')
	    switch (ofOld->lineType)
	      {
	      case 'I': if (!e->id) { e->id = strDup (oneString(ofOld)) ; e->hasId = true ; } break ;
	      case 'Y': if (!e->type) e->type = strDup (oneString(ofOld)) ; break ;
	      case 'X': e->hasX = true ; e->x = oneInt(ofOld,0) ; break ;
	      case 'U': if (!e->tsd) e->tsd = strDup (oneString(ofOld)) ; break ;
	      }
	  e->isSat = !e->type || !strncmp (e->type, "Satellite", 9) ; // as satscan decides
	  if (!e->id) // as satscan names it
	    { char buf[32] ; sprintf (buf, "Satellite-%d", (int)arrayMax(aEntry)) ; e->id = strDup (buf) ; }
	  if (e->isSat) ++nSat ;
	}
    }
  int nEntry = arrayMax(aEntry) ;
  fprintf (stderr, "read %d entries from %s, %d of them Satellite\n", nEntry, libFileName, nSat) ;
  if (nSat < 2) die ("need at least two Satellite entries to look for multimers") ;
  DICT *idDict = dictCreate (nEntry) ; int *idEntry = new (nEntry, int) ; // satellite ids to entries
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ; U32 k ;
      if (!e->isSat) continue ;
      if (dictAdd (idDict, e->id, &k)) idEntry[k] = j ;
      else die ("Satellite id %s is used by more than one entry, so satscan's matches can't be traced", e->id) ;
    }

  // write the target: each Satellite entry three times head to tail, named by its index
  char base[4096] ;
  { int n = strlen (libFileName) ;
    if (n > 5 && !strcmp (libFileName + n - 5, ".1lib")) n -= 5 ;
    if (n + 64 > (int) sizeof(base)) die ("library file name %s is too long", libFileName) ;
    sprintf (base, "%.*s.horlib.%d", n, libFileName, (int) getpid ()) ;
  }
  char targetFileName[4200], repFileName[4200] ;
  sprintf (targetFileName, "%s.fa", base) ; sprintf (repFileName, "%s.1rep", base) ;
  FILE *f = fopen (targetFileName, "w") ;
  if (!f) die ("failed to open target file %s", targetFileName) ;
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ;
      if (!e->isSat) continue ;
      fprintf (f, ">%d\n", j) ;
      for (int k = 0 ; k < 3 ; ++k) fwrite (e->seq, 1, e->len, f) ;
      fputc ('\n', f) ;
    }
  if (fclose (f)) die ("failed to write target file %s", targetFileName) ;

  // scan it with the library
  char command[16384] ;
  snprintf (command, sizeof(command), "%s -allowOverlaps -minCopyN50 0 -T %d -1 '%s' '%s' '%s'",
	    satscanPath (argv0), nThread, repFileName, libFileName, targetFileName) ;
  fprintf (stderr, "running: %s\n", command) ;
  int status = system (command) ;
  if (status) die ("satscan failed, status %d", status) ;
  timeUpdate (stderr) ;

  // read the matches: for each pair of query i and target j, the longest single match, and all of them
  OneFile *ofRep = oneFileOpenRead (repFileName, schema, "rep", 1) ;
  if (!ofRep) die ("failed to open satscan's output %s", repFileName) ;
  Array aTarget = arrayCreate (nSat, int) ; // the entry of each target sequence, in order
  Array aQuery = arrayCreate (nSat, int) ;  // the entry of each library I object of the .1rep, from 1
  array(aQuery, 0, int) = -1 ;
  DICT *pairDict = dictCreate (1024) ; Array aCover = arrayCreate (1024, Cover) ;
  I64 mTarget = -1, mStart = 0, mEnd = 0 ;
  int nMatch = 0 ;
  while (oneReadLine (ofRep))
    switch (ofRep->lineType)
      {
      case 'S': array(aTarget, arrayMax(aTarget), int) = atoi (oneString(ofRep)) ; break ;
      case 'I':
	{ U32 k ;
	  if (!dictFind (idDict, oneString(ofRep), &k)) die ("satscan reported unknown query %s", oneString(ofRep)) ;
	  array(aQuery, arrayMax(aQuery), int) = idEntry[k] ;
	}
	break ;
      case 'M': mTarget = oneInt(ofRep,0) ; mStart = oneInt(ofRep,1) ; mEnd = oneInt(ofRep,2) ; break ;
      case 'T':
	{ I64 q = oneInt(ofRep,1) ;
	  if (mTarget < 0 || mTarget >= arrayMax(aTarget) || q < 1 || q >= arrayMax(aQuery))
	    die ("bad match in satscan's output %s", repFileName) ;
	  int i = arr(aQuery, q, int), j = arr(aTarget, mTarget, int) ;
	  mTarget = -1 ;
	  if (i == j) break ; // a self-match
	  ++nMatch ;
	  char key[32] ; sprintf (key, "%d_%d", i, j) ;
	  U32 k ; Cover *c ;
	  if (dictAdd (pairDict, key, &k))
	    { c = arrayp (aCover, k, Cover) ; c->i = i ; c->j = j ; c->longest = 0 ; c->aInt = arrayCreate (8, I64) ; }
	  else c = arrp (aCover, k, Cover) ;
	  if (mEnd - mStart > c->longest) c->longest = mEnd - mStart ;
	  array(c->aInt, arrayMax(c->aInt), I64) = mStart ; array(c->aInt, arrayMax(c->aInt), I64) = mEnd ;
	}
	break ;
      }
  oneFileClose (ofRep) ;
  fprintf (stderr, "satscan found %d matches between different entries, of %d pairs\n", nMatch, (int)arrayMax(aCover)) ;

  // for each target, the pairs covering two copies of it, by query
  Array *aBy = new0 (nEntry, Array) ; // for each target entry j, its Cover indices with enough cover
  for (int k = 0 ; k < arrayMax(aCover) ; ++k)
    { Cover *c = arrp(aCover,k,Cover) ;
      I64 cover = isAllowSplits ? unionLength (c->aInt) : c->longest ;
      c->longest = cover ; // from here on, the cover counted
      if (cover >= 2 * (I64) arrp(aEntry,c->j,Entry)->len)
	{ if (!aBy[c->j]) aBy[c->j] = arrayCreate (4, int) ;
	  array(aBy[c->j], arrayMax(aBy[c->j]), int) = k ;
	}
    }

  // decide, from shortest to longest, so that a query's own status is known before it explains others
  int *order = new (nEntry, int), nOrder = 0 ;
  for (int j = 0 ; j < nEntry ; ++j) if (arrp(aEntry,j,Entry)->isSat) order[nOrder++] = j ;
  aEntrySort = aEntry ;
  qsort (order, nOrder, sizeof(int), entryLenCompare) ;
  int *explainer = new (nEntry, int), *copies = new0 (nEntry, int) ; // explainer[j] >= 0 if j is marked
  for (int j = 0 ; j < nEntry ; ++j) explainer[j] = -1 ;
  int nMarked = 0 ;
  for (int r = 0 ; r < nOrder ; ++r)
    { int j = order[r] ; Entry *ej = arrp(aEntry,j,Entry) ;
      if (!aBy[j]) continue ;
      int best = -1, nShorter = 0 ; I64 bestCover = 0 ; int bestN = 0 ;
      for (int m = 0 ; m < arrayMax(aBy[j]) ; ++m)
	{ Cover *c = arrp(aCover, arr(aBy[j],m,int), Cover) ;
	  Entry *ei = arrp(aEntry,c->i,Entry) ;
	  if (ei->len > ej->len) continue ; // a longer query can't explain a shorter target
	  ++nShorter ;
	  double ratio = (double) ej->len / ei->len ;
	  int n = (int) (ratio + 0.5) ;
	  if (n < 2)
	    { fprintf (stderr, "  %s (%d) is %.2f copies of %s (%d), %lld of %d bp covered: less than 1.5, not marked\n",
		       ej->id, ej->len, ratio, ei->id, ei->len, (long long)c->longest, 3*ej->len) ;
	      continue ;
	    }
	  if (explainer[c->i] >= 0)
	    { fprintf (stderr, "  %s (%d) is %.2f copies of %s (%d), %lld of %d bp covered, but %s is itself marked\n",
		       ej->id, ej->len, ratio, ei->id, ei->len, (long long)c->longest, 3*ej->len, ei->id) ;
	      continue ;
	    }
	  if (c->longest > bestCover || (c->longest == bestCover && ei->len < arrp(aEntry,best,Entry)->len))
	    { best = c->i ; bestCover = c->longest ; bestN = n ; }
	}
      if (best >= 0)
	{ explainer[j] = best ; copies[j] = bestN ; ++nMarked ;
	  Entry *ei = arrp(aEntry,best,Entry) ;
	  fprintf (stderr, "  %s (%d) marked HOR-%d_x_%s (%d), %.2f copies, %lld of %d bp covered\n",
		   ej->id, ej->len, bestN, ei->id, ei->len, (double) ej->len / ei->len, (long long)bestCover, 3*ej->len) ;
	}
      else if (nShorter) fprintf (stderr, "  %s (%d) not marked: no Satellite entry explains it\n", ej->id, ej->len) ;
    }
  fprintf (stderr, "marked %d of %d Satellite entries as multimers\n", nMarked, nSat) ;

  // write the new library, to a temporary file renamed at the end if it replaces the old one
  char tmpFileName[4200] ;
  if (outFileName) strcpy (tmpFileName, "") ;
  else sprintf (tmpFileName, "%s.tmp.1lib", base) ;
  char *writeName = outFileName ? outFileName : tmpFileName ;
  OneFile *ofNew = oneFileOpenWriteNew (writeName, schema, "lib", true, 1) ;
  if (!ofNew) die ("failed to open %s to write", writeName) ;
  oneInheritProvenance (ofNew, ofOld) ;
  oneInheritReference (ofNew, ofOld) ;
  oneAddProvenance (ofNew, "reptools", VERSION, getCommandLine()) ;
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ;
      oneWriteLine (ofNew, 'S', e->len, e->seq) ;
      if (e->hasId) oneWriteLine (ofNew, 'I', strlen(e->id), e->id) ;
      if (explainer[j] >= 0)
	{ char *idi = arrp(aEntry,explainer[j],Entry)->id ;
	  char *type = new (strlen(idi) + 32, char) ;
	  sprintf (type, "HOR-%d_x_%s", copies[j], idi) ;
	  oneWriteLine (ofNew, 'Y', strlen(type), type) ;
	  newFree (type, strlen(idi) + 32, char) ;
	}
      else if (e->type) oneWriteLine (ofNew, 'Y', strlen(e->type), e->type) ;
      if (e->hasX) { oneInt(ofNew,0) = e->x ; oneWriteLine (ofNew, 'X', 0, 0) ; }
      if (e->tsd) oneWriteLine (ofNew, 'U', strlen(e->tsd), e->tsd) ;
    }
  oneFileClose (ofNew) ;
  oneFileClose (ofOld) ;
  if (!outFileName && rename (tmpFileName, libFileName))
    die ("failed to replace %s by %s", libFileName, tmpFileName) ;
  fprintf (stderr, "wrote %s\n", outFileName ? outFileName : libFileName) ;

  if (!isKeep) { unlink (targetFileName) ; unlink (repFileName) ; }
  else fprintf (stderr, "kept %s and %s\n", targetFileName, repFileName) ;

  // tidy up
  for (int k = 0 ; k < arrayMax(aCover) ; ++k) arrayDestroy (arrp(aCover,k,Cover)->aInt) ;
  for (int j = 0 ; j < nEntry ; ++j)
    { Entry *e = arrp(aEntry,j,Entry) ;
      newFree (e->seq, e->len, char) ;
      if (e->id) newFree (e->id, strlen(e->id)+1, char) ;
      if (e->type) newFree (e->type, strlen(e->type)+1, char) ;
      if (e->tsd) newFree (e->tsd, strlen(e->tsd)+1, char) ;
      if (aBy[j]) arrayDestroy (aBy[j]) ;
    }
  arrayDestroy (aEntry) ; arrayDestroy (aCover) ; arrayDestroy (aTarget) ; arrayDestroy (aQuery) ;
  dictDestroy (idDict) ; dictDestroy (pairDict) ;
  newFree (idEntry, nEntry, int) ; newFree (aBy, nEntry, Array) ; newFree (order, nEntry, int) ;
  newFree (explainer, nEntry, int) ; newFree (copies, nEntry, int) ;
  oneSchemaDestroy (schema) ;
  return 0 ;
}

/************ main ************/

static struct { char *name ; char *summary ; } subcommand[] = {
  { "horlib", "mark the multimer (HOR) entries of a satellite .1lib library" },
} ;
#define N_SUBCOMMAND (int)(sizeof(subcommand)/sizeof(subcommand[0]))

int main (int argc, char *argv[])
{
  timeUpdate (0) ;
  storeCommandLine (argc, argv) ;
  char *argv0 = argv[0] ;
  --argc ; ++argv ;

  if (!argc)
    { fprintf (stderr, "Usage: reptools <command> [options] <arguments>\n"
	       "  Tools for repeat .1lib library files. Give a command with no arguments for its usage.\n"
	       "  Commands:\n") ;
      for (int k = 0 ; k < N_SUBCOMMAND ; ++k) fprintf (stderr, "    %-10s %s\n", subcommand[k].name, subcommand[k].summary) ;
      exit (0) ;
    }

  int result ;
  if (!strcmp (*argv, "horlib")) result = horlib (argc-1, argv+1, argv0) ;
  else die ("unknown command %s: give no arguments to list the commands", *argv) ;

  fprintf (stderr, "total: ") ; timeTotal (stderr) ;
  return result ;
}

/******************* end of file **************/
