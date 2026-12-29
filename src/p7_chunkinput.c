/* P7_CHUNKINPUT
 *
 * A target sequence file that worker threads share, reading it in
 * chunks.
 *
 * On the chunked input path of a threaded search, worker threads
 * share one open reader. Each worker owns one ESL_SQFILE_CHUNK and
 * one chunk parser. It takes a turn reading the next chunk of raw
 * input from the shared reader (esl_sqfile_ReadChunk(), under a mutex),
 * then parses that chunk with its own chunk parser and searches each
 * sequence in it, in parallel with the other workers.
 *
 * P7_CHUNKINPUT is a container for the data shared by the parallel
 * workers: the open ESL_SQFILE reader, its mutex, and bookkeeping for
 * earliest-error reporting.
 *
 * For more on chunked input, see Easel's esl_sqfile.md.
 *
 * Contents:
 *   1. The P7_CHUNKINPUT object
 *   2. Unit tests
 *   3. Test driver
 */
#include <p7_config.h>

#ifdef HMMER_THREADS
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

#include "easel.h"
#include "esl_sqfile.h"

#include "hmmer.h"
#include "p7_chunkinput.h"


/*****************************************************************
 * 1. The P7_CHUNKINPUT object
 *****************************************************************/

/* Function:  p7_chunkinput_Create()
 * Synopsis:  Create a shared chunked input for worker threads.
 *
 * Purpose:   Create a chunked input that worker threads will share, to
 *            read open sequence file <dbfp> in chunks of at least
 *            <chunksize> bytes.
 *
 *            Caller provides <dbfp>, a chunkable open <ESL_SQFILE>.
 *            Caller still owns this, and is responsible for closing
 *            it later. While any worker threads are running, only
 *            they may access <dbfp>, and they must do it through
 *            <p7_chunkinput_Read()>.
 *
 *            If no worker threads are running, the caller can access
 *            <dbfp> directly; for example, calling
 *            <esl_sqfile_Position()> to rewind for another iteration
 *            of jackhmmer, then calling <p7_chunkinput_Reuse()>.
 *            
 * Returns:   ptr to the new chunked input, or <NULL> on failure
 *            (allocation, or mutex initialization).
 */
P7_CHUNKINPUT *
p7_chunkinput_Create(ESL_SQFILE *dbfp, int64_t chunksize)
{
  P7_CHUNKINPUT *chin = NULL;
  int            status;

  ESL_ALLOC(chin, sizeof(P7_CHUNKINPUT));
  if (pthread_mutex_init(&(chin->mutex), NULL) != 0) goto ERROR;
  chin->dbfp      = dbfp;
  chin->chunksize = chunksize;
  p7_chunkinput_Reuse(chin);
  return chin;

 ERROR:
  free(chin);
  return NULL;
}

/* Function:  p7_chunkinput_Reuse()
 * Synopsis:  Reinitialize a chunked input for another search.
 *
 * Purpose:   Reinitialize bookkeeping information in <chin>. Usually
 *            this is so workers can read through its sequence file
 *            again. Nothing is changed in <chin->dbfp>; the
 *            caller needs to do any rewinding itself. 
 *
 *            Call this only while no workers are running (for
 *            example, before <esl_threads_WaitForStart()>).
 */
void
p7_chunkinput_Reuse(P7_CHUNKINPUT *chin)
{
  chin->stop      = FALSE;
  chin->status    = eslOK;
  chin->offset    = -1;
  chin->errbuf[0] = '\0';
}

/* Function:  p7_chunkinput_Destroy()
 * Synopsis:  Free a chunked input.
 *
 * Purpose:   Free <chin>. Doesn't close its <ESL_SQFILE> reader;
 *            that belongs to the caller.
 */
void
p7_chunkinput_Destroy(P7_CHUNKINPUT *chin)
{
  if (chin)
    {
      pthread_mutex_destroy(&(chin->mutex));
      free(chin);
    }
}


/* Function:  p7_chunkinput_Read()
 * Synopsis:  Read next chunk, taking turns with other workers.
 *
 * Purpose:   A worker thread calls this to read the next chunk of raw
 *            input from <chin>'s <ESL_SQFILE> reader into its own chunk
 *            <chu>.
 *
 *            Because the reader is shared amongst the workers, this
 *            function internally acquires and holds the mutex while
 *            it works.
 *
 *            Chunks are read in input order. Once the input is
 *            exhausted, or once any worker has recorded an error with
 *            <p7_chunkinput_SetError()>, no more chunks are issued.
 *
 * Returns:   <eslOK> on success; <chu> holds the next chunk.
 *
 *            <eslEOF> if there are no more chunks to issue (at end of
 *            input, or after an error was recorded); <chu->n> is 0.
 *
 * Throws:    <eslEMEM>, <eslESYS>, <eslEINVAL> from
 *            <esl_sqfile_ReadChunk()>; no more chunks will be issued.
 *            <eslESYS> if the mutex can't be locked or unlocked.
 */
int
p7_chunkinput_Read(P7_CHUNKINPUT *chin, ESL_SQFILE_CHUNK *chu)
{
  int status;

  if (pthread_mutex_lock(&(chin->mutex)) != 0) ESL_EXCEPTION(eslESYS, "mutex lock failed");

  if (chin->stop) { chu->n = 0; status = eslEOF; }
  else
    {
      status = esl_sqfile_ReadChunk(chin->dbfp, chin->chunksize, chu);
      if (status != eslOK) chin->stop = TRUE;
    }

  if (pthread_mutex_unlock(&(chin->mutex)) != 0) ESL_EXCEPTION(eslESYS, "mutex unlock failed");
  return status;
}


/* Function:  p7_chunkinput_SetError()
 * Synopsis:  Record an error found while parsing a chunk.
 *
 * Purpose:   A worker thread calls this when it gets error code
 *            <errcode> (<eslEFORMAT>, for instance) while parsing its
 *            chunk <chu>, with error message <errmsg>. Record the
 *            error in <chin>, unless an error from an earlier chunk
 *            (smaller <chu->offset>) is already recorded; and stop
 *            issuing new chunks. Holds the mutex while it does.
 *
 *            Chunks are issued in input order, so any chunk before
 *            <chu> has already been issued. As long as each worker
 *            finishes parsing the chunk it has (or stops at its first
 *            error in that chunk, and reports it here), the error
 *            that's recorded in the end is the earliest one in the
 *            input: the same one a serial read would find.
 *
 *            <errmsg> may be <NULL> for no message. A message longer
 *            than <eslERRBUFSIZE-1> is truncated.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslESYS> if the mutex can't be locked or unlocked.
 */
int
p7_chunkinput_SetError(P7_CHUNKINPUT *chin, const ESL_SQFILE_CHUNK *chu, int errcode, const char *errmsg)
{
  if (pthread_mutex_lock(&(chin->mutex)) != 0) ESL_EXCEPTION(eslESYS, "mutex lock failed");

  if (chin->status == eslOK || chu->offset < chin->offset)
    {
      chin->status = errcode;
      chin->offset = chu->offset;
      snprintf(chin->errbuf, eslERRBUFSIZE, "%s", (errmsg ? errmsg : ""));
    }
  chin->stop = TRUE;

  if (pthread_mutex_unlock(&(chin->mutex)) != 0) ESL_EXCEPTION(eslESYS, "mutex unlock failed");
  return eslOK;
}


/* Function:  p7_chunkinput_GetError()
 * Synopsis:  Get the earliest error the workers found, if any.
 *
 * Purpose:   After the workers have finished, return the error code
 *            of the earliest error that any of them recorded in
 *            <chin>, or <eslOK> if none did. Optionally, return its
 *            error message in <*opt_errmsg>, a ptr to <chin>'s own
 *            buffer (it's "" if there was no error).
 *
 *            Call it only while no workers are running. It doesn't
 *            take the mutex.
 *
 * Returns:   <eslOK> if no error was recorded; otherwise, the
 *            recorded error code.
 */
int
p7_chunkinput_GetError(const P7_CHUNKINPUT *chin, const char **opt_errmsg)
{
  if (opt_errmsg) *opt_errmsg = chin->errbuf;
  return chin->status;
}


/*****************************************************************
 * 2. Unit tests
 *****************************************************************/
#ifdef p7CHUNKINPUT_TESTDRIVE

#include "esl_alphabet.h"
#include "esl_random.h"
#include "esl_sq.h"

/* write_test_fasta()
 *
 * Write <nseq> random protein sequences in FASTA format to open
 * <fp>, 50..300 residues each, 60 per line. If <bad1> or <bad2> is
 * a sequence index (not -1), put an illegal '1' at a random position
 * in that sequence; <bad1> < <bad2>, if both are used. Return the
 * 0-based offset of the first illegal '1' in <*ret_badoff>, or -1 if
 * there isn't one.
 */
static void
write_test_fasta(ESL_RANDOMNESS *rng, FILE *fp, int nseq, int bad1, int bad2, off_t *ret_badoff)
{
  static const char aa[] = "ACDEFGHIKLMNPQRSTVWY";
  off_t badoff = -1;
  int   i, pos, L, x;

  for (i = 0; i < nseq; i++)
    {
      L = 50 + esl_rnd_Roll(rng, 251);
      x = (i == bad1 || i == bad2 ? esl_rnd_Roll(rng, L) : -1);

      fprintf(fp, ">seq%d\n", i);
      for (pos = 0; pos < L; pos++)
        {
          if (pos == x)
            {
              if (badoff == -1) badoff = ftello(fp);
              fputc('1', fp);
            }
          else fputc(aa[esl_rnd_Roll(rng, 20)], fp);
          if ((pos+1) % 60 == 0 || pos == L-1) fputc('\n', fp);
        }
    }
  *ret_badoff = badoff;
}


/* count_chunk_seqs()
 * Parse chunk <chu> with chunk parser <chunkfp>, and return the
 * number of sequences in it. Fail if it has a parse error.
 */
static int
count_chunk_seqs(ESL_SQFILE *chunkfp, ESL_SQFILE_CHUNK *chu, ESL_SQ *sq)
{
  char msg[] = "p7_chunkinput count_chunk_seqs() failed";
  int  n     = 0;
  int  status;

  if (esl_sqfile_SetChunk(chunkfp, chu) != eslOK) esl_fatal(msg);
  while ((status = esl_sqfile_Read(chunkfp, sq)) == eslOK) { n++; esl_sq_Reuse(sq); }
  if (status != eslEOF) esl_fatal(msg);
  return n;
}


/* utest_serial()
 *
 * One worker reads every chunk of a good file: chunks are contiguous
 * and complete, the stop flag persists after EOF, and Reuse() (after
 * a rewind) lets us read the file again.
 */
static void
utest_serial(ESL_RANDOMNESS *rng, ESL_ALPHABET *abc)
{
  char              msg[]       = "p7_chunkinput serial unit test failed";
  char              tmpfile[32] = "p7tmpXXXXXX";
  FILE             *fp          = NULL;
  ESL_SQFILE       *sqfp        = NULL;
  ESL_SQFILE       *chunkfp     = NULL;
  ESL_SQFILE_CHUNK *chu         = NULL;
  ESL_SQ           *sq          = esl_sq_CreateDigital(abc);
  P7_CHUNKINPUT    *chin        = NULL;
  int               nseq        = 200;
  int64_t           chunksize   = 1 + esl_rnd_Roll(rng, 4000);
  off_t             badoff;
  off_t             expect_offset;
  int               pass, n;
  int               status;

  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  write_test_fasta(rng, fp, nseq, -1, -1, &badoff);
  fclose(fp);

  if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if (! esl_sqfile_IsChunkable(sqfp))                                              esl_fatal(msg);
  if ((chin = p7_chunkinput_Create(sqfp, chunksize)) == NULL)                       esl_fatal(msg);
  if ((chu  = esl_sqfile_CreateChunk())              == NULL)                       esl_fatal(msg);
  if (esl_sqfile_CreateChunkParser(sqfp, &chunkfp)   != eslOK)                      esl_fatal(msg);

  for (pass = 0; pass < 2; pass++)
    {
      n             = 0;
      expect_offset = 0;
      while ((status = p7_chunkinput_Read(chin, chu)) == eslOK)
        {
          if (chu->offset != expect_offset) esl_fatal(msg);   // chunks are contiguous, in order
          n            += count_chunk_seqs(chunkfp, chu, sq);  // ... and each holds complete records
          expect_offset = chu->offset + chu->n;
        }
      if (status != eslEOF || chu->n != 0) esl_fatal(msg);
      if (n != nseq)                       esl_fatal(msg);

      /* stop persists */
      if (p7_chunkinput_Read(chin, chu) != eslEOF) esl_fatal(msg);
      if (chu->n != 0)                             esl_fatal(msg);
      if (p7_chunkinput_GetError(chin, NULL) != eslOK) esl_fatal(msg);

      /* rewind and reuse for pass 2 */
      if (esl_sqfile_Position(sqfp, 0) != eslOK) esl_fatal(msg);
      p7_chunkinput_Reuse(chin);
    }

  esl_sqfile_Close(chunkfp);
  esl_sqfile_DestroyChunk(chu);
  p7_chunkinput_Destroy(chin);
  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
  remove(tmpfile);
}


/* utest_errors()
 *
 * SetError() keeps the error with the smallest chunk offset, stops
 * issuing chunks, and Reuse() clears it.
 */
static void
utest_errors(ESL_RANDOMNESS *rng, ESL_ALPHABET *abc)
{
  char              msg[]       = "p7_chunkinput errors unit test failed";
  char              tmpfile[32] = "p7tmpXXXXXX";
  FILE             *fp          = NULL;
  ESL_SQFILE       *sqfp        = NULL;
  ESL_SQFILE_CHUNK *chu         = NULL;
  ESL_SQFILE_CHUNK *fake        = NULL;
  P7_CHUNKINPUT    *chin        = NULL;
  const char       *errmsg      = NULL;
  off_t             badoff;

  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  write_test_fasta(rng, fp, 200, -1, -1, &badoff);
  fclose(fp);

  if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
  if ((chin = p7_chunkinput_Create(sqfp, 100)) == NULL) esl_fatal(msg);
  if ((chu  = esl_sqfile_CreateChunk())        == NULL) esl_fatal(msg);
  if ((fake = esl_sqfile_CreateChunk())        == NULL) esl_fatal(msg);

  if (p7_chunkinput_Read(chin, chu) != eslOK) esl_fatal(msg);

  /* the first error is recorded, and stops new chunks */
  fake->offset = 500;
  if (p7_chunkinput_SetError(chin, fake, eslEFORMAT, "late") != eslOK) esl_fatal(msg);
  if (p7_chunkinput_GetError(chin, &errmsg) != eslEFORMAT)              esl_fatal(msg);
  if (strcmp(errmsg, "late") != 0)                                      esl_fatal(msg);
  if (p7_chunkinput_Read(chin, chu) != eslEOF || chu->n != 0)           esl_fatal(msg);

  /* an earlier chunk's error replaces it */
  fake->offset = 100;
  if (p7_chunkinput_SetError(chin, fake, eslEINCONCEIVABLE, "early") != eslOK) esl_fatal(msg);

  /* a later chunk's error, or another in the same chunk, doesn't */
  fake->offset = 300;
  if (p7_chunkinput_SetError(chin, fake, eslEFORMAT, "middle") != eslOK) esl_fatal(msg);
  fake->offset = 100;
  if (p7_chunkinput_SetError(chin, fake, eslEFORMAT, "again")  != eslOK) esl_fatal(msg);

  if (p7_chunkinput_GetError(chin, &errmsg) != eslEINCONCEIVABLE) esl_fatal(msg);
  if (strcmp(errmsg, "early") != 0)                               esl_fatal(msg);

  /* NULL message */
  p7_chunkinput_Reuse(chin);
  if (p7_chunkinput_SetError(chin, fake, eslEFORMAT, NULL) != eslOK) esl_fatal(msg);
  if (p7_chunkinput_GetError(chin, &errmsg) != eslEFORMAT)            esl_fatal(msg);
  if (errmsg[0] != '\0')                                              esl_fatal(msg);

  /* Reuse() clears the error and the stop flag; reading resumes where it left off */
  p7_chunkinput_Reuse(chin);
  if (p7_chunkinput_GetError(chin, &errmsg) != eslOK) esl_fatal(msg);
  if (errmsg[0] != '\0')                              esl_fatal(msg);
  if (p7_chunkinput_Read(chin, chu) != eslOK)         esl_fatal(msg);
  if (chu->offset == 0)                               esl_fatal(msg);

  esl_sqfile_DestroyChunk(fake);
  esl_sqfile_DestroyChunk(chu);
  p7_chunkinput_Destroy(chin);
  esl_sqfile_Close(sqfp);
  remove(tmpfile);
}


/* utest_threaded()
 *
 * <nthreads> workers parse a file in parallel. Without errors, they
 * see every sequence once. With two bad records, the reported error
 * is the earlier one, as a serial read would report it.
 */
struct utest_worker_s {
  P7_CHUNKINPUT    *chin;
  ESL_SQFILE       *chunkfp;
  ESL_SQFILE_CHUNK *chu;
  ESL_SQ           *sq;
  int               nseq;
};

static void *
utest_worker(void *arg)
{
  struct utest_worker_s *w = (struct utest_worker_s *) arg;
  int status;

  while ((status = p7_chunkinput_Read(w->chin, w->chu)) == eslOK)
    {
      if (esl_sqfile_SetChunk(w->chunkfp, w->chu) != eslOK) esl_fatal("utest_worker: SetChunk failed");
      while ((status = esl_sqfile_Read(w->chunkfp, w->sq)) == eslOK) { w->nseq++; esl_sq_Reuse(w->sq); }
      if (status != eslEOF)
        {
          esl_sq_Reuse(w->sq);
          if (p7_chunkinput_SetError(w->chin, w->chu, status, esl_sqfile_GetErrorBuf(w->chunkfp)) != eslOK) esl_fatal("utest_worker: SetError failed");
        }
    }
  if (status != eslEOF) esl_fatal("utest_worker: Read failed");
  return NULL;
}

static void
utest_threaded(ESL_RANDOMNESS *rng, ESL_ALPHABET *abc, int nthreads)
{
  char                   msg[]     = "p7_chunkinput threaded unit test failed";
  int                    ntrials   = 10;
  int                    nseq      = 400;
  struct utest_worker_s *w         = NULL;
  pthread_t             *tid       = NULL;
  char                   tmpfile[32];
  char                   expect[64];
  FILE                  *fp        = NULL;
  ESL_SQFILE            *sqfp      = NULL;
  P7_CHUNKINPUT         *chin      = NULL;
  const char            *errmsg    = NULL;
  off_t                  badoff;
  int                    bad1, bad2;
  int                    trial, t, n;
  int                    status;

  ESL_ALLOC(w,   sizeof(struct utest_worker_s) * nthreads);
  ESL_ALLOC(tid, sizeof(pthread_t)             * nthreads);

  for (trial = 0; trial < ntrials; trial++)
    {
      /* Trial 0 has no errors. Otherwise, two bad records in the back
       * half of the file; at >= 50 residues per record, they're well
       * past the first chunk (<= 2000 bytes + one record), so the
       * error message gives a byte offset, not a line number.
       */
      bad1 = (trial == 0 ? -1 : nseq/2 + esl_rnd_Roll(rng, nseq/4));
      bad2 = (trial == 0 ? -1 : bad1 + 1 + esl_rnd_Roll(rng, nseq - bad1 - 1));

      strcpy(tmpfile, "p7tmpXXXXXX");
      if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
      write_test_fasta(rng, fp, nseq, bad1, bad2, &badoff);
      fclose(fp);

      if (esl_sqfile_OpenDigital(abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
      if ((chin = p7_chunkinput_Create(sqfp, 1 + esl_rnd_Roll(rng, 2000))) == NULL)    esl_fatal(msg);

      for (t = 0; t < nthreads; t++)
        {
          w[t].chin = chin;
          w[t].nseq = 0;
          w[t].sq   = esl_sq_CreateDigital(abc);
          if ((w[t].chu = esl_sqfile_CreateChunk())              == NULL)  esl_fatal(msg);
          if (esl_sqfile_CreateChunkParser(sqfp, &(w[t].chunkfp)) != eslOK) esl_fatal(msg);
        }

      for (t = 0; t < nthreads; t++)
        if (pthread_create(&(tid[t]), NULL, utest_worker, &(w[t])) != 0) esl_fatal(msg);
      for (t = 0; t < nthreads; t++)
        if (pthread_join(tid[t], NULL) != 0) esl_fatal(msg);

      for (n = 0, t = 0; t < nthreads; t++) n += w[t].nseq;

      status = p7_chunkinput_GetError(chin, &errmsg);
      if (trial == 0)
        {
          if (status != eslOK) esl_fatal(msg);
          if (n != nseq)       esl_fatal(msg);
        }
      else
        {
          if (status != eslEFORMAT)                         esl_fatal(msg);
          if (strstr(errmsg, "illegal character 1") == NULL) esl_fatal(msg);
          snprintf(expect, 64, " at byte offset: %" PRId64, (int64_t) badoff);
          if (strlen(errmsg) < strlen(expect) || strcmp(errmsg + strlen(errmsg) - strlen(expect), expect) != 0) esl_fatal(msg);
          if (n >= nseq) esl_fatal(msg);
        }

      for (t = 0; t < nthreads; t++)
        {
          esl_sqfile_Close(w[t].chunkfp);
          esl_sqfile_DestroyChunk(w[t].chu);
          esl_sq_Destroy(w[t].sq);
        }
      p7_chunkinput_Destroy(chin);
      esl_sqfile_Close(sqfp);
      remove(tmpfile);
    }

  free(w);
  free(tid);
  return;

 ERROR:
  esl_fatal(msg);
}
#endif // p7CHUNKINPUT_TESTDRIVE

#else // ! HMMER_THREADS
/* Without threads, provide some nothingness to prevent the compiler
 * from complaining about an empty translation unit, and Mac OS/X
 * ranlib about a .o file that "has no symbols".
 */
void p7_chunkinput_DoAbsolutelyNothing(void) { return; }
#endif // HMMER_THREADS



/*****************************************************************
 * 3. Test driver
 *****************************************************************/
#ifdef p7CHUNKINPUT_TESTDRIVE

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_random.h"

#include "hmmer.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                             docgroup*/
  { "-h",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",  0 },
  { "--version", eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL, NULL, "show version information and exit",     0 },
  { "-s",        eslARG_INT,      "0",  NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",         0 },
  { "-t",        eslARG_INT,      "4",  NULL, "n>0", NULL,  NULL, NULL, "use <n> threads in the threaded test",  0 },
  { 0,0,0,0,0,0,0,0,0,0},
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for P7_CHUNKINPUT";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go  = p7_CreateDefaultApp("p7_chunkinput_utest", options, 0, argc, argv, banner, usage);
#ifdef HMMER_THREADS
  ESL_RANDOMNESS *rng = esl_randomness_Create(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abc = esl_alphabet_Create(eslAMINO);

  fprintf(stderr, "## %s\n", argv[0]);
  fprintf(stderr, "#  rng seed = %" PRIu32 "\n", esl_randomness_GetSeed(rng));

  utest_serial  (rng, abc);
  utest_errors  (rng, abc);
  utest_threaded(rng, abc, esl_opt_GetInteger(go, "-t"));

  fprintf(stderr, "#  status = ok\n");

  esl_alphabet_Destroy(abc);
  esl_randomness_Destroy(rng);
#else
  fprintf(stderr, "## %s\n", argv[0]);
  fprintf(stderr, "#  (no threads; nothing to test)\n");
  fprintf(stderr, "#  status = ok\n");
#endif
  esl_getopts_Destroy(go);
  return 0;
}
#endif // p7CHUNKINPUT_TESTDRIVE
