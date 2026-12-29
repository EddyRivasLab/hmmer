/* P7_CHUNKINPUT
 *
 * A target sequence file that worker threads share,
 * reading it in chunks.
 */
#ifndef P7_CHUNKINPUT_INCLUDED
#define P7_CHUNKINPUT_INCLUDED
#ifdef HMMER_THREADS

#include <pthread.h>
#include <sys/types.h>

#include "easel.h"
#include "esl_sqfile.h"

typedef struct {
  pthread_mutex_t  mutex;                  // guards everything below while workers are running
  ESL_SQFILE      *dbfp;                   // target db; workers take turns reading chunks from it. A copy of caller's ptr, not owned.
  int64_t          chunksize;              // minimum chunk size, in bytes
  int              stop;                   // TRUE: issue no more chunks (at EOF, or after an error)
  int              status;                 // eslOK, or the status of the earliest error a worker found in its chunk
  off_t            offset;                 //   ... the input offset of the chunk it's in; -1 if none
  char             errbuf[eslERRBUFSIZE];  //   ... and its error message; "" if none
} P7_CHUNKINPUT;

extern P7_CHUNKINPUT *p7_chunkinput_Create  (ESL_SQFILE *dbfp, int64_t chunksize);
extern void           p7_chunkinput_Reuse   (P7_CHUNKINPUT *chin);
extern void           p7_chunkinput_Destroy (P7_CHUNKINPUT *chin);

extern int            p7_chunkinput_Read    (P7_CHUNKINPUT *chin, ESL_SQFILE_CHUNK *chu);
extern int            p7_chunkinput_SetError(P7_CHUNKINPUT *chin, const ESL_SQFILE_CHUNK *chu, int errcode, const char *errmsg);
extern int            p7_chunkinput_GetError(const P7_CHUNKINPUT *chin, const char **opt_errmsg);

#endif // HMMER_THREADS
#endif // P7_CHUNKINPUT_INCLUDED
