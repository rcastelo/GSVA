#include <R.h>
#include <Rinternals.h>
#include <stdint.h>
#include <string.h>

/* the ranks of the columns are calculated by several threads with OpenMP,
 * when src/Makevars compiles with it, as it does on Linux, and otherwise with
 * POSIX threads, as on macOS and Windows, or in one thread when configure
 * defines GSVA_NO_THREADS, because POSIX threads did not compile */
#ifdef _OPENMP
/* <Rinternals.h> defines macro match that may break <omp.h> with clang */
#undef match
#include <omp.h>
#elif !defined(GSVA_NO_THREADS)
#include <pthread.h>
#endif

/* key of a double value whose order as an unsigned integer is the numeric
 * order of the value, with -0 taken as 0, which compares equal to it */
static R_INLINE uint64_t
dbl_radix_key(double x) {
  uint64_t u;

  if (x == 0)
    x = 0;
  memcpy(&u, &x, sizeof(u));

  return((u >> 63) ? ~u : u ^ ((uint64_t) 1 << 63));
}

/* stable LSD radix sort of the 'n' indices in 'idx' by their keys in 'key',
 * 8 bits per pass over the 'nbytes' lowest bytes of the keys, skipping the
 * passes in which all keys have the same byte, using the buffers 'tidx' and
 * 'tkey' of 'n' elements. the bytes of all the passes are counted in a single
 * read of the keys, which took about 13% less time than counting them in
 * each pass, on single-cell data */
static void
radix_sort_idx(int* idx, uint64_t* key, int* tidx, uint64_t* tkey, int n,
               int nbytes) {
  size_t count[8][256];

  if (n == 0)
    return;

  memset(count, 0, nbytes * sizeof(count[0]));
  for (int i=0; i < n; i++) {
    uint64_t k = key[i];

    for (int b=0; b < nbytes; b++)
      count[b][(k >> (8 * b)) & 0xff]++;
  }

  for (int b=0; b < nbytes; b++) {
    int     shift = 8 * b;
    size_t  pos = 0;
    size_t* cnt = count[b];

    if (cnt[(key[0] >> shift) & 0xff] == (size_t) n)
      continue;

    for (int v=0; v < 256; v++) {
      size_t c = cnt[v];

      cnt[v] = pos;
      pos += c;
    }
    for (int i=0; i < n; i++) {
      size_t p = cnt[(key[i] >> shift) & 0xff]++;

      tidx[p] = idx[i];
      tkey[p] = key[i];
    }
    memcpy(idx, tidx, n * sizeof(int));
    memcpy(key, tkey, n * sizeof(uint64_t));
  }
}

/* what the threads need of each column, taken in the calling thread, since
 * the threads call no function of the R API */
typedef struct {
  const void* vals;  /* NULL for 'lacunar' leaves */
  int*        rnks;  /* NULL for columns without nonzero values */
  int         n;
} RankCol;

typedef struct {
  RankCol*  cols;
  R_xlen_t  nc;
  int       maxn;
  int       isreal;
  R_xlen_t  next;    /* next column to take, shared by the threads */
  int*      idx;     /* sorting buffers, of 'maxn' elements per thread */
  int*      tidx;
  uint64_t* key;
  uint64_t* tkey;
} RankJob;

typedef struct {
  RankJob* job;
  int      tid;      /* index of the thread, from 0 */
} RankThread;

/* number of columns that a thread takes at a time, so that threads with
 * denser columns take fewer of them */
#define RANK_COLS_PER_TAKE 64

/* ranks of the column 'c', as rank() gives them with ties.method="last" and
 * na.last=TRUE: the non-missing values take the first ranks in ascending
 * order, ties in reverse order of appearance, and the missing values the last
 * ranks in order of appearance. the ranks are calculated with a stable radix
 * sort of the indices of the values, taken in reverse order */
static void
rank_col(const RankCol* c, int isreal, int* idx, int* tidx, uint64_t* key,
         uint64_t* tkey) {
  int  n = c->n, m=0, nbytes=8;
  int* rnks = c->rnks;

  if (c->vals == NULL) { /* lacunar leaf, all ties */
    for (int i=0; i < n; i++)
      rnks[i] = n - i;
    return;
  }

  if (isreal) {
    const double* x = (const double*) c->vals;

    for (int i=n-1; i >= 0; i--)
      if (!ISNAN(x[i])) {
        idx[m] = i;
        key[m++] = dbl_radix_key(x[i]);
      }
  } else {
    const int* x = (const int*) c->vals;

    for (int i=n-1; i >= 0; i--)
      if (x[i] != NA_INTEGER) {
        idx[m] = i;
        key[m++] = (uint32_t) x[i] ^ (uint32_t) 0x80000000;
      }
    nbytes = 4;
  }

  radix_sort_idx(idx, key, tidx, tkey, m, nbytes);
  for (int k=0; k < m; k++)
    rnks[idx[k]] = k + 1;

  if (m < n) { /* missing values */
    int r = m;

    if (isreal) {
      const double* x = (const double*) c->vals;

      for (int i=0; i < n; i++)
        if (ISNAN(x[i]))
          rnks[i] = ++r;
    } else {
      const int* x = (const int*) c->vals;

      for (int i=0; i < n; i++)
        if (x[i] == NA_INTEGER)
          rnks[i] = ++r;
    }
  }
}

/* work of each thread, which takes the columns not taken yet by the others,
 * and sorts them with its own slice of the sorting buffers */
static void*
rank_cols(void* arg) {
  RankJob*  job = ((RankThread*) arg)->job;
  size_t    off = (size_t) ((RankThread*) arg)->tid * job->maxn;
  int*      idx = job->idx + off;
  int*      tidx = job->tidx + off;
  uint64_t* key = job->key + off;
  uint64_t* tkey = job->tkey + off;

  for (;;) {
#if !defined(_OPENMP) && defined(GSVA_NO_THREADS)
    R_xlen_t j0 = job->next;
    job->next += RANK_COLS_PER_TAKE;
#else
    R_xlen_t j0 = __atomic_fetch_add(&job->next, RANK_COLS_PER_TAKE,
                                     __ATOMIC_RELAXED);
#endif
    R_xlen_t j1 = j0 + RANK_COLS_PER_TAKE < job->nc ?
                  j0 + RANK_COLS_PER_TAKE : job->nc;

    if (j0 >= job->nc)
      break;
    for (R_xlen_t j=j0; j < j1; j++)
      if (job->cols[j].rnks != NULL)
        rank_col(&job->cols[j], job->isreal, idx, tidx, key, tkey);
  }

  return(NULL);
}

/* calculate the ranks of the nonzero values of each column of an
 * SVT_SparseMatrix object, given by its list of leaves 'svtR', as rank()
 * gives them with ties.method="last" and na.last=TRUE, using 'nthreadsR'
 * threads. each leaf of the returned list has the integer ranks and the
 * offsets of the input leaf, which it shares with it. 'lacunar' leaves, which
 * have no values because all their nonzero values are equal to 1, are all
 * ties. the R objects of the result and the sorting buffers of the threads,
 * for the longest column, are allocated in this thread, before the threads
 * start, which then only fill the ranks, while rank() takes several temporary
 * vectors for each column. with 10 threads, ranking one million cells took
 * 2.3 s, against 20.9 s in one thread with the sort counting the bytes in
 * each pass, as measured on macOS */
SEXP
colranks_svt_last_R(SEXP svtR, SEXP nthreadsR) {
  int         nthreads = asInteger(nthreadsR);
  int         type = NILSXP;
  R_xlen_t    nc;
  RankCol*    cols;
  RankThread* threads;
  RankJob     job;
  SEXP        ranksR;

  if (svtR == R_NilValue) /* the SVT of a matrix with only zeros is NULL */
    return(R_NilValue);
  if (nthreads == NA_INTEGER || nthreads < 1)
    nthreads = 1;

  nc = XLENGTH(svtR);
  cols = (RankCol*) R_alloc(nc, sizeof(RankCol));
  job.cols = cols;
  job.nc = nc;
  job.maxn = 1;
  job.next = 0;

  ranksR = PROTECT(allocVector(VECSXP, nc));
  for (R_xlen_t j=0; j < nc; j++) {
    SEXP leaf = VECTOR_ELT(svtR, j);
    SEXP valsR, rnksR, rleaf;
    int  n;

    cols[j].rnks = NULL;
    if (leaf == R_NilValue)
      continue;

    valsR = VECTOR_ELT(leaf, 0);
    n = (int) XLENGTH(VECTOR_ELT(leaf, 1));
    if (valsR != R_NilValue) {
      if (TYPEOF(valsR) != REALSXP && TYPEOF(valsR) != INTSXP)
        error("the values of an SVT_SparseMatrix object to rank should be integer or double");
      if (type != NILSXP && TYPEOF(valsR) != type)
        error("the values of an SVT_SparseMatrix object to rank should all be of the same type");
      type = TYPEOF(valsR);
    }
    if (n > job.maxn)
      job.maxn = n;

    rnksR = PROTECT(allocVector(INTSXP, n));
    rleaf = PROTECT(allocVector(VECSXP, XLENGTH(leaf)));
    SET_VECTOR_ELT(rleaf, 0, rnksR);
    for (R_xlen_t e=1; e < XLENGTH(leaf); e++)
      SET_VECTOR_ELT(rleaf, e, VECTOR_ELT(leaf, e));
    SET_VECTOR_ELT(ranksR, j, rleaf);
    UNPROTECT(2); /* rnksR, rleaf */

    cols[j].vals = valsR == R_NilValue ? NULL :
                   (type == REALSXP ? (const void*) REAL(valsR) :
                                      (const void*) INTEGER(valsR));
    cols[j].rnks = INTEGER(rnksR);
    cols[j].n = n;
  }
  job.isreal = type != INTSXP;

#if !defined(_OPENMP) && defined(GSVA_NO_THREADS)
  nthreads = 1;
#endif
  if (nthreads > nc)
    nthreads = nc > 0 ? (int) nc : 1;
  job.idx = (int*) R_alloc((size_t) nthreads * job.maxn, sizeof(int));
  job.tidx = (int*) R_alloc((size_t) nthreads * job.maxn, sizeof(int));
  job.key = (uint64_t*) R_alloc((size_t) nthreads * job.maxn,
                                sizeof(uint64_t));
  job.tkey = (uint64_t*) R_alloc((size_t) nthreads * job.maxn,
                                 sizeof(uint64_t));
  threads = (RankThread*) R_alloc(nthreads, sizeof(RankThread));
  for (int t=0; t < nthreads; t++) {
    threads[t].job = &job;
    threads[t].tid = t;
  }

  /* the columns that threads not started would take are taken by the
   * others, including this one */
#ifdef _OPENMP
  #pragma omp parallel num_threads(nthreads)
  rank_cols(&threads[omp_get_thread_num()]);
#elif defined(GSVA_NO_THREADS)
  rank_cols(&threads[0]);
#else
  if (nthreads == 1)
    rank_cols(&threads[0]);
  else {
    pthread_t* tids = (pthread_t*) R_alloc(nthreads - 1, sizeof(pthread_t));
    int        started = 0;

    for (int t=1; t < nthreads; t++, started++)
      if (pthread_create(&tids[t-1], NULL, rank_cols, &threads[t]) != 0)
        break;
    rank_cols(&threads[0]);
    for (int t=0; t < started; t++)
      pthread_join(tids[t], NULL);
  }
#endif

  UNPROTECT(1); /* ranksR */

  return(ranksR);
}
