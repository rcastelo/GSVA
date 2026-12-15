#include <R.h>
#include <Rinternals.h>
#include <stdint.h>
#include <string.h>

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
 * 'tkey' of 'n' elements */
static void
radix_sort_idx(int* idx, uint64_t* key, int* tidx, uint64_t* tkey, int n,
               int nbytes) {
  size_t count[256];

  for (int b=0; b < nbytes; b++) {
    int    shift = 8 * b;
    size_t pos = 0;

    memset(count, 0, sizeof(count));
    for (int i=0; i < n; i++)
      count[(key[i] >> shift) & 0xff]++;
    if (n == 0 || count[(key[0] >> shift) & 0xff] == (size_t) n)
      continue;

    for (int v=0; v < 256; v++) {
      size_t c = count[v];

      count[v] = pos;
      pos += c;
    }
    for (int i=0; i < n; i++) {
      size_t p = count[(key[i] >> shift) & 0xff]++;

      tidx[p] = idx[i];
      tkey[p] = key[i];
    }
    memcpy(idx, tidx, n * sizeof(int));
    memcpy(key, tkey, n * sizeof(uint64_t));
  }
}

/* calculate the ranks of the nonzero values of each column of an
 * SVT_SparseMatrix object, given by its list of leaves 'svtR', as rank()
 * gives them with ties.method="last" and na.last=TRUE: the non-missing
 * values take the first ranks in ascending order, ties in reverse order of
 * appearance, and the missing values the last ranks in order of appearance.
 * each leaf of the returned list has the integer ranks and the offsets of
 * the input leaf, which it shares with it. 'lacunar' leaves, which have no
 * values because all their nonzero values are equal to 1, are all ties.
 * the ranks are calculated with a stable radix sort of the indices of the
 * values, taken in reverse order, which allocates only the ranks, besides
 * buffers for the longest column, while rank() takes several temporary
 * vectors for each column */
SEXP
colranks_svt_last_R(SEXP svtR) {
  R_xlen_t  nc;
  int       maxn=1;
  int*      idx;
  int*      tidx;
  uint64_t* key;
  uint64_t* tkey;
  SEXP      ranksR;

  if (svtR == R_NilValue) /* the SVT of a matrix with only zeros is NULL */
    return(R_NilValue);

  nc = XLENGTH(svtR);
  for (R_xlen_t j=0; j < nc; j++) {
    SEXP leaf = VECTOR_ELT(svtR, j);

    if (leaf != R_NilValue && XLENGTH(VECTOR_ELT(leaf, 1)) > maxn)
      maxn = (int) XLENGTH(VECTOR_ELT(leaf, 1));
  }

  idx = (int*) R_alloc(maxn, sizeof(int));
  tidx = (int*) R_alloc(maxn, sizeof(int));
  key = (uint64_t*) R_alloc(maxn, sizeof(uint64_t));
  tkey = (uint64_t*) R_alloc(maxn, sizeof(uint64_t));

  ranksR = PROTECT(allocVector(VECSXP, nc));
  for (R_xlen_t j=0; j < nc; j++) {
    SEXP leaf = VECTOR_ELT(svtR, j);
    SEXP valsR, rnksR, rleaf;
    int  n, m=0, nbytes=8;
    int* rnks;

    if (leaf == R_NilValue)
      continue;

    valsR = VECTOR_ELT(leaf, 0);
    n = (int) XLENGTH(VECTOR_ELT(leaf, 1));
    rnksR = PROTECT(allocVector(INTSXP, n));
    rnks = INTEGER(rnksR);

    if (valsR == R_NilValue) { /* lacunar leaf, all ties */
      for (int i=0; i < n; i++)
        rnks[i] = n - i;
    } else {
      if (TYPEOF(valsR) == REALSXP) {
        const double* x = REAL(valsR);

        for (int i=n-1; i >= 0; i--)
          if (!ISNAN(x[i])) {
            idx[m] = i;
            key[m++] = dbl_radix_key(x[i]);
          }
      } else if (TYPEOF(valsR) == INTSXP) {
        const int* x = INTEGER(valsR);

        for (int i=n-1; i >= 0; i--)
          if (x[i] != NA_INTEGER) {
            idx[m] = i;
            key[m++] = (uint32_t) x[i] ^ (uint32_t) 0x80000000;
          }
        nbytes = 4;
      } else
        error("the values of an SVT_SparseMatrix object to rank should be integer or double");

      radix_sort_idx(idx, key, tidx, tkey, m, nbytes);
      for (int k=0; k < m; k++)
        rnks[idx[k]] = k + 1;

      if (m < n) { /* missing values */
        int r = m;

        if (TYPEOF(valsR) == REALSXP) {
          const double* x = REAL(valsR);

          for (int i=0; i < n; i++)
            if (ISNAN(x[i]))
              rnks[i] = ++r;
        } else {
          const int* x = INTEGER(valsR);

          for (int i=0; i < n; i++)
            if (x[i] == NA_INTEGER)
              rnks[i] = ++r;
        }
      }
    }

    rleaf = PROTECT(allocVector(VECSXP, XLENGTH(leaf)));
    SET_VECTOR_ELT(rleaf, 0, rnksR);
    for (R_xlen_t e=1; e < XLENGTH(leaf); e++)
      SET_VECTOR_ELT(rleaf, e, VECTOR_ELT(leaf, e));
    SET_VECTOR_ELT(ranksR, j, rleaf);
    UNPROTECT(2); /* rnksR, rleaf */
  }

  UNPROTECT(1); /* ranksR */

  return(ranksR);
}
