// [[Rcpp::depends(Rcpp)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// ═════════════════════════════════════════════════════════════════════════
//  Null Alleles module - pairwise FST / FST-ENA and DCSE / DCSE-INA.
//  Same formulas and same order of summation as the former R code
//  (loci in the order of the data, alleles in ascending order, one
//  accumulator per pair), so the results are identical; only the speed changes.
//  Flat input layout: for locus l (0-based) with offset off[l], allele a
//  (0-based among the A[l] alleles observed at that locus, ascending) and
//  population p: index (off[l] + a) * P + p.
// ═════════════════════════════════════════════════════════════════════════

static inline double sum2(double a, double b) {
  return (double)((long double)a + (long double)b);   // R's sum() accumulates in long double
}

// Weir & Cockerham (1984) components for ONE allele and TWO populations (r = 2).
// Returns false when the former R function returned (0, 0, 0).
static inline bool weir2(double ni1, double nA1, double AA1,
                         double ni2, double nA2, double AA2,
                         double &s2P, double &s2I, double &s2G) {
  const double r = 2.0;
  const double N_tot = sum2(ni1, ni2);
  const double N2 = sum2(ni1 * ni1, ni2 * ni2);
  s2P = s2I = s2G = 0.0;
  if (N_tot == 0.0) return false;
  const double nc = (N_tot - N2 / N_tot) / (r - 1.0);
  if (nc <= 0.0 || N_tot - r <= 0.0) return false;
  const double snA = sum2(nA1, nA2);
  const double a1 = ni1 > 0 ? (nA1 * nA1) / (2.0 * ni1) : 0.0;
  const double a2 = ni2 > 0 ? (nA2 * nA2) / (2.0 * ni2) : 0.0;
  const double s2A = sum2(a1, a2);
  const double sAA = sum2(AA1, AA2);
  const double MSG = (0.5 * snA - sAA) / N_tot;
  const double MSI = (0.5 * snA + sAA - s2A) / (N_tot - r);
  const double MSP = (s2A - 0.5 * (snA * snA) / N_tot) / (r - 1.0);
  s2P = (MSP - MSI) / (2.0 * nc);
  s2I = 0.5 * (MSI - MSG);
  s2G = MSG;
  return true;
}

// [[Rcpp::export]]
List na_fst_pairwise_cpp(int P, int L, IntegerVector A, IntegerVector off,
                         IntegerMatrix nir, IntegerMatrix nic,
                         NumericVector gfo, NumericVector hii, NumericVector pf,
                         NumericMatrix rd) {
  const int npairs = P * (P - 1) / 2;
  NumericMatrix s12(P, P), s32(P, P), s12c(P, P), s32c(P, P);
  NumericMatrix s1r(npairs, L), s3r(npairs, L), s1e(npairs, L), s3e(npairs, L);
  std::vector<int> pi_of(npairs), pj_of(npairs);
  { int k = 0; for (int i = 0; i < P - 1; i++) for (int j = i + 1; j < P; j++) { pi_of[k] = i; pj_of[k] = j; k++; } }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
  for (int k = 0; k < npairs; k++) {
    const int ii = pi_of[k], jj = pj_of[k];
    double a12 = 0, a32 = 0, a12c = 0, a32c = 0;
    for (int l = 0; l < L; l++) {
      const double ni_ri = nir(l, ii), ni_rj = nir(l, jj);
      const double ni_ci = nic(l, ii), ni_cj = nic(l, jj);
      const double N_r = ni_ri + ni_rj, N2_r = ni_ri * ni_ri + ni_rj * ni_rj;
      const double N_c = ni_ci + ni_cj, N2_c = ni_ci * ni_ci + ni_cj * ni_cj;
      const double nc_r = (N_r > 0 && ni_ri > 0 && ni_rj > 0) ? (N_r - N2_r / N_r) : 0.0;
      const double nc_c = (N_c > 0 && ni_ci > 0 && ni_cj > 0) ? (N_c - N2_c / N_c) : 0.0;
      const double rdi = rd(l, ii), rdj = rd(l, jj);
      double l1r = 0, l3r = 0, l1e = 0, l3e = 0;
      for (int a = 0; a < A[l]; a++) {
        const size_t bi = (size_t)(off[l] + a) * P + ii, bj = (size_t)(off[l] + a) * P + jj;
        double s2P, s2I, s2G;
        if (nc_r > 0) {
          weir2(ni_ri, gfo[bi] * 2.0 * ni_ri, hii[bi], ni_rj, gfo[bj] * 2.0 * ni_rj, hii[bj], s2P, s2I, s2G);
          a12 += s2P * nc_r; a32 += (s2P + s2I + s2G) * nc_r;
          l1r += s2P * nc_r;  l3r += (s2P + s2I + s2G) * nc_r;
        }
        if (nc_c > 0) {
          const double pfi = pf[bi], pfj = pf[bj], AAi = hii[bi], AAj = hii[bj];
          const double di = pfi + 2.0 * rdi, dj = pfj + 2.0 * rdj;
          const double AAci = (AAi > 0 && di > 0) ? AAi * (pfi / di) : 0.0;
          const double AAcj = (AAj > 0 && dj > 0) ? AAj * (pfj / dj) : 0.0;
          weir2(ni_ci, pfi * 2.0 * ni_ci, AAci, ni_cj, pfj * 2.0 * ni_cj, AAcj, s2P, s2I, s2G);
          a12c += s2P * nc_c; a32c += (s2P + s2I + s2G) * nc_c;
          l1e += s2P * nc_c;  l3e += (s2P + s2I + s2G) * nc_c;
        }
      }
      s1r(k, l) = l1r; s3r(k, l) = l3r; s1e(k, l) = l1e; s3e(k, l) = l3e;
    }
    s12(ii, jj) = a12; s32(ii, jj) = a32; s12c(ii, jj) = a12c; s32c(ii, jj) = a32c;
  }
  return List::create(_["s12p"] = s12, _["s32p"] = s32, _["s12pc"] = s12c, _["s32pc"] = s32c,
                      _["s1_raw_ml"] = s1r, _["s3_raw_ml"] = s3r,
                      _["s1_ena_ml"] = s1e, _["s3_ena_ml"] = s3e);
}

// Cavalli-Sforza & Edwards chord distance between two populations at one locus.
// Sum over the alleles present in both, in ascending allele order, then (INA) the null allele last.
static inline double cs_dist(const double *fi, const double *fj, int A, int P,
                             size_t base, int ii, int jj, bool ina, double rdi, double rdj) {
  double csprod = 0.0;
  for (int a = 0; a < A; a++) {
    const double x = fi[(base + a) * P + ii], y = fj[(base + a) * P + jj];
    if (x > 0 && y > 0) csprod += std::sqrt(x * y);
  }
  if (ina && rdi > 0 && rdj > 0) csprod += std::sqrt(rdi * rdj);
  if (csprod > 1.0) return NA_REAL;
  return (2.0 / 3.14159265358979323846) * std::sqrt(2.0 * (1.0 - csprod));
}

// [[Rcpp::export]]
List na_dc_pairwise_cpp(int P, int L, IntegerVector A, IntegerVector off,
                        IntegerMatrix ni_r, IntegerMatrix ni_c, IntegerMatrix nga,
                        NumericVector gfo, NumericVector pf, NumericMatrix rd) {
  const int npairs = P * (P - 1) / 2;
  NumericMatrix sum_raw(P, P), sum_ina(P, P);
  IntegerMatrix nloc(P, P), nloc_c(P, P);
  NumericMatrix dc_raw(npairs, L), dc_ina(npairs, L);
  std::fill(dc_raw.begin(), dc_raw.end(), NA_REAL);
  std::fill(dc_ina.begin(), dc_ina.end(), NA_REAL);
  std::vector<int> pi_of(npairs), pj_of(npairs);
  { int k = 0; for (int i = 0; i < P - 1; i++) for (int j = i + 1; j < P; j++) { pi_of[k] = i; pj_of[k] = j; k++; } }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
  for (int k = 0; k < npairs; k++) {
    const int ii = pi_of[k], jj = pj_of[k];
    double sr = 0, si = 0; int nr = L, nc = L;
    for (int l = 0; l < L; l++) {
      if (ni_r(l, ii) > 0 && ni_r(l, jj) > 0 && nga(l, ii) > 0 && nga(l, jj) > 0) {
        const double d = cs_dist(gfo.begin(), gfo.begin(), A[l], P, off[l], ii, jj, false, 0, 0);
        if (!NumericVector::is_na(d)) { sr += d; dc_raw(k, l) = d; } else nr--;
      } else nr--;
      if (ni_c(l, ii) > 0 && ni_c(l, jj) > 0) {
        const double d = cs_dist(pf.begin(), pf.begin(), A[l], P, off[l], ii, jj, true, rd(l, ii), rd(l, jj));
        if (!NumericVector::is_na(d)) { si += d; dc_ina(k, l) = d; } else nc--;
      } else nc--;
    }
    sum_raw(jj, ii) = sr; sum_ina(jj, ii) = si; nloc(jj, ii) = nr; nloc_c(jj, ii) = nc;
  }
  return List::create(_["sum_raw"] = sum_raw, _["sum_ina"] = sum_ina,
                      _["nloc_eff"] = nloc, _["nloc_eff_c"] = nloc_c,
                      _["dc_raw_ml"] = dc_raw, _["dc_ina_ml"] = dc_ina);
}
