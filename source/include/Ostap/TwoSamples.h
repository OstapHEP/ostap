// ============================================================================
#ifndef OSTAP_TWOSAMPLES_H
#define OSTAP_TWOSAMPLES_H 1
// ============================================================================
#include "Ostap/ECDF.h"
// ============================================================================
/** @file Ostap/TwoSamples.h
 *  @brief Collection of non-parametric two-sample goodness-of-fit test statistics.
 *
 *  This header provides non-parametric statistics comparing two empirical
 *  cumulative distribution functions (unweighted ECDF or weighted WECDF).
 *
 *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
 *  @date 2026-02-22
 */
// ============================================================================
namespace Ostap
{
  // ==========================================================================
  namespace Math
  {
    // ========================================================================
    // Forward declarations
    // ========================================================================
    class  ECDF ;
    class WECDF ;
    // ========================================================================
    /** @brief Kolmogorov-Smirnov two-sample statistic (\f$D\f$).
     *
     *  Calculates the supremum difference between two empirical CDFs:
     *  \f[ D = \sup_x |F_1(x) - F_2(x)| \f]
     *
     *  @see https://en.wikipedia.org/wiki/Kolmogorov%E2%80%93Smirnov_test
     *  @note Kolmogorov, A.N. (1933). "Sulla determinazione empirica di una legge di distribuzione".
     *        Giornale dell'Istituto Italiano degli Attuari, 4: 83–91.
     *  @note Smirnov, N.V. (1939). "On the estimation of the discrepancy between empirical curves of distribution".
     *        Rec. Math. (Matematicheskii Sbornik) N.S., 6(48): 3–26.
     */
    double kolmogorov_smirnov ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double kolmogorov_smirnov ( const WECDF& e1 , const WECDF& e2 ) ;
    double kolmogorov_smirnov ( const ECDF&  e1 , const WECDF& e2 ) ;
    double kolmogorov_smirnov ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Kuiper's two-sample test statistic (\f$V\f$).
     *
     *  A variant of the Kolmogorov-Smirnov test invariant under cyclic transformations:
     *  \f[ V = D^+ + D^- = \sup_x (F_1(x) - F_2(x)) + \sup_x (F_2(x) - F_1(x)) \f]
     *
     *  @see https://en.wikipedia.org/wiki/Kuiper%27s_test
     *  @note Kuiper, N.H. (1960). "Tests concerning random points on a circle".
     *        Proceedings of the Koninklijke Nederlandse Akademie van Wetenschappen, Series A, 63: 38–47.
     */
    double kuiper             ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double kuiper             ( const WECDF& e1 , const WECDF& e2 ) ;
    double kuiper             ( const ECDF&  e1 , const WECDF& e2 ) ;
    double kuiper             ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Cramér-von Mises two-sample statistic (\f$T\f$ or \f$W^2\f$).
     *
     *  Integrated squared difference between two empirical CDFs with respect to pooled CDF \f$H(x)\f$:
     *  \f[ T = \int_{-\infty}^{\infty} (F_1(x) - F_2(x))^2 dH(x) \f]
     *
     *  @see https://en.wikipedia.org/wiki/Cram%C3%A9r%E2%80%93von_Mises_criterion
     *  @note Cramér, H. (1928). "On the composition of elementary errors". Skandinavisk Aktuarietidskrift, 11: 13–74.
     *  @note von Mises, R.E. (1931). "Wahrscheinlichkeitsrechnung und ihre Anwendung in der Statistik und theoretischen Physik".
     */
    double cramer_von_mises   ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double cramer_von_mises   ( const WECDF& e1 , const WECDF& e2 ) ;
    double cramer_von_mises   ( const ECDF&  e1 , const WECDF& e2 ) ;
    double cramer_von_mises   ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Anderson-Darling two-sample statistic (\f$A^2\f$).
     *
     *  Weighted integrated squared difference giving higher weight to distribution tails:
     *  \f[ A^2 = \int_{-\infty}^{\infty} \frac{(F_1(x) - F_2(x))^2}{H(x)(1 - H(x))} dH(x) \f]
     *
     *  @param eps Threshold to clip \f$H(x)\f$ into \f$[\epsilon, 1-\epsilon]\f$ avoiding division by zero.
     *
     *  @see https://en.wikipedia.org/wiki/Anderson%E2%80%93Darling_test
     *  @note Anderson, T.W., Darling, D.A. (1952). "Asymptotic theory of certain 'goodness of fit' criteria based on stochastic processes".
     *        The Annals of Mathematical Statistics, 23(2): 193–212.
     */
    double anderson_darling   ( const ECDF&  e1 , const ECDF&  e2 , const double eps = 1e-12 ) ;
    double anderson_darling   ( const WECDF& e1 , const WECDF& e2 , const double eps = 1e-12 ) ;
    double anderson_darling   ( const ECDF&  e1 , const WECDF& e2 , const double eps = 1e-12 ) ;
    double anderson_darling   ( const WECDF& e1 , const ECDF&  e2 , const double eps = 1e-12 ) ;
    // ========================================================================
    /** @brief Berk-Jones two-sample statistic (\f$R_{BJ}\f$).
     *
     *  Likelihood ratio-based statistic defined as maximum pointwise Kullback-Leibler divergence:
     *  \f[ R_{BJ} = \sup_x \max \left( K(F_1(x), H(x)), K(F_2(x), H(x)) \right) \f]
     *
     *  @param eps Threshold to clip CDF values into \f$[\epsilon, 1-\epsilon]\f$ avoiding \f$\ln(0)\f$.
     *
     *  @see https://en.wikipedia.org/wiki/Berk%E2%80%93Jones_statistic
     *  @note Berk, R.H., Jones, L.L. (1979). "Goodness-of-fit statistics based on maximum likelihood ratios".
     *        Z. Wahrscheinlichkeitstheorie verw. Gebiete, 47(1): 47–59.
     */
    double berk_jones         ( const ECDF&  e1 , const ECDF&  e2 , const double eps = 1e-12 ) ;
    double berk_jones         ( const WECDF& e1 , const WECDF& e2 , const double eps = 1e-12 ) ;
    double berk_jones         ( const ECDF&  e1 , const WECDF& e2 , const double eps = 1e-12 ) ;
    double berk_jones         ( const WECDF& e1 , const ECDF&  e2 , const double eps = 1e-12 ) ;
    // ========================================================================
    /** @brief Zhang-Wu \f$Z_A\f$ two-sample test statistic (sign-aligned for GoF drivers).
     *
     *  Original unweighted formula (Zhang & Wu 2007, Eq. 2.2*, where small values reject \f$H_0\f$):
     *  \f[ Z_A^{\mathrm{orig}} = -\sum_{m=1}^{N} \sum_{i=1}^{k} n_i
     *      \frac{F_{im}\log F_{im} + (1 - F_{im})\log(1 - F_{im})}{(m - 0.5)(N - m + 0.5)} \f]
     *  In Ostap, the sign is flipped (\f$Z_A = -Z_A^{\mathrm{orig}}\f$) so that smaller values indicate
     *  closer distributions (smaller departure from \f$H_0\f$) and larger values indicate stronger
     *  departure.
     *
     *  Weighted extension for @c WECDF (scale-invariant under \f$w \mapsto c w\f$, \f$c > 0\f$):
     *  uses normalized weight shares \f$s_i = W_i / W\f$, midrank-centered shares
     *  \f$u_{i,b} \in (0,1)\f$, \f$u_{\mathrm{pool},b} \in (0,1)\f$, and internal log-clamping
     *  to avoid \f$\log(0)\f$.
     *
     *  @note Zhang, J., Wu, Y. (2007). "k-Sample tests based on the likelihood ratio".
     *        Computational Statistics & Data Analysis, 51: 4682–4691.
     */
    double ZA                 ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double ZA                 ( const WECDF& e1 , const WECDF& e2 ) ;
    double ZA                 ( const ECDF&  e1 , const WECDF& e2 ) ;
    double ZA                 ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Zhang-Wu \f$Z_C\f$ two-sample test statistic (sign-aligned for GoF drivers).
     *
     *  Original unweighted formula (Zhang & Wu 2007, Eq. 2.3*, where small values reject \f$H_0\f$):
     *  \f[ Z_C^{\mathrm{orig}} = \frac{1}{N} \sum_{i=1}^{k} \sum_{j=1}^{n_i}
     *      \log\!\left(\frac{n_i}{j - 0.5} - 1\right)\log\!\left(\frac{N}{R_{ij} - 0.5} - 1\right) \f]
     *  In Ostap, the sign is negated (\f$Z_C = -Z_C^{\mathrm{orig}}\f$) so that smaller values indicate
     *  smaller departure from \f$H_0\f$ and larger values indicate stronger departure.
     *
     *  Weighted extension for @c WECDF (scale-invariant under \f$w \mapsto c w\f$, \f$c > 0\f$):
     *  replaces raw counts/ranks with dimensionless midrank shares \f$u_{i,b} = (\text{cum}_i + 0.5 b_i)/W_i\f$
     *  and \f$u_{\mathrm{pool},b} = (\text{cum}_P + 0.5 b_P)/W\f$, accumulating block-weighted
     *  \f$b_i \log(1/u_{i,b} - 1)\log(1/u_{\mathrm{pool},b} - 1) / W\f$ with internal guards.
     *
     *  @note Zhang, J., Wu, Y. (2007). "k-Sample tests based on the likelihood ratio".
     *        Computational Statistics & Data Analysis, 51: 4682–4691.
     */
    double ZC                 ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double ZC                 ( const WECDF& e1 , const WECDF& e2 ) ;
    double ZC                 ( const ECDF&  e1 , const WECDF& e2 ) ;
    double ZC                 ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Zhang-Wu \f$Z_K\f$ two-sample test statistic.
     *
     *  Original unweighted formula (Zhang & Wu 2007, Eq. 2.1*, where large values reject \f$H_0\f$):
     *  \f[ Z_K = \max_{1 \le m \le N} \left\{ \sum_{i=1}^{k} n_i
     *      \left[ F_{im}\log\frac{F_{im}}{F_m} + (1 - F_{im})\log\frac{1 - F_{im}}{1 - F_m} \right] \right\} \f]
     *  Smaller values indicate closer distributions; larger values indicate stronger departure.
     *
     *  Weighted extension for @c WECDF (scale-invariant under \f$w \mapsto c w\f$, \f$c > 0\f$):
     *  evaluates \f$\max_b \sum_{i \in \{1,2\}} (W_i / W)\, D_{\mathrm{KL}}(u_{i,b} \,\|\, u_{\mathrm{pool},b})\f$
     *  using midrank-centered shares and internal \f$\log(0)\f$ clamping.
     *
     *  @note Zhang, J., Wu, Y. (2007). "k-Sample tests based on the likelihood ratio".
     *        Computational Statistics & Data Analysis, 51: 4682–4691.
     */
    double ZK                 ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double ZK                 ( const WECDF& e1 , const WECDF& e2 ) ;
    double ZK                 ( const ECDF&  e1 , const WECDF& e2 ) ;
    double ZK                 ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief First Wasserstein distance (\f$W_1\f$ / Earth Mover's Distance).
     *
     *  Calculates the 1st Wasserstein distance between two empirical distributions:
     *  \f[ W_1(F_1, F_2) = \int_{-\infty}^{\infty} |F_1(x) - F_2(x)| \, dx \f]
     *
     *  @see https://en.wikipedia.org/wiki/Wasserstein_metric
     */
    double wasserstein1       ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double wasserstein1       ( const WECDF& e1 , const WECDF& e2 ) ;
    double wasserstein1       ( const ECDF&  e1 , const WECDF& e2 ) ;
    double wasserstein1       ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Second Wasserstein distance (\f$W_2\f$).
     *
     *  Calculates the square root of the integrated squared differences between empirical CDFs:
     *  \f[ W_2(F_1, F_2) = \left( \int_{-\infty}^{\infty} (F_1(x) - F_2(x))^2 \, dx \right)^{1/2} \f]
     *
     *  @see https://en.wikipedia.org/wiki/Wasserstein_metric
     */
    double wasserstein2       ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double wasserstein2       ( const WECDF& e1 , const WECDF& e2 ) ;
    double wasserstein2       ( const ECDF&  e1 , const WECDF& e2 ) ;
    double wasserstein2       ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Rosenblatt-type two-sample test statistic (\f$R\f$).
     *
     *  Calculates cumulative squared discrepancies between two empirical CDFs
     *  evaluated on the pooled sample points:
     *  \f[ R = \sum_i (F_1(x_i) - F_2(x_i))^2 \f]
     *
     *  @see Rosenblatt, M. (1952)
     */
    double rosenblatt         ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double rosenblatt         ( const WECDF& e1 , const WECDF& e2 ) ;
    double rosenblatt         ( const ECDF&  e1 , const WECDF& e2 ) ;
    double rosenblatt         ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    /** @brief Watson's two-sample test statistic (\f$U^2\f$).
     *
     *  A Cramér-von Mises type variant invariant under cyclic transformations:
     *  \f[ U^2 = \int_{-\infty}^{\infty} \left( (F_1(x) - F_2(x)) - \bar{D} \right)^2 dH(x) \f]
     *
     *  @see https://en.wikipedia.org/wiki/Watson_test
     *  @note Watson, G.S. (1961, 1962).
     */
    double watson_u2          ( const ECDF&  e1 , const ECDF&  e2 ) ;
    double watson_u2          ( const WECDF& e1 , const WECDF& e2 ) ;
    double watson_u2          ( const ECDF&  e1 , const WECDF& e2 ) ;
    double watson_u2          ( const WECDF& e1 , const ECDF&  e2 ) ;
    // ========================================================================
    // Rank-based estimators
    // ========================================================================
    /** @brief Mann-Whitney U two-sample test statistic (Wilcoxon rank-sum).
     *
     *  Computes the absolute deviation of the minimum Mann-Whitney count from its
     *  null expectation \f$\mu_U = n_1 n_2 / 2\f$:
     *  \f[ U_1 = \sum_{x \in S_1} R_{S_2}(x), \quad U_2 = n_1 n_2 - U_1, \quad
     *      T_{\mathrm{MW}} = \left| \min(U_1, U_2) - \frac{n_1 n_2}{2} \right| \f]
     *  where \f$R_{S_2}(x)\f$ is the rank count of \f$x\f$ in the other sample.
     *
     *  @param e1 First unweighted sample (@c ECDF).
     *  @param e2 Second unweighted sample (@c ECDF).
     *  @return Centered rank-sum discrepancy (larger values indicate stronger location shift).
     *
     *  @see https://en.wikipedia.org/wiki/Mann%E2%80%93Whitney_U_test
     *  @note Mann, H.B., Whitney, D.R. (1947). "On a test of whether one of two random variables is stochastically larger than the other".
     *        The Annals of Mathematical Statistics, 18(1): 50–60.
     *  @note Wilcoxon, F. (1945). "Individual comparisons by ranking methods".
     *        Biometrics Bulletin, 1(6): 80–83.
     */
    double mann_whitney ( const ECDF& e1 , const ECDF& e2 ) ;
    // ========================================================================
    /** @brief Symmetrized Savage (exponential scores) two-sample test statistic.
     *
     *  Evaluates rank-based exponential scores \f$E_r = \sum_{j=r}^{N} j^{-1}\f$ on the
     *  pooled sample of size \f$N = n_1 + n_2\f$, forming sample sums \f$S_1, S_2\f$ and
     *  returning the weighted contrast:
     *  \f[ T_{\mathrm{Savage}} = \left| \frac{n_2}{N} S_1 - \frac{n_1}{N} S_2 \right| \f]
     *  Particularly sensitive to differences in the right tails of distributions.
     *
     *  @param e1 First unweighted sample (@c ECDF).
     *  @param e2 Second unweighted sample (@c ECDF).
     *  @return Symmetrized Savage score discrepancy.
     *
     *  @note Savage, I.R. (1956). "Contributions to the theory of rank order statistics — the two-sample case".
     *        The Annals of Mathematical Statistics, 27(3): 590–615.
     *  @note Hájek, J., Šidák, Z. (1967). "Theory of Rank Tests". Academic Press.
     */
    double savage ( const ECDF& e1 , const ECDF& e2 ) ;
    // ========================================================================
    /** @brief Ansari-Bradley two-sample scale test statistic.
     *
     *  Nonparametric dispersion test assigning smaller scores near the extremes and
     *  larger scores near the center:
     *  \f[ a(r) = \frac{W_{\mathrm{tot}} + 1}{2} - \left| r_{\mathrm{mid}} - \frac{W_{\mathrm{tot}} + 1}{2} \right| \f]
     *  Returns the standardized two-sided score \f$|W - \mathbb{E}[W]| / \sqrt{\mathrm{Var}(W)}\f$
     *  using weighted midranks across ties (generalizing unweighted counts to @c WECDF).
     *
     *  @see https://en.wikipedia.org/wiki/Ansari%E2%80%93Bradley_test
     *  @note Ansari, A.R., Bradley, R.A. (1960). "Rank-sum tests for dispersions".
     *        The Annals of Mathematical Statistics, 31(4): 1174–1189.
     */
    double ansari_bradley  ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double ansari_bradley  ( const WECDF& e1 , const WECDF& e2 ) ;
    double ansari_bradley  ( const  ECDF& e1 , const WECDF& e2 ) ;
    double ansari_bradley  ( const WECDF& e1 , const  ECDF& e2 ) ;
    // ========================================================================
    /** @brief Siegel-Tukey two-sample scale test statistic.
     *
     *  Nonparametric dispersion test using serpentine alternating ranks from the
     *  boundaries inward (\f$1, 4, 5, 8, \dots\f$ from left; \f$2, 3, 6, 7, \dots\f$ from right),
     *  averaged over tied blocks weighted by entry weights for @c WECDF and standardized
     *  as \f$|W - \mathbb{E}[W]| / \sqrt{\mathrm{Var}(W)}\f$.
     *
     *  @see https://en.wikipedia.org/wiki/Siegel%E2%80%93Tukey_test
     *  @note Siegel, S., Tukey, J.W. (1960). "A nonparametric sum of ranks procedure for relative spread in unpaired samples".
     *        JASA, 55(291): 429–445.
     */
    double siegel_tukey    ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double siegel_tukey    ( const WECDF& e1 , const WECDF& e2 ) ;
    double siegel_tukey    ( const  ECDF& e1 , const WECDF& e2 ) ;
    double siegel_tukey    ( const WECDF& e1 , const  ECDF& e2 ) ;
    // ========================================================================
    /** @brief Mood's two-sample scale test statistic.
     *
     *  Nonparametric dispersion test based on squared deviations of midranks from the
     *  median rank:
     *  \f[ a(r) = \left( r_{\mathrm{mid}} - \frac{W_{\mathrm{tot}} + 1}{2} \right)^2 \f]
     *  Returns the standardized two-sided statistic \f$|W - \mathbb{E}[W]| / \sqrt{\mathrm{Var}(W)}\f$
     *  with weighted tie-block aggregation for @c WECDF.
     *
     *  @note Mood, A.M. (1954). "On the asymptotic efficiency of certain nonparametric two-sample tests".
     *        The Annals of Mathematical Statistics, 25(3): 514–522.
     */
    double mood            ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double mood            ( const WECDF& e1 , const WECDF& e2 ) ;
    double mood            ( const  ECDF& e1 , const WECDF& e2 ) ;
    double mood            ( const WECDF& e1 , const  ECDF& e2 ) ;
    // ========================================================================
    /** @brief Van der Waerden (normal scores) two-sample location test statistic.
     *
     *  Maps midrank quantiles into normal scores via the probit function:
     *  \f[ a(r) = \Phi^{-1}\!\left( \frac{r_{\mathrm{mid}}}{W_{\mathrm{tot}} + 1} \right) \f]
     *  and returns the standardized two-sided statistic \f$|W - \mathbb{E}[W]| / \sqrt{\mathrm{Var}(W)}\f$,
     *  generalizing unweighted normal scores to weighted @c WECDF blocks.
     *
     *  @see https://en.wikipedia.org/wiki/Van_der_Waerden_test
     *  @note Van der Waerden, B.L. (1952). "Order tests for the two-sample problem and their power".
     *        Indagationes Mathematicae, 14: 453–458.
     */
    double van_der_waerden ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double van_der_waerden ( const WECDF& e1 , const WECDF& e2 ) ;
    double van_der_waerden ( const  ECDF& e1 , const WECDF& e2 ) ;
    double van_der_waerden ( const WECDF& e1 , const  ECDF& e2 ) ;
    // ========================================================================
    /** @brief Brunner-Munzel two-sample rank test statistic.
     *
     *  Heteroscedastic rank test for stochastic equality
     *  \f$p = P(X_1 < X_2) + \tfrac{1}{2} P(X_1 = X_2)\f$:
     *  \f[ T_{\mathrm{BM}} = \frac{|\hat{p} - 0.5|}{\sqrt{\widehat{\mathrm{Var}}(\hat{p})}} \f]
     *  Uses weighted mid-ECDF placements and Bessel-corrected variances scaled by
     *  effective sample sizes \f$n_{\mathrm{eff},i}\f$ for @c WECDF (reducing to unweighted
     *  sizes for @c ECDF).
     *
     *  @see https://en.wikipedia.org/wiki/Brunner%E2%80%93Munzel_test
     *  @note Brunner, E., Munzel, U. (2000). "The nonparametric Behrens-Fisher problem: asymptotic theory and a small-sample approximation".
     *        Biometrical Journal, 42(1): 17–25.
     */
    double brunner_munzel  ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double brunner_munzel  ( const WECDF& e1 , const WECDF& e2 ) ;
    double brunner_munzel  ( const  ECDF& e1 , const WECDF& e2 ) ;
    double brunner_munzel  ( const WECDF& e1 , const  ECDF& e2 ) ;
    // ========================================================================
    /** @var EPPS_SINGLETON_FREQUENCIES
     *  Default set of standardized frequencies for the Epps-Singleton two-sample test.
     */
    inline const std::vector<double> EPPS_SINGLETON_FREQUENCIES { 0.2 , 0.5 , 1.1 , 2.5 , 5.0 , 10.0 } ;
    // ========================================================================
    /** @brief Epps-Singleton two-sample test statistic.
     *
     *  Omnibus characteristic-function test comparing empirical characteristic
     *  functions \f$\hat{\varphi}_i(t)\f$ at frequencies scaled by the pooled RMS:
     *  \f[ T_{\mathrm{ES}} = \frac{W_1 W_2}{W_1 + W_2}
     *      \sum_{t \in \mathcal{T}} \left| \hat{\varphi}_1(t/\hat{\sigma}_{\mathrm{pool}})
     *      - \hat{\varphi}_2(t/\hat{\sigma}_{\mathrm{pool}}) \right|^2 \f]
     *  For unweighted @c ECDF, weights reduce to sample counts \f$n_1, n_2\f$.
     *
     *  @param e1 First sample (@c ECDF or @c WECDF).
     *  @param e2 Second sample (@c ECDF or @c WECDF).
     *  @param freqs Standardized evaluation frequencies.
     *
     *  @see https://en.wikipedia.org/wiki/Epps%E2%80%93Singleton_test
     *  @note Epps, T.W., Singleton, K.J. (1986). "An omnibus test for the two-sample problem using the empirical characteristic function".
     *        Journal of Statistical Computation and Simulation, 26(3-4): 177–203.
     */
    double epps_singleton
    ( const  ECDF&               e1    ,
      const  ECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ;
    double epps_singleton
    ( const WECDF&               e1    ,
      const  ECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ;
    double epps_singleton
    ( const  ECDF&               e1    ,
      const WECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ;
    double epps_singleton
    ( const WECDF&               e1    ,
      const WECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ;
    // ========================================================================
  } // namespace Math
} // namespace Ostap
// ============================================================================
#endif // OSTAP_TWOSAMPLES_H
// ============================================================================