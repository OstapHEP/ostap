#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/twosamples.py
#  Two-Sample Tests for 1D datasets 
#  @see https://www.jstor.org/stable/25471118
#  For dataset with weights, see 
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
#  @date   2024-10-16
# =============================================================================
""" Two-Sample Tests for 1D datasets 
 - see https://www.jstor.org/stable/25471118
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2024-09-16"
__all__     = (
    ##  Classical Two-Samples Tests: 
    'kolmogorov_smirnov' , ## Kolmogorov-Smirnov     2-samples test 
    'kuiper'             , ## Kuiper                 2-samples test 
    'cramer_von_mises'   , ## Cramer-von Mises       2-samples test 
    'anderson_darling'   , ## Anderson-Darling       2-samples test 
    'berk_jones'         , ## Berk-Jones             2-samples test 
     'wasserstein1'       , ## The first  Wasserstein 2-samples test
    'wasserstein2'       , ## The second Wasserstein 2-samples test
    'rosenblatt'         , ## Rosenblatt             2-samples test 
    'watson_u2'          , ## Watson U2              2-samples test
    ## Zhang' tests: *NO WEIGHT*
    'ZA'                 , ## Zhang's ZA             2-samples test (NO WEIGHTs!)
    'ZC'                 , ## Zhang's ZC             2-samples test (NO WEIGHTS!)
    'ZK'                 , ## Zhang's ZK             2-samples test (NO WEIGHTS!)
    ## Rank-based Two-Samples Tests:  *WITH WEIGHTS* 
    'mann_whitney'       , ## Mann-Whitney           2-samples test (WITH WEIGHTS!)  
    'ansari_bradley'     , ## Ansari-Bradley         2-samples test (WITH WEIGHTS!)
    'siegel_tukey'       , ## Siegel-Tukey           2-samples test (WITH WEIGHTS!)
    'mood'               , ## Mood                   2-samples test (WITH WEIGHTS!)
    'van_der_waerden'    , ## Van der Waerden        2-samples test (WITH WEIGHTS!)
    'brunner_munzel'     , ## Brunner-Munzel         2-samples test (WITH WEIGHTS!)
    'epps_singleton'     , ## Epps-Singleton         2-samples test (WITH WEIGHTS!) 
    ## Rank-based Two-Samples Tests:  *NO WEIGHTS* 
    'savage'             , ## (symmetrized) Savage   2-samples test (NO WEIGHTS!)
    ## Pair-combined Lepage-like test: *WITH WEIGHTS*
    'lepage_1'           , ## Lepage-1               2-samples test (WITH WEIGHTS!)
    'lepage_2'           , ## Lepage-2               2-samples test (WITH WEIGHTS!)
    'lepage_3'           , ## Lepage-3               2-samples test (WITH WEIGHTS!)
    'lepage_4'           , ## Lepage-4               2-samples test (WITH WEIGHTS!)
    'lepage_5'           , ## Lepage-5               2-samples test (WITH WEIGHTS!)
    'lepage_6'           , ## Lepage-6               2-samples test (WITH WEIGHTS!)
    'lepage_7'           , ## Lepage-7               2-samples test (WITH WEIGHTS!)
    ## 
    "TwoSamples1DTest"   , ## Two-Samples Test
    "TwoSamples1DToys"   , ## Toys/Permutations for Two-Samples Test 
    ## 
)
# =============================================================================
from   collections             import defaultdict
from   ostap.core.meta_info    import python_info 
from   ostap.core.core         import Ostap
from   ostap.math.math_base    import axis_range, data2vct, pos_infinity
from   ostap.utils.cidict      import cidict_fun
from   ostap.logger.pretty     import pretty_float, format_pow10 
from   ostap.stats.gof_utils   import Labels, Keys, clip_pvalue 
from   ostap.stats.utils       import full_header, t_header  
from   ostap.math.math_ve      import significance
from   ostap.stats.counters    import SE, EffCounter, ECDF
from   ostap.stats.utils       import ( data2ecdf          ,
                                        weight_trivial     ,
                                        valid_data_shape   ,
                                        valid_weight       ,
                                        compatible_weights ,
                                        num_features       ,  
                                        clip_pvalue        ,
                                        method_name        ,
                                        symbol_name        ,   
                                        symbol_COMBINE     ,
                                        method_COMBINE     ,
                                        ComparisonResult   )
from   ostap.stats.gof_utils   import format_row 
from   ostap.stats.pvalue      import make_permutations
from   ostap.utils.ranges      import lrange 
import ostap.stats.pvalues     as     PVS       
import ostap.logger.table      as     T
import ostap.math.models 
import ostap.fitting.ds2numpy 
import ostap.fitting.roofit
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.twosamples' )
# =============================================================================
logger.debug ( 'Two-Samples Test for 1D datasets' )
# =============================================================================
## Calculates the two-sample Kolmogorov-Smirnov D-statistic for 1D datasets
#  with weights.
def kolmogorov_smirnov ( data1    ,
                         data2    ,
                         weight1 = None ,
                         weight2 = None ):
    """ Calculates the two-sample Kolmogorov-Smirnov D-statistic for 1D datasets
    with weights.
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.kolmogorov_smirnov ( ecdf1 , ecdf2 )

# =============================================================================
## Calculates the two-sample Kuiper statistic (V-statistic) for 1D datasets
#  with weights.
def kuiper ( data1          ,
             data2          ,
             weight1 = None ,
             weight2 = None ) :
    """ Calculates the two-sample Kuiper statistic for 1D datasets with weights.
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.kuiper ( ecdf1 , ecdf2 )

# =============================================================================
## Calculates the two-sample Cramér-von Mises statistic (T / W^2) for 1D datasets
#  with weights.
def cramer_von_mises ( data1          ,
                       data2          ,
                       weight1 = None ,
                       weight2 = None ) :
    """ Calculates the two-sample Cramér-von Mises statistic for 1D datasets
    with weights.
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.cramer_von_mises  ( ecdf1 , ecdf2 )

# =============================================================================
## Calculates the two-sample Anderson-Darling statistic (A^2) for 1D datasets
#  with weights.
def anderson_darling ( data1           ,
                       data2           ,
                       weight1 = None  ,
                       weight2 = None  ,
                       eps     = 1e-12 ) :
    """ Calculates the two-sample Anderson-Darling statistic for 1D datasets
    with weights.
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.anderson_darling ( ecdf1 , ecdf2 , eps )

# =============================================================================
## Calculates the two-sample Berk-Jones statistic (R_BJ) for 1D datasets
#  with weights.
def berk_jones ( data1          ,
                 data2          ,
                 weight1 = None ,
                 weight2 = None ,
                 eps     = 1e-12 ) :
    """ Calculates the two-sample Berk-Jones statistic for 1D datasets
    with weights.
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.berk_jones ( ecdf1 , ecdf2 , eps )

# =============================================================================
## Calculates the two-sample Zhang's Z_A statistic for 1D datasets with weights.
def ZA ( data1           ,
         data2           ,
         weight1 = None  ,
         weight2 = None  ) :
    """ Calculates the two-sample Zhang's Z_A statistic for 1D datasets
    with weights.
    """
    if not weight_trivial ( weight1 ) : raise ValueError ( "Zhang' ZA does not support weights!" )
    if not weight_trivial ( weight2 ) : raise ValueError ( "Zhang' ZA does not support weights!" )    
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.ZA ( ecdf1 , ecdf2 )

# =============================================================================
## Calculates the two-sample Zhang's Z_C statistic for 1D datasets with weights.
def ZC ( data1           ,
         data2           ,
         weight1 = None  ,
         weight2 = None  ) :
    """ Calculates the two-sample Zhang's Z_C statistic for 1D datasets
    with weights.
    """
    if not weight_trivial ( weight1 ) : raise ValueError ( "Zhang' ZC does not support weights!" )
    if not weight_trivial ( weight2 ) : raise ValueError ( "Zhang' ZC does not support weights!" )    
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.ZC ( ecdf1 , ecdf2 )

# =============================================================================
## Calculates the two-sample Zhang's Z_K statistic for 1D datasets with weights.
def ZK ( data1           , 
         data2           ,
         weight1 = None  ,
         weight2 = None  ) :
    """ Calculates the two-sample Zhang's Z_K statistic for 1D datasets
    with weights.
    """
    if not weight_trivial ( weight1 ) : raise ValueError ( "Zhang' ZK does not support weights!" )
    if not weight_trivial ( weight2 ) : raise ValueError ( "Zhang' ZK does not support weights!" )    
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.ZK ( ecdf1 , ecdf2 )

# =============================================================================
## Calculates First Wasserstein distance \f$W_1\f$ / Earth Mover's Distance.
#
#  Calculates the 1st Wasserstein distance between two empirical distributions:
#  \f[ W_1(F_1, F_2) = \int_{-\infty}^{\infty} |F_1(x) - F_2(x)| \, dx \f]
#
#  @see https://en.wikipedia.org/wiki/Wasserstein_metric
def wasserstein1 ( data1           , 
                   data2           ,
                   weight1 = None  ,
                   weight2 = None  ) : 
    """ Calculates the First Wasserstein distance / Earth Mover's Distance).
    @see https://en.wikipedia.org/wiki/Wasserstein_metric
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.wasserstein1 ( ecdf1 , ecdf2 )

# =============================================================================
## Calculates First Wasserstein distance (\f$W_1\f$ / Earth Mover's Distance).
#
#  Calculates the square root of the integrated squared differences between empirical CDFs:
#  \f[ W_2(F_1, F_2) = \left( \int_{-\infty}^{\infty} (F_1(x) - F_2(x))^2 \, dx \right)^{1/2} \f]
#
#
#  @see https://en.wikipedia.org/wiki/Wasserstein_metric
def wasserstein2 ( data1           , 
                   data2           ,
                   weight1 = None  ,
                   weight2 = None  ) : 
    """ Calculates the second Wasserstein distance .
    @see https://en.wikipedia.org/wiki/Wasserstein_metric
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.wasserstein2 ( ecdf1 , ecdf2 )

# =============================================================================
## @brief Rosenblatt-type two-sample test statistic (\f$R\f$).
#  Calculates cumulative squared discrepancies between two empirical CDFs 
#  evaluated on the pooled sample points:
#   \f[ R = \sum_i (F_1(x_i) - F_2(x_i))^2 \f]
# 
#   @see Rosenblatt, M. (1952)
def rosenblatt ( data1           , 
                 data2           ,
                 weight1 = None  ,
                 weight2 = None  ) : 
    """ Calculates Rosenblatt distance .
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.rosenblatt ( ecdf1 , ecdf2 )

# =============================================================================
## @brief Watson's two-sample test statistic (\f$U^2\f$).
#
#  A Cramér-von Mises type variant invariant under cyclic transformations:
#  \f[ U^2 = \int_{-\infty}^{\infty} \left( (F_1(x) - F_2(x)) - \bar{D} \right)^2 dH(x) \f]
#  @see https://en.wikipedia.org/wiki/Watson_test
#   @note Watson, G.S. (1961, 1962).
def watson_u2 ( data1           , 
                data2           ,
                weight1 = None  ,
                weight2 = None  ) : 
    """ Calculates Watson U2 distance .
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.watson_u2 ( ecdf1 , ecdf2 )

# =============================================================================
## Matt-Whitney statistics 
#  @code
#  ecdf1 =...
#  ecdf2 =...
#  mw    = mann_whitney ( ecdf1, ecdf2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Matt-Whitney statistics 
def mann_whitney ( data1   ,
                   data2   ,
                   weight1 = None , 
                   weight2 = None ) : 
    """ Get Mann-Whitney statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.mann_whitney ( ecdf1 , ecdf2 )

# =============================================================================
## Symmetrized Savage statistics 
#  @code
#  ecdf1 =...
#  ecdf2 =...
#  ss    = savage ( ecdf1, ecdf2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Savage statistics 
def savage ( data1   ,
             data2   ,
             weight1 = None , 
             weight2 = None ) :              
    """ Get Savage statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    if not weight_trivial ( weight1 ) : raise ValueError ( "Savage does not support weights!" )
    if not weight_trivial ( weight2 ) : raise ValueError ( "Savage does not support weights!" )    
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.savage ( ecdf1 , ecdf2 )


# =============================================================================
## Ansari-Bradley two-sample scale test statistic.
# 
# Rank-based nonparametric test for equality of scale (dispersion) parameters
# assuming equal medians. Assigns smaller ranks to extreme observations and
# larger ranks to central observations. Returns the absolute standardized
# deviation from the null expectation to provide a two-sided test statistic.
# 
# @see https://en.wikipedia.org/wiki/Ansari%E2%80%93Bradley_test
# @note Ansari, A.R., Bradley, R.A. (1960). "Rank-sum tests for dispersions".
#       The Annals of Mathematical Statistics, 31(4): 1174–1189.
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Andari-Bradley statistics 
def ansari_bradley ( data1   ,
                     data2   ,
                     weight1 = None , 
                     weight2 = None ) :              
    """ Get Ansari-Bradley statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.ansari_bradley ( ecdf1 , ecdf2 )

# =============================================================================
##  Siegel-Tukey two-sample scale test statistic.
#
# Rank-based nonparametric test for differences in scale/variability.
# Assigns ranks in a serpentine pattern from the extremes toward the center
#  (1, 4, 5, 8, 9... from left; 2, 3, 6, 7, 10... from right). Returns the
# absolute standardized deviation from the null expectation.
#
# @see https://en.wikipedia.org/wiki/Siegel%E2%80%93Tukey_test
# @note Siegel, S., Tukey, J.W. (1960). "A nonparametric sum of ranks procedure
#         for relative spread in unpaired samples". JASA, 55(291): 429–445.
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Siegel-Tukey statistics 
def siegel_tukey ( data1   ,
                   data2   ,
                   weight1 = None , 
                   weight2 = None ) :              
    """ Get Siegel-Tukey statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.siegel_tukey ( ecdf1 , ecdf2 )

# =============================================================================
## Mood's two-sample scale test statistic.
#
# Rank-based nonparametric test for equality of scale parameters based on
# squared deviations of ordinary ranks from the median rank (N+1)/2.
# Returns the absolute standardized deviation from the null expectation.
#  
# @note Mood, A.M. (1954). "On the asymptotic efficiency of certain nonparametric
#   two-sample tests". The Annals of Mathematical Statistics, 25(3): 514–522.
#
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Mood statistics 
def mood  ( data1   ,
            data2   ,
            weight1 = None , 
            weight2 = None ) :              
    """ Get Mood statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.mood  ( ecdf1 , ecdf2 )

# =============================================================================
## Van der Waerden (normal scores) two-sample location test statistic.
#  
# Nonparametric rank-based test that converts midranks \f$ r_i \f$ into 
# standard normal quantiles (probit transformation) using Ostap::Math::probit:
# \f[ a(r_i) = \Phi^{-1}\left( \frac{r_i}{N + 1} \right) \f]
#  where \f$ \Phi^{-1} \f$ is the inverse standard normal CDF.
#
# Achieves the same asymptotic relative efficiency as the parametric Student's
# t-test under normality while remaining strictly distribution-free. Returns 
# the standardized absolute deviation from the null expectation (asymptotic 
# \f$ |Z| \f$-score) with exact finite-sample variance accounting for ties.
#
# Standardized two-sided Van der Waerden statistic \f$ |Z| \f$
# @see https://en.wikipedia.org/wiki/Van_der_Waerden_test
# @note Van der Waerden, B.L. (1952). "Order tests for the two-sample problem 
#       and their power". Indagationes Mathematicae, 14: 453–458.
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Van der Waerden statistics 
def van_der_waerden ( data1   ,
                      data2   ,
                      weight1 = None , 
                      weight2 = None ) :              
    """ Get Van der Waerden statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.van_der_waerden ( ecdf1 , ecdf2 )

# =============================================================================
## Brunner-Munzel two-sample rank test statistic.
#
# Nonparametric test for stochastic equality (generalized Mann-Whitney test)
# that remains robust under unequal variances and heterogeneous distributions 
# (Behrens-Fisher problem for ranks). 
#  Supports both unweighted (\f$ ECDF \f$) and weighted (\f$ WECDF \f$) data containers.
#
# @see https://en.wikipedia.org/wiki/Brunner%E2%80%93Munzel_test
# @note Brunner, E., Munzel, U. (2000). "The nonparametric Behrens-Fisher problem: 
#      asymptotic theory and a small-sample approximation". 
#      Biometrical Journal, 42(1): 17–25.
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Standardized two-sided Brunner-Munzel test statistic (|Z|-score) 
def brunner_munzel ( data1   ,
                     data2   ,
                     weight1 = None , 
                     weight2 = None ) :              
    """ Get Brunner-Munzel statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.brunner_munzel ( ecdf1 , ecdf2 )


# =============================================================================
## Get an array of Epps-Singleton frequencins
#  N+1 points from low to high uniformly in log-scale  
def epps_singleton_frequencies ( * , 
                                 low  = 0.2 , 
                                 high = 10  , 
                                 N    = 12  ) :
    """ Get an array  of Epps-Singleton frequencies
    - N+1 points from low to high uniformly in log-scale 
    """
    if not   0 < low < high                      : raise ValueError ( "Epps-Sigleton frequencies: invalid `low/high' %s,%s" % ( low , high ) )
    if not ( isinstance ( N , int ) and 1 <= N ) : raise ValueError ( "Epps-Sigleton frequencies: invalid `N' %s" % N )
    return tuple (  i for i in lrange ( low , high , N ) )

# =============================================================================
## Epps-Singleton two-sample test statistic.
# 
# Omnibus nonparametric test based on the empirical characteristic function (ECF) 
# evaluated at specific frequency points. Highly sensitive to differences in 
# distribution shape, skewness, and tails.
# Supports both unweighted (\f$ ECDF \f$) and weighted (\f$ WECDF \f$) data containers.
#  
# @attention Frequencies are defined in terms of standardized data! 
# @see https://en.wikipedia.org/wiki/Epps%E2%80%93Singleton_test
# @note Epps, T.W., Singleton, K.J. (1986). "An omnibus test for the two-sample 
#       problem using the empirical characteristic function". 
#       Journal of Statistical Computation and Simulation, 26(3-4): 177–203.
#
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Epps-Singleton test statistic
def epps_singleton ( data1       ,
                     data2       ,
                     weight1     = None , 
                     weight2     = None , 
                     frequencies = epps_singleton_frequencies() ) :              
    """ Get Epps-Singleton statistics 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ##
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    return Ostap.Math.epps_singleton ( ecdf1 , ecdf2 , frequencies )


# =============================================================================
## Basic Lepage test: 
#  - Mann-Whitney
#  - Ansari-Bradley
#  @code
#  data1 =...
#  data2 =...
#  ss    = lepage_1 ( data1, data2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Lepage-1 statistics 
def lepage_1 ( data1   ,
               data2   ,
               weight1 = None , 
               weight2 = None ) :              
    """ Get Lepage-1 statistics: Mann-Whitney + Ansari-BRadley
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    e1    = Ostap.Math.mann_whitney   ( ecdf1 , ecdf2 )
    e2    = Ostap.Math.ansari_bradley ( ecdf1 , ecdf2 )
    return e1 * e1 + e2 * e2  

# =============================================================================
## Lepage-2 test: 
#  - Mann-Whitney
#  - Mood 
#  @code
#  data1 =...
#  data2 =...
#  ss    = lepage_2 ( data1, data2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Lepage-1 statistics 
def lepage_2 ( data1   ,
               data2   ,
               weight1 = None , 
               weight2 = None ) :              
    """ Get Lepage-2 statistics: Mann-Whitney + Mood 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    e1    = Ostap.Math.mann_whitney   ( ecdf1 , ecdf2 )
    e2    = Ostap.Math.mood           ( ecdf1 , ecdf2 )
    return e1 * e1 + e2 * e2  

# =============================================================================
## Lepage-3 test: 
#  - Mann-Whitney
#  - Siegel-Tukey 
#  @code
#  data1 =...
#  data2 =...
#  ss    = lepage_3 ( data1, data2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Lepage-1 statistics 
def lepage_3 ( data1   ,
               data2   ,
               weight1 = None , 
               weight2 = None ) :              
    """ Get Lepage-3 statistics: Mann-Whitney + Siegel-Tukey 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    e1    = Ostap.Math.mann_whitney   ( ecdf1 , ecdf2 )
    e2    = Ostap.Math.siegel_tukey   ( ecdf1 , ecdf2 )
    return e1 * e1 + e2 * e2  

# =============================================================================
## Lepage-4 test: 
#  - Brunner-Munzel
#  - Mood
#  @code
#  data1 =...
#  data2 =...
#  ss    = lepage_4 ( data1, data2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Lepage-1 statistics 
def lepage_4 ( data1   ,
               data2   ,
               weight1 = None , 
               weight2 = None ) :              
    """ Get Lepage-4 statistics: Brunner-Munzel + Mood 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    e1    = Ostap.Math.brunner_munzel ( ecdf1 , ecdf2 )
    e2    = Ostap.Math.mood           ( ecdf1 , ecdf2 )
    return e1 * e1 + e2 * e2  

# =============================================================================
## Lepage-5 test: 
#  - Brunner-Munzel
#  - Ansari-Bradley
#  @code
#  data1 =...
#  data2 =...
#  ss    = lepage_5 ( data1, data2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Lepage-5 statistics 
def lepage_5 ( data1   ,
               data2   ,
               weight1 = None , 
               weight2 = None ) :              
    """ Get Lepage-5 statistics: Brunner-Munzel + Ansari-Bradley 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    e1    = Ostap.Math.brunner_munzel ( ecdf1 , ecdf2 )
    e2    = Ostap.Math.ansari_bradley ( ecdf1 , ecdf2 )
    return e1 * e1 + e2 * e2  

# =============================================================================
## Lepage-6 test: 
#  - van der Waerden
#  - Mood
#  @code
#  data1 =...
#  data2 =...
#  ss    = lepage_6 ( data1, data2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Lepage-6 statistics 
def lepage_6 ( data1   ,
               data2   ,
               weight1 = None , 
               weight2 = None ) :              
    """ Get Lepage-4 statistics: van der Waerden  + Mood 
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    e1    = Ostap.Math.van_der_waerden ( ecdf1 , ecdf2 )
    e2    = Ostap.Math.mood            ( ecdf1 , ecdf2 )
    return e1 * e1 + e2 * e2  

# =============================================================================
## Lepage-7 test: 
#  - van der Waerden
#  - Ansari-Bradley
#  @code
#  data1 =...
#  data2 =...
#  ss    = lepage_7 ( data1, data2 )
#  @endcode
#  @param data1  the 1st dataset 
#  @param data2  the 2nd dataset 
#  @return Lepage-7 statistics 
def lepage_7 ( data1   ,
               data2   ,
               weight1 = None , 
               weight2 = None ) :              
    """ Get Lepage-7 statistics: van der Waerden  + Ansari-Bradley  
    - data1  : the 1st dataset 
    - data2  : the 2nd dataset 
    """
    ## 
    ecdf1 = data2ecdf ( data1 , weight1 )
    ecdf2 = data2ecdf ( data2 , weight2 )
    e1    = Ostap.Math.van_der_waerden ( ecdf1 , ecdf2 )
    e2    = Ostap.Math.ansari_bradley  ( ecdf1 , ecdf2 )
    return e1 * e1 + e2 * e2  


# =============================================================================
## @class TwoSamples1DTest
#  Two-Samples Test for 1D-datasets  
class TwoSamples1DTest ( object ) :
    """ Two-sample test for 1D-datasets 
    """
    def __init__ ( self        ,
                   data1       ,
                   data2       , 
                   weight1     = None ,
                   weight2     = None , *  , 
                   frequencies = epps_singleton_frequencies () ) :

        
        if not valid_data_shape   ( data1   )           : raise TypeError ( "Invalid `data1`" )        
        if not valid_data_shape   ( data2   )           : raise TypeError ( "Invalid `data2`" )
        if 1 != num_features      ( data1   )           : raise TypeError ( "Invalid `data1` shape" )
        if 1 != num_features      ( data2   )           : raise TypeError ( "Invalid `data1` shape" )        
        if not valid_weight       ( weight1 )           : raise TypeError ( "Invalid `weight1`" )
        if not valid_weight       ( weight2 )           : raise TypeError ( "Invalid `weight2`" )
        if not compatible_weights ( data1   , weight1 ) : raise TypeError ( "Incompatible `data1/weight1`" )
        if not compatible_weights ( data2   , weight2 ) : raise TypeError ( "Incompatible `data2/weight2`" )
        
        ## transform input data 
        ecdf1 = data2ecdf ( data1 , weight1 )
        ecdf2 = data2ecdf ( data2 , weight2 )
        
        self.__frequencies = tuple  ( frequencies )
            
        self.__ecdf1   = ecdf1
        self.__ecdf2   = ecdf2
        self.__weight1 = weight1 
        self.__weight2 = weight2 
        self.__ecdf    = ecdf1.merge ( ecdf2 ) 
        
        self.__estimators = {            
            'KS'  : kolmogorov_smirnov ( self.ecdf1 , self.ecdf2 ) , 
            'K'   : kuiper             ( self.ecdf1 , self.ecdf2 ) , 
            'AD'  : anderson_darling   ( self.ecdf1 , self.ecdf2 ) , 
            'CM'  : cramer_von_mises   ( self.ecdf1 , self.ecdf2 ) , 
            'BJ'  : berk_jones         ( self.ecdf1 , self.ecdf2 ) , 
            'W1'  : wasserstein1       ( self.ecdf1 , self.ecdf2 ) , 
            'W2'  : wasserstein2       ( self.ecdf1 , self.ecdf2 ) , 
            'R'   : rosenblatt         ( self.ecdf1 , self.ecdf2 ) , 
            'U2'  : watson_u2          ( self.ecdf1 , self.ecdf2 ) ,
            'AB'  : ansari_bradley     ( self.ecdf1 , self.ecdf2 ) , 
            'ST'  : siegel_tukey       ( self.ecdf1 , self.ecdf2 ) , 
            'MD'  : mood               ( self.ecdf1 , self.ecdf2 ) , 
            'VDW' : van_der_waerden    ( self.ecdf1 , self.ecdf2 ) , 
            'BM'  : brunner_munzel     ( self.ecdf1 , self.ecdf2 ) ,
            'ES'  : epps_singleton     ( self.ecdf1 , self.ecdf2 , frequencies = self.frequencies ) ,   
            'MW'  : mann_whitney       ( self.ecdf1 , self.ecdf2 ) , 
            'L1'  : lepage_1           ( self.ecdf1 , self.ecdf2 ) ,
            'L2'  : lepage_2           ( self.ecdf1 , self.ecdf2 ) ,
            'L3'  : lepage_3           ( self.ecdf1 , self.ecdf2 ) ,
            'L4'  : lepage_4           ( self.ecdf1 , self.ecdf2 ) ,
            'L5'  : lepage_5           ( self.ecdf1 , self.ecdf2 ) ,
            'L6'  : lepage_6           ( self.ecdf1 , self.ecdf2 ) ,
            'L7'  : lepage_7           ( self.ecdf1 , self.ecdf2 ) ,
        }
        if  weight_trivial ( weight1 ) and weight_trivial ( weight2 ) :
            self.__estimators [ 'ZA' ] = ZA           ( self.ecdf1 , self.ecdf2 )
            self.__estimators [ 'ZC' ] = ZC           ( self.ecdf1 , self.ecdf2 )
            self.__estimators [ 'ZK' ] = ZK           ( self.ecdf1 , self.ecdf2 )
            self.__estimators [ 'S'  ] = savage       ( self.ecdf1 , self.ecdf2 )

        ## 
        if ( 3 , 15 ) <= python_info : self.__estimators = frozendict ( self.__estimators )
            
    @property
    def ecdf1 ( self ) :
        """`ecdf1` : empirical CDF for the 1st dataset
        """
        return self.__ecdf1 
    @property
    def ecdf2 ( self ) :
        """`ecdf2` : empirical CDF for the 2nd dataset
        """
        return self.__ecdf2
    
    @property
    def ecdf ( self ) :
        """`ecdf` : total/combined CDF for both datasets
        """
        return self.__ecdf
    
    @property
    def weight1  ( self  ) :
        """`weight1`: weight for the 1st dataset
        """
        return self.__weight1 
    
    @property
    def weight2  ( self  ) :
        """`weight2`: weight for the 2nd dataset
        """
        return self.__weight2 
        
    @property
    def frequencies ( self ) :
        """`frequencies`: frequences for Epps-Singleton method
        """
        return self.__frequencies 
    
    # =========================================================================
    ## Print the summary as Table
    def table ( self             , * , 
                title     = ''   ,
                prefix    = ''   ,
                precision = 4    , 
                width     = 6    ,
                style     = None ) :
        """ Print the summary as Table
        """
        ##
        header = ( '' , 'Statistics' , )  + t_header 
        rows   = [] 
        
        for label , value  in self.estimators.items () :
            
            symbol, method = Labels.get ( label , ( symbol_name ( label ) , method_name ( label ) ) )             
            result , expo  = pretty_float ( value , width = width , precision = precision )            
            row            = symbol , method , result , ( '[%s]' % format_pow10 ( expo ) )  if expo else ''
            
            rows.append ( row )
            
        rows  = [ header ] + sorted ( rows ) 
        rows  = T.remove_empty_columns ( rows )
        title = title if title else 'Two-Samples Test'    
        return T.table ( rows , title = title , prefix = prefix , alignment = 'lllcc' , style = style  )

    ## print estimator as table 
    __repr__ = table
    __str__  = table
    
    # =========================================================================
    @property
    def estimators ( self ) :
        """`estimators` : get a dictionary of all estimators"""
        return self.__estimators

    # =========================================================================
    ## draw all involved empirical CDFS
    def draw  ( self , option = '' , *options , **kwargs ) :
        """ Draw fit CDF & empirical CDF
        """

        ecdf1 = self.ecdf1
        ecdf2 = self.ecdf2
        ecdf  = self.ecdf

        xmin  , xmax  = ecdf .xmin (), ecdf .xmax()
        xmin1 , xmax1 = ecdf1.xmin (), ecdf1.xmax()
        xmin2 , xmax2 = ecdf2.xmin (), ecdf2.xmax()

        xmin = min ( xmin , xmin1 , xmin2 )
        xmax = max ( xmax , xmax1 , xmax2 )

        xmin , xmax = axis_range ( xmin , xmax , delta = 0.10 )

        xmin = kwargs.pop ( 'xmin' , xmin )
        xmax = kwargs.pop ( 'xmax' , xmax )
        
        option  = option.strip() 
        optsame = 'same' if not option else '%s %s' % ( 'same' , option ) 
        r  = ecdf .draw ( option  , *options , color = 8 , linewidth = 3 , xmin = xmin , xmax = xmax , **kwargs )
        r1 = ecdf1.draw ( optsame , *options , color = 2 , linewidth = 3 , xmin = xmin , xmax = xmax , **kwargs )
        r2 = ecdf2.draw ( optsame , *options , color = 4 , linewidth = 3 , xmin = xmin , xmax = xmax , **kwargs )
        
        return r, r1, r2

# =============================================================================
## @class TwoSamples1DToys
#  Toys for Two-Samples Test for 1D datasets 
class TwoSamples1DToys(TwoSamples1DTest):
    """ Toys for Two-sample test for 1D datasets 
    """
    # =========================================================================
    ## Initialize the object 
    def __init__ ( self            ,
                   data1           ,
                   data2           ,
                   weight1 = None  ,
                   weight2 = None  , * , 
                   nToys   = 100   , 
                   silent  = False , **kwargs ) :
        
        ## initialize the base
        super().__init__ (  data1   = data1   , 
                            data2   = data2   , 
                            weight1 = weight1 , 
                            weight2 = weight2 , **kwargs ) 

        self.__t_counters = defaultdict(SE) 
        self.__t_ecdfs    = {} 
        self.__silent     = True if silent else False
        
        self.__p_counter  = EffCounter() 
        
        self.__nToys  = 0 
        if 0 < nToys : self.run ( nToys , silent = silent ) 
    
    # =========================================================================
    ## number of toys/permutations 
    @property
    def nToys ( self ) :
        """`nToys` : number of toys/permutations
        """
        return self.__nToys
    
    # =========================================================================
    ## efficienty counter for p-value
    @property
    def p_counter ( self ) : 
        """`p_counter`: efficiency counter for p-value
        """
        return self.__p_counter
     
    # =========================================================================
    ## ECDFs
    @property 
    def t_ecdfs ( self ) :
        """`ecdfs` : toys/permutations results as empirical cumulative distribution functions"""
        return self.__t_ecdfs
    
    # =========================================================================
    ## Counters  
    @property 
    def t_counters ( self ) :
        """`counters` : toy results as counters"""
        return self.__t_counters
    
    # ===============================================================================
    ## run toys 
    def run ( self , nToys = 1000 , silent = False ) :
        """ Run toys 
        """ 
        assert isinstance ( nToys , int ) and 0 < nToys , "Invalid `nToys` argument!"

        n1   = len ( self.ecdf1 )
        n2   = len ( self.ecdf1 )
        
        data1 , weight1 = self.ecdf1.raw_data ()
        data2 , weight2 = self.ecdf2.raw_data ()
         
        results    = defaultdict(list)
        counters   = self.t_counters
        estimators = self.estimators 
        
        no_weight = weight_trivial ( weight1 ) and weight_trivial ( weight2 )
        
        ref_ks  = estimators.get ( 'KS'  , pos_infinity )
        ref_k   = estimators.get ( 'K'   , pos_infinity )
        ref_ad  = estimators.get ( 'AD'  , pos_infinity )
        ref_cm  = estimators.get ( 'CM'  , pos_infinity )
        ref_bj  = estimators.get ( 'BJ'  , pos_infinity )
        ref_zk  = estimators.get ( 'ZK'  , pos_infinity )
        ref_za  = estimators.get ( 'ZA'  , pos_infinity )
        ref_zc  = estimators.get ( 'ZC'  , pos_infinity )
        ref_w1  = estimators.get ( 'W1'  , pos_infinity )
        ref_w2  = estimators.get ( 'W2'  , pos_infinity )
        ref_r   = estimators.get ( 'R'   , pos_infinity )
        ref_u2  = estimators.get ( 'U2'  , pos_infinity )
        ref_ab  = estimators.get ( 'AB'  , pos_infinity )
        ref_st  = estimators.get ( 'ST'  , pos_infinity )
        ref_md  = estimators.get ( 'MD'  , pos_infinity ) 
        ref_vdw = estimators.get ( 'VDW' , pos_infinity )
        ref_bm  = estimators.get ( 'BM'  , pos_infinity )
        ref_es  = estimators.get ( 'ES'  , pos_infinity )
        ref_mw  = estimators.get ( 'MW'  , pos_infinity )
        ref_s   = estimators.get ( 'S'   , pos_infinity ) 
        
        ref_l1  = estimators.get ( 'L1'  , pos_infinity ) 
        ref_l2  = estimators.get ( 'L2'  , pos_infinity )                          
        ref_l3  = estimators.get ( 'L3'  , pos_infinity ) 
        ref_l4  = estimators.get ( 'L4'  , pos_infinity )   
        ref_l5  = estimators.get ( 'L5'  , pos_infinity ) 
        ref_l6  = estimators.get ( 'L6'  , pos_infinity )   
        ref_l7  = estimators.get ( 'L7'  , pos_infinity ) 
              
                                        
        for ds1, ds2, w1, w2 in make_permutations ( nToys , 
                                                      data1   = data1   , 
                                                      data2   = data1   , 
                                                      weight1 = weight1 , 
                                                      weight2 = weight2 ) :
        
            ## transform input data 
            ecdf1 = data2ecdf ( ds1 , w1  )
            ecdf2 = data2ecdf ( ds2 , w2  )
                
            ks  = kolmogorov_smirnov ( ecdf1 , ecdf2 )
            k   = kuiper             ( ecdf1 , ecdf2 )
            ad  = anderson_darling   ( ecdf1 , ecdf2 )            
            cm  = cramer_von_mises   ( ecdf1 , ecdf2 )   
            bj  = berk_jones         ( ecdf1 , ecdf2 )          
            w1  = wasserstein1       ( ecdf1 , ecdf2 )             
            w2  = wasserstein2       ( ecdf1 , ecdf2 )             
            r   = rosenblatt         ( ecdf1 , ecdf2 )             
            u2  = watson_u2          ( ecdf1 , ecdf2 )             
            ab  = ansari_bradley     ( ecdf1 , ecdf2 )
            st  = siegel_tukey       ( ecdf1 , ecdf2 )
            md  = mood               ( ecdf1 , ecdf2 )
            vdw = van_der_waerden    ( ecdf1 , ecdf2 )
            bm  = brunner_munzel     ( ecdf1 , ecdf2 )
            es  = epps_singleton     ( ecdf1 , ecdf2 , frequencies = self.frequencies )
            mw  = mann_whitney       ( ecdf1 , ecdf2 )  
            
            l1  = lepage_1           ( ecdf1 , ecdf2 ) 
            l2  = lepage_2           ( ecdf1 , ecdf2 ) 
            l3  = lepage_3           ( ecdf1 , ecdf2 ) 
            l4  = lepage_4           ( ecdf1 , ecdf2 ) 
            l5  = lepage_5           ( ecdf1 , ecdf2 )        
            l6  = lepage_6           ( ecdf1 , ecdf2 ) 
            l7  = lepage_7           ( ecdf1 , ecdf2 )        
                               
                             
            counters [ 'KS'  ] += ks 
            counters [ 'K'   ] += k 
            counters [ 'AD'  ] += ad
            counters [ 'CM'  ] += cm
            counters [ 'BJ'  ] += bj
            counters [ 'W1'  ] += w1 
            counters [ 'W2'  ] += w2 
            counters [ 'R'   ] += r
            counters [ 'U2'  ] += u2
            counters [ 'AB'  ] += ab 
            counters [ 'ST'  ] += st  
            counters [ 'MD'  ] += md 
            counters [ 'VDW' ] += vdw 
            counters [ 'BM'  ] += bm 
            counters [ 'ES'  ] += es 
            counters [ 'MW'  ] += mw
            
            counters [ 'L1'  ] += l1
            counters [ 'L2'  ] += l2
            counters [ 'L3'  ] += l3
            counters [ 'L4'  ] += l4
            counters [ 'L5'  ] += l5
            counters [ 'L6'  ] += l6
            counters [ 'L7'  ] += l7               
                   
            results  [ 'KS'  ] .append ( ks  )    
            results  [ 'K'   ] .append ( k   ) 
            results  [ 'AD'  ] .append ( ad  ) 
            results  [ 'CM'  ] .append ( cm  ) 
            results  [ 'BJ'  ] .append ( bj  ) 
            results  [ 'W1'  ] .append ( w1  ) 
            results  [ 'W2'  ] .append ( w2  ) 
            results  [ 'R'   ] .append ( r   ) 
            results  [ 'U2'  ] .append ( u2  ) 
            results  [ 'AB'  ] .append ( ab  ) 
            results  [ 'ST'  ] .append ( st  ) 
            results  [ 'MD'  ] .append ( md  ) 
            results  [ 'VDW' ] .append ( vdw ) 
            results  [ 'BM'  ] .append ( bm  ) 
            results  [ 'ES'  ] .append ( es  ) 
            results  [ 'MW'  ] .append ( mw  )
            
            results  [ 'L1'  ] .append ( l1  )
            results  [ 'L2'  ] .append ( l2  )
            results  [ 'L3'  ] .append ( l3  )
            results  [ 'L4'  ] .append ( l4  )
            results  [ 'L5'  ] .append ( l5  )
            results  [ 'L6'  ] .append ( l6  )
            results  [ 'L7'  ] .append ( l7  )                         
                                    
              
            in_excess =   ( ref_ks  <= ks  or 
                            ref_k   <= k   or 
                            ref_ad  <= ad  or 
                            ref_cm  <= cm  or 
                            ref_bj  <= bj  or 
                            ref_w1  <= w1  or 
                            ref_w2  <= w2  or  
                            ref_r   <= r   or
                            ref_u2  <= u2  or  
                            ref_ab  <= ab  or 
                            ref_st  <= st  or 
                            ref_md  <= md  or 
                            ref_vdw <= vdw or 
                            ref_bm  <= bm  or 
                            ref_es  <= es  or 
                            ref_mw  <= mw  or
                            ref_l1  <= l1  or  
                            ref_l2  <= l2  or 
                            ref_l3  <= l3  or  
                            ref_l4  <= l4  or
                            ref_l5  <= l5  or 
                            ref_l6  <= l6  or
                            ref_l7  <= l7  )  
                                                                                                            
            if no_weight : 
                za  = ZA           ( ecdf1 , ecdf2 )
                zc  = ZC           ( ecdf1 , ecdf2 )                                                
                zk  = ZK           ( ecdf1 , ecdf2 )   
                s  = savage        ( ecdf1 , ecdf2 ) 
                          
                counters [ 'ZK'  ] += zk
                counters [ 'ZA'  ] += za
                counters [ 'ZC'  ] += zc
                counters [ 'S'   ] += s 
                
                results  [ 'ZK'  ] .append ( zk  ) 
                results  [ 'ZA'  ] .append ( za  ) 
                results  [ 'ZC'  ] .append ( zc  ) 
                results  [ 'S'   ] .append ( s   )
                 
                in_excess = ( in_excess or ref_zk  <= zk  or 
                                           ref_za  <= za  or 
                                           ref_zc  <= zc  or 
                                           ref_s   <= s      )
                
            self.__p_counter += in_excess 
            self.__nToys     += 1 
            
        ## accumulate number of to

        ##  ECDF = Ostap.Math.ECDF 
        for key in results :
            data = results [ key ]
            if not data : continue
            if not key in self.__t_ecdfs : self.__t_ecdfs [ key ] = ECDF ( data , True ) ## complementary ECDF!
            else                         : self.__t_ecdfs [ key ]  .add  ( data2vct ( data ) ) 
            
        del results

    # ========================================================================
    ## Helper method to get the result
    def result ( self , label ) :
        """ Helper method to get the result 
        """
        if not label in self.estimators : return None
        if not label in self.t_ecdfs    : return None
        if not label in self.t_counters : return None
        ##
        t_value   = self.estimators   [ label ]
        t_ecdf    = self.t_ecdfs      [ label ] 
        t_counter = self.t_counters   [ label ] 
        ##
        p_value   = t_ecdf. estimate ( t_value ) ## estimate the p-value
        #
        pv        = clip_pvalue      ( p_value  ) 
        n_sigma   = significance     ( pv       ) ## convert  it to significace

        symbol, method = Labels.get ( label , ( symbol_name ( label ) , method_name ( label ) ) )             
        
        return ComparisonResult ( symbol    = symbol    ,
                                  method    = method    , 
                                  t_value   = t_value   , 
                                  p_value   = p_value   ,
                                  n_sigma   = n_sigma   ,
                                  t_counter = t_counter ,
                                  t_ecdf    = t_ecdf    )
    
    # =========================================================================
    ## format a row in the summary table
    def row  ( self , result , width = 6 , precision = 4 ) :
        """ Format a row in the sumamry table
        """
        ## format single row 
        header , row   = format_row ( tvalue   = result.t_value   ,
                                      pvalue   = result.p_value   ,
                                      tecdf    = result.t_ecdf    ,
                                      pcounter = result.p_counter ,
                                      tcounter = result.t_counter ,
                                      nsigma   = result.n_sigma   ) 
        return row
    
    # =========================================================================
    ## Make a summary table
    def table ( self , title = '' , prefix = '' , width = 6 , precision = 4 , style = None ) :
        """ Make a summary table
        """
        import ostap.logger.table  as     T                 
        header = ( '' , 'Statistics' ) + full_header
        rows   = [] 

        pvs    = [] 
        for label in self.t_ecdfs :
            
            result  = self.result ( label )
            if not result : continue
            pvs.append ( result.p_value ) 
            row = ( result.symbol , result.method ) + self.row ( result , width = width , precision = precision )
            rows.append ( row ) 
                    
        if   not title and self.nToys : title = 'Goodness of 1D-fit with #%d toys' % self.nToys  
        elif not title                : title = 'Goodness of 1D-fit'

        rows = [ header ] + sorted ( rows ) 
        
        ## the combined row
        p_value  = self.p_counter.eff
        combined = ComparisonResult ( p_value = p_value )
        combined = ( symbol_COMBINE , method_COMBINE ) + self.row ( result , width = width , precision = precision )
        rows.append ( combined  )

        ## various combinations 
        pvs = tuple ( pvs )
        for method in PVS.combine_methods :
            p_value     = PVS.combine_pvalues ( pvs , method )
            mname       = method_name ( method.title () ) 
            cmb         = ComparisonResult ( symbol  = symbol_COMBINE ,
                                             method  = mname          ,
                                             p_value = p_value        )
            combined = ( symbol_COMBINE , mname ) + self.row ( cmb , width = width , precision = precision )
            rows.append ( combined  )
                    
        rows = T.remove_empty_columns ( rows ) 
        return T.table ( rows , title = title , prefix = prefix , alignment = 'llccccccccc' , style = style )

    __repr__ = table
    __str__  = table

    # =========================================================================
    ## Draw ECDF for toys & statistical estimator 
    def draw  ( self , what , option = '' , *options , **kwargs ) :
        """ Draw ECDF for toys & statistical estgimator 
        """
        key = cidict_fun ( what ) 
        if   key in Keys [ 'KS' ] and 'KS' in self.t_ecdfs :             
            result = self.result  ( 'KS' )
            ecdf   = self.t_ecdfs [ 'KS' ]
        elif key in Keys [ 'K'  ] and 'K'  in self.t_ecdfs : 
            result = self.result ( 'K' )
            ecdf   = self.t_ecdfs [ 'K' ]
        elif key in Keys [ 'AD' ] and 'AD' in self.t_ecdfs :             
            result = self.result  ( 'AD' )
            ecdf   = self.t_ecdfs [ 'AD' ]
        elif key in Keys [ 'CM' ] and 'CM' in self.t_ecdfs : 
            result = self.result  ( 'CM' )
            ecdf   = self.t_ecdfs [ 'CM' ]
        elif key in Keys [ 'BJ' ] and 'BJ' in self.t_ecdfs : 
            result = self.result  ( 'BJ' )
            ecdf   = self.t_ecdfs [ 'BJ' ]            
        elif key in Keys [ 'ZK' ]  and 'ZK' in self.t_ecdfs : 
            result = self.result  ( 'ZK' )
            ecdf   = self.t_ecdfs [ 'ZK' ]
        elif key in Keys [ 'ZA' ]   and 'ZA' in self.t_ecdfs :  
            result = self.result  ( 'ZA' )
            ecdf   = self.t_ecdfs [ 'ZA' ]
        elif key in Keys [ 'ZC' ] and 'ZC' in self.t_ecdfs : 
            result = self.result  ( 'ZC' )
            ecdf   = self.t_ecdfs [ 'ZC' ]
        elif key in Keys [ 'W1' ] and 'W1' in self.t_ecdfs : 
            result = self.result  ( 'W1' )
            ecdf   = self.t_ecdfs [ 'W1' ]
        elif key in Keys [ 'W2' ] and 'W2' in self.t_ecdfs : 
            result = self.result  ( 'W2' )
            ecdf   = self.t_ecdfs [ 'W2' ]
        elif key in Keys [ 'R' ] and 'R' in self.t_ecdfs : 
            result = self.result  ( 'R' )
            ecdf   = self.t_ecdfs [ 'R' ]
        elif key in Keys [ 'U2' ] and 'U2' in self.t_ecdfs : 
            result = self.result  ( 'U2' )
            ecdf   = self.t_ecdfs [ 'U2' ]
        elif key in Keys [ 'AB' ] and 'AB' in self.t_ecdfs : 
            result = self.result  ( 'AB' )
            ecdf   = self.t_ecdfs [ 'AB' ]
        elif key in Keys [ 'ST' ] and 'ST' in self.t_ecdfs : 
            result = self.result  ( 'ST' )
            ecdf   = self.t_ecdfs [ 'ST' ]
        elif key in Keys [ 'MD' ] and 'MD' in self.t_ecdfs : 
            result = self.result  ( 'MD' )
            ecdf   = self.t_ecdfs [ 'MD' ] 
        elif key in Keys [ 'VDW' ] and 'VDW' in self.t_ecdfs : 
            result = self.result  ( 'VDW' )
            ecdf   = self.t_ecdfs [ 'VDW' ]    
        elif key in Keys [ 'BM' ] and 'BM' in self.t_ecdfs : 
             result = self.result  ( 'BM' )
             ecdf   = self.t_ecdfs [ 'BM' ] 
        elif key in Keys [ 'ES' ] and 'ES' in self.t_ecdfs : 
             result = self.result  ( 'ES' )
             ecdf   = self.t_ecdfs [ 'ES' ]    
        elif key in Keys [ 'MW' ] and 'MW' in self.t_ecdfs : 
            result = self.result  ( 'MW' )
            ecdf   = self.t_ecdfs [ 'MW' ]
        elif key in Keys [ 'S' ] and 'S' in self.t_ecdfs : 
            result = self.result  ( 'S' )
            ecdf   = self.t_ecdfs [ 'S' ]
        else :
            raise KeyError (  "draw: Invalid `what`:%s" % what )

        xmin , xmax = ecdf.low_edge () , ecdf.high_edge ()
                    
        t_value     = result.t_value 
        xmin        = min ( xmin , t_value )
        xmax        = max ( xmax , t_value )
        xmin , xmax = axis_range ( xmin , xmax , delta = 0.10 )

        kwargs [ 'xmin' ] = kwargs.get ( 'xmin' , xmin ) 
        kwargs [ 'xmax' ] = kwargs.get ( 'xmax' , xmax )

        import ROOT 
        result    = ecdf.draw  ( option  , *options , **kwargs )
        eps       = 1.e-3 
        line      = ROOT.TLine ( t_value , eps      , t_value , 1 - eps )
        ## 
        line.SetLineWidth ( 4 ) 
        line.SetLineColor ( 8 ) 
        line.draw ( 'same' )
        ##
        self._line = line
        return result, line
    
# =============================================================================
if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
##                                                                      The END 
# =============================================================================




