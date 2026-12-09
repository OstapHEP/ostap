
#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/uniformity.py
#  Python wrappers for uniformity goodness-of-fit tests on [0, 1]
#  delegating numerical evaluation to Ostap::Math::Uniform in C++.
#
#  Provides unified *_uniform entry points (along with backward-compatible
#  aliases) for empirical distribution function (EDF), Zhang, Berk-Jones,
#  and spacing-based uniformity statistics on the unit interval [0, 1].
#
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
#  @date   2024-09-16
# =============================================================================
""" Uniformity goodness-of-fit tests on [0, 1] delegating to Ostap::Math::Uniform.

This module exposes standardized and raw uniformity statistics computed in C++
via ``Ostap.Math.Uniform`` for sequences or NumPy arrays of values expected
to follow a uniform distribution on ``[0, 1]``.
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2026-12-06"
__all__     = (
    'kolmogorov_smirnov_uniform' , ## Kolmogorov-Smirnov uniformity test
    'kuiper_uniform'             , ## Kuiper V uniformity test
    'anderson_darling_uniform'   , ## Anderson-Darling uniformity test
    'cramer_von_mises_uniform'   , ## Cramer-von Mises uniformity test
    'watson_u2_uniform'          , ## Watson U^2 uniformity test
    'rosenblatt_uniform'         , ## Rosenblatt uniformity test
    'ZA_uniform'                 , ## Zhang Z_A uniformity test
    'ZC_uniform'                 , ## Zhang Z_C uniformity test
    'ZK_uniform'                 , ## Zhang Z_K uniformity test
    'berk_jones_uniform'         , ## Berk-Jones uniformity test
    'moran_spacing_uniform'      , ## Moran log-spacing uniformity test
    'maximum_spacing_uniform'    , ## Maximum spacing uniformity test
    'greenwood_uniform'          , ## Greenwood spacing uniformity test
    'logarithmic_tail_uniform'   , ## Logarithmic tail uniformity test
)
# =============================================================================
from collections        import namedtuple 
from ostap.utils.cidict import cidict, cidict_fun 
from ostap.core.core    import Ostap
import numpy
# =============================================================================
## Logging 
# =============================================================================
from ostap.logger.logger    import getLogger
# =============================================================================
logger = getLogger ( 'ostap.stats.uniformity' )
# =============================================================================
U = Ostap.Math.Uniform
# =============================================================================
## Convert an arbitrary input sequence or array into a 1D contiguous
#  ``numpy.float64`` array suitable for passing to C++ routines.
#  @param uvalues Input sequence, list, tuple, or NumPy array of values in [0, 1].
#  @return 1D C-contiguous ``numpy.float64`` array.
def _as_vector ( uvalues ) :
    """ Convert an arbitrary sequence or array into a 1D C-contiguous float64 array.

    Parameters
    ----------
    uvalues : sequence or array_like
        Input values expected to lie in ``[0, 1]``.

    Returns
    -------
    numpy.ndarray
        Flattened 1D ``numpy.float64`` array with contiguous memory layout
        ready for C++ binding calls.
    """
    arr = numpy.asarray ( uvalues , dtype = numpy.float64 )
    if 0 == arr.size : return numpy.empty ( 0 , dtype = numpy.float64 )
    return numpy.ascontiguousarray ( arr.ravel () , dtype = numpy.float64 )

# =============================================================================
## Calculate the Stephens-adjusted standardized Kolmogorov-Smirnov statistic
#  for testing uniformity of values on [0, 1].
#
#  Measures the maximum absolute vertical discrepancy between the empirical
#  cumulative distribution function (EDF) and the theoretical uniform CDF F(u) = u,
#  scaled by Stephens' finite-sample factor.
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Stephens-adjusted KS statistic (returns 0.0 for fewer than 2 values).
def kolmogorov_smirnov_uniform ( uvalues ) :
    """ Calculate the Stephens-adjusted standardized Kolmogorov-Smirnov test statistic.

    Evaluates the supremum absolute difference between the empirical CDF and the
    uniform CDF on ``[0, 1]``, adjusted for finite sample size following Stephens.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Stephens-adjusted KS statistic (``0.0`` if ``len(uvalues) < 2``).
    """
    return U.kolmogorov_smirnov ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate Kuiper's V statistic for testing uniformity on [0, 1].
#
#  Defined as V = D^+ + D^-, the sum of the maximum upward and maximum downward
#  deviations of the empirical CDF from the uniform distribution. Unlike the
#  Kolmogorov-Smirnov statistic, Kuiper's V is invariant under cyclic shifts on [0, 1].
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Kuiper V statistic in [0, 1] (returns 0.0 for an empty input).
def kuiper_uniform ( uvalues ) :
    """ Calculate Kuiper's V statistic for uniformity on ``[0, 1]``.

    Computes ``D+ + D-`` between the empirical CDF and the uniform CDF, providing
    cyclic (rotational) invariance across ``[0, 1]``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Kuiper ``V`` statistic (``0.0`` for empty input).
    """
    return U.kuiper ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate the standardized t-value (z-score) derived from the classical
#  Anderson-Darling A^2 statistic for testing uniformity on [0, 1].
#
#  Weights squared EDF discrepancies by 1 / [F(u)(1 - F(u))], giving heightened
#  sensitivity to deviations near the boundaries u -> 0 and u -> 1 while covering
#  the full interval.
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Standardized Anderson-Darling t-value (~ N(0, 1) under H0; 0.0 for N < 2).
def anderson_darling_uniform ( uvalues ) :
    """ Calculate the standardized t-value from the classical Anderson-Darling ``A^2`` test.

    Applies tail-weighted quadratic EDF comparison against ``U(0, 1)`` and
    standardizes the resulting ``A^2`` statistic.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Standardized Anderson-Darling ``t``-value (``0.0`` if ``len(uvalues) < 2``).
    """
    return U.anderson_darling ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate the standardized t-value from the finite-sample Cramer-von Mises
#  W^2 statistic for testing uniformity on [0, 1].
#
#  Integrates the squared difference between the empirical CDF and the uniform CDF
#  across [0, 1] and standardizes using the finite-sample mean and variance under H0.
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Standardized Cramer-von Mises t-value (~ N(0, 1) under H0; 0.0 for N < 2).
def cramer_von_mises_uniform ( uvalues ) :
    """ Calculate the standardized t-value from the finite-sample Cramer-von Mises ``W^2`` test.

    Measures integrated squared EDF deviation across ``[0, 1]`` and standardizes
    using finite-sample moments under the uniform null hypothesis.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Standardized Cramer-von Mises ``t``-value (``0.0`` if ``len(uvalues) < 2``).
    """
    return U.cramer_von_mises ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate Watson's U^2 statistic for testing uniformity on [0, 1].
#
#  Provides a rotationally invariant modification of the Cramer-von Mises W^2
#  statistic by subtracting the mean-shift term N * (mean(u) - 0.5)^2.
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Watson U^2 statistic (returns 0.0 for an empty input).
def watson_u2_uniform ( uvalues ) :
    """ Calculate Watson's ``U^2`` statistic for uniformity on ``[0, 1]``.

    Computes the mean-centered, rotationally invariant variant of the
    Cramer-von Mises criterion.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Watson ``U^2`` statistic (``0.0`` for empty input).
    """
    return U.watson_u2 ( _as_vector ( uvalues ) )

# =============================================================================
## Calculate Rosenblatt's statistic for testing uniformity on [0, 1].
#
#  Accumulates squared deviations of sorted order statistics against their expected
#  uniform order-statistic positions (i + 1) / (N + 1).
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Rosenblatt statistic (returns 0.0 for an empty input).
def rosenblatt_uniform ( uvalues ) :
    """ Calculate Rosenblatt's statistic for uniformity on ``[0, 1]``.

    Sums squared differences between sorted observations and expected uniform order
    statistics ``(i + 1) / (N + 1)``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Rosenblatt statistic (``0.0`` for empty input).
    """
    return U.rosenblatt ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate Zhang's Z_A statistic for testing uniformity on [0, 1].
#
#  Evaluates Zhang's (2002) non-parametric likelihood-based goodness-of-fit
#  statistic Z_A over the sorted sample on [0, 1].
#
#  @see https://doi.org/10.1111/1467-9868.00337
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Zhang Z_A statistic (returns 0.0 for an empty input).
def ZA_uniform ( uvalues ) :
    """ Calculate Zhang's ``Z_A`` statistic for uniformity on ``[0, 1]``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Zhang ``Z_A`` statistic (``0.0`` for empty input).

    """
    return U.ZA ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate Zhang's Z_C statistic for testing uniformity on [0, 1].
#
#  Evaluates Zhang's (2002) sum-of-squared-logits goodness-of-fit statistic Z_C
#  over the sorted sample on [0, 1].
#
#  @see https://doi.org/10.1111/1467-9868.00337
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Zhang Z_C statistic (returns 0.0 for an empty input).
def ZC_uniform ( uvalues ) :
    """ Calculate Zhang's ``Z_C`` statistic for uniformity on ``[0, 1]``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Zhang ``Z_C`` statistic (``0.0`` for empty input).

    See Also
    --------
    zhang_za_uniform, zhang_zk_uniform
    """
    return U.ZC ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate Zhang's Z_K statistic for testing uniformity on [0, 1].
#
#  Evaluates Zhang's (2002) supremum log-likelihood-ratio goodness-of-fit
#  statistic Z_K over the sorted sample on [0, 1].
#
#  @see https://doi.org/10.1111/1467-9868.00337
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Zhang Z_K statistic (returns 0.0 for an empty input).
def ZK_uniform ( uvalues ) :
    """ Calculate Zhang's ``Z_K`` statistic for uniformity on ``[0, 1]``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Zhang ``Z_K`` statistic (``0.0`` for empty input).

    """
    return U.ZK ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate the classic two-sided Berk-Jones statistic for testing uniformity
#  on [0, 1].
#
#  Takes the supremum over order statistics of the two-sided Kullback-Leibler /
#  binomial tail divergence between the empirical CDF and the uniform CDF.
#
#  @see https://en.wikipedia.org/wiki/Berk-Jones_test
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Two-sided Berk-Jones statistic (returns 0.0 for an empty input).
def berk_jones_uniform ( uvalues ) :
    """ Calculate the classic two-sided Berk-Jones statistic for uniformity on ``[0, 1]``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Two-sided Berk-Jones statistic (``0.0`` for empty input).
    """
    return U.berk_jones ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate Moran's negative log-spacing statistic across all N + 1 spacings
#  on [0, 1] (including boundaries 0.0 and 1.0).
#
#  Computes -sum_i ln(max(D_i, min_spacing)), making it strongly sensitive to
#  tight local clustering (very small gaps between neighboring points).
#
#  @param uvalues     Input sequence or NumPy array of u-values in [0, 1].
#  @param min_spacing Lower clamp applied to each spacing width to avoid ln(0).
#  @return Moran log-spacing statistic (returns 0.0 for an empty input).
def moran_spacing_uniform ( uvalues , min_spacing = 1.e-12 ) :
    """ Calculate Moran's negative log-spacing statistic across ``N + 1`` spacings.

    Includes both boundary intervals ``[0, u_(1)]`` and ``[u_(N), 1]`` and
    clamps spacing widths from below by ``min_spacing`` to prevent ``ln(0)``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.
    min_spacing : float, optional
        Lower threshold for spacing width ``D_i`` (default: ``1.e-12``).

    Returns
    -------
    float
        Moran log-spacing statistic (``0.0`` for empty input).
    """
    return U.moran_spacing ( _as_vector ( uvalues ) , float ( min_spacing ) ) 

# =============================================================================
## Calculate the maximum spacing width max_i D_i across all N + 1 intervals
#  on [0, 1] (including boundaries 0.0 and 1.0).
#
#  Sensitive to unusually wide gaps or sparse/empty regions in the distribution.
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Maximum spacing width in [0, 1] (returns 0.0 for an empty input).
def maximum_spacing_uniform ( uvalues ) :
    """ Calculate the maximum spacing width across ``N + 1`` intervals on ``[0, 1]``.

    Evaluates the largest gap among adjacent sorted points including the boundaries
    ``0.0`` and ``1.0``.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Largest spacing width in ``[0, 1]`` (``0.0`` for empty input).
    """
    return U.maximum_spacing ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate the standardized t-value from Greenwood's spacing statistic
#  (sum of squared spacings across [0, 1], including boundaries 0.0 and 1.0).
#
#  Particularly sensitive to local clustering and non-uniformity in nearest-neighbor
#  spacing lengths.
#
#  @see Greenwood, P. E. (1946), Ann. Math. Statist. 17(2), 257-259.
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @return Standardized Greenwood t-value (~ N(0, 1) under H0; 0.0 for N < 2).
def greenwood_uniform ( uvalues ) :
    """ Calculate the standardized t-value from Greenwood's spacing statistic.

    Computes the sum of squared spacings across ``[0, 1]`` (including ``0.0`` and
    ``1.0`` boundaries) and standardizes against exact uniform moments.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.

    Returns
    -------
    float
        Standardized Greenwood ``t``-value (``0.0`` if ``len(uvalues) < 2``).
    """
    return U.greenwood ( _as_vector ( uvalues ) ) 

# =============================================================================
## Calculate the standardized t-value from the logarithmic tail mean
#  -mean(ln(u) + ln(1 - u)) for testing uniformity on [0, 1].
#
#  Strongly sensitive to excess or deficit of events near the endpoints 0 and 1.
#
#  @param uvalues Input sequence or NumPy array of u-values in [0, 1].
#  @param delta   Safety margin clamping values to [delta, 1 - delta].
#  @return Standardized logarithmic-tail t-value (~ N(0, 1) under H0; 0.0 for N < 2).
def logarithmic_tail_uniform ( uvalues , delta = 1.e-8 ) :
    """ Calculate the standardized t-value from the logarithmic tail mean.

    Evaluates ``-mean(ln(u) + ln(1 - u))`` with values clamped to
    ``[delta, 1 - delta]`` and standardizes under the uniform null hypothesis.

    Parameters
    ----------
    uvalues : sequence or array_like
        Sample values in ``[0, 1]`` to test for uniformity.
    delta : float, optional
        Boundary safety margin in ``[0, 0.5]`` (default: ``1.e-8``).

    Returns
    -------
    float
        Standardized logarithmic-tail ``t``-value (``0.0`` if ``len(uvalues) < 2``).
    """
    return U.logarithmic_tail ( _as_vector ( uvalues ) , float ( delta ) ) 

# =============================================================================
Uniformity = namedtuple ( 'Uniformity' , ( "enum" , "func" , "method" ) )
# =============================================================================
import ostap.stats.utils as US 
algorithms = { # ==============================================================
    # =========================================================================
    'Kolmogorov-Smirnov' : Uniformity ( Ostap.Math.Uniformity.KolmogorovSmirnov  , kolmogorov_smirnov_uniform , US.method_KS  ) , 
    'Kuiper'             : Uniformity ( Ostap.Math.Uniformity.Kuiper             , kuiper_uniform             , US.method_K   ) , 
    'Anderson-Darling'   : Uniformity ( Ostap.Math.Uniformity.AndersonDarling    , anderson_darling_uniform   , US.method_AD  ) , 
    'Cramer-von-Mises'   : Uniformity ( Ostap.Math.Uniformity.CramerVonMises     , cramer_von_mises_uniform   , US.method_CVM ) , 
    'Watson-U2'          : Uniformity ( Ostap.Math.Uniformity.WatsonU2           , watson_u2_uniform          , US.method_U2  ) , 
    'Rosenblatt'         : Uniformity ( Ostap.Math.Uniformity.Rosenblatt         , rosenblatt_uniform         , US.method_R   ) , 
    'ZA'                 : Uniformity ( Ostap.Math.Uniformity.ZA                 , ZA_uniform                 , US.method_ZA  ) ,
    'ZC'                 : Uniformity ( Ostap.Math.Uniformity.ZC                 , ZC_uniform                 , US.method_ZC  ) ,
    'ZK'                 : Uniformity ( Ostap.Math.Uniformity.ZK                 , ZK_uniform                 , US.method_ZK  ) ,    
    'Berk-Jones'         : Uniformity ( Ostap.Math.Uniformity.BerkJones          , berk_jones_uniform         , US.method_BJ  ) , 
    'Moran-Spacing'      : Uniformity ( Ostap.Math.Uniformity.MoranSpacing       , moran_spacing_uniform      , US.method_MS  ) ,
    'Maximum-Spacing'    : Uniformity ( Ostap.Math.Uniformity.MaximumSpacing     , maximum_spacing_uniform    , US.method_MXS ) ,
    'Greenwood'          : Uniformity ( Ostap.Math.Uniformity.Greenwood          , greenwood_uniform          , US.method_GW  ) , 
    'Logarithmic Tail'   : Uniformity ( Ostap.Math.Uniformity.LogarithmicTail    , logarithmic_tail_uniform   , US.method_LT  ) ,
} # ===========================================================================
# =============================================================================
## known algorithms 
algo_names  = tuple  ( k for k in algorithms ) 
algorithms  = cidict ( algorithms , transform = cidict_fun ) 
# =============================================================================

# =============================================================================
if '__main__' == __name__ :

    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
#                                                                       The END
# =============================================================================
