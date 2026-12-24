#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/gof_utils.py
#  Set of utilities for goodness-of-fit studies 
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
#  @date   2023-12-06
# =============================================================================
""" Simple utilities for Goodness-of-Fit studies 
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2023-12-06"
__all__     = (
    ##
    'mean_var'           , ## mean and variance for (weighted) arrays
    'nEff'               , ## get number of effective entries
    'normalize'          , ## "normalize" variables in dataset/structured array
    'normalize_pooled'   , ## "normalize" variables in pooled dataset 
    'clip_pvalue'        , ## clip-value
    'pairwise_distances' , ## get array of all pair-wise distances between two datasets
    'nearest_neighbors'  , ## get all nearest neigbours
    'nearest_distances'  , ## get all nearest distances 
    ##
    'format_row'         , ## format the single row in Goodness-Of-Fit Summary Table 
    'format_result'      , ## format result of Goodness-Of-Fit/Two-Samples-Test as row in Summary Table 
    'format_table'       , ## format the Goodness-Of-Fit Summary Table
    # =========================================================================    
) # ===========================================================================
# =============================================================================
from   ostap.core.meta_info     import python_info 
from   ostap.core.core          import Ostap, VE, SE 
from   ostap.utils.cidict       import cidict, cidict_fun
from   ostap.core.ostap_types   import string_types, num_types, numpy_floats  
from   ostap.math.math_base     import axis_range
from   ostap.math.math_ve       import significance
from   ostap.stats.utils        import ( nEff             ,
                                         weight_trivial   ,
                                         normalize_pooled , 
                                         full_header      ,
                                         short_header     ,
                                         t_header         , 
                                         p_header         , 
                                         clip_pvalue      , 
                                         format_pvalue    , 
                                         format_nsigma    ) 
from   ostap.stats.counters     import SE, WSE, ECDF, EE, EffCounter 
from   ostap.stats.tools        import hasSkLearn
from   ostap.logger.pretty      import pretty_row 
from   ostap.plotting.color     import Orange, Green, Blue
from   packaging.version        import Version
import ostap.math.linalg 
import ostap.logger.table       as     T
import ostap.logger.symbols     as     S
import ostap.stats.utils        as     U 
import ROOT, numpy, scipy    
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.gof_utils' )
# =============================================================================
logger.debug ( 'Simple utilities for Goodness-of-Fit studies' )#
# =============================================================================
## pair-wise distances between two datasets 
pairwise_distance = None # ====================================================
# =============================================================================
## (1) use cdist from scipy.spatial
# =============================================================================
try : # =======================================================================
    # =========================================================================
    from scipy.spatial.distance import cdist as _scipy_pw_distances
    ## Calculate all pair-wise distances using scipy 
    def pairwise_distances ( data1  ,
                             data2  ,
                             metric = 'sqeuclidean'   , *  ,
                             n_jobs = None            , **kwargs ) : 
        """ Calculate all pair-wise distances using scipy 
        -   scipy.spatial.distance.cdist  
        """
        return _scipy_pw_distances ( data1 , data2 , metric , **kwargs ).flatten()
    # =========================================================================
except ImportError : # ========================================================
    # =========================================================================
    pass
# =============================================================================
## (2) make a try to use more-efficient (?) pair-wise distances from scikit-learn
# =============================================================================
has_sklearn = hasSkLearn () # =================================================
# =============================================================================
try : # =======================================================================
    # =========================================================================
    from sklearn.metrics import pairwise_distances as _sk_pw_distances    
    ## Calculate all pair-wise distances   using sklearn/scikit-learn 
    def pairwise_distances ( data1  ,
                             data2  ,
                             metric = 'sqeuclidean' , **kwargs ) : 
        """ Calculate all pair-wise distances using scikit-learn
        -  see `sklearn.metrics.pairwise_distances` 
        """
        if data1 is data2 : data2 = None 
        return _sk_pw_distances ( data1 , Y = data2 , metric = metric , **kwargs ).flatten()
    # =========================================================================
except ImportError : # ========================================================
    # =========================================================================
    has_sklearn = False # =====================================================
    # =========================================================================
    
# =============================================================================
## Nearest distances 
# =============================================================================
try : # =======================================================================
    # =========================================================================
    import sklearn.neighbors 
    # =========================================================================
except ImportError : # ========================================================
    # =========================================================================
    has_sklearn = False 

# =============================================================================
## (2) Helper constants
# =============================================================================
WORKER_KEY    = 'workers' if Version ( "1.6.0" ) <= Version ( scipy.__version__ ) else 'n_jobs'
SCIPY_METRICS = {
    'minkowski' , 'euclidean' , 'l2' , 'sqeuclidean' , 
    'manhattan' , 'cityblock' , 'l1' ,
    'chebyshev' , 'infinity'
}
# =============================================================================
## (3) Nearest Neighbors implementation
# =============================================================================
def nearest_neighbors ( data ,
                        n_neighbors = 10 ,
                        metric      = 'euclidean' ,
                        p           = 2           ,
                        n_jobs      = -1           , **config ) : 
    """ Get nearest neighbors using scipy.spatial.cKDTree (fast L_p metrics) 
        or sklearn.neighbors (advanced metrics)
    """
    metric_clean = str ( metric ).lower ()
    
    # =========================================================================
    ## Use scipy.spatial.cKDTree for standard L_p metrics
    # =========================================================================
    if metric_clean in SCIPY_METRICS or isinstance ( metric , ( int , float ) ) :
        
        if   metric_clean in ( 'euclidean' , 'sqeuclidean' , 'l2' ) : p_val = 2
        elif metric_clean in ( 'manhattan' , 'cityblock'   , 'l1' ) : p_val = 1
        elif metric_clean in ( 'chebyshev' , 'infinity'           ) : p_val = numpy.inf
        else : p_val = p

        config [ WORKER_KEY ] = n_jobs
        tree = scipy.spatial.cKDTree ( data )
        _ , indices = tree.query ( data , k = n_neighbors + 1 , p = p_val , **config )
        return indices [ :, 1: ]

    # =========================================================================
    ## Use sklearn.neighbors for advanced metrics (cosine, haversine, etc.)
    # =========================================================================
    elif has_sklearn :
        
        nn = sklearn.neighbors.NearestNeighbors ( n_neighbors = n_neighbors + 1 , 
                                                  metric      = metric          , 
                                                  p           = p               , 
                                                  n_jobs      = n_jobs          , **config )
        nn.fit ( data )
        _ , indices = nn.kneighbors ( data )
        return indices [ :, 1: ]
    
    # =========================================================================
    ## Error handling
    # =========================================================================
    else : # ==================================================================
        # =====================================================================
        raise ValueError ( f"Metric '{metric}' requires sklearn, which is not installed." )
        # =====================================================================
        

# =============================================================================
## Compute distances to the k-th nearest neighbor for each point in data.
# 
#  Parameters:
#    data (array-like): Input dataset of shape (N, D).
#    k (int): Target neighbor index (default is 1 for the immediate nearest neighbor).
#       metric (str or int): Distance metric to use.
#       p (int): Power parameter for the Minkowski metric.
#         n_jobs (int): Number of parallel jobs for neighbor search (-1 uses all cores).
#         **config: Additional parameters passed to the tree search backend.
#        
#    Returns:
#        numpy.ndarray: 1D array of shape (N,) containing distances to the k-th neighbor.
def nearest_distances (  data   ,
                         k      =  1            ,
                         metric = 'euclidean'   ,
                         p      =  2            ,
                         n_jobs = -1 , **config ):
    """ Compute distances to the k-th nearest neighbor for each point in data.
    
    Parameters:
        data (array-like): Input dataset of shape (N, D).
        k (int): Target neighbor index (default is 1 for the immediate nearest neighbor).
        metric (str or int): Distance metric to use.
        p (int): Power parameter for the Minkowski metric.
        n_jobs (int): Number of parallel jobs for neighbor search (-1 uses all cores).
        **config: Additional parameters passed to the tree search backend.
        
    Returns:
        numpy.ndarray: 1D array of shape (N,) containing distances to the k-th neighbor.
    """
    metric_clean = str(metric).lower()
    
    # =========================================================================
    ## (1) Use scipy.spatial.cKDTree for fast standard L_p metrics
    # =========================================================================
    if metric_clean in SCIPY_METRICS or isinstance(metric, (int, float)):
        
        if   metric_clean in ( 'euclidean' , 'sqeuclidean' , 'l2' ) : p_val = 2
        elif metric_clean in ( 'manhattan' , 'cityblock'   , 'l1' ) : p_val = 1
        elif metric_clean in ( 'chebyshev' , 'infinity'           ) : p_val = numpy.inf
        else                                                        : p_val = p

        config [ WORKER_KEY ] = n_jobs
        tree = scipy.spatial.cKDTree( data )
        
        # Query k + 1 neighbors because the 0-th neighbor is the point itself (distance = 0.0)
        distances, _ = tree.query(data, k=k + 1, p=p_val, **config)
        
        # Extract the k-th neighbor column to guarantee a flat 1D array of shape (N,)
        return distances[:, k]

    # =========================================================================
    ## (2) Use sklearn.neighbors for advanced metrics (cosine, haversine, etc.)
    # =========================================================================
    elif has_sklearn:
        
        nn = sklearn.neighbors.NearestNeighbors ( n_neighbors = k + 1  ,
                                                  metric      = metric ,
                                                  p           = p      ,
                                                  n_jobs      = n_jobs , **config ) 
        nn.fit ( data )
        
        distances , _ = nn.kneighbors(data)
        
        # Extract the k-th neighbor column to guarantee a flat 1D array of shape (N,)
        return distances[:, k]
    
    # =========================================================================
    ## Error handling
    # =========================================================================
    else: # ===================================================================
        # =====================================================================
        raise ValueError(f"Metric '{metric}' requires scikit-learn, which is not installed.")
    
# =============================================================================
## Get the mean and variance for (1D) data array with optional (1D) weight array
#  @code
#  ds = ... ## dataset as structured array
#  mean, cov2 = mean_var ( ds ['x'] )
#  @endcode
#  - with weight 
#  @code
#  ds = ... ## dataset as structured array with weight 
#  mean, cov2 = mean_var ( ds ['x'] , ds['weight'] )
#  @endcode 
def mean_var ( data , weight = None ) :
    """ Get the mean and variance for 1D-data array with optional 1D-weight array

    >>> ds = ... ## dataset as structured array
    >>> mean, cov2 = mean_var( ds ['x'] )
    
    - with weight 
    
    >>> ds = ... ## dataset as structured array with weight 
    >>> mean, cov2 = mean_var ( ds ['x'] , ds['weight'] )
    """
    #
    if weight_trivial ( weight ) :
        mean = numpy.mean ( data , axis = 0 , dtype = float ) 
        var  = numpy.var  ( data , axis = 0 , dtype = float ) 
        return mean , var
    # 
    mean  = numpy.average (   data               , weights = weight , axis = 0 )
    var   = numpy.average ( ( data - mean ) ** 2 , weights = weight , axis = 0 )
    #
    return mean , var 

# =============================================================================
## Get the "normalized" input datasets
#  All floating fields  are calculated as
#  \f[ x = \frac{x - \left\langle x \right\rangle}{\sigma} \f]
#  where \f$ \left\langle x \right\rangle\f$ is a mean  value
#  and \f$ \sigma \f$ is a standard deviation.
# 
#  @code
#  ds      = ... # data set as structured array
#  dsn, J  = normalize ( ds ) 
#  @endcode
#
#  - If several datasets are specified, all floating names must be the same
#  and the mean and sigma are either taken either from the first dataset,
#  if <code>first=True</code> or as combined through all datasets otherwise 
#
#  @code
#  ds1 = ... # data set as structured array
#  ds2 = ... # data set as structured array
#  ds3 = ... # data set as structured array
#  ds1n, ds2n, ds3n = normalize ( ds1 , ds2 , ds3 , first = True )
#  @endcode
#
#  - If <code>weight</code> is specified, this floating column is considered
#  as the weight
#
#  @code
#  ds  = ... # data set as structured array with weight 
#  dsn = normalize ( ds , weight = 'weight' ) 
#  @endcode
#
#  @code
#  ds1 = ... # data set as structured array without weight 
#  ds2 = ... # data set as structured array with weight 
#  datasets    = normalize ( ds1 , ds2 , weight = ( None , 'weight'  ) )
#  ds1n , ds2n = datasets 
#  @endcode
#
#  @attention Only the floating point columns are transformed! 
#  @attention Input datasets are expected to be numpy structured arrays
#
#  @code
#  ds = ... # data set as structured array
#  dsn = normalize ( ds ) 
#  @endcode
def normalize ( ds , *others , weight = () , first = True ) :
    """ Get the `normalized' input datasets
    All floating fields  are calculated as
    
    x = (x - <x>)/sigma
    
    - <x> is a mean value 
    - is a standard deviation.
    
    - If several datasets are specified, all floating names must be the same
    and the mean and sigma are either taken either from the first dataset,
    if `first=True` or as combined through all datasets, otherwise  
    
    - If `weight` is specified, this floating column is considered
    as the weight
    
    - attention Only the floating point columns are transformed! 
    - attention Input datasets are expected to be numpy structured arrays 
    """

    datasets = ( ds , ) + others
    
    nd = len ( datasets ) 
    if not weight                             : weight = nd * [ ''     ]
    elif isinstance ( weight , string_types ) : weight = nd * [ weight ]
    
    assert ( len ( weight ) == nd ) and \
           all ( ( not w ) or isinstance ( w , string_types ) for w in weight ) , \
           'Invalid specification of weight!'
        
    weight = list ( weight )
    for i , w in enumerate ( weight ) :
        if not w : weight [ i ] = '' 
    weight = tuple ( weight )

    ds     = datasets [ 0  ]
    others = datasets [ 1: ]
    
    ## collect the floating columns 
    columns = []
    w0      = weight [ 0 ] 
    for n,t in ds.dtype.fields.items () :
        if t [ 0 ] in numpy_floats  and n != w0 : columns.append ( n ) 
        
    vmeans  = [] 
    for i , c in enumerate ( columns ) :
        mean, var    = mean_var ( ds [ c ] , None if not w0 else ds [ w0 ] )
        vmeans.append ( VE ( mean , var ) )
        
    ## Number of events/effective entries 
    nevents = 1.0 * ds.shape [ 0 ] if not w0 else nEff ( ds [ w0 ] )
    
    if not first and others : 
        nevents = ds.shape[0] 
        for k , dd in enumerate ( others ) :
            
            wk = weight [ k + 1 ] 
            nn = 1.0 * dd.shape [ 0 ] if not wk else nEff ( dd [ wk ] )                
            
            for i , c in enumerate ( columns ) :
                
                mean, var = mean_var ( dd [ c ] , None if not wk else dd [ wk ] )                    
                vv = VE ( mean , var ) 
                vmeans [ i ] = Ostap.Math.two_samples ( vmeans [ i ] , nevents , vv , nn )
                
            nevents += nn
                
    result = []  
    for d in datasets :
        
        nds = d.copy ()
        for ic , c in enumerate ( columns ) :
            vv        = vmeans [ ic ]
            mean      = vv.value ()
            sigma     = vv.error ()                 
            a         = nds [ c ]
            nds [ c ] =  ( a - mean ) / sigma
            
        result.append ( nds )
            
    return tuple ( result ) 

# =============================================================================
## Normalize sample weights to match effective dataset sizes sum(|w|) = N.
def normalize_weight_to_N ( weight , N ) :
    """ Normalize sample weights using sum of absolute values 
    such that sum(|w1|) == N1 and sum(|w2|) == N2.
    """
    weight = numpy.ones ( N , dtype = numpy.float32 ) if weight_trivial ( weight ) else numpy.asarray ( weight , dtype = numpy.float32 )
    weight *= N / numpy.sum ( numpy.abs ( weight ) , dtype = numpy.float64 )
    ## 
    return weight 

# =============================================================================
## Normalize sample weights to match effective dataset sizes sum(|w|) = N.
def normalize_weights_to_N ( weight1 ,
                             weight2 ,
                             N1      ,
                             N2      ) :
    """ Normalize sample weights using sum of absolute values 
    such that sum(|w1|) == N1 and sum(|w2|) == N2.
    """
    w1_trivial = weight_trivial ( weight1 )
    w2_trivial = weight_trivial ( weight2 )

    if w1_trivial and w2_trivial :
        return None , None

    weight1 = normalize_weight_to_N ( weight1 , N1 )
    weight2 = normalize_weight_to_N ( weight2 , N2 )
    
    return weight1 , weight2 

# =============================================================================
## Short labels for various statitical estimators 
Labels = {
    'KS'  : ( U.symbol_KS  , U.method_KS  ) ,  
    'K'   : ( U.symbol_K   , U.method_K   ) , 
    'AD'  : ( U.symbol_AD  , U.method_AD  ) ,
    'CM'  : ( U.symbol_CVM , U.method_CVM ) , 
    'BJ'  : ( U.symbol_BJ  , U.method_BJ  ) , 
    'ZA'  : ( U.symbol_ZA  , U.method_ZA  ) , 
    'ZC'  : ( U.symbol_ZC  , U.method_ZC  ) , 
    'ZK'  : ( U.symbol_ZK  , U.method_ZK  ) ,
    'R'   : ( U.symbol_R   , U.method_R   ) ,
    'U2'  : ( U.symbol_U2  , U.method_U2  ) ,
    ##
    'L1'  : ( U.symbol_L1  , U.method_L1  ) , 
    'L2'  : ( U.symbol_L2  , U.method_L2  ) , 
    'L3'  : ( U.symbol_L3  , U.method_L3  ) , 
    'L4'  : ( U.symbol_L4  , U.method_L4  ) , 
    'L5'  : ( U.symbol_L5  , U.method_L5  ) ,            
    'L6'  : ( U.symbol_L6  , U.method_L6  ) , 
    'L7'  : ( U.symbol_L7  , U.method_L7  ) , 
    ## 
    'W1'  : ( U.symbol_W1  , U.method_W1  ) ,
    'W2'  : ( U.symbol_W2  , U.method_W2  ) ,
    'AB'  : ( U.symbol_AB  , U.method_AB  ) , 
    'ST'  : ( U.symbol_ST  , U.method_ST  ) , 
    'MD'  : ( U.symbol_MD  , U.method_MD  ) , 
    'VDW' : ( U.symbol_VDW , U.method_VDW ) ,
    'BM'  : ( U.symbol_BM  , U.method_BM  ) , 
    'ES'  : ( U.symbol_ES  , U.method_ES  ) , 
    'MW'  : ( U.symbol_MW  , U.method_MW  ) ,
    'S'   : ( U.symbol_S   , U.method_S   ) ,  
    'W'   : ( U.symbol_W   , U.method_W   ) ,
    ##
    'NLL' : ( U.symbol_NLL , U.method_NLL ) ,
    'AIC' : ( U.symbol_AIC , U.method_AIC ) ,
    'BIC' : ( U.symbol_BIC , U.method_BIC ) ,  
} 
# =============================================================================
## lower-case shortcuts:
Keys = {    
    'KS'  : ( 'ks'   , 'kolmogorov'    , 'kolmogorovsmirnov'     , 'smirnov'   ) , 
    'K'   : ( 'k'    , 'kuiper'                                          ) , 
    'AD'  : ( 'ad'   , 'anderson'      , 'andersondarling'        , 'darling'  ) , 
    'CM'  : ( 'cm'   , 'cramer'        , 'cramervonmises'         , 'vonmises' ) , 
    'BJ'  : ( 'bj'   , 'berkjones'     , 'berk'                 ) ,
    'ZA'  : ( 'za'   , 'zhanga'        , 'zhangza'              ) , 
    'ZC'  : ( 'zc'   , 'zhangc'        , 'zhangzc'              ) , 
    'ZK'  : ( 'zk'   , 'zhangk'        , 'zhangzk'              ) ,
    'R'   : ( 'r'    , 'rosenblatt'    ) ,     
    'U2'  : ( 'u2'   , 'watsonu2'      , 'u2watson' , 'watson'   ) ,
    ## 
    'W1'  : ( 'w1'   , 'wasserstein1'  ) ,     
    'W2'  : ( 'w2'   , 'wasserstein2'  ) ,
    'AB'  : ( 'ab'   , 'anseribradley' , 'anseri'   , 'bradley'  ) ,
    'ST'  : ( 'st'   , 'siegeltukey'   , 'siegel'   , 'tukey'    ) , 
    'MD'  : ( 'md'   , 'mood'          ) , 
    'VDW' : ( 'vdw'  , 'vanderwaerden' ) , 
    'BM'  : ( 'bm'   , 'brunnermunzel' , 'brunner'  , 'munzel'    ) , 
    'ES'  : ( 'es'   , 'eppssingleton' , 'epps'     , 'singleton' ) ,
    'MW'  : ( 'mw'   , 'mannwhitney'   , 'mann'     , 'whitney'     , 'wilcoxon' ) ,
    'S'   : ( 's'    , 'savage'        ) ,
    ##
    'W'   : ( 'w'   , 'wasserstein'  ) ,     
    ##
    'NLL' : ( 'nll' ,              ) , 
    'AIC' : ( 'aic' , 'akaike'     ) ,  
    'BIC' : ( 'bic' , 'bayesian'   ) , 
    ##
    'L1'  : ( 'l1'  , 'lepage' , 'lepage1' , 'lepagel1' ) ,
    'L2'  : ( 'l2'  ,            'lepage2' , 'lepagel2' ) ,
    'L3'  : ( 'l3'  ,            'lepage3' , 'lepagel3' ) ,
    'L4'  : ( 'l4'  ,            'lepage4' , 'lepagel4' ) ,
    'L5'  : ( 'l5'  ,            'lepage5' , 'lepagel5' ) ,
    'L6'  : ( 'l6'  ,            'lepage6' , 'lepagel6' ) ,
    'L7'  : ( 'l7'  ,            'lepage7' , 'lepagel7' ) ,      
    }
# =============================================================================
if ( 3 , 15 ) <= python_info : # ==============================================
    Labels = frozendict ( Labels )
    Keys   = frozendict ( Keys   )    
# =============================================================================
assert Labels.keys() == Keys.keys() , "Mismatch between Labels & Keys structures!"
# =============================================================================
__all_1D_names = cidict ( transform = cidict_fun )
for k,vv in Keys.items() :
    for v in vv : __all_1D_names [ v ] = k
# =============================================================================
## Get the internal  name for external 1D-method
def method_1D ( mm ) :
    """ Get the internal  name for external 1D-method
    """
    return __all_1D_names.get ( mm , '' ) 

# =============================================================================
pvalue_types = num_types + ( VE , )
nsigma_types = pvalue_types  
# =============================================================================
## Format the row for Goodness-of-Fit/Two-Sampes-Test tables
#  @code
#  tvalue = ...
#  pvalue = ...
#  ecdf   = ... 
#  header , row = format_row ( tvalue = tvalue, pvalue = pvalue , ecdf = ecdf )
#  @endcode
def format_row ( tvalue    = None , ## observed t-value 
                 pvalue    = None , ## p-value 
                 tecdf     = None , ## ECDF fot t-values fom toys  
                 pcounter  = None , ## efficiency counter from toys -> p-value 
                 tcounter  = None , ## simple counter for t-values from toys
                 nsigma    = None , ## significance (in units of sigma) 
                 precision = 4    ,
                 width     = 6    ) :
    """ Format the row for the 2S/GoF tables
    >>> tvalue = ...
    >>> pvalue = ...
    >>> ecdf   = ...
    >>> header , row = format_row ( tvalue = tvalue , pvalue = pvalue  , ecdf = ecdf )
    """
    
    has_tvalue   = not tvalue   is None and isinstance ( tvalue   , num_types            ) 
    has_tecdf    = not tecdf    is None and isinstance ( tecdf    , ECDF                 ) and not    tecdf.empty () 
    has_pvalue   = not pvalue   is None and isinstance ( pvalue   , pvalue_types         ) and 0 <= float ( pvalue ) <= 1 
    has_pcounter = not pcounter is None and isinstance ( pcounter , ( EE , EffCounter )  ) and not pcounter.empty () 
    has_tcounter = not tcounter is None and isinstance ( tcounter , ( SE , WSE        )  ) and not tcounter.empty () 
    has_nsigma   = not nsigma   is None and isinstance ( nsigma   , pvalue_types         ) and 0 <= float ( nsigma ) 
        
    if   not has_pvalue and has_tecdf and has_tvalue :
        pvalue       = tecdf.estimate ( tvalue )
        has_pvalue   = True 
    elif not has_pvalue and has_pcounter          :
        pvalue       = counter.eff    
        has_pvalue   = True 

    if not has_tcounter and has_tecdf :
        tcounter     = tecdf.counter () 
        has_tcounter = True 

    if not has_nsigma and has_pvalue :
        
        pv         = clip_pvalue  ( pvalue ) 
        nsigma     = significance ( pv     ) ## convert  it to significance
        has_nsigma = True 
    
    header     = full_header

    ## full row 
    if has_tvalue and has_pvalue and has_tcounter :
        

        mean       = tcounter.mean   ()
        rms        = tcounter.rms    () 
        vmin, vmax = tcounter.minmax () 

        items      = tvalue, mean, rms , vmin , vmax
        row, unit  = pretty_row  ( *items , width = width , precision = precision )
        unit       = '[%s]' % unit if unit else unit
        
        pv         = clip_pvalue  ( pvalue ) 
        nsigma     = significance ( pv     ) ## convert  it to significance
        ##
        
        pvalue     = format_pvalue ( pvalue )
        nsigma     = format_nsigma ( nsigma )

        row = row + ( unit , pvalue , nsigma )
        
        return header , row

    elif has_tvalue and has_pvalue :
        
        items      = tvalue, 
        row, unit  = pretty_row  ( *items , width = width , precision = precision )
        unit       = '[%s]' % unit if unit else unit
        
        pv         = clip_pvalue  ( pvalue )
        nsigma     = significance ( pv     )
        
        pvalue     = format_pvalue ( pvalue )
        nsigma     = format_nsigma ( nsigma )
         
        row     = row + ( '' , '' , '' , '' , unit , pvalue , nsigma )
        return header , row 

    elif has_pvalue :

        pv         = clip_pvalue  ( pvalue ) 
        nsigma     = significance ( pv     ) ## convert  it to significance
        ## 
       
        pvalue     = format_pvalue ( pvalue )
        nsigma     = format_nsigma ( nsigma )

        row        = '' , '' , '' , '', '' , '' , pvalue , nsigma  
        
        return header , row

    elif has_tcounter :
        
        mean       = tcounter.mean   ()
        rms        = tcounter.rms    () 
        vmin, vmax = tcounter.minmax () 

        items      = mean, rms , vmin , vmax
        row, unit  = pretty_row  ( *items , width = width , precision = precision )
        unit       = '[%s]' % unit if unit else unit
        
        row = ( '', ) + row + ( unit , '' , '' )
        
        return header , row
    
    elif has_tvalue :
        
        items      = tvalue, 
        row, unit  = pretty_row  ( *items , width = width , precision = precision )
        unit       = '[%s]' % unit if unit else unit
        row        = row + ( '' , '' , '' , '' , unit , '' , '' ) 
        
        return header, row

    elif has_nsigma :
        
        nsigma     = format_nsigma ( nsigma )
        row        = '' , '' , '' , '' , '' , '' , '' , nsigma 
        
        return header, row
    
    ## no data for table 
    return header , ()

# =============================================================================
## Format the result of  the Goodness-of-Fit/Two-Sampes-Test into tabel row 
#  @code
#  header , row = format_result ( result = result  )
#  @endcode
def format_result ( result ,
                    precision = 4    ,
                    width     = 6    ) :
    """ Format the result of  the Goodness-of-Fit/Two-Sampes-Test into tabel row 
    >>> header , row = format_result ( result = result  )
    """
    return format_row ( tvalue    = result.t_value   ,
                        pvalue    = result.p_value   ,
                        tecdf     = result.t_ecdf    , 
                        pcounter  = result.p_counter ,
                        tcounter  = result.t_counter ,
                        nsigma    = result.n_sigma   ,
                        precision = precision        ,
                        width     = width            ) 

# ==========================================================================
## Get results in form of the table 
def format_table ( tvalue    = None ,
                   pvalue    = None ,
                   tecdf     = None ,
                   tcounter  = None ,
                   pcounter  = None ,
                   nsigma    = None ,
                   precision = 4    ,
                   width     = 6    , 
                   title     = ''   ,
                   prefix    = ''   ,
                   style     = ''   ) :
    """ Get results in form of the table 
    """
    
    header , row = format_row ( tvalue    = tvalue    ,
                                pvalue    = pvalue    ,
                                tecdf     = tecdf     ,
                                pcounter  = pcounter  , 
                                tcounter  = tcounter  , 
                                nsigma    = nsigma    , 
                                precision = precision ,
                                width     = width     ) 
    rows = [ header ]
    rows.append ( row )
    rows = T.remove_empty_columns ( rows ) 
    return T.table ( rows               ,
                     title     = title  ,
                     prefix    = prefix ,
                     alignment = 10*'c' ,
                     style     = style  )

# =============================================================================
## Draw ECDF + 2 lines when/if t-value specified
#  @code
#  ecdf   = ...
#  tvalue = ...
#  result = draw_ecdf ( ecdf , tvalue = tvalue ) 
#  @endcode 
def draw_ecdf ( ecdf          ,
                tvalue = None ,
                option = ''   , *options , **kwargs ) :
    """ Draw ECDF + 2 lines when/if t-value specified
    >>> ecdf   = ...
    >>> tvalue = ...
    >>> result = draw_ecdf ( ecdf , tvalue = tvalue ) 
    """

    has_tvalue  = isinstance ( tvalue , num_types )
    
    xmin , xmax = ecdf.xmin () , ecdf.xmax ()
    
    if has_tvalue :
        tvalue  = float ( tvalue ) 
        xmin    = min ( xmin , tvalue )
        xmax    = max ( xmax , tvalue )

    delta  = xmax - xmin
    xmin  -= 0.10 * delta 
    xmax  += 0.10 * delta 
 
    xmin , xmax = axis_range ( xmin , xmax , delta = 0.20 )

    ## some transformation  
    kw = cidict ( transform = cidict_fun , **kwargs )
        
    kw [ 'xmin'      ] = kw.pop ( 'xmin'       , xmin   ) 
    kw [ 'xmax'      ] = kw.pop ( 'xmax'       , xmax   )
    kw [ 'color'     ] = kw.pop ( 'linecolor'  , Orange )
    kw [ 'linewidth' ] = kw.pop ( 'linewidth'  , 2      )
    kw [ 'maxvalue'  ] = kw.pop ( 'maxvalue'   , 1.05   )
    kw [ 'minvalue'  ] = kw.pop ( 'minvalue'   , 1e-8   )
    kw [ 'copy'      ] = kw.pop ( 'copy'       , True   )

    result = ecdf.draw  ( option = option , *options , **kw )
    
    ## draw ECDF 
    if not  has_tvalue : return result
    
    ## vertical line 
    vline     = ROOT.TLine ( tvalue , 1e-3 , tvalue , 1 - 1e-3 )
    
    ## horisontal line 
    xmin      = kw [ 'xmin' ]
    xmax      = kw [ 'xmax' ]
    dx        = ( xmax - xmin ) / 200.0 
    e         = ecdf ( tvalue )
    hline     = ROOT.TLine ( xmin + dx , e , xmax - dx , e )

    ## 
    vline.SetLineWidth  ( 4     ) 
    vline.SetLineColor  ( Green )
    ## 
    hline.SetLineWidth  ( 2     ) 
    hline.SetLineColor  ( Blue  )  
    hline.SetLineStyle  ( 9     ) 
    ##
    ecdf.__lines = vline , hline 
    ##
    ## ROOT.SetOwnership ( vline , False ) 
    ## ROOT.SetOwnership ( hline , False )
    ## 
    vline.draw ( 'same' , copy = True )
    hline.draw ( 'same' , copy = True )
    ## 
    return result, vline, hline 


# ==============================================================================
if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
##                                                                      The END 
# =============================================================================


    
