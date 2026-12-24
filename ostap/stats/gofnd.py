#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/gof_1d.py
#  Set of utulities for goodness-of-fit studies for multidimensional fits
#  @see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
#  @see https://doi.org/10.1088/1748-0221/5/09/P09004
#  @see http://arxiv.org/abs/arXiv:1003.1768
# 
#  @author Artem Egorychev Artem.Egorychev@cern.ch 
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
#  @date   2024-09-16
# =============================================================================
""" Simple utulities for goodness-of-fit studies for multidimensionao fits 

- see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
- see https://doi.org/10.1088/1748-0221/5/09/P09004
- see http://arxiv.org/abs/arXiv:1003.1768

"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2024-09-29"
__all__     = (
    ## 
    'MIX'                , ## Mixed-Samples                Goodness-of-Fit method 
    'PPD'                , ## Point-to-Point Dissimilarity Goodness-of-Fit method 
    'DNN'                , ## Distance-to-Nearest-Neighbor Goodness-Of-Fit method
    ##
    'USTAT'              , ## Alternative implementation of DNN method
    'NLL'                , ## Use -log L       as GoF estimator 
    'AkaikeIC'           , ## Use Akaike IC    as GoF estimator 
    'BayesianIC'         , ## Use Bayesian IC  as GoF estimator
    ## 
    'ADVAL_LightGBM'      , ## Use Adversarial Validation as GoF estimator 
    'ADVAL_HistoGBoost'   , ## Use Adversarial Validation as GoF estimator 
    'ADVAL_GBoost'        , ## Use Adversarial Validation as GoF estimator 
    'ADVAL_CatBoost'      , ## Use Adversarial Validation as GoF estimator
    'ADVAL_XGBoost'       , ## Use Adversarial Validation as GoF estimator 
    'ADVAL_RandomForest'  , ## Use Adversarial Validation as GoF estimator 
    'ADVAL_PyTorch_Adam'  , ## Use Adversarial Validation as GoF estimator 
    'ADVAL_PyTorch_LBFGS' , ## Use Adversarial Validation as GoF estimator 
    ##
    ## 1D-(weighted) case
    'KolmogorovSmirnov'  , ## Kolmogorov-Sminov GoF estimator
    'Kuiper'             , ## Kuiper            GoF estimator 
    'AndersonDarling'    , ## Anderson-Darling  GoF estimator 
    'CramerVonMises'     , ## Cramer-von Mises  GoF estimator 
    'BerkJones'          , ## Berk-Jones        GoF estimator     
    ## 1D-(non-weighted) case 
    'ZK'                 , ## ZK                GoF estimator
    'ZA'                 , ## ZA                GoF estimator
    'ZC'                 , ## ZC                GoF estimator
    ## Some simple, fast but crude estimators
    'KullbackLeibler'    , ## Very crude estimator based on Kullback-Leibler's divergency 
    'Jeffrey'            , ## Very crude estimator based on Jeffrey's divergency 
    'JensenShannon'      , ## Very crude estimator based on Jensen-Shannon divergency 
    'Mahalanobis'        , ## Very crude estimator based on Mahalanobis' distance
    'Hotelling'          , ## Very crude estimator based on Hotelling's distance 
    'Bhattacharyya'      , ## Very crude estimator based on Bhattacharyya's divergency 
    'Wasserstein'        , ## Very crude estimator based on Wasserstein's divergency 
    'Hellinger'          , ## Very crude estimator based on Hellinger's divergency 
    ## Pair-combinations Lepage-like estmators 
    'Lepage1'            , ## Lepage-1                GoF estimator
    'Lepage1'            , ## Lepage-2                GoF estimator
    'Lepage1'            , ## Lepage-3                GoF estimator
    'Lepage1'            , ## Lepage-4                GoF estimator
    'Lepage1'            , ## Lepage-5                GoF estimator
    'Lepage1'            , ## Lepage-6                GoF estimator
    'Lepage1'            , ## Lepage-7                GoF estimator      
    ##
    'Chi2'               , ## Use binned chi2 as an estimator (1,2&3D)
    # =========================================================================
    ## useful wrappers to run several Goodness-Of-Fit estimators 
    # =========================================================================
    'GoodnessOfFitTest1' , ## useful wrapper to run several Goodness-Of-Fit estimators 
    'GoodnessOfFitTest2' , ## useful wrapper to run several Goodness-Of-Fit estimators 
    'GoodnessOfFitTest3' , ## useful wrapper to run several Goodness-Of-Fit estimators 
    # =========================================================================    
) # ===========================================================================
# =============================================================================
from   ostap.core.ostap_types   import num_types, integer_types, sized_types, sequence_types 
from   ostap.core.cpu_info      import HAS_AVX2 
from   ostap.utils.core         import typename  
from   ostap.utils.basic        import classprop
from   ostap.stats.gof          import AGoF, AGoFnp 
from   ostap.core.core          import Ostap, VE 
from   ostap.math.math_base     import axis_range
from   ostap.fitting.ds2numpy   import ds2numpy
from   ostap.stats.counters     import EffCounter 
from   ostap.utils.progress_bar import progress_bar
from   ostap.utils.utils        import random_name
from   ostap.utils.config       import Config
from   ostap.stats.ustat        import USTAT
from   ostap.plotting.color     import Navy, DarkGreen
from   ostap.stats.gof_utils    import format_row, draw_ecdf  
from   ostap.stats.utils        import ( weight_trivial   ,
                                         TwoDataSets      ,
                                         ComparisonResult ,
                                         method_name      , 
                                         symbol_COMBINE   ,
                                         method_COMBINE   )
from   ostap.fitting.pdfbasic   import APDF1, PDF1
from   ostap.fitting.fithelpers import SETPARS
from   ostap.stats.gofnp        import TwoSamplesTest2 
import ostap.stats.pvalues      as     PVS
import ostap.stats.utils        as     U 
import ostap.stats.gof_np       as     GNP
import ostap.logger.table       as     T 
import ROOT, numpy, math, abc   
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.gofnd' )
# =============================================================================
logger.debug ( 'Simple utilities for goodness-of-fit studies for multidimensional fits' )
# =============================================================================
## @class GoF
#  A base class for family of methods to probe Goodness-of-Fit
class GoF(AGoF,Config) :
    """ A base class for family of methods to probe Goodness-of-Fit
    """
    def __init__ ( self               ,
                   estimator          , ## actual GoF-evaluator
                   mcFactor           ,
                   mcMin      = 1000  , ## minimal size of MC sample 
                   sample     = False ,
                   parameters = {}    , ## PDF parameters 
                   genconf    = {}    ) : 
        ##
        if not isinstance ( estimator  , AGoFnp ) : raise TypeError  ( "Invalid type  for `estimator` : %s" % typename ( estimator ) )
        if not isinstance ( mcFactor   , int    ) : raise TypeError  ( "Invalid type  for `mcFactor`  : %s" % typename ( mcFactor  ) )
        if not 1 <= mcFactor                      : raise ValueError ( "Invalid value for `mcFactor`  : %d" %            mcFactor     )
        ##
        if isinstance ( mcMin , int ) and 1 <= mcMin : self.__mcMin = mcMin
        else                                         : self.__mcMin = None 
        ##
        self.__estimator  = estimator 
        self.__mcFactor   = mcFactor
        self.__sample     = True if sample else False
        self.__genconf    = genconf
        self.__parameters = {}     ## PDF parameters 

        silent = estimator.silent if hasattr ( estimator , 'silent' ) else True  
        Config.__init__ ( self , silent = silent )
        
    # =======================================================================
    ## get all configration parameters
    @property 
    def config ( self ) :
        conf = {}
        conf.update ( super().config )
        conf [ 'estimator'  ] = self.estimator
        conf [ 'mcFactor'   ] = self.mcFactor 
        conf [ 'mcMin'      ] = self.mcMin 
        conf [ 'sample'     ] = self.sample   
        conf [ 'genconf'    ] = self.genconf  
        conf [ 'parameetrs' ] = self.parameters 
        return conf 

    @property
    def estimator( self ) :
        """`estimator` : Actual Goodness-of-Fit estimator, same as `gof`"""
        return self.__estimator
    
    @property
    def gof      ( self ) :
        """`gof`       : Actual Goodness-of-Fit estimator, same as `estimator`"""
        return self.estimator    
        
    @property
    def mcFactor ( self ) :
        """`mcFactor` : scale-factor for the size of MC-dataset,  O(10)"""
        return self.__mcFactor
    
    @property
    def mcMin ( self ) :
        """`mcMin` : minimal size of MC-daatset to generate """
        return self.__mcMin
    
    @property
    def nToys ( self )  :
        """`nToys` : number of toys/permutations for toys/permutations test"""
        return self.gof.nToys

    @property
    def sample ( self ) :
        """`sample` : sample number of events for generation step?"""
        return self.__sample

    @property
    def genconf ( self ) :
        """`genconf` : additinnal parameters for `pdf.generate`"""
        return self.__genconf     

    @property
    def parameters ( self ) :
        """`parameters`: addtitional PDF parameters to be set"""
        return self.__parameters 
      
    @property
    def progress ( self ) :
        """`progress` : show progress bar?"""
        return self.gof.progress 
    
    @property
    def parallel ( self ) :
        """`parallel` : parallel processing where/when/if possible?"""
        return self.gof.parallel
    
    @property
    def symbol ( self ) :
        """`symbol` : symbol, associated with the actual GoF-method 
        """
        return self.gof.symbol 
    
    @property
    def method ( self ) :
        """`method` : the actual GoF-method 
        """
        return self.gof.method

    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weights_supported`: Are weights supported by this estimator?
        """
        return self.gof.weights_supported
    
    # =========================================================================
    ## Does it rely on Two-Samples-Test? 
    @property 
    def two_samples ( self ) :
        """`two_samples`: does it rely on Two-Samples-Test? 
        """
        return self.gof.two_samples 

    # =========================================================================
    ## dimensionality of the problem: 
    #  - <code>dmax=None</code> or <code>dmax=0</code> : no upper limit 
    #  @code
    #  gof = ...
    #  dmin , dmax = gof.dimensionality
    #  n_features  = ...
    #  if  1 <= dmin <= n_features and ( not dmax or n_features <= dmax ) :
    #  ...    <it's OK>  
    #  @endcode
    @property 
    def dimensionality ( self ) :
        """`dimensionality` : dimensionality of the problem
        
        - `dmax=None` or `dmax=0` :  no upper limit
        
        >>> gof = ...
        >>> dmin , dmax = gof.dimensionality
        >>> n_features  = ...
        >>> if  1 <= dmin <= n_features and ( not dmax or n_features <= dmax ) :
        ...      <it's OK>  
        """
        return self.gof.dimensionality 

    @property
    def t_value   ( self ) : return self.gof.t_value
    @property
    def p_value   ( self ) : return self.gof.p_value
    @property
    def t_ecdf    ( self ) : return self.gof.t_ecdf 
    @property
    def t_counter ( self ) : return self.gof.t_counter 
    @property
    def p_counter ( self ) : return self.gof.p_counter 
        
    # =========================================================================
    # serialize it (for parallelization) 
    def __getstate__ ( self ) :
        """ Serialize it (for parallelization)
        """
        return { 'estimator'  : self.gof      ,
                 'mcFactor'   : self.mcFactor ,
                 'mcMin'      : self.mcMin    ,
                 'sample'     : self.sample   , 
                 'genconf'    : self.genconf  ,
                 'parameters' : self.parameters }
    
    # =========================================================================
    # De-serialize it (for parallelization) 
    def __setstate__ ( self , state ) :
        """ (De)Serialize it (for parallelization)
        """
        self.__estimator  = state.pop ( 'estimator'          )
        self.__mcFactor   = state.pop ( 'mcFactor'   , 20    )
        self.__mcMin      = state.pop ( 'mcMin'              )
        self.__sample     = state.pop ( 'sample'     , False )
        self.__genconf    = state.pop ( 'genconf'    , {}    )
        self.__parameters = state.pop ( 'parameters' , {}    )

    # =========================================================================
    ## Check PDF & DATA
    #  @code
    #  pdf  = ...
    #  data = ...
    #  gof  = ....
    #  gof.check ( pdf ,data ) 
    #  @endcode 
    def check ( self , pdf , data ) :
        """ Check PDF & DATA
        >>> pdf  = ...
        >>> data = ...
        >>> gof  = ....
        >>> gof.check ( pdf ,data ) 
        """
        if not isinstance ( pdf  , APDF1           ) : raise TypeError ( "Invalid type of `pdf`: %s"  % typename ( pdf  ) )
        if not isinstance ( data , ROOT.RooAbsData ) : raise TypeError ( "Invalid type of `data`: %s" % typename ( data ) )
        ##
        if not self.weights_supported and not data.weight_trivial :
            raise TypeError ( "data has weights but weights are not supported %s" % typename ( self ) ) 
        ##
        dmin , dmax = self.dimensionality
        dim  = len ( pdf.vars ) 
        if dim < dmin or ( dmax and 0 < dmax < dim ) :
            raise TypeError ( "invalid problem dimension: %s<=%s<=%s" % ( dmin , dim , dmax ) )
        ## 
        return True
    
    # =========================================================================
    ## Calculate t-value for Goodness-of-Fit 
    #  - convert to numpy arrays and call corresponding Two-Sample-Test estimator 
    #  @code
    #  ppd    = ...
    #  pdf    = ...  
    #  data   = ... 
    #  tvalue = ppd ( pdf , data ) 
    #  @endcode
    def tvalue ( self , pdf , data ) :
        """ Calculate t-value for Goodness-of-Fit
        - convert to numpy arrays and call corresponding Two-Sample-Test estimator 
        >>> gof    = ...
        >>> pdf    = ... 
        >>> data   = ... 
        >>> tvalue = gof.tvalue ( pdf , data ) 
        """
        ## 
        self.check ( pdf , data ) 
        ## 
        with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) :
            datasets = self.transform ( pdf , data )
        return self.gof.tvalue ( data1     = datasets.data1   ,
                                 data2     = datasets.data2   ,
                                 weight1   = datasets.weight1 ,
                                 weight2   = datasets.weight2 ,
                                 normalize = True    )
    
    # =========================================================================
    ## Calculate the t & p-values
    #  - convert to numpy arrays and call GoF 
    #  @code
    #  ppd  = ...
    #  pdf  = ...
    #  data = ... 
    #  t , p = ppd.pvalue ( pdf , data )
    #  @endcode 
    def pvalue ( self , pdf , data , * , tvalue = None ) :
        """ Calculate the t & p-values
        >>> gof   = ...
        >>> pdf   = ... 
        >>> data  = ... 
        >>> t , p = gof.pvalue ( pdf , data ) 
        """
        if not self.two_samples : raise TypeError ( "Invalid PVALUE-method for this estimator" % typename ( self ) )
        ## 
        self.check ( pdf , data )
        ## 
        with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) :
            datasets = self.transform ( pdf , data )            
        return self.gof.pvalue ( data1   = datasets.data1   ,
                                 data2   = datasets.data2   ,
                                 weight1 = datasets.weight1 ,
                                 weight2 = datasets.weight2 ,
                                 tvalue  = tvalue           )
        
    # =========================================================================
    ## Calculate t-value for Goodness-of-Fit test
    #  @code
    #  gof   = ...
    #  pdf   = ...  
    #  data  = ... 
    #  t_value = gof ( pdf , data ) 
    #  @endcode
    def __call__ ( self , pdf , data ) :
        """ Calculate T-value for Goodness-of-Fit
        >>> gof   = ...
        >>> pdf   = ... 
        >>> data  = ... 
        >>> t_value = gof ( pdf , data ) 
        """
        ## 
        self.check ( pdf , data )
        ## 
        with SETPARS ( pdf , dataset = data ) :
            return self.tvalue ( pdf , data ) 

    # =======================================================================
    ## Generate MC dataset from PDF according to the model data
    def generate ( self , pdf , data ) :
        """ Generate MC dataset from PDF according to data 
        """
        
        if isinstance ( pdf  , APDF1 ) :

            ## (1) use the effective number of entries here!            
            nEvents = data.nEff () * self.mcFactor
            ## (2) integer? 
            if not self.sample : nEvents = math.ceil ( nEvents )
            ## (3) apply mc-min:
            if isinstance ( self.mcMin , int ) and 1 < self.mcMin :
                nEvents = max ( nEvents , self.mcMin ) 

        else :

            from ostap.fitting.simfit import SimFit 
            if isinstance ( pdf , SimFit ) :
                
                nEvents = data.sizes ( pdf.sample )
                nEvents.pop ( '' , None )
                if not nEvents : raise TypeError ( "Cannot deduce category sizes from dataset" )
                if  0 < self.mcFactor and 1 != self.mcFactor :
                    nEvents = { c : n * self.mcFactor for c,n in nEvents.items () }
                    
                total       = float ( sum ( n for c,n in nEvents.items() ) ) 
                if isinstance ( self.mcMin , int ) and 1 < self.mcMin and total < self.mcMin :
                    nEvents = { c : n * self.mcMin / total for c,n in nEvents.items() } 
                                            
                else :
                    
                    raise TypeError ( "Invalid type of `pdf`: %s"  % typename ( pdf  ) )

                
        with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) :            
                    
            ## 
            dset    = pdf.generate ( nEvents = nEvents     ,
                                     varset  = data        ,
                                     sample  = self.sample , **self.genconf )
            ## 
            while self.sample and not dset :
                dset = pdf.generate ( nEvents = nEvents     ,
                                      varset  = data        ,
                                      sample  = self.sample , **self.genconf )        
            return dset 

    # ==========================================================================
    ## Transform a (pdf,data) pair into (data_np, mc_np, w_data,w_mc) fourplet 
    #  @code
    #  gof      = ...
    #  pdf      = ...
    #  data     = ... ## as ROOT.RooAbsData 
    #  datasets = gof.transform ( pdf , data ) 
    #  @endcode
    def transform  ( self , pdf , data ) :
        """ Transform a (pdf,data) pair into (data_np, mc_np, w_data, w_mc) fourplet 
        >>> gof      = ...
        >>> pdf      = ...
        >>> data     = ... ## as ROOT.RooAbsData
        >>> datasets = gof.transform ( pdf , data ) 
        """
        self.check ( pdf , data ) 

        trivial_weight = data.weight_trivial
        
        with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) :            
            
            data1    = data
            data2    = self.generate ( pdf , data )
        
        vars1    = data1.get () 
        vars2    = data2.get ()
        
        wname    = data1.wname
        
        var_lst  = tuple ( sorted ( v.name for v in vars1 if v in vars2 and v.name != wname ) )  
        
        ds1 , w1 = data1.slice ( var_lst , progress = False , structured = True )
        ds2 , _  = data2.slice ( var_lst , progress = False , structured = True )
        
        if trivial_weight or weight_trivial ( w1 ) : return TwoDataSets ( data1   = ds1 ,
                                                                          data2   = ds2 ) 
        return TwoDataSets ( data1   = ds1  ,
                             data2   = ds2  ,
                             weight1 = w1   ,
                             weigth2 = None ) 
    
    # =========================================================================
    ## Draw the empirical CDF from permutations or toys  
    def draw  ( self , option = '' , * , tvalue = None , **kwargs ) :
        """ Draw empirical CDF from permutations or toys 
        """
        ## 
        ecdf = self.t_ecdf 
        if not ecdf : return ecdf 
        ## 
        has_tvalue = isinstance ( tvalue , num_types )
        ## 
        if not has_tvalue : return draw_ecdf ( ecdf , tvalue = None   , option = option , **kwargs )
        result, vline, hline     = draw_ecdf ( ecdf , tvalue = tvalue , option = option , **kwargs )
        ## 
        self._vline = vline 
        self._hline = hline 
        ##
        return result, vline, hline   

    # =========================================================================
    ## Get results in a form of the table 
    def report ( self            ,
                 tvalue   = None ,
                 pvalue   = None ,
                 tecdf    = None ,
                 pcounter = None ,
                 tcounter = None ,
                 title    = ''   ,
                 prefix   = ''   ,
                 style    = None ) :
        """ Get results in a for of the table 
        """
        title    = title  if title else '%s %s GoF-report' % ( self.symbol , self.method )  
        return self.gof.report ( tvalue   = tvalue   , 
                                 pvalue   = pvalue   , 
                                 tecdf    = tecdf    , 
                                 pcounter = pcounter , 
                                 tcounter = tcounter , 
                                 title    = title    , 
                                 prefix   = prefix   ,
                                 style    = style    )
    
    # ========================================================================
    ## Get results in form of the row in the table
    #  @code
    #  gof = ...
    #  header , row = gof.the_row ( ... ) 
    #  @endcode `
    def the_row ( self             ,
                  tvalue    = None ,
                  pvalue    = None ,
                  tecdf     = None ,
                  pcounter  = None ,
                  tcounter  = None ,
                  precision = 4    ,
                  width     = 6    ) :         
        """ Get results in form of the table 
        >>> gof = ...
        >>> header , row = gof.the_row ( ... ) 
        """
        return self.gof.the_row ( tvalue    = tvalue    ,
                                  pvalue    = pvalue    , 
                                  tecdf     = tecdf     ,
                                  pcounter  = pcounter  ,
                                  tcounter  = tcounter  ,
                                  precision = precision ,
                                  width     = width     )
    
    # =========================================================================
    ## Get results in a form of the table 
    def report ( self          ,
                 title  = ''   ,
                 prefix = ''   ,
                 style  = None ) :
        """ Get results in a for of the table 
        """
        return self.gof.report ( title  = title  if title else '%s GoF-report' % typename ( self ) , 
                                 prefix = prefix ,
                                 style  = style  )
    
# =============================================================================
## @class MIX
#  Implementation of "Mixed samples" method 
#  for probing of Goodness-Of-Fit
#  @see M.Williams, "How good are your fits?
#       Unbinned multivariate goodness-of-fit tests in high energy physics"
#  @see https://doi.org/10.1088/1748-0221/5/09/P09004
#  @see http://arxiv.org/abs/arXiv:1003.1768
#
#  M.Williams writes:
#     The method <...> is easy to use and conceptually it is easy to understand.
#     It is excellent at rejecting large localized discrepancies but fairly poor
#     at rejecting small omnipresent ones.  The p-values can be calculated analytically.
#     This method would make a nice addition to the high energy physics g.o.f. toolkit.
class MIX(GoF) : 
    """ Implementation of "Mixed Sample" method 
    for probing of Goodness-Of-Fit
    - see M.Williams, "How good are your fits?
           Unbinned multivariate goodness-of-fit tests in high energy physics"
    - see https://doi.org/10.1088/1748-0221/5/09/P09004
    - see http://arxiv.org/abs/arXiv:1003.1768

    M.Williams writes:
    The method <...> is easy to use and conceptually it is easy to understand.
    It is excellent at rejecting large localized discrepancies but fairly poor
    at rejecting small omnipresent ones.  The p-values can be calculated analytically.
    This method would make a nice addition to the high energy physics g.o.f. toolkit.
    """
    # =========================================================================
    ## create the estimator
    #  @param nToys    : (int)  number of permutations/toys 
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param mcMin    : (int)  minimal size of MC-dataset 
    def __init__ ( self                 ,
                   nToys       = 1000   ,
                   parallel    = False  ,
                   n_neighbors = 10     ,
                   mcFactor    = 20     ,
                   mcMin       = 1000   , 
                   silent      = True   , **params ) : 
        """ Create Mixed Sample Estimator
    
        Parameters  

        - mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int)  number of permutations/toys 
        """
        
        GoF.__init__ ( self ,
                       estimator = GNP.MIXnp ( nToys       = nToys       ,
                                               parallel    = parallel    ,
                                               n_neighbors = n_neighbors ,
                                               silent      = silent      , **params ) ,                          
                       mcFactor = mcFactor ,
                       mcMin    = mcMin    )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return GNP.MIXnp.symbol
            
# =============================================================================
## @class PPD
#  Implementation of concrete method "Point-To-Point Dissimilarity"
#  for probing of Goodness-Of-Fit
#  @see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
#  @see https://doi.org/10.1088/1748-0221/5/09/P09004
#  @see http://arxiv.org/abs/arXiv:1003.1768 
#  Important parameters:
#  - mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data
#  - mc2mc    : (bool) should distances witng (large) mc-dataset be accounted for? 
#  - nToys    : (int)  number of permutations/toys 
#  - psi      : type of psi/distance function 
#  - sigma    : sigma scale (used for psi=`gaussian`)
#
#  M.Williams writes: 
#    The method <...> has excellent rejection power for both large localized
#    discrepancies and small omnipresent ones.  Determining the p-value
#    requires re-sampling the data (using the permutation test) which uses
#    a relatively large amount of processing time.
#    The method is not as easy to understand conceptually as some of
#    the other methods <..> .
#    These downsides are not enough to out-way its excellent performance;
#    this is a very powerful g.o.f. tool.
class PPD(GoF) : 
    """ Implementation of concrete method "Point-To-Point Dissimilarity" for probing of Goodness-Of-Fit
    - see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
    - see https://doi.org/10.1088/1748-0221/5/09/P09004
    - see http://arxiv.org/abs/arXiv:1003.1768 

    Important parameters:
    
    - mc2mc    : (bool)  should distances within (large) mc-dataset be accounted for? 
    - nToys    : (int)   number of permutations/toys 
    - psi      : (str)   type of psi/distance function 
    - sigma    : (float) sigma scale (used for psi=`gaussian`) 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data

    M.Williams writes: 
    ... The method <...> has excellent rejection power for both large localized
    ... discrepancies and small omnipresent ones.  Determining the p-value
    ... requires re-sampling the data (using the permutation test) which uses
    ... a relatively large amount of processing time.
    ... The method is not as easy to understand conceptually as some of
    ... the other methods <..> .
    ... These downsides are not enough to out-way its excellent performance;
    ... this is a very powerful g.o.f. tool.
    """
    # =========================================================================
    ## create the estimator
    #  @param mc2mc    : (bool) should distances within (large) mc-dataset be accounted for? 
    #  @param nToys    : (int)  number of permutations/toys 
    #  @param psi      : type of psi/distance function 
    #  @param sigma    : sigma scale (used for psi=`gaussian`)
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    def __init__ ( self                   , * , 
                   mc2mc     = False      , 
                   nToys     = 1000       ,
                   psi       = 'gaussian' ,
                   sigma     = 0.10       ,
                   parallel  = False      ,
                   mcFactor  = 20         ,
                   mcMin     = 1000       , 
                   silent    = True       , **params ) : 
        """ Create the Point-to-Point Dissimilarity estimator
        
        Parameters  

        - mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data
        - mc2mc    : (bool) should distances within (large) mc-dataset be accounted for? 
        - nToys    : (int)  number of permutations/toys 
        - psi      : type of psi/distance function 
        - sigma    : sigma scale (used for psi=`gaussian`)
        """
        
        GoF.__init__ ( self ,
                       estimator = GNP.PPDnp ( mc2mc    = mc2mc    , 
                                               nToys    = nToys    ,
                                               psi      = psi      ,
                                               sigma    = sigma    ,
                                               parallel = parallel ,
                                               silent   = True     , **params ) ,                          
                       mcFactor = mcFactor ,
                       mcMin    = mcMin    )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return GNP.PPDnp.symbol
    
# =============================================================================
## @class DNN
#  Distance-to-Nearest-Neighour GoF-method 
#  @see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
#  @see https://doi.org/10.1088/1748-0221/5/09/P09004
#  @see http://arxiv.org/abs/arXiv:1003.1768
#
#  - M.Williams writes: 
#    The method <..> is easy to use, requires very little processing time and is
#    conceptually fairly easy to understand; however it is not very powerful.
#    The U-statistic it defines does provide a useful easy-to-visualize diagnostic
#    tool (especially for very high dimensional analyses), but its quantitative
#    usefulness as a g.o.f. test is limited.  
class DNN(GoF) : 
    """ Implementation of concrete method "Distance-to-Nearest Neighbor" for probing of Goodness-Of-Fit
    - see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
    - see https://doi.org/10.1088/1748-0221/5/09/P09004
    - see http://arxiv.org/abs/arXiv:1003.1768 

    M.Williams writes: 
    ... The method <..> is easy to use, requires very little processing time and is
    ... conceptually fairly easy to understand; however it is not very powerful.
    ... The U-statistic it defines does provide a useful easy-to-visualize diagnostic
    ... tool (especially for very high dimensional analyses), but its quantitative
    ... usefulness as a g.o.f. test is limited.  
    """
    def __init__ ( self                    ,
                   histo     = 100         ,
                   nToys     = 500         ,
                   sample    = False       ,
                   parallel  = False       ,
                   algorithm = 'Greenwood' , 
                   silent    = True        ,
                   
                   progress = True  ) : 
        
        ## initialize the base 
        GoF.__init__ ( self             ,
                       estimator = GNP.DNNnp ( histo     = histo     ,
                                               nToys     = nToys     ,
                                               algorithm = algorithm ,
                                               parallel  = parallel  , 
                                               silent    = silent    ,
                                               progress  = progress  ) ,
                       mcFactor = 1      ,
                       mcMin    = None   , 
                       sample   = sample )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return GNP.DNNnp.symbol
    
    # =========================================================================
    ## Calculate t-value for Goodness-of-Fit 
    #  @code
    #  ppd    = ...
    #  pdf    = ...  
    #  data   = ... 
    #  tvalue = ppd ( pdf , data ) 
    #  @endcode
    def tvalue ( self , pdf , data ) :
        """ Calculate t-value for Goodness-of-Fit
        >>> gof    = ...
        >>> pdf    = ... 
        >>> data   = ... 
        >>> tvalue = gof.tvalue ( pdf , data ) 
        """
        ##
        self.check ( pdf, data )
        ##
        with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) :
            datasets = self.transform ( pdf , data )
        return self.gof ( datasets.data1   ,
                          datasets.data2   , 
                          normalize = True )
    
    # =========================================================================
    ## (internal method) Transform pdf&data
    def transform ( self , pdf , data ) :
        """ (internal method) Transform pdf&data
        """
        self.check ( pdf , data ) 
        
        trivial_weight = data.weight_trivial 
  
        vs1  = pdf .vars
        vs2  = data.get()
        vlst = set() 
        for v in vs1 :
            if v in vs2 : vlst.add ( v.name )
        vlst = tuple ( vlst ) 
        
        pdf_name = random_name ( prefix = 'pdf_' , suffix = '_value' )
        while pdf_name in data : pdf_name = random_name ( prefix = 'pdf_' , suffix = '_value' )            

        with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) :
            ## convert the input data into structured array with the additional column with PDF-values 
            ds1  = ds2numpy ( data , vlst , more_vars = { pdf_name : pdf } )
            
        ## split structured array into "normal" array of PDF-values & (structured) array of data 
        vpdf = ds1 [ pdf_name      ]         
        ds1  = ds1 [ list ( vlst ) ]
        
        return TwoDataSets ( data1 = ds1 , data2 = vpdf )
        
    # =========================================================================
    ## Calculate the t & p-values
    #  - p-value is estimated using toys 
    #  @code
    #  dnn  = ...
    #  pdf  = ...
    #  data = ... 
    #  t , p = dnn.pvalue ( pdf , data )
    #  @endcode 
    def pvalue ( self , pdf , data , * , tvalue = None ) :
        """ Calculate the t & p-values
        - p-value is estimated using toys 
        >>> dnn  = ...
        >>> pdf  = ... 
        >>> data = ... 
        >>> t , p = dnn.pvalue ( pdf , data ) 
        """
        self.check ( pdf , data ) 

        ## call underlying method
        t_value = self.tvalue ( pdf , data  ) if tvalue is None else tvalue 
        
        ## prepare toys
        from ostap.stats.pvalue import TOYS 
        toys = TOYS ( self                   ,
                      t_value = t_value      ,
                      pdf     = pdf          ,
                      N_data  = len ( data ) ,
                      sample  = self.sample  )
        
        result = toys.run ( self.nToys               ,
                            parallel = self.parallel , 
                            progress = self.progress ,
                            silent   = self.silent   )
                        
        self.gof.t_value   = result.t_value 
        self.gof.p_value   = result.p_value 
        self.gof.t_ecdf    = result.t_ecdf
        self.gof.t_counter = result.t_counter 
        self.gof.p_counter = result.p_counter
        
        p_value = result.p_value
        
        return t_value, p_value
    
# =============================================================================
## @class NLL
#  Trivial `estimator' for -log N as `fit-quality'
#  - @attention the absolute value of -log L is *not* a true GoF-estimator
#  toys are needed!
class NLL(AGoF,Config) :
    """  Trivial `estimator' for -log N as fit-quality.
    - attention the absolute value of -log L is not a true GoF-estimator
    - toys are needed!
    """
    def __init__ ( self             ,
                   fitresult        , * , 
                   fitconf    = { 'silent' : True  , 'draw' : False } ,
                   nToys      = 100   , 
                   sample     = False ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   parameters = {}    ) :

        if not fitresult or  not isinstance ( fitresult , ROOT.RooFitResult ) :
            raise TypeError ( "Invalid fit-result %s" % typename ( fitresult ) )

        assert isinstance ( nToys , integer_types ) and 1 <= nToys , \
            "Invalid nToys %s" % typename ( nToys )

        self.__sample     = True if sample   else False 
        self.__parallel   = True if parallel else False 
        self.__progress   = True if progress else False 
        self.__fitconf    = fitconf
        self.__nToys      = nToys
        ## 
        self.__fitresult  = fitresult
        self.__parameters = parameters
        ## 
        self.__t_value    = None
        self.__t_counter  = None
        self.__t_ecdf     = None
        self.__p_value    = None
        self.__p_counter  = None
        ### 
        self.__n_data     = 0
        ## 
        Config.__init__ ( self , silent     = silent  )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_NLL
    
    @property
    def method ( self ) :
        """`method` : the actual GoF-method 
        """
        return U.method_NLL

    # =========================================================================
    ## dimensionality of the problem: 
    #  - <code>dmax=None</code> or <code>dmax=0</code> : no upper limit 
    #  @code
    #  gof = ...
    #  dmin , dmax = gof.dimensionality
    #  n_features  = ...
    #  if  1 <= dmin <= n_features and ( not dmax or n_features <= dmax ) :
    #  ...    <it's OK>  
    #  @endcode
    @property 
    def dimensionality ( self ) :
        """`dimensionality` : dimensionality of the problem
        
        - `dmax=None` or `dmax=0` :  no upper limit
        
        >>> gof = ...
        >>> dmin , dmax = gof.dimensionality
        >>> n_features  = ...
        >>> if  1 <= dmin <= n_features and ( not dmax or n_features <= dmax ) :
        ...      <it's OK>  
        """
        return ( 1 , None ) 

    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weghts_supported`: Are weights supported by this estimator?
        """
        return False 

    # =========================================================================
    ## Does it rely on Two-Samples-Test? 
    @property 
    def two_samples ( self ) :
        """`two_samples`: does it rely on Two-Samples-Test? 
        """
        return False 

    # =======================================================================
    ## get all configration parameters
    @property 
    def config ( self ) :
        
        conf = {}
        conf.update ( super().config )
        conf [ 'fitresult'         ] = self.fitresult 
        conf [ 'fitconf'           ] = self.fitconf   
        conf [ 'nToys'             ] = self.nToys      
        conf [ 'sample'            ] = self.sample   
        conf [ 'parallel'          ] = self.parallel 
        conf [ 'progress'          ] = self.progress
        conf [ 'weights_supported' ] = self.weights_supported
        conf [ 'parameters'        ] = self.parameters

        return conf
    
    # =======================================================================
    ## serialize the object 
    def __getstate__ ( self ) :
        """ Serialize the object
        """
        return { 'sample'     : self.sample      ,  
                 'parallel'   : self.parallel    ,
                 'silent'     : self.silent      ,
                 'progress'   : self.progress    ,
                 'fitconf'    : self.fitconf     ,
                 'fitresult'  : self.fitresult   ,
                 'nToys'      : self.nToys       ,
                 't_ecdf'     : self.__t_ecdf    ,
                 't_value'    : self.__t_value   , 
                 't_counter'  : self.__t_counter ,
                 'p_value'    : self.__p_value   ,
                 'p_counter'  : self.__p_counter , 
                 'n_data'     : self.__n_data    , 
                 'parameters' : self.parameters  } 
    
    # =======================================================================
    ## De-serialize the object 
    def __setstate__ ( self , state ) :
        """ De-serialize the object
        """
        self.  silent     = state.pop ( 'silent'     )        
        self.__sample     = state.pop ( 'sample'     )
        self.__parallel   = state.pop ( 'parallel'   )
        self.__progress   = state.pop ( 'progress'   )        
        self.__fitconf    = state.pop ( 'fitconf'    )
        self.__fitresult  = state.pop ( 'fitresult'  )        
        self.__nToys      = state.pop ( 'nToys'      )
        self.__t_ecdf     = state.pop ( 't_ecdf'     )
        self.__t_value    = state.pop ( 't_value'    )
        self.__t_counter  = state.pop ( 't_counter'  )
        self.__p_value    = state.pop ( 'p_value'    )
        self.__p_counter  = state.pop ( 'p_counter'  )
        self.__n_data     = state.pop ( 'n_data'     )
        self.__parameters = state.pop ( 'parameters' )

    # =========================================================================
    @property
    def sample    ( self ) :
        """`sample` : sample number of events for toys?"""
        return self.__sample
    
    @property
    def progress    ( self ) :
        """`progress` : show progress bar?"""
        return self.__progress
    
    @property
    def parallel  ( self ) :
        """`parallel` : parallel processing?"""
        return self.__parallel
    
    @property
    def fitconf   ( self ) :
        """`fitconf` : configuraton of fit (arguments for `PDF.fitTo`)"""
        return self.__fitconf
    
    @property
    def fitresult ( self ) :
        """`fitresult` : initially specified fit result"""
        return self.__fitresult
    
    @property
    def parameters ( self ) :
        """`parameters` : more PDF parameters"""
        return self.__parameters
    
    @property
    def nToys     ( self ) :
        """`nToys: number of pseudoexperiments for p-value"""
        return self.__nToys  

    @property
    def n_data ( self ) :
        """`n_data: size of dataset"""
        return self.__n_data
    
    @property
    def t_ecdf ( self ) :
        """`t_ecdf: empirical CDF for t-values"""
        return self.__t_ecdf 

    # =========================================================================
    ## Check PDF & DATA
    #  @code
    #  pdf  = ...
    #  data = ...
    #  gof  = ....
    #  gof.check ( pdf ,data ) 
    #  @endcode 
    def check ( self , pdf , data ) :
        """ Check PDF & DATA
        >>> pdf  = ...
        >>> data = ...
        >>> gof  = ....
        >>> gof.check ( pdf ,data ) 
        """
        if not isinstance ( pdf  , APDF1           ) : raise TypeError ( "Invalid type of `pdf`: %s"  % typename ( pdf  ) )
        if not isinstance ( data , ROOT.RooAbsData ) : raise TypeError ( "Invalid type of `data`: %s" % typename ( data ) )
        ##
        if not self.weights_supported and not data.weight_trivial :
            raise TypeError ( "data has weights but weights are not supported %s" % typename ( self  ) ) 
        ##
        dmin , dmax = self.dimensionality
        dim  = len ( pdf.vars ) 
        if dim < dmin or ( dmax and 0 < dmax < dim ) :
            raise TypeError ( "invalid problem dimension: %s<=%s<=%s" % ( dmin , dim , dmax ) )
        ## 
        return True

    # =========================================================================
    ## Calculate t-value for Goodness-of-Fit test
    #  @code
    #  gof   = ...
    #  pdf   = ...  
    #  data  = ... 
    #  t_value = gof ( pdf , data ) 
    #  @endcode
    def __call__ ( self , pdf , data ) :
        """ Calculate T-value for Goodness-of-Fit
        >>> gof   = ...
        >>> pdf   = ... 
        >>> data  = ... 
        >>> t_value = gof ( pdf , data ) 
        """
        return self.tvalue ( pdf , data ) 
    
    # =========================================================================
    ## Get the actual t-value from the fit-result 
    def the_tvalue   ( self , fitresult , n_data  ) :
        """ Get the actual t-value from the fit-result
        """        
        return fitresult.minNll () 
        
    # ===========================================================================
    ## get the t-value 
    def tvalue ( self, pdf , data ) :
        """ Get t-value: -log L here 
        """
        ##
        self.check ( pdf , data ) 
        ##
        with SETPARS ( pdf , dataset = data , set_pars = self.parameters , silent = True  ) : 
            
            pdf.load_params ( self.fitresult , silent = True )            
            r , _ = pdf.fitTo ( data , **self.fitconf )
            
        self.__n_data = len ( data ) 
        tv = self.the_tvalue ( r , self.n_data ) 
        del r
        
        self.__t_value = tv         
        return tv
    
    # =========================================================================
    ## Calculate the t & p-values
    #  @code
    #  gof  = ...
    #  pdf  = ...
    #  data = ... 
    #  t_value , p_value = gof.pvalue ( pdf , data )
    #  @endcode 
    def pvalue ( self , pdf , data , * , tvalue = None ) :
        """ Calculate the t & p-values
        >>> gof  = ...
        >>> pdf  = ... 
        >>> data = ... 
        >>> t_value , p_value = gof.pvalue ( pdf , data ) 
        """
        self.check ( pdf , data )
        ##
        with SETPARS ( pdf , dataset = data , silent = True , set_pars = self.parameters  ) :
            
            pdf.load_params ( self.fitresult , silent = True )
            
            t_value   = self.the_tvalue ( self.fitresult , len ( data ) ) if tvalue is None else tvalue 
            
            ## prepare toys
            from ostap.stats.pvalue import TOYS 
            toys = TOYS ( self                        ,
                          t_value    = t_value        ,
                          pdf        = pdf            ,
                          N_data     = len ( data )   ,
                          sample     = self.sample    ,
                          parameters = self.fitresult )
            
            result = toys.run ( self.nToys , 
                                parallel = self.parallel , 
                                progress = self.progress , 
                                silent   = self.silent   ) 
                        
        ## get ECDF from toys
        
        self.__t_ecdf    = result.t_ecdf        
        self.__p_counter = result.p_counter
        self.__t_counter = result.t_counter
        self.__t_value   = result.t_value
        self.__p_value   = result.p_value
        
        p_value          = result.p_value
        self.__n_data    = len ( data ) 
            
        return t_value, p_value
        
    # =========================================================================
    ## Draw the empirical CDF from toys  
    def draw  ( self , option = '' , * , tvalue = None , **kwargs ) :
        """ Draw empirical CDF from toys 
        """
        ## 
        ecdf = self.t_ecdf 
        if not ecdf : return ecdf 
        ##
        t_value = self.the_tvalue ( self.fitresult , self.n_data ) if tvalue is None else tvalue
        ## 
        result, vline, hline = draw_ecdf (  ecdf , tvalue = t_value , option = option , **kwargs )
        ## 
        self._vline = vline 
        self._hline = hline 
        ##
        ecdf.__lines = vline , hline 
        ## 
        return result, vline, hline   

    # =========================================================================
    ## Get results in a form of the table 
    def report ( self           ,
                 tvalue   = None ,
                 pvalue   = None ,
                 tecdf    = None ,
                 pcounter = None ,
                 tcounter = None ,
                 title    = ''   ,
                 prefix   = ''   ,
                 style    = None ) :
        """ Get results in a for of the table 
        """
        title    = title if title else '%s %s GoF-report [#%d]' %  ( self.symbol , self.method , self.nToys ) 
        return super().report ( tvalue   = tvalue   if not tvalue   is None else self.__t_value   ,
                                pvalue   = pvalue   if not pvalue   is None else self.__p_value   ,
                                tecdf    = tecdf    if not tecdf    is None else self.__t_ecdf    ,
                                pcounter = pcounter if not pcounter is None else self.__p_counter ,
                                tcounter = tcounter if not tcounter is None else self.__t_counter ,
                                title    = title  , 
                                prefix   = prefix ,
                                style    = style  )
    
    # ========================================================================
    ## Get results in form of the row in the table
    #  @code
    #  gof = ...
    #  header , row = gof.the_row ( ... ) 
    #  @endcode `
    def the_row ( self             ,
                  tvalue    = None ,
                  pvalue    = None ,
                  tecdf     = None ,
                  pcounter  = None ,                  
                  tcounter  = None ,                  
                  precision = 4    ,
                  width     = 6    ) :         
        """ Get results in form of the table 
        >>> gof = ...
        >>> header , row = gof.the_row ( ... ) 
        """
        return super().the_row ( tvalue    = tvalue   if not tvalue   is None else self.__t_value   ,
                                 pvalue    = pvalue   if not pvalue   is None else self.__p_value   ,
                                 tecdf     = tecdf    if not tecdf    is None else self.__t_ecdf    ,
                                 pcounter  = pcounter if not pcounter is None else self.__p_counter ,
                                 tcounter  = tcounter if not tcounter is None else self.__t_counter ,
                                 precision = precision ,
                                 width     = width     )
# =============================================================================
## @class AkaikeIC
#  Use Akaike information criterion as `estimate` for Goodness-of-Fit
class AkaikeIC(NLL) :
    """  Trivial `estimator' for Akaike information criterion as fit-quality.
    - attention: the absolute value of -log L is not a true GoF-estimator
    - toys are needed!
    """
    # =========================================================================
    ## get the actual t-value from the fit-result 
    def the_tvalue   ( self , fitresult , n_data ) : return fitresult.aic () 

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_AIC
    
    @property
    def method ( self ) :
        """`method` : the actual GoF-method 
        """
        return U.method_AIC

# =============================================================================
## @class BayesianIC
#  Use Bayesian information criterion as `estimate` for Goodness-of-Fit
class BayesianIC(NLL) :
    """  Trivial `estimator' for Bayesian informatio criterion as fit-quality.
    - attention: the absolute value of -log L is not a true GoF-estimator
    - toys are needed!
    """
    
    # =========================================================================
    ## get the actual t-value from the fit-result 
    def the_tvalue   ( self , fitresult , n_data ) : return fitresult.bic ( n_data ) 

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_BIC
    
    @property
    def method ( self ) :
        """`method` : the actual GoF-method 
        """
        return U.method_BIC

# =============================================================================
## @class ADVAL_LightGBM
#  Use "adversatial validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_LGBM 
class ADVAL_LightGBM(GoF) : 
    """ Implementation of concrete method LightGBM-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   mcFactor   = 20    ,
                   mcMin      = 1000  ,                   
                   ADVAL_TYPE = None  , **params ) : 
    
        """ Create the Adversarial Validation estimator 

        Parameters  

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        if ADVAL_TYPE is None : 
            from ostap.stats.adval import ADVAL_LGBM as ADVAL_TYPE
            
        from ostap.stats.adval import ADVAL_base
        assert issubclass ( ADVAL_TYPE , ADVAL_base ) , "Invalid ADVAL_TYPE %s" % ADVAL_TYPE 
            
        GoF.__init__ ( self ,
                       estimator = ADVAL_TYPE ( nToys    = nToys    ,
                                                parallel = parallel ,
                                                silent   = silent   ,
                                                progress = progress , **params ) ,                       
                       mcFactor = mcFactor ,
                       mcMin    = mcMin    )
    
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_LGBM
    
    @property
    def t_value   ( self ) : return self.gof.t_value
    @property
    def p_value   ( self ) : return self.gof.p_value
    @property
    def t_ecdf    ( self ) : return self.gof.t_ecdf 
    @property
    def p_counter ( self ) : return self.gof.p_counter 
    @property
    def t_counter ( self ) : return self.gof.t_counter 

    # =========================================================================
    ## Calculate T-value for Goodness-of-Fit 
    #  @code
    #  ppd    = ...
    #  pdf    = ...  
    #  data   = ... 
    #  tvalue = ppd ( pdf , data ) 
    #  @endcode
    def tvalue ( self , pdf , data ) :
        """ Calculate T-value for Goodness-of-Fit
        >>> ppd    = ...
        >>> pdf    = ... 
        >>> data   = ... 
        >>> tvalue = ppd.tvalue ( pdf , data ) 
        """
        self.check ( pdf , data )
        ## 
        with SETPARS ( pdf , dataset = data , silent = True , set_pars = self.parameters ) :
            datasets = self.transform ( pdf , data )         
        ## estimate the t-value 
        return self.gof ( data1   = datasets.data1   ,    
                          data2   = datasets.data2   , 
                          weight1 = datasets.weight1 , 
                          weight2 = datasets.weight2 ) 
    
    # =========================================================================
    ## Calculate the t & p-values
    #  @code
    #  ppd  = ...
    #  pdf  = ...
    #  data = ... 
    #  t , p = ppd.pvalue ( pdf , data )
    #  @endcode 
    def pvalue ( self , pdf , data , * , tvalue = None ) :
        """ Calculate the t & p-values
        >>> ppd  = ...
        >>> pdf  = ... 
        >>> data = ... 
        >>> t , p = ppd.pvalue ( pdf , data ) 
        """
        ##
        self.check ( pdf , data )
        ## 
        with SETPARS ( pdf , dataset = data , silent = True , set_pars = self.parameters ) :
            datasets = self.transform ( pdf , data )         
        ## estimate t&p-values 
        return self.gof.pvalue ( data1   = datasets.data1   ,    
                                 data2   = datasets.data2   , 
                                 weight1 = datasets.weight1 , 
                                 weight2 = datasets.weight2 ,
                                 tvalue  = tvalue           )        

    
# =============================================================================
## @class ADVAL_HistoGBoost
#  Use "Adversarial Validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_HGBC 
class ADVAL_HistoGBoost(ADVAL_LightGBM) : 
    """ Implementation of concrete method XGBoost-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations
    
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               ,
                   mcFactor  = 20     , 
                   nToys     = 400    ,
                   parallel  = False  ,
                   silent    = True   ,
                   progress  = True   , **params ) : 
    
        """ Create the Adversarial Validation estimator 

        Parameters  

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        from ostap.stats.adval import ADVAL_HGBC as ADVAL_TYPE 
        ADVAL_LightGBM.__init__ ( self ,
                                  mcFactor   = mcFactor ,
                                  nToys      = nToys    ,
                                  parallel   = parallel ,
                                  silent     = silent   ,
                                  ADVAL_TYPE = ADVAL_TYPE , **params )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_HGBC
    
# =============================================================================
## @class ADVAL_GBoost
#  Use "Adversarial Validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_GBC 
class ADVAL_GBoost(ADVAL_LightGBM) : 
    """ Implementation of concrete method XGBoost-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations
    
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               ,
                   mcFactor  = 20     , 
                   nToys     = 400    ,
                   parallel  = False  ,
                   silent    = True   ,
                   progress  = True   , **params ) : 
    
        """ Create the Adversarial Validation estimator 

        Parameters  

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        from ostap.stats.adval import ADVAL_GBC as ADVAL_TYPE 
        ADVAL_LightGBM.__init__ ( self ,
                                  mcFactor   = mcFactor ,
                                  nToys      = nToys    ,
                                  parallel   = parallel ,
                                  silent     = silent   ,
                                  ADVAL_TYPE = ADVAL_TYPE , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_GBC 
    
# =============================================================================
## @class ADVAL_XGBoost
#  Use "Adversarial Validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_XGB 
class ADVAL_XGBoost(ADVAL_LightGBM) : 
    """ Implementation of concrete method XGBoost-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations
    
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               ,
                   mcFactor  = 20     , 
                   nToys     = 400    ,
                   parallel  = False  ,
                   silent    = True   ,
                   progress  = True   , **params ) : 
    
        """ Create the Adversarial Validation estimator 

        Parameters  

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        from ostap.stats.adval import ADVAL_XGB as ADVAL_TYPE 
        ADVAL_LightGBM.__init__ ( self ,
                                  mcFactor   = mcFactor ,
                                  nToys      = nToys    ,
                                  parallel   = parallel ,
                                  silent     = silent   ,
                                  ADVAL_TYPE = ADVAL_TYPE , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_XGB 
    
# =============================================================================
## @class ADVAL_RandomForest
#  Use "Adversarial Validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_RF 
class ADVAL_RandomForest(ADVAL_LightGBM) : 
    """ Implementation of concrete method RandomForest-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations
    
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               ,
                   mcFactor  = 20     , 
                   nToys     = 400    ,
                   parallel  = False  ,
                   silent    = True   ,
                   progress  = True   , **params ) : 
    
        """ Create the Adversarial Validation estimator 

        Parameters  

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        from ostap.stats.adval import ADVAL_RF as ADVAL_TYPE 
        ADVAL_LightGBM.__init__ ( self ,
                                  mcFactor   = mcFactor   ,
                                  nToys      = nToys      ,
                                  parallel   = parallel   ,
                                  silent     = silent     ,
                                  ADVAL_TYPE = ADVAL_TYPE , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_RF
    
# ============================================================================
## @class ADVAL_CatBoost
#  Use "Adversarial Validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_CATB 
class ADVAL_CatBoost(ADVAL_LightGBM) : 
    """ Implementation of concrete method CatBoost-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations
        
    Important parameters:
        
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
        
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               ,
                   mcFactor  = 20     , 
                   nToys     = 400    ,
                   parallel  = False  ,
                   silent    = True   ,
                   progress  = True   , **params ) : 
            
        """ Create the Adversarial Validation estimator 

        Parameters  
            
        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        from ostap.stats.adval import ADVAL_CATB as ADVAL_TYPE 
        ADVAL_LightGBM.__init__ ( self ,
                                  mcFactor   = mcFactor ,
                                  nToys      = nToys    ,
                                  parallel   = parallel ,
                                  silent     = silent   ,
                                  ADVAL_TYPE = ADVAL_TYPE , **params )
            
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_CATB
    
# ============================================================================
## @class ADVAL_PyTorch_Adam
#  Use "Adversarial Validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_TORCH
class ADVAL_PyTorch_Adam(ADVAL_LightGBM) : 
    """ Implementation of concrete method CatBoost-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations
        
    Important parameters:
        
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
        
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               ,
                   mcFactor  = 20     , 
                   nToys     = 400    ,
                   parallel  = False  ,
                   silent    = True   ,
                   progress  = True   , **params ) : 
            
        """ Create the Adversarial Validation estimator 

        Parameters  
            
        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        from ostap.stats.adval import ADVAL_TORCH_ADAM as ADVAL_TYPE 
        ADVAL_LightGBM.__init__ ( self       ,
                                  mcFactor   = mcFactor ,
                                  nToys      = nToys    ,
                                  parallel   = parallel ,
                                  silent     = silent   ,
                                  ADVAL_TYPE = ADVAL_TYPE , **params )

# ============================================================================
## @class ADVAL_PyTorch_LBFGS
#  Use "Adversarial Validation" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
#  @see ADVAL_TORCH
class ADVAL_PyTorch_LBFGS(ADVAL_LightGBM) : 
    """ Implementation of concrete method CatBoost-based Adversation Validation for probing of Goodness-Of-Fit
    -   t-value is defined via AUC
    -   p-value if defined via permutations
        
    Important parameters:
        
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
        
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               ,
                   mcFactor  = 20     , 
                   nToys     = 400    ,
                   parallel  = False  ,
                   silent    = True   ,
                   progress  = True   , **params ) : 
            
        """ Create the Adversarial Validation estimator 

        Parameters  
            
        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        from ostap.stats.adval import ADVAL_TORCH_LBFGS as ADVAL_TYPE 
        ADVAL_LightGBM.__init__ ( self ,
                                  mcFactor   = mcFactor ,
                                  nToys      = nToys    ,
                                  parallel   = parallel ,
                                  silent     = silent   ,
                                  ADVAL_TYPE = ADVAL_TYPE , **params )

        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_TORCH_LBFGS

# =============================================================================
## @class KolmogorovSmirnov
#  Goodness of 1D (weighted) fit estimator using Kolmogorov-Smirnot test 
class KolmogorovSmirnov(GoF) :
    """ Goodness of 1D (weighted) fit estimator using Kolmogorov-Smirnot test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self           , *     , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   ESTIMATOR_TYPE = None  ,
                   mcFactor       = 20    ,
                   mcMin          = 1000  , **params     ) : 
        
        from ostap.stats.gof1dw import KolmogorovSmirnov as KS, ClassicalGoF as BS 
        if not ESTIMATOR_TYPE : ESTIMATOR_TYPE = KS        
        assert issubclass ( ESTIMATOR_TYPE , BS ) , "Invalid ESTIMATOR %s" % ESTIMATOR_TYPE
        
        GoF.__init__ ( self ,
                       estimator = ESTIMATOR_TYPE ( nToys    = nToys    ,
                                                    parallel = parallel ,
                                                    silent   = silent   ,
                                                    progress = progress , **params ) ,                       
                       mcFactor = mcFactor ,
                       mcMin    = mcMin    )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_KS
                
    @property
    def t_value   ( self ) : return self.gof.t_value
    @property
    def p_value   ( self ) : return self.gof.p_value
    @property
    def t_ecdf    ( self ) : return self.gof.t_ecdf 
    @property
    def p_counter ( self ) : return self.gof.p_counter 
    @property
    def t_counter ( self ) : return self.gof.t_counter 

    # =========================================================================
    ## Calculate T-value for Goodness-of-Fit 
    #  @code
    #  ppd    = ...
    #  pdf    = ...  
    #  data   = ... 
    #  tvalue = ppd ( pdf , data ) 
    #  @endcode
    def tvalue ( self , pdf , data ) :
        """ Calculate T-value for Goodness-of-Fit
        >>> ppd    = ...
        >>> pdf    = ... 
        >>> data   = ... 
        >>> tvalue = ppd.tvalue ( pdf , data ) 
        """
        self.check ( pdf , data )
        ##
        with SETPARS ( pdf , dataset = data , silent = True , set_pars = self.parameters ) :
            datasets = self.transform ( pdf , data )         
        ## estimate the t-value 
        return self.gof ( data1   = datasets.data1   ,    
                          data2   = datasets.data2   , 
                          weight1 = datasets.weight1 , 
                          weight2 = datasets.weight2 ) 
    
    # =========================================================================
    ## Calculate the t & p-values
    #  @code
    #  ppd  = ...
    #  pdf  = ...
    #  data = ... 
    #  t , p = ppd.pvalue ( pdf , data )
    #  @endcode 
    def pvalue ( self , pdf , data , * , tvalue = None ) :
        """ Calculate the t & p-values
        >>> ppd  = ...
        >>> pdf  = ... 
        >>> data = ... 
        >>> t , p = ppd.pvalue ( pdf , data ) 
        """
        self.check ( pdf , data )
        ## 
        with SETPARS ( pdf , dataset = data , silent = True , set_pars = self.parameters ) :
            datasets = self.transform ( pdf , data )         
        ## estimate t&p-values 
        return self.gof.pvalue ( data1   = datasets.data1   ,    
                                 data2   = datasets.data2   , 
                                 weight1 = datasets.weight1 , 
                                 weight2 = datasets.weight2 ,
                                 tvalue  = tvalue           )        

# =============================================================================
## @class Kuiper
#  Goodness of 1D (weighted) fit estimator using Kuiper test 
class Kuiper ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Kolmogorov-Smirnot test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self           , *     , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Kuiper as KK
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = K        ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_K
                
# =============================================================================
## @class AndersonDarling
#  Goodness of 1D (weighted) fit estimator using Anderson-Darling test 
class AndersonDarling ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Anderson-Darlinh test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self               , * , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = False ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import AndersonDarling as AD 
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AD       ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_AD

# =============================================================================
## @class CramerVonMises
#  Goodness of 1D (weighted) fit estimator using Cramer-von Mises test 
class CramerVonMises ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Cramer-von Mises test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self           , *     , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import CramerVonMises as CvM 
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = CvM      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_CVM
    
# =============================================================================
## @class BerkJones 
#  Goodness of 1D (weighted) fit estimator using Berk-Jones test 
class BerkJones ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Berk-Jones test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import BerkJones as BJ
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = BJ     ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_BJ
    
# =============================================================================
## @class ZA
#  Goodness of 1D (weighted) fit estimator using Zhang' ZA test 
class ZA ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Zhang' ZA test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import ZA as AAA
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA   ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ZA
    
# =============================================================================
## @class ZC
#  Goodness of 1D (weighted) fit estimator using Zhang' ZC test 
class ZC ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Zhang' ZC test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , * , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import ZC as AAA
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ZC
    
# =============================================================================
## @class ZK
#  Goodness of 1D (weighted) fit estimator using Zhang' ZK test 
class ZK ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Zhang' ZK test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , * , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import ZK as AAA 
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
      
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ZK

# =============================================================================
## @class Wasserstein1 
#  Goodness of 1D (weighted) fit estimator using Wasserstein-1  
class Wasserstein1 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Wasserstein-1  
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , * , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Wasserstein1 as W1  
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = W1    ,
                           mcFactor       = mcFactor , **params )
      
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_W1

# =============================================================================
## @class Wasserstein2
#  Goodness of 1D (weighted) fit estimator using Wasserstein-2
class Wasserstein2 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Wasserstein-2  
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , * , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Wasserstein1 as W2  
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = W2    ,
                           mcFactor       = mcFactor , **params )
      
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_W2

# =============================================================================
## @class Lepage1
#  Goodness of 1D (weighted) fit estimator using Lepage-1 test 
class Lepage1 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Lepage-1 test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Lepage1 as AAA   
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L1
    
# =============================================================================
## @class Lepage2
#  Goodness of 1D (weighted) fit estimator using Lepage-2 test 
class Lepage2 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Lepage2  test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Lepage2 as AAA   
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L2
        
# =============================================================================
## @class Lepage3
#  Goodness of 1D (weighted) fit estimator using Lepage-3 test 
class Lepage2 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Lepage-3  test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Lepage3 as AAA   
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L3

# =============================================================================
## @class Lepage4
#  Goodness of 1D (weighted) fit estimator using Lepage-4 test 
class Lepage4 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Lepage-4  test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Lepage4 as AAA   
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L4
    
       
# =============================================================================
## @class Lepage5
#  Goodness of 1D (weighted) fit estimator using Lepage-5 test 
class Lepage5 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Lepage-5  test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Lepage5 as AAA   
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L5
  
# =============================================================================
## @class Lepage6
#  Goodness of 1D (weighted) fit estimator using Lepage-6 test 
class Lepage6 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Lepage-6  test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Lepage6 as AAA   
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L6
    
# =============================================================================
## @class Lepage7
#  Goodness of 1D (weighted) fit estimator using Lepage-7 test 
class Lepage7 ( KolmogorovSmirnov ) : 
    """ Goodness of 1D (weighted) fit estimator using Lepage-7  test 
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of bootstrapping/toys     
    """
    def __init__ ( self                   , *  , 
                   nToys          = 400   ,
                   parallel       = False ,
                   silent         = True  ,
                   progress       = True  ,
                   mcFactor       = 20    , **params    ) : 
        
        from ostap.stats.gof1dw import Lepage7 as AAA   
        super().__init__ ( nToys          = nToys    ,
                           parallel       = parallel ,
                           silent         = silent   ,
                           progress       = progress ,
                           ESTIMATOR_TYPE = AAA      ,
                           mcFactor       = mcFactor , **params )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L7
         
# =============================================================================
## @class KullbackLeibler 
#  Use "Kullback-Leibler" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class KullbackLeibler(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Kullback-Leibler' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   symmetric  = True  , 
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Mahalanobis' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """        
        from ostap.stats.gof_np import KullbackLeibler as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys     = nToys     ,
                                         symmetric = symmetric ,
                                         parallel  = parallel  ,
                                         silent    = silent    ,
                                         progress  = progress  , **params ) ) 
                              
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_KL
  
# =============================================================================
## @class Jeffrey
#  Use Jeffrey' aka symmetrized "Kullback-Leibler" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class Jeffrey(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Kullback-Leibler' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   symmetric  = True  , 
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Jeffrey' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gof_np import Jeffrey as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys     = nToys     ,
                                         symmetric = symmetric ,
                                         parallel  = parallel  ,
                                         silent    = silent    ,
                                         progress  = progress  , **params ) ) 
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_J 

# =============================================================================
## @class JensenShannon
#  Use Jensen-Shannon' aka symmetrized "Kullback-Leibler" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class JensenShannon (GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Kullback-Leibler' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   symmetric  = True  , 
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Jensen-Shannon' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gof_np import JensenShannon as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys     = nToys     ,
                                         symmetric = symmetric ,
                                         parallel  = parallel  ,
                                         silent    = silent    ,
                                         progress  = progress  , **params ) ) 
    
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_JS

# =============================================================================
## @class Mahalanobis
#  Use "Mahalanobis" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class Mahalanobis(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Mahalanobis' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Mahalanobis' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gof_np import Mahalanobis as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys    = nToys    ,
                                         parallel = parallel ,
                                         silent   = silent   ,
                                         progress = progress , **params ) )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_M

# =============================================================================
## @class Hotelling
#  Use "Hotelling" method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class Hotelling(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Hotelling' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Hotelling' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gof_np import Hotelling as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys    = nToys    ,
                                         parallel = parallel ,
                                         silent   = silent   ,
                                         progress = progress , **params ) ) 

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_T2

# =============================================================================
## @class Bhattacharyya
#  Use Bhatatcharyya method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class Bhattacharyya(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Hotelling' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Bhattacharyya' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gof_np import Bhattacharyya as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys    = nToys    ,
                                         parallel = parallel ,
                                         silent   = silent   ,
                                         progress = progress , **params ) ) 

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_B

# =============================================================================
## @class Wasserstein
#  Use Wasserstein method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class Wasserstein(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Hotelling' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Wasserstein' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gof_np import Wasserstein as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys    = nToys    ,
                                         parallel = parallel ,
                                         silent   = silent   ,
                                         progress = progress , **params ) ) 

        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_W

# =============================================================================
## @class Hellinger
#  Use Hellinger method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class Hellinger(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as Hotelling' distance 
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   mcFactor   = 20    , **params ) : 
    
        """ Create the Hellinger' estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gof_np import Hellinger as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       estimator = GOF ( nToys    = nToys    ,
                                         parallel = parallel ,
                                         silent   = silent   ,
                                         progress = progress , **params ) ) 

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_H

# =============================================================================
## @class Chi2
#  Use binned chi2-method to estimate the Goodness-of-Fit
#  Actually we'll compare the dataset (possible weighted) and MC-dataset generated from PDF
class Chi2(GoF) : 
    """ Implementation of concrete method for probing of Goodness-Of-Fit
    -   t-value is defined as binned chi2
    -   p-value if defined via permutations 
    Important parameters:
    
    - mcFactor : (int)   the size of mc-dataset is `mcFactor` times size of real data
    - nToys    : (int)   number of permutations/toys 
    
    """
    # =========================================================================
    ## create the estimator
    #  @param mcFactor : (int)  the size of mc-dataset is `mcFactor` times size of real data    
    #  @param nToys    : (int)  number of permutations/toys 
    def __init__ ( self               , * ,
                   binning            , 
                   nToys      = 400   ,
                   parallel   = False ,
                   silent     = True  ,
                   progress   = True  ,
                   mcFactor   =   20  , 
                   mcMin      = 10000 , **params ) : 
    
        """ Create the Chi2 estimator 

        Parameters

        - mcFactor : (int) the size of mc-dataset is `mcFactor` times size of real data
        - nToys    : (int) number of permutations/toys 
        """
        
        from ostap.stats.gofchi2 import Chi2 as GOF
        GoF.__init__ ( self      ,
                       mcFactor  = mcFactor , 
                       mcMin     = mcMin    , 
                       estimator = GOF ( nToys    = nToys    ,
                                         binning  = binning  ,
                                         parallel = parallel ,
                                         silent   = silent   ,
                                         progress = progress , **params ) ) 

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_CHI2 

# =============================================================================
## @class GoodnessOfFitTestBase  
#  Helper base class to run several Goodness-Of-Fit estimators
class GoodnessOfFitTestBase (abc.ABC,Config) :
    """ Helper class to use several Goodness-Of-Fit estimators
    """
    def __init__  ( self                 ,
                    gofs                 , ## estimators
                    silent       = False ,
                    progress     = True  ,
                    parallel     = False ,
                    parameters   = {}    , 
                    random_state = None  ) : 

        if     isinstance ( gofs , AGoF           ) : gofs = gofs ,        
        if not isinstance ( gofs , sequence_types ) :
            raise TypeError ( "Invalid `gofs' type: %s" % typename ( gofs ) )

        if not gofs or any ( not isinstance ( gof , AGoF ) for gof in gofs ) :
            raise TypeError ( "Invalid `gofs' type: [%s]" %  ( ', '.join ( typename ( g ) for g in gofs ) ) ) 

        self.__gofs        = gofs
        self.__N           = len ( self.gofs ) 
        
        self.__progress    = True if progress else False
        self.__parallel    = all ( gof.parallel for gof in self.gofs ) if parallel else False

        if self.__parallel and isinstance ( random_state , int ) :
            logger.warning ( "%s: Re-set random state to `None' for parallel proceessing!" % typename ( self ) )
            random_state = None
            
        self.__random_state = random_state

        ## weight supported ? 
        self.__weights_supported = all ( gof.weights_supported for gof in self.gofs )
        self.__two_samples       = all ( gof.two_samples       for gof in self.gofs )

        ## get correct dimensionality  
        dimmnmx = [ gof.dimensionality for gof in self.gofs ]
        dmin    = max ( ( dmn for dmn, dmx in dimmnmx                    )                  )
        dmax    = min ( ( dmx for dmn, dmx in dimmnmx if not dmx is None ) , default = None )        
        if dmin < 1 or ( dmax and dmax < dmin ) : raise TypeError ( "Invalid `dimensionality` [%s,%s]" % ( dmin , dmax ) )
        self.__dimensionality  = dmin , dmax 

        self.__parameters  = {}

        self.__results     = ()
        self.__combined    = ()
        
        ## initialize the base 
        super().__init__ ( silent       = True if silent else False ,
                           progress     = self.progress   ,
                           parallel     = self.parallel   ,
                           parameters   = self.parameters , 
                           N            = self.N          ,
                           random_state = random_state    )

    # =======================================================================
    ## get all configration parameters
    @property 
    def config ( self ) :
        conf = {}
        conf.update ( super().config )
        conf [ 'two_samples'       ] = self.two_samples
        conf [ 'weights_supported' ] = self.weights_supported 
        conf [ 'dimensionality'    ] = self.dimensionality
        return conf 

    # =========================================================================
    ## show progress bar?
    @property
    def progress ( self  ) :
        """`progress`: show progress bar?
        """
        return self.__progress 

    # =========================================================================
    ## use parallel processing?
    @property
    def parallel  ( self  ) :
        """`parallel`: use parallel processing?
        """
        return self.__parallel 

    # =========================================================================
    ## use this random state
    @property
    def random_state ( self  ) :
        """`random_state`: use this random state 
        """
        return self.__random_state

    # =========================================================================
    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weghts_supported`: Are weights supported by this estimator?
        """
        return self.__weights_supported

    # =========================================================================
    ## All methods are based on two-samples comparison ? 
    @property 
    def two_samples ( self ) :
        """`two_samples` : All methods are based on two-samples comparison ? 
        """
        return self.__two_samples 
    
    # =========================================================================
    ## dimensionality of the problem: 
    #  - <code>dmax=None</code> or <code>dmax=0</code> : no upper limit 
    #  @code
    #  gof = ...
    #  dmin , dmax = gof.dimensionality
    #  n_features  = ...
    #  if  1 <= dmin <= n_features and ( not dmax or n_features <= dmax ) :
    #  ...    <it's OK>  
    #  @endcode
    @property 
    def dimensionality ( self ) :
        """`dimensionality` : dimensionality of the problem
        
        - `dmax=None` or `dmax=0` :  no upper limit
        
        >>> gof = ...
        >>> dmin , dmax = gof.dimensionality
        >>> n_features  = ...
        >>> if  1 <= dmin <= n_features and ( not dmax or n_features <= dmax ) :
        ...      <it's OK>  
        """
        return self.__dimensionality 

    # =========================================================================
    ## List of Two-Samples-Test estimators
    @property
    def gofs  ( self ) :
        """`gofs` : List of Two-Samples-Test estimators 
        """
        return self.__gofs
    
    # =========================================================================
    ## number Two-Samples-Test estimators
    @property
    def N ( self ) :
        """`N` : number of of Goodness-of-Fit/Two-Samples-Test estimators 
        """
        return self.__N 

    # =========================================================================
    ## dictionary of fit parameters or RoofitResult 
    @property
    def parameters ( self ) :
        """`parameters` : dictionary of fit parameters or RoofitResult 
        """
        return self.__parameters 
        
    # =========================================================================
    ## Get ALL results for ALL Goodness-of-Fit estimators"""
    @property
    def results  ( self ) :
        """`results` : get ALL results for ALL Goodness-of-Fit estimators"""
        return self.__results
    @results.setter
    def results  ( self , value ) :
        self.__results = value 
        
    # =========================================================================
    ## Get ALL COMBINED results for ALL Goodness-of-Fit estimators"""
    @property
    def combined ( self ) :
        """`combined` : get all COMBINED results for ALL Goodness-of-Fit estimators"""
        return self.__combined 
    @combined.setter
    def combined ( self , value ) :
        self.__combined  = value 
        
    # =========================================================================
    ## Get the results for *ALL* estimators and *ALL* combined results
    #  @code
    #  gof               = 
    #  results, combined = gof.run ( pdf = ... , data = ... ) 
    #  @endcode 
    @abc.abstractmethod
    def run ( self    ,
              pdf     , 
              data    ,
              tvalues = None ) :
        """ Get the results for all estimators and all combined results
        >>> gof               = 
        >>> results, combined = gof.run ( pdf = ... , data = ... ) 
        """
        return NotImplemented 

    # =========================================================================
    ## Check PDF & DATA
    #  @code
    #  pdf  = ...
    #  data = ...
    #  gof  = ....
    #  gof.check ( pdf ,data ) 
    #  @endcode 
    def check ( self , pdf , data ) :
        """ Check PDF & DATA
        >>> pdf  = ...
        >>> data = ...
        >>> gof  = ....
        >>> gof.check ( pdf ,data ) 
        """
        if not isinstance ( pdf  , APDF1           ) : raise TypeError ( "Invalid type of `pdf`: %s"  % typename ( pdf  ) )
        if not isinstance ( data , ROOT.RooAbsData ) : raise TypeError ( "Invalid type of `data`: %s" % typename ( data ) )
        # 
        # =====================================================================
        ## check weights 
        # =====================================================================
        if not self.weights_supported and not data.weight_trivial :
            raise TypeError ( "data has weights but weights are not supported %s/%s" % ( typename ( self ) , typename ( self.gof ) ) )
        ##
        # =====================================================================
        ## check dimension 
        # =====================================================================
        dmin , dmax = self.dimensionality
        dim  = len ( pdf.vars ) 
        if dim < dmin or ( dmax and 0 < dmax < dim ) :
            raise TypeError ( "invalid problem dimension: %s<=%s<=%s" % ( dmin , dim , dmax ) )
        ## 
        return True    
    
    # =========================================================================
    ## Get a vector of t-values for ALL estimators
    #  @code
    #  gof      = ...
    #  t_values = gof.tvalues ( pdf = ... , data = ... ) 
    #  @endcode 
    def tvalues ( self ,
                  pdf  ,
                  data ) :  
        """ Get the vector of t-values for ALL estimators
        >>> gof = GOF ( ... )
        >>> t_values = gof.tvalues ( data1 = ... , data2 = ... ) 
        """
        self.check ( pdf , data )
        with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) : 
            return tuple ( gof.tvalue ( pdf  = pdf , data = data ) for gof in self.gofs )
        
    # =========================================================================
    ## Prepare the summary table  
    def make_table ( self          ,
                     title  = ''   ,
                     prefix = ''   ,
                     style  = None ) :
        """ Prepare the summary table
        """
        header = ( '' , 'Method' ) +  U.full_header        
        rows   = [ header ]

        for r in ( self.results + self.combined ) : 
            
            ## format single row 
            hdr , row = format_row ( tvalue   = r.t_value   ,
                                     pvalue   = r.p_value   ,
                                     tecdf    = r.t_ecdf    ,
                                     pcounter = r.p_counter ,
                                     tcounter = r.t_counter )
            
            row = ( r.symbol , r.method ) + row
            rows.append ( row )
            
        import ostap.logger.table as T 
        rows  = T.remove_empty_columns ( rows )

        title = title if title else 'Goodness-of-Fit-Tests report' 
        table = T.table  ( rows , title = title , prefix = prefix , style = style , alignment = 'llcccccccccccc' ) 

        return table

    # =========================================================================
    ## Prepare the summary table  
    def report ( self          ,
                 title  = ''   ,
                 prefix = '# ' ,
                 style  = None ) :
        """ Prepare the summary table
        """        
        title = title if title else 'Goodness-of-Fit-Tests report' 
        table = self.make_table ( title  = title  ,
                                  prefix = prefix ,
                                  style  = style  )
        logger.info ( '%s:\n%s' % ( title , table ) ) 


# =============================================================================
## @class GoodnessOfFitTestTest1
#  Helper base class to run several Goodness-of-Fit estimators
class GoodnessOfFitTest1 (GoodnessOfFitTestBase) :
    """ Helper class to use several Two-Samples-Test estimators
    """
    # =========================================================================
    ## Get the results for *ALL* estimators and *ALL* combined results
    #  @code
    #  gof               = 
    #  results, combined = gof.run ( pdf = ... , data = ... ) 
    #  @endcode 
    def run ( self    ,
              pdf     ,
              data    ,
              tvalues = None ) :
        """ Get the results for ALL estimators and ALL combined results
        >>> gof               = 
        >>> results, combined = gof.run ( pdf = ... , data = ... ) 
        """
        ## 
        self.results  = () 
        self.combined = () 
        ##
        self.check ( pdf , data )
        # 
        # =====================================================================
        # check vector of t-values 
        # =====================================================================
        if tvalues is None or \
           not tvalues     or \
           not isinstance ( tvalue , sequence_types ) or \
           not len ( tvalues ) == self.N              or \
           not all ( isinstance ( t , num_types ) for t in tvalues ) : 
            
            tvalues = self.tvalues ( pdf        = pdf  ,
                                     data       = data )

        results = []
        
        # =====================================================================
        ## run ALL estimators sequentially one-by-one
        # =====================================================================
        for gof , tvalue in zip ( self.gofs , tvalues ) :
            
            with SETPARS ( pdf , dataset = data , set_pars = self.parameters ) : 
                tv , pv = gof.pvalue  ( pdf     = pdf    ,
                                        data    = data   ,
                                        tvalue  = tvalue )
                
            result = ComparisonResult ( symbol    = gof.symbol ,
                                        method    = gof.method ,
                                        t_value   = tv         ,
                                        p_value   = pv         ,
                                        t_ecdf    = gof.t_ecdf    if hasattr ( gof , 't_ecdf'    ) else None ,
                                        t_counter = gof.t_counter if hasattr ( gof , 't_counter' ) else None ,
                                        p_counter = gof.p_counter if hasattr ( gof , 'p_counter' ) else None )

            results.append ( result ) 
            self.results = tuple ( results )
        
        # =====================================================================
        ## collect all p-values from all individual 
        pvs = tuple ( [ r.p_value for r in self.results ] )

        
        combined = [] 
        for method in PVS.combine_methods :
            
            pv = PVS.combine_pvalues ( pvs , method )
            rr = ComparisonResult    ( symbol  = symbol_COMBINE                   , 
                                       method  = method_name ( method.title () )  , 
                                       p_value = pv )
            combined.append ( rr )

        self.results  = tuple ( results  )
        self.combined = tuple ( combined )
            
        if not self.silent : self.report ( prefix = '# ' )

        return self.results, self.combined 
                
        
# =============================================================================
## @class GoodnessOfFitTestTest2
#  Helper base class to run several Goodness-of-Fit estimators
class GoodnessOfFitTest2 (GoodnessOfFitTest1) :
    """ Helper class to use several Two-Samples-Test estimators
    """
    def __init__  ( self                 ,
                    gofs                 , ## estimators
                    nToys        = None  ,
                    silent       = False ,
                    progress     = True  ,
                    parallel     = False , 
                    random_state = None  ) :

        self.__nToys  = None
        self.__sample = False  
        
        ## initiailze the base 
        super() .__init__ (  gofs                 , ## estimators
                             silent       = False ,
                             progress     = True  ,
                             parallel     = False , 
                             random_state = None  )
        
        if     isinstance ( nToys , integer_types ) and 1 < nToys : self.__nToys = nToys
        else : self.__nToys  = min ( ( g.nToys for g in self.gofs if hasattr ( g , 'nToys' ) and 1 < g.nToys ) , default = 100 )

        samples = [ gof.sample for gof in self.gofs if hasattr ( gof , 'sample' ) ]   
        if samples : self.__sample = any ( samples )
                
    # =========================================================================
    @property 
    def nToys ( self ) :
        """`nToys` : number of toys/permutations used for p-value"""
        return self.__nToys

    
    # =========================================================================
    @property
    def sample ( self ) :
        """`sample` : sample dataset size for toys?
        """
        return self.__sample

    # =======================================================================
    ## get all configration parameters
    @property 
    def config ( self ) :
        conf = {}
        conf.update ( super().config )
        conf [ 'ntoys'  ] = self.nToys
        conf [ 'sample' ] = self.sample   
        return conf 
    
    # =========================================================================
    ## Get the results for *ALL* estimators and *ALL* combined results
    #  @code
    #  gof               = 
    #  results, combined = gof.run ( pdf = ... , data = ... ) 
    #  @endcode 
    def run ( self    ,
              pdf     ,
              data    ,
              tvalues = None ) :
        """ Get the results for ALL estimators and ALL combined results
        >>> gof               = 
        >>> results, combined = gof.run ( pdf = ... , data = ... ) 
        """
        ## 
        self.results  = () 
        self.combined = () 
        ##
        self.check ( pdf , data )
        # 
        # =====================================================================
        # check vector of t-values 
        # =====================================================================
        if tvalues is None or \
           not tvalues     or \
           not isinstance ( tvalue , sequence_types ) or \
           not len ( tvalues ) == self.N              or \
           not all ( isinstance ( t , num_types ) for t in tvalues ) : 
            
            tvalues = self.tvalues ( pdf        = pdf  ,
                                     data       = data )
            
        ## use permutations to get the p-values 
        from ostap.stats.pvalue import NTOYS as RESAMPLER   
        resampler         = RESAMPLER     ( gofs         = self.gofs         ,
                                            t_values     = tvalues           ,
                                            pdf          = pdf               ,
                                            N_data       = len ( data )      ,
                                            sample       = self.sample       ,
                                            parameters   = self.parameters   , 
                                            random_state = self.random_state )
        
        results, combined = resampler.run ( self.nToys               ,
                                            parallel = self.parallel ,
                                            silent   = self.silent   ,
                                            progress = self.progress )

        self.results = results 
        
        # =====================================================================
        ## collect all p-values from all individual 
        pvs = tuple ( [ r.p_value for r in self.results ] )

        combined = [ combined ] 
        for method in PVS.combine_methods :
            
            pv = PVS.combine_pvalues ( pvs , method )
            rr = ComparisonResult    ( symbol  = symbol_COMBINE                   , 
                                       method  = method_name ( method.title () )  , 
                                       p_value = pv )
            combined.append ( rr )

        self.results  = tuple ( results  )
        self.combined = tuple ( combined )
            
        if not self.silent : self.report ( prefix = '# ' )
        return self.results, self.combined 


# =============================================================================
## @class GoodnessOfFitTestTest3
#  Helper base class to run several Goodness-of-Fit estimators
class GoodnessOfFitTest3 (GoodnessOfFitTest2) :
    """ Helper class to use several Two-Samples-Test estimators
    """
    def __init__  ( self                 ,
                    gofs                 , ## estimators
                    nToys        = None  ,
                    silent       = False ,
                    progress     = True  ,
                    parallel     = False , 
                    random_state = None  ) :

        ## initiailze the base 
        super() .__init__ (  gofs                , ## estimators
                             nToys        = nToys ,
                             silent       = False ,
                             progress     = True  ,
                             parallel     = False , 
                             random_state = None  )

        
        ok             = lambda gof : gof.two_samples and hasattr ( gof , 'transform' ) and hasattr ( gof , 'gof' )
        self.__my_gofs = tuple ( gof for gof in self.gofs if ok ( gof ) )        
        self.__tstest  = TwoSamplesTest2 ( tuple ( gof.gof for gof in self.__my_gofs )  , 
                                           nToys        = self.nToys        ,
                                           silent       = self.silent       ,
                                           progress     = self.progress     ,
                                           parallel     = self.parallel     ,
                                           random_state = self.random_state )

    @property
    def tstest   ( self ) : return self.__tstest
    @property 
    def results  ( self ) : return self.tstest.results
    @property 
    def combined ( self ) : return self.tstest.combined
    
    # =========================================================================
    ## Get a vector of t-values  for all estimators
    #  @code
    #  gof      = ...
    #  t_values = gof.tvalues ( data1 = ... , data2 = ... ) 
    #  @endcode 
    def tvalues ( self               ,
                  data1              ,
                  data2              , 
                  weight1    = None  ,
                  weight2    = None  ,
                  normalize  = True  ,
                  importance = False ) :
        """ Get the vector of t-values for all estimators
        >>> gof = GOF ( ... )
        >>> t_values = gof.tvalues ( data1 = ... , data2 = ... ) 
        """
        return self.tstest.tvalues ( data1      = data1      ,
                                     data2      = data2      ,
                                     weight1    = weight1    , 
                                     weight2    = weight2    ,
                                     normalize  = normalize  ,
                                     importance = importance ) 
    
    # =========================================================================
    ## Get the results for *ALL* estimators and *ALL* combined results
    #  @code
    #  gof               = 
    #  results, combined = gof.run ( pdf = ... , data = ... ) 
    #  @endcode 
    def run ( self    ,
              pdf     ,
              data    ,
              tvalues = None ) :
        """ Get the results for ALL estimators and ALL combined results
        >>> gof               = 
        >>> results, combined = gof.run ( pdf = ... , data = ... ) 
        """
        ## 
        self.check ( pdf , data )
        ##
        first_my_gof = self.__my_gofs [ 0 ] 
        
        datasets  = first_my_gof.transform ( pdf , data )

        # =====================================================================
        # check vector of t-values 
        # =====================================================================
        if tvalues is None or \
           not tvalues     or \
           not isinstance ( tvalue , sequence_types ) or \
           not len ( tvalues ) == self.N              or \
           not all ( isinstance ( t , num_types ) for t in tvalues ) : 
            
            tvalues = self.tvalues ( data1     = datasets.data1   ,
                                     data2     = datasets.data2   ,
                                     weight1   = datasets.weight1 ,
                                     weight2   = datasets.weight2 )

        ## run permutations 
        return self.tstest.run    ( data1   = datasets.data1   ,
                                    data2   = datasets.data2   ,
                                    tvalues = tvalues          , 
                                    weight1 = datasets.weight1 ,
                                    weight2 = datasets.weight2 )
        

    # =========================================================================
    ## Prepare the summary table  
    def make_table ( self          ,
                     title  = ''   ,
                     prefix = ''   ,
                     style  = None ) :
        """ Prepare the summary table
        """
        title = title if title else 'Goodness-of-Fit-Tests report'
        return self.tstest.make_table ( title  = title  ,
                                        prefix = prefix ,
                                        style  = style  )

# =============================================================================
# 
# =============================================================================
if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
##                                                                      The END 
# =============================================================================
