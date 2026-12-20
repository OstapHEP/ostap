#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/gofnp.py
#  Base class for implementation of Two-Samples/Goddness-of-Fit methods
#  @date   2024-09-16
# =============================================================================
""" Base class for implementatio Two-Samples/Goddness-of-Fit methods
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2024-09-29"
__all__     = (
    'GoFnp'           , ## A base class for numpy-related family of methods to probe goodness-of-fit
    'TwoSamplesTest1' , ## Run several Two-Sample-Test estimators  
    'TwoSamplesTest2' , ## Run several Two-Sample-Test estimators 
)
# =============================================================================
from   ostap.core.ostap_types   import num_types, integer_types, sequence_types  
from   ostap.core.core          import VE  
from   ostap.utils.core         import typename 
from   ostap.utils.basic        import safe_loop 
from   ostap.utils.config       import Config
from   ostap.stats.gof          import AGoFnp
from   ostap.stats.utils        import ( weight_trivial          ,
                                         check_all               ,
                                         num_features            ,
                                         normalize_pooled        ,
                                         structured2unstructured ,
                                         ComparisonResult        ,
                                         full_header             , 
                                         method_name             ,
                                         symbol_COMBINE          ,
                                         method_COMBINE          ) 
from   ostap.stats.counters     import EffCounter, ECDF, EE, SE, WSE 
from   ostap.stats.gof_utils    import draw_ecdf, format_row 
from   ostap.utils.memory       import memory_enough
import ostap.stats.pvalues      as     PVS
import ostap.math.math_base
import abc 
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.gofnp' )
# =============================================================================
logger.debug ( 'Base class for Two-Samples/Goodness-of-Fit methods' ) 
# =============================================================================
## @class GoFnp 
#  A base class for numpy-related family of methods to probe Goodness-of-Fit/Two-Samples-Test 
class GoFnp (AGoFnp,Config) :
    """ A base class for numpy-related family of methods to probe Goodness-of-Fit/Two-Samples-Test
    """
    def __init__ ( self                , * , 
                   nToys        = 100  ,
                   silent       = True , 
                   parallel     = True ,
                   progress     = True ,                   
                   normalize    = True ,
                   random_state = None , **params ) : 
        
        if not isinstance ( nToys   , int ) : raise TypeError  ( "Invalid type  for `nToys`  : %s" % typename ( nToys   ) )
        if not 0 <= nToys                   : raise ValueError ( "Invalid value for `nToys`  : %d" %            nToys     )
        
        self.__nToys       = nToys
        ## 
        self.__parallel    = True if parallel  else False
        self.__progress    = True if progress  else False
        self.__normalize   = True if normalize else False 
        ##
        ## Empirical CDF for t-value distribution from permutations/toys"""
        ## 
        self.__t_ecdf      = None ## Empirical complementary CDF for t-values 
        self.__p_counter   = None ## p-value (efficiency) counter 
        self.__t_counter   = None ## t-values statistic counter 
        self.__t_value     = None ## observed t-value 
        self.__p_value     = None ## p-value 
        ##
        
        if self.__parallel and isinstance ( random_state , int ) :
            logger.warning ( "%s: Re-set random state to `None' for parallel proceessing!" % typename ( self ) )
            random_state = None

        self.__random_state = random_state
        
        if self.__parallel :
            mratio = memory_enough ()  
            if mratio <= 1 :
                logger.warning ( 'Available/used memory ratio: %.1f; switch-off parallel processing' % mratio )                
                ## self.__parallel = False

        
        ## initialize the base
        Config.__init__ ( self , silent = silent , **params ) 
                
    @property
    def normalize ( self ) :
        """`normalize` : scale and shift both datasets to have mean = 0 and rms=1 for each column of POOLED data
        """
        return self.__normalize
    
    # ==================================================================================
    @property
    def config ( self ) :
        """`config` : get all configuration parameters
        """
        conf = {} 
        conf.update ( super().config  )        
        conf [ 'nToys'                      ] = self.nToys
        conf [ 'random_state'               ] = self.random_state         
        conf [ 'progress'                   ] = self.progress
        conf [ 'parallel'                   ] = self.parallel
        conf [ 'normalize'                  ] = self.normalize
        conf [ 'weights_supported'          ] = self.weights_supported
        conf [ 'two_samples'                ] = self.two_samples 
        conf [ 'method'                     ] = self.method  
        conf [ 'symbol'                     ] = self.symbol
        conf [ 'dimensionality'             ] = self.dimensionality
        return conf 
    
    # =========================================================================
    @property 
    def nToys ( self ) :
        """`nToys` : number of permutations/toys used for permutation/toys test"""
        return self.__nToys
 
    # =========================================================================
    @property
    def random_state ( self ) :
        """`random_state` : random seed to be used for pseudoexperimens"""
        return self.__random_state
    
    # =========================================================================
    @property
    def parallel ( self ) :
        """`parallel` : parallel processing where/when/if possible?"""
        return self.__parallel
    
   # ========================================================================
    @property
    def progress ( self ) :
        """`progress` : show progress bar?"""
        return self.__progress
    
    # =======================================================================
    ## Calculate T-value for two (structured) datasets 
    #  @code
    #  adval  = ...
    #  data1 = ... ## the first  data set 
    #  data2 = ... ## the second data set
    #  t = adval ( data1 , data1 , normalize = False ) 
    #  t = adval ( data1 , data1 , normalize = True  ) 
    #  @endcode
    def __call__ ( self              ,
                   data1             ,
                   data2             , * ,
                   weight1   = None  ,
                   weight2   = None  ,
                   normalize = True  ) :
        
        """ Calculate T-value for two (STRUCTURED) data sets 
        >>> adval = ...
        >>> data1 = ... ## the first  data set 
        >>> data2 = ... ## the second data set 
        >>> t = adval ( data1 , data1 , normalize = False ) 
        >>> t = adval ( data1 , data1 , normalize = True  ) 
        """        
        
        if not self.weights_supported :
            if not weight_trivial ( weight1 ) : raise ValueError ( "weight1 must be *trivial*" ) 
            if not weight_trivial ( weight2 ) : raise ValueError ( "weight2 must be *trivial*" ) 
            weight1 = None
            weight2 = None

        ## transform ?  
        uds1 , uds2 = GoFnp.unpack ( data1 , data2 ) 
        
        ## check validity and consitency of input parameters 
        check_all ( uds1 , uds2 , weight1 , weight2 , typename ( self ) )

        dimension  = num_features ( uds1 )
        dmin, dmax = self.dimensionality
        if dimension < dmin or ( dmax and dmax < dimension ) :
            raise TypeError ( 'Invalid dimension of the problem: %d' % dimension )
            
        ## normalize
        if normalize and self.normalize :
            uds1 , uds2 = GoFnp.normalize_pooled ( data1   = uds1    ,
                                                   data2   = uds2    ,
                                                   weight1 = weight1 ,
                                                   weight2 = weight2 ) 
        
        return self.tvalue ( uds1      ,
                             uds2      ,
                             weight1   = weight1 ,
                             weight2   = weight2 ,
                             normalize = False   )
    
    # =========================================================================
    ## Calculate the t & p-values
    #  @code
    #  gof = ...
    #  data1 , data2 = ...
    #  t , p = gof.pvalue ( data1 , data2 , normalize = False ) 
    #  @endcode 
    def pvalue ( self           , 
                 data1          ,
                 data2          , * ,
                 tvalue  = None , 
                 weight1 = None ,
                 weight2 = None ) : 
                
        """ Calculate the t & p-values
        >>> gof  = ...
        >>> data1 , data2 = ...
        >>> t   , p = gof.pvalue ( ds1 , ds2 , normalize = True ) 
        """
        
        if not self.weights_supported :
            if not weight_trivial ( weight1 ) : raise ValueError ( "weight1 must be *trivial*" ) 
            if not weight_trivial ( weight2 ) : raise ValueError ( "weight2 must be *trivial*" )
            weight1 = None
            weight2 = None

        ## transform ?
        uds1 , uds2 = GoFnp.unpack ( data1 , data2 ) 
    
        ## check validity and consitency of input parameters 
        check_all ( uds1 , uds2 , weight1 , weight2 , typename ( self ) ) 

        ## normalize ? 
        if self.normalize :
            uds1 , uds2 = GoFnp.normalize_pooled ( data1   = uds1    ,
                                                   data2   = uds2    ,
                                                   weight1 = weight1 ,
                                                   weight2 = weight2 )

        ## calculate t-value if not specified 
        t_value    = tvalue if not tvalue is None else self.tvalue ( uds1       ,
                                                                     uds2       ,
                                                                     weight1    = weight1 ,
                                                                     weight2    = weight2 ,
                                                                     normalize  = False   ,
                                                                     ## importance = True    )        
                                                                     importance = False  )        
        ## use permutations to get the p-value
        from ostap.stats.pvalue import PERMUTATOR as RESAMPLER 
        ## from ostap.stats.pvalue import BOOTSTRAPPER as RESAMPLER 
        resampler = RESAMPLER ( gof          = self              ,
                                t_value      = t_value           , 
                                data1        = uds1              ,
                                data2        = uds2              ,
                                weight1      = weight1           ,                                 
                                weight2      = weight2           ,
                                random_state = self.random_state ) ;

        ## run permutations 
        result = resampler.run ( self.nToys               ,
                                 parallel = self.parallel ,
                                 progress = self.progress ,
                                 silent   = self.silent   ) 

        # ==================================================
        ## @see Phipson, Belinda; Smyth, Gordon K (2010).
        #       "Permutation p-values should never be zero:
        #       calculating exact p-values when permutations are randomly drawn".
        #       Statistical Applications in Genetics and Molecular Biology. 9 (1) 39.
        #       arXiv:1603.05766. doi:10.2202/1544-6115.1585. PMID 21044043. S2CID 10735784.
        # counter += True

        self.set ( t_value   = result.t_value   ,
                   p_value   = result.p_value   ,
                   t_counter = result.t_counter ,
                   p_counter = result.p_counter ,
                   t_ecdf    = result.t_ecdf    )
        
        return self.t_value , self.p_value
    
    # =========================================================================
    ## Results of 2-samples test 
    @property
    def result ( self ) :
        """ Results of Two-Sample-Test
        """
        return ComparisonResult ( symbol    = self.symbol    ,
                                  method    = self.method    ,
                                  t_value   = self.t_value   , 
                                  p_value   = self.p_value   , 
                                  t_counter = self.t_counter , 
                                  p_counter = self.p_counter , 
                                  t_ecdf    = self.t_ecdf    )
    # =========================================================================
    ## (re)set all statistics at once
    def set ( self ,
              t_value   = None ,
              p_value   = None ,
              p_counter = None ,
              t_counter = None ,
              t_ecdf    = None ,
              force     = True ) :
        """ (re)set all statistics at once
        """
        if force or not t_value   is None : self.t_value   = t_value 
        if force or not p_value   is None : self.p_value   = p_value 
        if force or not t_counter is None : self.t_counter = t_counter 
        if force or not p_counter is None : self.p_counter = p_counter 
        if force or not t_ecdf    is None : self.t_ecdf    = t_ecdf  
        
    @property
    def t_ecdf ( self ) :
        """`t_ecdf` : empirical CDF for t-value distribution from toys/permutations
        """
        return self.__t_ecdf
    @t_ecdf.setter
    def t_ecdf ( self , value ) :
        assert value is None or isinstance ( value , ECDF ) , \
            "Invalid type for ECDF: %s" % typename ( value )
        self.__t_ecdf = value 

    @property
    def p_counter ( self ) :
        """`p_counter` : get the efficiency (p)-counter from toys/permutations
        """
        return self.__p_counter
    @p_counter.setter
    def p_counter ( self , value ) :
        assert value is None or isinstance ( value , ( EE  , EffCounter ) ) , \
            "Invalid p-counter type %s" % typename ( value ) 
        self.__p_counter = value
        
    @property
    def t_counter ( self ) :
        """`tcounter` : get the t-counter from toys/permutations
        """
        return self.__t_counter
    @t_counter.setter
    def t_counter ( self , value ) :
        assert value is None or isinstance ( value , ( SE , WSE ) ) , \
            "Invalid t-counter type %s" % typename ( value ) 
        self.__t_counter = value
        
    ## access the observed  t-value 
    @property 
    def t_value ( self ) :
        """`t_value` : get the observed t-value
        """
        return self.__t_value
    @t_value.setter
    def t_value ( self , value ) :
        assert value is None or isinstance ( value , num_types ) , \
            "Invalid observed t-value type %s" % typename ( value ) 
        self.__t_value = value

    # ========================================================================
    ## access the calculated p-value 
    @property 
    def p_value ( self ) :
        """`p_value` : get the calculated p-value """
        return self.__p_value
    @p_value.setter
    def p_value ( self , value ) :
        assert value is None or isinstance ( value , num_types ) or isinstance ( value , VE ) , \
            "Invalid p-value type %s" % typename ( value ) 
        self.__p_value = value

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
        title    = title  if title else '%s %s report [#%d]' %  ( self.symbol , self.method , self.nToys )
        return super().report ( tvalue   = tvalue   if not tvalue   is None else self.t_value   ,
                                pvalue   = pvalue   if not pvalue   is None else self.p_value   ,
                                tecdf    = tecdf    if not tecdf    is None else self.t_ecdf    ,
                                pcounter = pcounter if not pcounter is None else self.p_counter ,
                                tcounter = tcounter if not tcounter is None else self.t_counter ,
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
        return super().the_row ( tvalue   = tvalue   if not tvalue   is None else self.t_value   ,
                                 pvalue   = pvalue   if not pvalue   is None else self.p_value   , 
                                 tecdf    = tecdf    if not tecdf    is None else self.t_ecdf    ,
                                 pcounter = pcounter if not pcounter is None else self.p_counter , 
                                 tcounter = tcounter if not tcounter is None else self.t_counter )
    
    # =========================================================================
    ## Draw the empirical CDF from toys/permutations
    def draw  ( self , option = '' , * , tvalue = None , **kwargs ) :
        """ Draw empirical CDF from toys/permutations 
        """
        ## 
    
        ecdf = self.t_ecdf 
        if not ecdf or ecdf.empty() : return ecdf 
        ## 
        tvalue     = self.t_value if tvalue is None else tvalue 
        has_tvalue = isinstance ( tvalue , num_types ) 
        ##
        if not has_tvalue : return draw_ecdf (  ecdf , tvalue = None   , option = option , **kwargs )
        result , vline , hline =   draw_ecdf (  ecdf , tvalue = tvalue , option = option , **kwargs )
        ## 
        self._vline = vline 
        self._hline = hline 
        ##
        return result, vline, hline   

    # =======================================================================
    ##  Unpack data ( convert from structured to unstructured arrays)
    #   @code
    #   gof   = 
    #   ds1   , ds2  = ...
    #   data1 , dat2 = gof.unpack ( ds1 , ds2 ) 
    #   @endcode
    @staticmethod 
    def unpack ( ds1 , ds2 ) :
        """ Unpack data ( convert from structured to unstructured arrays)
        >>> gof   = 
        >>> ds1   , ds2   = ...
        >>> data1 , data2 = gof.unpack ( ds1 , ds2 ) 
        """
        ## 
        ## convert to unstructured datasets
        data1 = structured2unstructured ( ds1 , copy = False ) 
        data2 = structured2unstructured ( ds2 , copy = False ) 
        ## 
        return data1 , data2 
                       
    # ========================================================================
    ## Normalize/"standartize" two numpy arrays such that mean and rms for the pooled sample
    #  are equal to 0 and 1 correspondinly
    #  @code
    #  ds1 = ...
    #  ds2 = ...
    #  ds1 , ds2 = gof.normalize_pooled  ( ds1 , ds2 ) 
    #  @endcode 
    @staticmethod 
    def normalize_pooled ( data1   ,
                           data2   ,
                           weight1 = None ,
                           weight2 = None ) :
        """ Normalize/standartize two numpy arrays such that the mean and rms for the POOLED sample
        are equal to 0 and 1 correspondingly
        
        >>> ds1 = ...
        >>> ds2 = ...
        >>> ds1 , ds2 = gof.normalize_pooled  ( ds1 , ds2 )        
        """        
        return normalize_pooled ( data1   = data1   ,
                                  data2   = data2   ,
                                  weight1 = weight1 ,
                                  weight2 = weight2 )
    
# =============================================================================
## @class TwoSamplesTestBase  
#  Helper base class to run several Two-Samples-Test estimators
class TwoSamplesTestBase (abc.ABC,Config) :
    """ Helper class to use several Two-Samples-Test estimators
    """
    def __init__  ( self                 ,
                    gofs                 , ## estimators
                    silent       = False ,
                    progress     = True  ,
                    parallel     = None  , 
                    random_state = None  ) : 

        if     isinstance ( gofs , AGoFnp         ) : gofs = gofs ,        
        if not isinstance ( gofs , sequence_types ) :
            raise TypeError ( "Invalid `gofs' type: %s" % typename ( gofs ) )
        
        if not gofs or any ( not isinstance ( gof , AGoFnp ) or not gof.two_samples for gof in gofs ) :
            raise TypeError ( "Invalid `gofs' type: [%s]" %  ( ', '.join ( typename ( g ) for g in gofs ) ) ) 

        self.__gofs        = gofs
        self.__N           = len ( self.gofs ) 
        
        self.__progress    = True if progress else False
        
        if   parallel is True  : self.__parallel = True 
        elif parallel is False : self.__parallel = False
        else                   : self.__parallel = all ( gof.parallel for gof in self.gofs )
        
        if self.__parallel and isinstance ( random_state , int ) :
            logger.warning ( "%s: Re-set random state to `None' for parallel proceessing!" % typename ( self ) )
            random_state = None

        self.__random_state = random_state

        ## weight supported ? 
        self.__weights_supported = all ( gof.weights_supported for gof in self.gofs )

        ## get correct dimensuonality 
        dimmnmx = [ gof.dimensionality for gof in self.gofs ]
        dmin    = max ( ( dmn for dmn, dmx in dimmnmx                    )                  )
        dmax    = min ( ( dmx for dmn, dmx in dimmnmx if not dmx is None ) , default = None )        
        if dmin < 1 or ( dmax and dmax < dmin ) : raise TypeError ( "Invalid `dimensionality` [%s,%s]" % ( dmin , dmax ) )
        self.__dimensionality  = dmin , dmax 
        
        self.__results     = ()
        self.__combined    = ()

        self.__importance_features = [] 
        
        ## initialize the base 
        super().__init__ ( silent       = True if silent else False ,
                           progress     = self.progress ,
                           parallel     = self.parallel ,
                           N            = self.N        ,
                           random_state = random_state  ) 
        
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
    ## use this random seed
    @property
    def random_state ( self  ) :
        """`random_state`: use this random seed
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
    ## Get ALL results for ALL Two-Samples-Test estimators"""
    @property
    def results  ( self ) :
        """`results` : get ALL results for ALL Two-Samples-Test estimators"""
        return self.__results
    @results.setter
    def results  ( self , value ) :
        self.__results = value 
        
    # =========================================================================
    ## Get ALL COMBINED results for ALL Two-Samples-Test estimators"""
    @property
    def combined ( self ) :
        """`combined` : get all COMBINED results for ALL Two-Samples-Test estimators"""
        return self.__combined 
    @combined.setter
    def combined ( self , value ) :
        self.__combined  = value 
        
    # =========================================================================
    ## Get the results for *ALL* estimators and *ALL* combined results
    #  @code
    #  gof               = 
    #  results, combined = gof.run ( data1 = ... , data2 = ... ) 
    #  @endcode 
    @abc.abstractmethod
    def run ( self           ,
              data1          ,
              data2          , * ,
              tvalues = None , 
              weight1 = None ,
              weight2 = None ) :
        """ Get the results for all estimators and all combined results
        >>> gof               = 
        >>> results, combined = gof.run ( data1 = ... , data2 = ... ) 
        """
        return NotImplemented 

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
        if importance :
            
            tvalues                    = []
            self.__importance_features = []
            
            for gof in self.gofs :
                tvalues.append ( gof.tvalue ( data1      = data1      ,
                                              data2      = data2      ,
                                              weight1    = weight1    , 
                                              weight2    = weight2    ,
                                              normalize  = normalize  ,
                                              importance = importance ) )
                self.__importance_features.append ( gof.importance_features )
            ## 
            return tuple ( tvalues ) 
        
        tvalues = []
        
        for gof in self.gofs :
            print ( ' %s TVALUES %s ' % ( typename ( self ) , gof.method ) ) 
            tv = gof.tvalue ( data1      = data1      ,
                              data2      = data2        ,
                              weight1    = weight1    , 
                              weight2    = weight2    ,
                              normalize  = normalize  ,
                              importance = importance )
            tvalues.append ( tv )
            
        return tuple ( tvalues )
    
    ## return tuple ( gof.tvalue ( data1      = data1      ,
    ## data2      = data2      ,
    ## weight1    = weight1    , 
    ## weight2    = weight2    ,
    ## normalize  = normalize  ,
    ## importance = importance ) for gof in self.gofs )

    # =========================================================================
    ## Prepare the summary table  
    def make_table ( self          ,
                     title  = ''   ,
                     prefix = ''   ,
                     style  = None ) :
        """ Prepare the summary table
        """
        header = ( '' , 'Method' ) + full_header        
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

        title = title if title else 'Two-Samples-Tests report' 
        table = T.table  ( rows , title = title , prefix = prefix , style = style , alignment = 'llcccccccccc' ) 

        return table

    # =========================================================================
    ## Prepare the summary table  
    def report ( self          ,
                 title  = ''   ,
                 prefix = '# ' ,
                 style  = None ) :
        """ Prepare the summary table
        """        
        title = title if title else 'Two-Samples-Tests report' 
        table = self.make_table ( title  = title  ,
                                  prefix = prefix ,
                                  style  = style  )
        logger.info ( '%s:\n%s' % ( title , table ) ) 
    
# =============================================================================
## @class TwoSamplesTest1
#  Helper base class to run several Two-Samples-Test estimators
class TwoSamplesTest1 (TwoSamplesTestBase) :
    """ Helper class to use several Two-Samples-Test estimators
    """
    # =========================================================================
    ## Get the results for *ALL* estimators and *ALL* combined results
    #  @code
    #  gof               = 
    #  results, combined = gof.run ( data1 = ... , data2 = ... ) 
    #  @endcode 
    def run ( self           ,
              data1          ,
              data2          , * ,
              tvalues = None , 
              weight1 = None ,
              weight2 = None ) :
        """ Get the results for all estimators and all combined results
        >>> gof               = 
        >>> results, combined = gof.run ( data1 = ... , data2 = ... ) 
        """
        self.results  = () 
        self.combined = () 
        
        if not self.weights_supported : 
            if not weight_trivial ( weight1 ) : raise ValueError ( "weight1 must be *trivial*" ) 
            if not weight_trivial ( weight2 ) : raise ValueError ( "weight2 must be *trivial*" )

        ## transform ?
        uds1 , uds2 = GoFnp.unpack ( data1 , data2 ) 

        ## check validity and consitency of input parameters 
        check_all ( uds1 , uds2 , weight1 , weight2 , typename ( self ) ) 

        
        normalize = True        
        if all ( gof.normalize for gof in self.gofs ) :
            uds1 , uds2 = GoFnp.normalize_pooled ( data1   = uds1    ,
                                                   data2   = uds2    ,
                                                   weight1 = weight1 ,
                                                   weight2 = weight2 )
            normalize = False 
            
        # =====================================================================
        # check vector of t-values 
        # =====================================================================
        if tvalues is None or \
           not tvalues     or \
           not isinstance ( tvalue , sequence_types ) or \
           not len ( tvalues ) == self.N              or \
           not all ( isinstance ( t , num_types ) for t in tvalues ) : 
            
            tvalues = self.tvalues ( data1      = uds1      ,
                                     data2      = uds2      ,
                                     weight1    = weight1   ,
                                     weight2    = weight2   ,
                                     normalize  = normalize ,
                                     ## importance = True   )
                                     importance = False     )

        results = [] 
        # =====================================================================
        ## run ALL estimators sequentially one-by-one
        # =====================================================================
        for gof , tvalue in safe_loop ( zip ( self.gofs , tvalues ) ) :

            tv , pv = gof.pvalue  ( data1   = uds1    ,
                                    data2   = uds2    ,
                                    weight1 = weight1 , 
                                    weight2 = weight2 ,
                                    tvalue  = tvalue  )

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
        combined = []
        
        # =====================================================================
        ## collect all p-values from all individual
        if 1 < len ( self.results ) : 
            
            pvs = tuple ( [ r.p_value for r in self.results ] )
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
## @class TwoSamplesTest2
#  Helper class to run several Two-Samples-Test estimators
#  It can be (much?) more efficient than running all estimators one-by-one 
class TwoSamplesTest2 (TwoSamplesTestBase) :
    """ Helper class to use several Two-Samples-Test estimators
    - It can be (much?) more efficient than running all estimators one-by-one 
    """
    
    def __init__  ( self         ,
                    gofs         , ## estimators
                    nToys = None , **kwargs ) :
        
        ## initialize the base 
        super().__init__  ( gofs , **kwargs )
        
        # ====================================================================
        ## number of toys/permutations
        if     isinstance ( nToys , integer_types ) and 1 < nToys : self.__nToys = nToys
        else : self.__nToys  = min ( ( g.nToys for g in self.gofs if hasattr ( g , 'nToys' ) and 1 < g.nToys ) , default = 100 )
        
    # =========================================================================
    @property 
    def nToys ( self ) :
        """`nToys` : number of toys/permutations used for p-value"""
        return self.__nToys

    # =========================================================================
    ## Get the results for *ALL* estimators and *ALL* combined results
    #  @code
    #  gof               = 
    #  results, combined = gof.run ( data1 = ... , data2 = ... ) 
    #  @endcode 
    def run ( self           ,
              data1          ,
              data2          , * ,
              tvalues = None , 
              weight1 = None ,
              weight2 = None ) :
        """ Get the results for all estimators and all combined results
        >>> gof               = 
        >>> results, combined = gof.run ( data1 = ... , data2 = ... ) 
        """

        print ( '%s RUN/1' % typename ( self ) )
        
        self.results  = ()
        self.combined = ()

        print ( '%s RUN/2' % typename ( self ) )
        
        if any ( not gof.weights_supported for gof in self.gofs ) : 
            if not weight_trivial ( weight1 ) : raise ValueError ( "weight1 must be *trivial*" ) 
            if not weight_trivial ( weight2 ) : raise ValueError ( "weight2 must be *trivial*" )
            weight1 = None
            weight2 = None

        ## transform ?
        uds1 , uds2 = GoFnp.unpack ( data1 , data2 ) 
        
        ## check validity and consitency of input parameters 
        check_all ( uds1 , uds2 , weight1 , weight2 , typename ( self ) ) 

        normalize = True
        
        print ( '%s RUN/3' % typename ( self ) )

        if all ( gof.normalize for gof in self.gofs ) :
            uds1 , uds2 = GoFnp.normalize_pooled ( data1   = uds1    ,
                                                   data2   = uds2    ,
                                                   weight1 = weight1 ,
                                                   weight2 = weight2 )
            normalize = False 

            
        print ( '%s RUN/4' % typename ( self ) )
        # =====================================================================
        # check vector of t-values 
        # =====================================================================
        if tvalues is None or \
           not tvalues     or \
           not isinstance ( tvalues , sequence_types ) or \
           not len ( tvalues ) == self.N               or \
           not all ( isinstance ( t , num_types ) for t in tvalues ) :
            
            print ( '%s RUN/5' % typename ( self ) )            
            tvalues = self.tvalues ( data1      = uds1      ,
                                     data2      = uds2      ,
                                     weight1    = weight1   ,
                                     weight2    = weight2   ,
                                     normalize  = normalize ,
                                     ## importance = True      )
                                     importance = False      )
            
        print ( '%s RUN/6' % typename ( self ) )
        
        ## use permutations to get the p-values 
        from ostap.stats.pvalue import PERMUTATORS as RESAMPLER        
        resampler = RESAMPLER ( gofs         = self.gofs         ,
                                t_values     = tvalues           , 
                                data1        = uds1              ,
                                data2        = uds2              ,
                                weight1      = weight1           , 
                                weight2      = weight2           ,
                                random_state = self.random_state )
        
        print ( '%s RUN/7' % typename ( self ) )
        results, combined = resampler.run ( self.nToys               ,
                                            parallel = self.parallel ,
                                            silent   = self.silent   ,
                                            progress = self.progress )

        # =====================================================================
        ## Use more algorithms to combine p-values  
        # =====================================================================
        
        combined = [ combined ]
        
        ## collect all p-values from all individual results
        if 1 < len ( results ) :             
            pvs = tuple ( [ r.p_value for r in results ] )            
            for method in PVS.combine_methods :            
                pv  = PVS.combine_pvalues ( pvs , method )
                rr  = ComparisonResult    ( symbol    = symbol_COMBINE                   , 
                                            method    = method_name ( method.title () )  , 
                                            p_value   = pv )
                combined.append ( rr )
                
        # =====================================================================
        ## store all local results 
        # =====================================================================
        self.results  = tuple ( results  ) 
        self.combined = tuple ( combined )
        
        if not self.silent : self.report ( prefix = '# ' ) 
        return self.results, self.combined 
                            
# =============================================================================

if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )
    
# =============================================================================
##                                                                      The END 
# =============================================================================
        
