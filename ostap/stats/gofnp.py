#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/gofnp.py
#  Base class for implementation of Two-Samples/Goddness-of-Fit methos
#  @date   2024-09-16
# =============================================================================
""" Base class for implementatio Two-Samples/Goddness-of-Fit methos
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2024-09-29"
__all__     = (
    'GoFnp' , ## A base class for numpy-related family of methods to probe goodness-of-fit
)
# =============================================================================
from   ostap.core.ostap_types   import num_types 
from   ostap.core.core          import VE  
from   ostap.utils.core         import typename 
from   ostap.utils.config       import Config
from   ostap.stats.gof          import AGoFnp
from   ostap.stats.utils        import ( weight_trivial          ,
                                         check_all               ,
                                         num_features            ,
                                         normalize_pooled        ,
                                         structured2unstructured ,
                                         TwoSamplesTestResult    ) 
from   ostap.stats.counters     import EffCounter, ECDF, EE, SE, WSE 
from   ostap.stats.gof_utils    import draw_ecdf
from   ostap.utils.memory       import memory_enough
import ostap.math.math_base    
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.gofnp' )
# =============================================================================
logger.debug ( 'Base class for implementation of Two-Samples/Goddness-of-Fit methos' ) 
# =============================================================================
## @class GoFnp 
#  A base class for numpy-related family of methods to probe Goodness-of-Fit/Two-Samples-Test 
class GoFnp (AGoFnp,Config) :
    """ A base class for numpy-related family of methods to probe Goodness-of-Fit/Two-Samples-Test
    """
    def __init__ ( self               , * , 
                   nToys     = 100    ,
                   silent    = True   , 
                   parallel  = True   ,
                   progress  = True   ,
                   normalize = True   , **params ) : 
        
        if not isinstance ( nToys   , int ) : raise TypeError  ( "Invalid type  for `nToys`  : %s" % typename ( nToys   ) )
        if not 0 <= nToys                   : raise ValueError ( "Invalid value for `nToys`  : %d" %            nToys     )
        
        self.__nToys    = nToys
        ## 
        self.__parallel  = True if parallel  else False
        self.__progress  = True if progress  else False
        self.__normalize = True if normalize else False 
        ##
        ##
        self.__result   = TwoSamplesTestResult ( symbol  = self.symbol ,
                                                 method  = self.method ,
                                                 ecdf    = ECDF ()     ) 
        
        ## Empirical CDF for t-value distribution from permutations/toys"""
        ## 
        self.__ecdf      = None
        self.__p_counter = None
        self.__t_counter = None
        self.__t_value   = None
        self.__p_value   = None
        ## 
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
        conf [ 'progress'                   ] = self.progress
        conf [ 'parallel'                   ] = self.parallel
        conf [ 'normalize'                  ] = self.normalize
        conf [ 'weights_supported'          ] = self.weights_supported
        conf [ 'two_samples'                ] = self.two_samples 
        conf [ 'method'                     ] = self.method  
        conf [ 'symbol'                     ] = self.symbol
        maxdim = self.max_dimensionality
        if maxdim and 1 <= maxdim: conf [ 'max_dimensionality' ] = maxdim
        return conf 
    
    # =========================================================================
    @property 
    def nToys ( self ) :
        """`nToys` : number of permutations/toys used for permutation/toys test"""
        return self.__nToys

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
    ##  Unpack data ( convert from structured to unstructured arrays)
    #   @code
    #   gof   = 
    #   ds1   , ds2  = ...
    #   data1 , dat2 = gof.unpack ( ds1 , ds2 ) 
    #   @endcode 
    def unpack ( self , ds1 , ds2 ) :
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
        uds1 , uds2 = self.unpack ( data1 , data2 ) 
        
        ## check vaildity and consitency of input parameters 
        check_all ( uds1 , uds2 , weight1 , weight2 , typename ( self ) )

        maxdim = self.max_dimensionality
        if maxdim and 1 <= maxdim : 
            nf = num_features ( uds1 ) 
            if maxdim < nf : raise ValueError ( "Dataset dimensionality %d exceeds max_dimensionlaty %d " % ( nf , maxdim ) )
            
        ## normalize
        if normalize and self.normalize :
            uds1 , uds2 = self.normalize_pooled ( data1   = uds1    ,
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
        uds1 , uds2 = self.unpack ( data1 , data2 ) 
    
        ## check vaildity and consitency of input parameters 
        check_all ( uds1 , uds2 , weight1 , weight2 , typename ( self ) ) 

        ## normalize ? 
        if self.normalize :
            uds1 , uds2 = self.normalize_pooled ( data1   = uds1    ,
                                                  data2   = uds2    ,
                                                  weight1 = weight1 ,
                                                  weight2 = weight2 )

        ## calculate t-value if not specified 
        t_value    = tvalue if not tvalue is None else self.tvalue ( uds1      ,
                                                                     uds2      ,
                                                                     weight1   = weight1 ,
                                                                     weight2   = weight2 ,
                                                                     normalize = False   )        
        ## use permutations to get the p-value
        from ostap.stats.pvalue import PERMUTATOR as RESAMPLER 
        ## from ostap.stats.pvalue import BOOTSTRAPPER as RESAMPLER 
        resampler = RESAMPLER ( gof     = self         ,
                                t_value = t_value      , 
                                data1   = uds1         ,
                                data2   = uds2         ,
                                weight1 = weight1      ,
                                weight2 = weight2      ) ;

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

        
        self.ecdf      = result.ecdf
        self.t_counter = result.t_counter 
        self.p_counter = result.p_counter         
        self.t_value   = result.t_value 
        self.p_value   = result.p_value
        
        return self.t_value , self.p_value
    
    # =========================================================================
    ## Results of 2-samples test 
    @property
    def result ( self ) :
        """ Results of Two-Sample-Test
        """
        return self.__result
        
    @property
    def ecdf ( self ) :
        """`ecdf` : empirical CDF for t-value distribution from toys/permutations
        """
        return self.__ecdf

    @property
    def ecdf ( self ) :
        """`ecdf` : empirical CDF for t-value distribution from toys/permutations
        """
        return self.__ecdf
    @ecdf.setter
    def ecdf ( self , value ) :
        assert value is None or isinstance ( value , ECDF ) , \
            "Invalid type for ECDF: %s" % typename ( value )
        self.__ecdf = value 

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
        
    ## access the calculated t-value 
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
                 ecdf     = None ,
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
                                ecdf     = ecdf     if not ecdf     is None else self.ecdf      ,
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
                  ecdf      = None ,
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
                                 ecdf     = ecdf     if not ecdf     is None else self.ecdf      ,
                                 pcounter = pcounter if not pcounter is None else self.p_counter , 
                                 tcounter = tcounter if not tcounter is None else self.t_counter )
    
    # =========================================================================
    ## Draw the empirical CDF from toys/permutations
    def draw  ( self , option = '' , * , tvalue = None , **kwargs ) :
        """ Draw empirical CDF from toys/permutations 
        """
        ## 
    
        ecdf = self.ecdf 
        if not ecdf : return ecdf 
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

    # ========================================================================
    ## Normalize/standartize two numpy arrays such that mean and rms for the pooled sample
    #  are equal to 0 and 1 correspondinly
    #  @code
    #  ds1 = ...
    #  ds2 = ...
    #  ds1 , ds2 = gof.normalize_pooled  ( ds1 , ds2 ) 
    #  @endcode 
    def normalize_pooled ( self    ,
                           data1   ,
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
if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )
    
# =============================================================================
##                                                                      The END 
# =============================================================================
        
