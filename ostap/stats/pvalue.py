#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/pvalue.py
#  Utilities to get p-values for Two-Samples & Goodness-of-Fit tests
#  using permutations, bootstrap and toys
#  - parallelization is included 
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
#  @date   2023-12-06
# =============================================================================
""" Utilities to get p-values for Two-Samples & Goodness-of-Fit tests  
    using permutations, bootstrap and toys 
- parallelization is included 
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2023-12-06"
__all__     = ( 
    'PERMUTATOR'    , ## get p-value using permutations
    'BOOTSTRAPPER'  , ## get p-value using bootstrap
    'PERMUTATORS'   , ## get p-value using permutations
    'BOOTSTRAPPERS' , ## get p-value using bootstrap    
    'TOYS'          , ## get p-value using toys
    'NTOYS'         , ## get p-value using toys
    # =========================================================================    
) # ===========================================================================
# =============================================================================
from   collections              import namedtuple
from   dataclasses              import dataclass
from   ostap.core.meta_info     import python_info 
from   ostap.core.ostap_types   import sequence_types
from   ostap.utils.core         import typename
from   ostap.utils.basic        import safe_loop
from   ostap.math.math_base     import data2vct
from   ostap.utils.random_seed  import seed_for_NUMPY 
from   ostap.stats.utils        import ( weight_trivial     ,
                                         check_all          ,
                                         ComparisonResult   ,
                                         method_name        ,
                                         symbol_PERMUTATION ,
                                         symbol_BOOTSTRAP   ,
                                         symbol_TOYS        ,
                                         symbol_COMBINE     ,
                                         method_COMBINE     )
from   ostap.stats.counters     import EffCounter, ECDF 
from   ostap.utils.progress_bar import progress_bar
import ostap.utils.random_seed  as     RS 
import ostap.logger.symbols     as     S 
import ROOT, numpy, math, abc, gc  
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.pvalue' )
# =============================================================================
logger.debug ( 'Utilities to get p-values for Two-Samples & Goodness-of-Fit tests' ) 
# =============================================================================
from dataclasses import dataclass, field
kw = {"slots": True} if ( 3, 10 ) <= python_info else {} 
# =============================================================================
## helper structures for Goodness-of-Fit/Two-Samples-Test 
@dataclass ( **kw )  
class StatItem1:
    """ Helper structures for Goodness-of-Fit/Two-Samples-Test
    """
    p_counter : EffCounter  = field ( default_factory = EffCounter  )
    t_values  : list[float] = field ( default_factory = list        )
    def __iter__ ( self ) :
        yield self.p_counter
        yield self.t_values
## helper structures for Goodness-of-Fit/Two-Samples-Test 
@dataclass ( **kw )
class StatItem2:
    """ Helper structures for Goodness-of-Fit/Two-Samples-Test
    """
    p_counter : EffCounter = field ( default_factory = EffCounter            )
    t_ecdf    : ECDF       = field ( default_factory = lambda: ECDF ( True ) )       
    def __iter__ ( self ) :
        yield self.p_counter
        yield self.t_ecdf
# =============================================================================
## Sampling without replacement (Permutations)
def _permutations ( rng , n1 , n2  ) :
    """ Sampling without replacement (Permutations)
    """
    return numpy.split ( rng.permutation ( n1 + n2 ) , [ n1 ] )
# ============================================================================
## Sampling with replacement (Bootstrap)
def _bootstrap   ( rng , n1 , n2 ) :
    """ Sampling with replacement (Bootstrap)
    """
    idx1 = rng.integers ( 0, n1 + n2 , size = n1 )
    idx2 = rng.integers ( 0, n1 + n2 , size = n2 )
    return idx1 , idx2
# ============================================================================
## Resampling generator for datasets (and associated weights)
#  @attention: weights are renormalized such that mean-weights are equal for two samples 
def make_resampling ( sampler      ,
                      N            ,
                      data1        ,
                      data2        , *     ,
                      weight1      = None  ,
                      weight2      = None  ,
                      silent       = True  ,
                      progress     = True  , 
                      random_state = None  , 
                      description  = "Resampling:" ) : 
    """ Yields (data1, data2, weight1, weight2) pairs generated by pooled resampling 
    - ATTENTION:  weights are renormalized such that mean-weights are equal for two samples! 
    """
    if not isinstance ( N , int ) : raise TypeError  ( "Invalid type of `N`: %s" % typename ( N ) )
    if                  N < 1     : raise ValueError ( "Invalid value of `N`: %d" %            N   )

    n1       = len ( data1 )
    n2       = len ( data2 )
    n_total  = n1 + n2

    pooled_x = numpy.concatenate ( [ data1 , data2 ] , axis = 0 )
    pooled_w = None

    w1_trivial = weight_trivial ( weight1 )
    w2_trivial = weight_trivial ( weight2 )
    
    if   w1_trivial and w2_trivial : pass
    else :

        w1mean = 1 if w1_trivial else numpy.mean ( weight1 , dtype = numpy.float64 )
        w2mean = 1 if w2_trivial else numpy.mean ( weight2 , dtype = numpy.float64 )
        scale  = numpy.float32 ( w1mean / w2mean ) 
                
        if   w1_trivial :
            w1_arr   = numpy.ones        ( n1       , dtype = numpy.float32 )
            w2_arr   = numpy.asarray     ( weight2  , dtype = numpy.float32 ) * scale 
        elif w2_trivial :
            w1_arr   = numpy.asarray     ( weight1  ,                      dtype = numpy.float32 )        
            w2_arr   = numpy.full        ( n2       , fill_value = scale , dtype = numpy.float32 )
        else :
            w1_arr   = numpy.asarray     ( weight1  , dtype = numpy.float32 )
            w2_arr   = numpy.asarray     ( weight2  , dtype = numpy.float32 ) * scale 

        pooled_w = numpy.concatenate ( [ w1_arr , w2_arr ] , axis = 0 )


    ## make good seed 
    random_state = seed_for_NUMPY           ( random_state )
    rng          = numpy.random.default_rng ( random_state )

    from ostap.utils.progress_bar import progress_bar
    for _ in safe_loop ( progress_bar ( N           ,
                                        silent      = silent and not progress ,
                                        description = description             ) ) :
        
        ## the sampling!
        idx1 , idx2 = sampler ( rng , n1 , n2 )

        ds1  = pooled_x [ idx1 ]
        ds2  = pooled_x [ idx2 ]

        w1 , w2 = None , None
        if pooled_w is not None :            
            w1 , w2 = pooled_w [ idx1 ] , pooled_w [ idx2 ]

        yield ds1 , ds2 , w1 , w2

    del pooled_x
    del pooled_w

# =============================================================================
## Helper generator to produce N permutations resamples from pooled datasets under H0
#  1. Pooled dataset is created
#  2. Indices are chosen with replacement for pooled bootstrap
#  3. If present, weights are renormalized to preserve original sample masses
def make_permutations ( N            ,
                        data1        ,
                        data2        , *     ,
                        weight1      = None  ,
                        weight2      = None  ,
                        silent       = True  ,
                        progress     = True  ,
                        random_state = None  , 
                        description  = symbol_PERMUTATION ) :
    """ Yields (data1, data2, weight1, weight2) pairs generated by pooled
    resampling with replacement under H0. Preserves the exact initial weight
    sum normalization for both samples.
    """
    return make_resampling ( sampler      = _permutations , 
                             N            = N             ,
                             data1        = data1         ,
                             data2        = data2         ,
                             weight1      = weight1       ,
                             weight2      = weight2       ,
                             silent       = silent        ,
                             progress     = progress      ,
                             random_state = random_state  ,
                             description  = description   ) 

# =============================================================================
## Helper generator to produce N bootstrap resamples from pooled datasets under H0
#  1. Pooled dataset is created
#  2. Indices are chosen with replacement for pooled bootstrap
#  3. If present, weights are renormalized to preserve original sample masses
def make_bootstrap ( N           ,
                     data1       ,
                     data2       , *     ,
                     weight1     = None  ,
                     weight2     = None  ,
                     silent      = True  ,
                     random_state = None  , 
                     progress    = True  ,
                     description = symbol_BOOTSTRAP ) :
    """ Yields (data1, data2, weight1, weight2) pairs generated by pooled
    resampling with replacement under H0. Preserves the exact initial weight
    sum normalization for both samples.
    """
    return make_resampling ( sampler     = _bootstrap  , 
                             N           = N           ,
                             data1       = data1       ,
                             data2       = data2       ,
                             weight1     = weight1     ,
                             weight2     = weight2     ,
                             silent      = silent      ,
                             progress    = progress    , 
                             random_state = random_state ,
                             description = description ) 

# =============================================================================
## @class PVALUE_BASE
#  Helper base class to run permutation/bootstrap test in parallel
class PVALUE_BASE(abc.ABC) :
    """ Helper base class that allows running permutation/bootstrap tests 
    """
    def __init__ ( self        ,
                   data1       ,
                   data2       ,
                   weight1     = None ,
                   weight2     = None ,
                   random_state = None ,
                   description = symbol_PERMUTATION ) :
        
        self.__data1       = data1
        self.__data2       = data2
        self.__weight1     = weight1 if not weight_trivial ( weight1 ) else None
        self.__weight2     = weight2 if not weight_trivial ( weight2 ) else None
        self.__random_state = random_state
        #
        self.description = description 
        
    @property
    def data1 ( self ) :
        """`data1` : the first dataset
        """
        return self.__data1 

    @property
    def data2 ( self ) :
        """`data2` : the second  dataset
        """
        return self.__data2
    
    @property
    def weight1 ( self ) :
        """`weight1` : the first weight
        """
        return self.__weight1 

    @property
    def weight2 ( self ) :
        """`weight2` : the second weight
        """
        return self.__weight2 

    @property
    def random_state ( self ) :
        """`random_state` :  random seed fo toys/permuattinos/bootstrapping
        """
        return self.__random_state 
    @random_state.setter
    def random_state ( self , value ) : 
        self.__random_state = value 

    # =========================================================================
    ## Serialize the object for multiprocessing
    def __getstate__ ( self ) :
        """ Serialize state dictionary without redundant original ds2
        """
        return { 'data1'       : self.data1       ,   
                 'data2'       : self.data2       ,   
                 'weight1'     : self.weight1     ,
                 'weight2'     : self.weight2     ,
                 'random_state' : self.random_state , 
                 'description' : self.description   }
    
    # =========================================================================
    ## De-serialize the object
    def __setstate__ ( self , state ) :
        """ Restore object state from dictionary
        """
        self.__data1       = state.pop ( 'data1'       )
        self.__data2       = state.pop ( 'data2'       )
        self.__weight1     = state.pop ( 'weight1'     )
        self.__weight2     = state.pop ( 'weight2'     )
        self.__random_state = state.pop ( 'random_state' )
        self.description   = state.pop ( 'description' )

    # =========================================================================
    ## Run N toys/permutations/boostrapping 
    def __call__ ( self , N , * , parallel = True , silent = True , progress = False ) :
        """ Run N-permutations/boostrapping
        """
        return self.run ( N ,
                          parallel = parallel ,
                          silent   = silent   ,
                          progress = progress ) 
    
    # =========================================================================
    ## Run N toys/permutations/bootstrapping 
    #  @code
    #  toys   = ....
    #  result = toys.run ( 1000 ) 
    #  @endcode     
    @abc.abstractmethod 
    def run ( self , N , * , parallel = True , silent = False , progress  = True ) :
        """ Execute toys/permutations/bootstrap in parallel using ostap' WorkManager
        >>> toys   = ....
        >>> result = toys.run ( 1000 ) 
        """        
        return NotImplemented 
        
    # ========================================================================
    ## Run N-toys/permutations/bootstrappings/...  
    #  @code
    #  toys   = ....
    #  result = toys.run_toys ( 1000 ) 
    #  @endcode 
    @abc.abstractmethod 
    def run_toys ( self, N , silent = True , progress = False ) :
        """ Run N toys/permutations/bootstrappings/...
        >>> toys   = ....
        >>> result = toys.run_toys ( 1000 ) 
        """
        return NotImplemented

# =============================================================================
## @class PVALUE
#  Helper base class to run permutation/bootstrap test in parallel
class PVALUE (PVALUE_BASE) :
    """ Helper base class that allows running permutation/bootstrap tests 
    """
    def __init__ ( self         ,
                   gof          ,
                   t_value      ,
                   data1        ,
                   data2        ,
                   weight1      = None ,
                   weight2      = None ,
                   random_state = None ,
                   description  = symbol_PERMUTATION ) :
        
        self.__gof     = gof
        self.__t_value = t_value

        ## initialize the base class 
        super().__init__ ( data1       = data1       ,
                           data2       = data2       , 
                           weight1     = weight1     ,
                           weight2     = weight2     ,
                           random_state = random_state ,
                           description = description )
                
    @property
    def gof ( self ) :
        """`gof` : the actual Goodness-of-Fit/Two-Sample-Test estimator
        """
        return self.__gof 

    @property
    def t_value ( self ) :
        """`t_value` : observed t-value"""
        return self.__t_value

    # =========================================================================
    ## Serialize the object for multiprocessing
    def __getstate__ ( self ) :
        """ Serialize state dictionary without redundant original ds2
        """
        state = super().__getstate__ ()
        state [ 'gof'     ] = self.gof
        state [ 't_value' ] = self.t_value 
        return state
    
    ## De-serialize the object
    def __setstate__ ( self , state ) :
        """ Restore object state from dictionary
        """
        self.__gof       = state.pop ( 'gof'     )
        self.__t_value   = state.pop ( 't_value' )
        super().__setstate__ ( state )
        
    # =========================================================================
    ## Execute toys/permutations/bootstrap 
    #  @code
    #  toys = ....
    #  result = toys.toys ( 1000 ) 
    #  @endcode     
    def run ( self , N , * , parallel = True , silent = False , progress  = True ) :
        """ Execute toys/permutations/bootstrap in parallel using ostap' WorkManager
        >>> toys   = ....
        >>> result = toys.run ( 1000 ) 
        """        
        if parallel and isinstance ( self.random_state , int ) :
            logger.warning ( "%s: Re-set random-seed to `None' for parallel proceessing!" % typename ( self ) )
            self.random_state = None
            
        # =====================================================================
        ## SEQUENTIAL processing
        # =====================================================================
        if not parallel : 
            return self.run_toys ( N        = N        ,
                                   silent   = silent   ,
                                   progress = progress )
        
        # =====================================================================
        ## PARALLEL processing
        # =====================================================================
        
        from ostap.utils.basic  import numcpu
        from ostap.utils.memory import memory_enough
        from ostap.utils.utils  import splitter
        ## 
        me       = math.floor ( memory_enough() ) + 1 
        njobs    = 5 * numcpu () + 1 
        the_list = [ n for n in splitter ( N , njobs ) ]
        njobs    = len ( the_list ) 

        if not silent :
            goftype = typename ( self.gof ) 
            logger.info ( 'GoF %s [%s]: #%d parallel subjobs to run' % ( S.p_value_expr , goftype , njobs ) )

        ## efficiency counter (p-value) 
        p_counter = EffCounter ()
        ## complementary ECDF 
        t_ecdf    = ECDF       ( True )
        
        from ostap.parallel.parallel import WorkManager
        with WorkManager ( silent = silent ) as manager : 
            for result in manager.execute ( self.run_toys ,
                                            the_list      ,
                                            block_size    = min ( me , 2 * numcpu() ) , 
                                            progress      = progress         ,
                                            njobs         = njobs            ,
                                            description   = self.description ) :
                
                ## accumulate p-counter & ecdf 
                p_counter += result.p_counter
                t_ecdf    += result.t_ecdf      

        p_value   = p_counter.eff
        t_counter = t_ecdf.counter ()        
        return ComparisonResult ( symbol    = self.gof.symbol ,
                                  method    = self.gof.method ,
                                  t_value   = self.t_value    ,
                                  p_value   = p_value         ,
                                  t_counter = t_counter       ,
                                  p_counter = p_counter       ,                                  
                                  t_ecdf    = t_ecdf          )
    
# =============================================================================
## @class RESAMPLER
#  Helper class to run permutation/boostrat test in parallel with optional dataset slicing.
class RESAMPLER(PVALUE) :
    """ Helper class that allows running permutation tests in parallel,
    with support for slicing large datasets (ds2) into sub-samples.
    """
    # =========================================================================
    def __init__ ( self        ,
                   gof         ,
                   t_value     ,
                   data1       ,
                   data2       ,
                   weight1     = None ,
                   weight2     = None ,
                   random_state = None , 
                   description = symbol_PERMUTATION ) :
            
        from ostap.stats.gof import AGoFnp 
        if not isinstance ( gof , AGoFnp ) :
            raise TypeError ( "Invalid `gof' type: %s" % typename ( gof ) )
        
        check_all ( data1 , data2, weight1 , weight2 , typename  ( self ) )

        
        super().__init__ ( gof         = gof         ,
                           t_value     = t_value     ,
                           data1       = data1       ,
                           data2       = data2       ,
                           weight1     = weight1     ,
                           weight2     = weight2     ,
                           random_state = random_state , 
                           description = description )
    
    # =========================================================================
    ## The actual resampler function to be used
    @property         
    @abc.abstractmethod 
    def resampler ( self ) :
        """`resampler`: the actual resampler function to be used
        """
        return NotImplemented
        
    # =========================================================================
    ## Run N resamplings/permutations/boostrappings
    #  @code
    #  toys = ....
    #  result = toys.run_toys ( 1000 ) 
    #  @endcode     
    def run_toys ( self, N , * ,  silent = True , progress = False ) :
        """ Run N resampling/permutations/boostrappings
        >>> toys = ....
        >>> result = toys.run_toys ( 1000 )         
        """
        
        ## use random seed 
        random_state = RS.seed_for_NUMPY ( self.random_state ) 
        
        ## efficiency counter (p-value) 
        p_counter   = EffCounter ()
        ## observed t-value 
        t_value     = self.t_value

        tvalues   = []
        
        ## actual resampler function
        resampler = self.resampler

        for data1 , data2 , weight1 , weight2 in resampler ( N ,
                                                             self.data1                     ,
                                                             self.data2                     ,
                                                             weight1     = self.weight1     ,
                                                             weight2     = self.weight2     ,
                                                             progress    = progress         ,   
                                                             silent      = silent           ,
                                                             random_state = random_state      , 
                                                             description = self.description ) :
            
            ## Note: normalize = False is *REQUIRED* here (normalized earlier) 
            tv       = self.gof.tvalue ( data1     ,
                                         data2     ,
                                         weight1   = weight1 ,
                                         weight2   = weight2 ,
                                         normalize = False   )
            
            tv         = float ( tv )
            
            ## accumulate efficiency counter  
            p_counter += bool  ( t_value <= tv  )

            ## accumulate t-values 
            tvalues.append ( tv )

        ## complementary ECDF 
        t_ecdf   = ECDF  ( data2vct ( tvalues ) , True ) 

        gc.collect()

        p_value   = p_counter.eff
        t_counter = t_ecdf.counter () 
        return ComparisonResult ( symbol    = self.gof.symbol ,
                                  method    = self.gof.method ,
                                  t_value   = t_value         ,
                                  p_value   = p_value         ,
                                  t_counter = t_counter       ,
                                  p_counter = p_counter       ,                                  
                                  t_ecdf    = t_ecdf          )
    
# =============================================================================
## @class PERMUTATOR
#  Helper class to run permutation test in parallel with optional dataset slicing.
class PERMUTATOR (RESAMPLER) :
    """ Helper class that allows running permutation tests in parallel,
    with support for slicing large datasets (ds2) into sub-samples.
    """
    # =========================================================================
    ## The actual resampler function to be used
    @property         
    def resampler ( self ) :
        """`resampler`: the actual resampler function to be used
        """
        return make_permutations 
            
# =============================================================================
## @class BOOTSTRAPPER
#  Helper class to run bootstrap tests in parallel
class BOOTSTRAPPER (RESAMPLER) :
    """ Helper class that allows running bootstrap tests in parallel,
    """
    # =========================================================================
    ## The actual resampler function to be used
    @property         
    def resampler ( self ) :
        """`resampler`: the actual resampler function to be used
        """
        return make_bootstrap

# =============================================================================
## @class PVALUES
#  Helper base class to run several Goodness-of-Fit/Two-Samples-Test
#  - Usually it is more CPU efficient than runnig them one-by-one 
class PVALUES(PVALUE_BASE) :
    """ Helper base class that allows running permutation/bootstrap tests 
    - Usually it is more CPU efficinect than runnig them one-by-one 
    """
    def __init__ ( self        ,
                   gofs        ,
                   t_values    ,
                   data1       ,
                   data2       ,
                   weight1     = None ,
                   weight2     = None ,
                   random_state = None ,
                   description = symbol_PERMUTATION ) :

        from ostap.stats.gof import AGoFnp        
        if     isinstance ( gofs , AGoFnp ) : gofs = gofs ,
        
        if not isinstance ( gofs , sequence_types ) :
            raise TypeError ( "Invalid `gofs' type: %s" % typename ( gofs ) )
        
        if not gofs or any ( not isinstance ( gof , AGoFnp ) or not gof.two_samples for gof in gofs ) :
            raise TypeError ( "Invalid `gofs' type: [%s]" %  ( ', '.join ( typename ( g ) for g in gofs ) ) ) 
            
        self.__gofs     = tuple ( gofs      ) 
        self.__N        = len   ( self.gofs )
        
        if not isinstance ( t_values , sequence_types ) :
            raise TypeError ( "Invalid `t_values' type: %s" % typename ( t_values ) )
        
        if not self.N == len ( t_values ) :
            raise TypeError ( "Invalid `t_values' length: %s" % len ( t_values ) )

        self.__t_values = tuple ( t_values  ) 

        ## initialize the base class 
        super().__init__ ( data1       = data1       ,
                           data2       = data2       , 
                           weight1     = weight1     ,
                           weight2     = weight2     ,
                           random_state = random_state ,
                           description = description )
        
    @property
    def gofs ( self ) :
        """`gofs` : the actual Goodness-of-Fit/Two-Sample-Test estimators 
        """
        return self.__gofs 

    @property
    def N  ( self ) :
        """`N` : number Goodness-of-Fit/Two-Sample-Tests estimators
        """
        return self.__N

    @property
    def t_values ( self ) :
        """`t_values` : vector of observed t-values"""
        return self.__t_values

    # =========================================================================
    ## Serialize the object for multiprocessing
    def __getstate__ ( self ) :
        """ Serialize state dictionary without redundant original ds2
        """
        state = super().__getstate__ ()
        state [ 'gofs'     ] = self.gofs
        state [ 't_values' ] = self.t_values 
        return state
    
    # =========================================================================
    ## De-serialize the object
    def __setstate__ ( self , state ) :
        """ Restore object state from dictionary
        """
        self.__gofs     = state.pop ( 'gofs'     )
        self.__t_values = state.pop ( 't_values' )               
        self.__N        = len ( self.gofs ) 
        super().__setstate__ ( state )
        
    # =========================================================================
    ## The actual resampler function to be used
    @property                 
    @abc.abstractmethod 
    def resampler ( self ) :
        """`resampler`: the actual resampler function to be used
        """
        return NotImplemented
        
    # =========================================================================
    ## Execute toys/permutations/bootstrap 
    #  @code
    #  toys              = ....
    #  results, combined = toys.toys ( 1000 ) 
    #  @endcode     
    def run ( self , N , * , parallel = True , silent = False , progress  = True ) :
        """ Execute toys/permutations/bootstrap 
        >>> toys               = ....
        >>> results , combined = toys.run ( 1000 ) 
        """        
        if parallel and isinstance ( self.random_state , int ) :
            logger.warning ( "%s: Re-set random-seed to None for parallel proceessing!" % typename ( self ) )
            self.random_state = None

        # =====================================================================
        ## SEQUENTIAL processing
        # =====================================================================
        if not parallel : 
            return self.run_toys ( N        = N        ,
                                   silent   = silent   ,
                                   progress = progress )
        
        # =====================================================================
        ## PARALLEL processing
        # =====================================================================
        
        from ostap.utils.basic  import numcpu
        from ostap.utils.memory import memory_enough
        from ostap.utils.utils  import splitter
        ## 
        me       = math.floor ( memory_enough() ) + 1 
        njobs    = 5 * numcpu () + 1 
        the_list = [ n for n in splitter ( N , njobs ) ]
        njobs    = len ( the_list ) 
        
        if not silent : logger.info ( 'TwoSamplesTest %s : #%d parallel subjobs to run' % ( S.p_value_expr , njobs ) )
        
        ## efficiency counter (p-value) 
        p_counter = EffCounter ()
        
        ## collector of statistics from toys
        statistics = [ StatItem2 () for _ in range ( self.N ) ]
        
        from ostap.parallel.parallel import WorkManager
        with WorkManager ( silent = silent ) as manager :
            for outputs, result in manager.execute ( self.run_toys ,
                                                     the_list      ,
                                                     block_size    = min ( me , 2 * numcpu() ) , 
                                                     progress      = progress         ,
                                                     njobs         = njobs            ,
                                                     description   = self.description ) :
                for s , o in zip ( statistics , outputs ) :
                    s.p_counter += o.p_counter
                    s.t_ecdf    += o.t_ecdf 
                                    
                ## accumulate global p-counter 
                p_counter       += result.p_counter

        # =====================================================================
        results = []
        for gof, item, t_value  in zip ( self.gofs , statistics , self.t_values ) :
            
            t_ecdf    = item.t_ecdf
            p_counter = item.p_counter
            p_value   = p_counter.eff
            t_counter = t_ecdf.counter() 
            
            results.append ( ComparisonResult ( symbol    = gof.symbol   ,
                                                method    = gof.method   ,
                                                t_value   = t_value      ,
                                                p_value   = p_value      ,
                                                t_counter = t_counter    ,
                                                p_counter = p_counter    ,                                  
                                                t_ecdf    = t_ecdf       ) )
            ## needed???
            gof.set ( t_value   = t_value   ,
                      p_value   = p_value   ,
                      t_counter = t_counter ,
                      p_counter = p_counter ,
                      t_ecdf    = t_ecdf    )
                                  
        results  = tuple ( results )
        
        p_value  = p_counter.eff
        combined = ComparisonResult ( symbol    = symbol_COMBINE , 
                                      method    = method_COMBINE ,
                                      p_value   = p_value        ,
                                      p_counter = p_counter      ) 
        
        del statistics        
        return results, combined 

    # =========================================================================
    ## Run N  resamplings  (permutations/boostrappings)
    #  @code
    #  toys               = ....
    #  results , combined = toys.run_toys ( 1000 ) 
    #  @endcode     
    def run_toys ( self, N , * , silent = True , progress = False ) :
        """ Run N presampling (permutations/boostrappings)
        >>> toys               = ....
        >>> results , combined = toys.run_toys ( 1000 )         
        """
        
        ## use random seed 
        random_state = RS.seed_for_NUMPY ( self.random_state ) 
        
        ## global p-value
        p_counter  = EffCounter ()
        
        ## actual resampler function
        resampler = self.resampler
        
        ## collector of statistics from toys
        statistics = [ StatItem1 () for _  in range ( self.N ) ]
        
        for data1 , data2 , weight1 , weight2 in resampler ( N ,
                                                             self.data1                     ,
                                                             self.data2                     ,
                                                             weight1     = self.weight1     ,
                                                             weight2     = self.weight2     ,
                                                             progress    = progress         ,   
                                                             silent      = silent           ,
                                                             random_state = random_state      , 
                                                             description = self.description ) :

            at_least_one = False 
            for gof, item, t_value in zip ( self.gofs , statistics , self.t_values ) :
                
                ## Note: normalize = False is *REQUIRED* here (normalized earlier) 
                tv         = gof.tvalue ( data1     ,
                                          data2     ,
                                          weight1   = weight1 ,
                                          weight2   = weight2 ,
                                          normalize = False   )                                                                
                tv         = float ( tv )

                ## success ? 
                ok         = t_value <= tv 

                ## accumulate efficiency counter
                pc  = item.p_counter 
                pc += ok
                
                ## accumulate efficiency t-values                  
                item.t_values  .append ( tv )

                if ok : at_least_one = True 
                  
            ## accumulate global p-value
            p_counter += at_least_one 
        
        # =====================================================================
        ## post-processing
        # =====================================================================

        results = [] 
        for gof, item, t_value in zip ( self.gofs , statistics , self.t_values ) :
            
            ## complementary ECDF 
            t_ecdf    = ECDF  ( data2vct ( item.t_values ) , True ) 
            t_counter = t_ecdf.counter()
            p_counter = item.p_counter
            p_value   = p_counter.eff 
            
            results.append ( ComparisonResult ( symbol    = gof.symbol ,
                                                method    = gof.method ,
                                                t_value   = t_value    ,
                                                p_value   = p_value    ,
                                                t_counter = t_counter  ,
                                                p_counter = p_counter  ,                                  
                                                t_ecdf    = t_ecdf     ) )
            
        results = tuple ( results )
        
        p_value  = p_counter.eff        
        combined = ComparisonResult ( symbol    = symbol_COMBINE , 
                                      method    = method_COMBINE , 
                                      p_value   = p_value        ,
                                      p_counter = p_counter      ) 
    
        del statistics 
        gc.collect()
        
        return results, combined 


# =============================================================================
## @class PERMUTATORS
#  Helper class to run permutation test in parallel with optional dataset slicing.
class PERMUTATORS (PVALUES) :
    """ Helper class that allows running permutation tests in parallel,
    with support for slicing large datasets (ds2) into sub-samples.
    """
    # =========================================================================
    ## The actual resampler function to be used
    @property                 
    def resampler ( self ) :
        """`resampler`: the actual resampler function to be used
        """
        return make_permutations 
            
# =============================================================================
## @class BOOTSTRAPPERS
#  Helper class to run bootstrap tests in parallel
class BOOTSTRAPPERS (PVALUES) :
    """ Helper class that allows running bootstrap tests in parallel,
    """
    # =========================================================================
    ## The actual resampler function to be used
    @property                 
    def resampler ( self ) :
        """`resampler`: the actual resampler function to be used
        """
        return make_bootstrap

# =============================================================================
## @class TOYS_BASE
#  Helper base class to run toys for Goodness-of-Fit studies
class TOYS_BASE (PVALUE_BASE) :
    """ Helper class that allow to run toys in parallel 
    """
    def __init__ ( self    , *               , 
                   pdf                       ,
                   N_data                    ,
                   sample      = True        , 
                   parameters  = {}          ,
                   random_state = None        ,
                   description = symbol_TOYS ) :
    
        from ostap.fitting.pdfbasic import APDF1
        if not isinstance ( pdf , APDF1 ) :
            raise TypeError ( "Invalid `pdf` type:%s" % typename ( pdf ) ) 
                
        self.__pdf      = pdf
        self.__N_data   = N_data
        self.__sample   = True if sample else False 

        if parameters : self.__parameters = parameters
        else          : self.__parameters = pdf.dct_params () 

        self.pdf.load_params ( self.parameters , silent = True )
        
        super().__init__ ( data1       = None        ,
                           data2       = None        ,
                           random_state = random_state ,                                                       
                           description = description )

    @property
    def pdf ( self ) :
        """`pdf` : actual PDF"""
        return self.__pdf

    @property
    def N_data ( self ) :
        """`N_data` : size(s) for generated datasets"""
        return self.__N_data

    @property
    def sample ( self ) :
        """`sample` : sampel size(s) of geenrated dateasets"""
        return self.__sample
    
    @property
    def parameters ( self ) :
        """`parameters`: parameters for daatset generation"""
        return self.__parameters
    
    # =========================================================================
    ## serialize the object 
    def __getstate__ ( self ) :
        """ Serialize the object
        """
        ## the base 
        state  = super().__getstate__ () 
        
        self.pdf.load_params ( self.parameters , silent = True )
        state [ 'pdf'        ] = self.pdf
        state [ 'N_data'     ] = self.N_data
        state [ 'sample'     ] = self.sample 
        state [ 'parameters' ] = self.parameters 
        return state

    # =========================================================================
    ## de-serialize the object 
    def __setstate__ ( self , state ) :
        """ De-serialize the object
        """
        super().__setstate__ ( state )
        
        self.__pdf        = state.pop ( 'pdf'        )
        self.__N_data     = state.pop ( 'N_data'     )
        self.__sample     = state.pop ( 'sample'     ) 
        self.__parameters = state.pop ( 'parameters' )

        ## (1) re-load parameters tp PDF 
        self.pdf.load_params ( self.parameters , silent = True )

# =============================================================================
## @class TOYS
#  Helper class to run toys for Goodness-of-Fit studies 
class TOYS (TOYS_BASE) :
    """ Helper class that allow to run toys in parallel 
    """
    def __init__ ( self    , 
                   gof     , *         , 
                   t_value             ,
                   pdf                 ,
                   N_data              ,
                   sample      = True  , 
                   parameters  = {}    ,
                   random_state = None  ,
                   description = symbol_TOYS ) :
    
        from ostap.stats.gof import AGoF
        if not isinstance ( gof , AGoF ) :
            raise TypeError ( "Invalid `gof' type: %s" % typename ( gof ) )

        self.__gof     = gof
        self.__t_value = t_value

        super().__init__ ( pdf         = pdf         ,
                           N_data      = N_data      ,
                           sample      = sample      , 
                           parameters  = parameters  ,
                           random_state = random_state ,                                                       
                           description = description )
    @property
    def gof ( self ) :
        """`gof` : actual Goodness-of-Fit estimator"""
        return self.__gof
    
    @property
    def t_value ( self ) :
        """`t_value` : observed t-value"""
        return self.__t_value

    # =========================================================================
    ## serialize the object 
    def __getstate__ ( self ) :
        """ Serialize the object
        """
        ## the base 
        state  = super().__getstate__ () 
        state [ 'gof'        ] = self.gof 
        state [ 't_value'    ] = self.t_value 
        return state

    # =========================================================================
    ## de-serialize the object 
    def __setstate__ ( self , state ) :
        """ De-serialize the object
        """        
        self.__gof       = state.pop ( 'gof'     )
        self.__t_value   = state.pop ( 't_value' )        
        super().__setstate__ ( state )

    # =========================================================================
    ## Execute toys
    #  @code
    #  toys = ....
    #  result = toys.toys ( 1000 ) 
    #  @endcode     
    def run ( self , N , * , parallel = True , silent = False , progress  = True ) :
        """ Execute toys
        >>> toys   = ....
        >>> result = toys.run ( 1000 ) 
        """        
        # 
        if parallel and isinstance ( self.random_state , int ) :
            logger.warning ( "%s: Re-set random-seed to None for parallel proceessing!" % typename ( self ) )
            self.random_state = None
       
        # =====================================================================
        ## SEQUENTIAL processing
        # =====================================================================
        if not parallel : 
            ## keep consistency
            return self.run_toys ( N        =  N       ,
                                   silent   = silent   ,
                                   progress = progress )
        
        # =====================================================================
        ## PARALLEL processing
        # =====================================================================
        
        from ostap.utils.basic  import numcpu
        from ostap.utils.memory import memory_enough
        from ostap.utils.utils  import splitter
        ## 
        me       = math.floor ( memory_enough() ) + 1 
        njobs    = 5 * numcpu () + 1 
        the_list = [ n for n in splitter ( N , njobs ) ]
        njobs    = len ( the_list ) 

        if not silent :
            goftype = typename ( self.gof ) 
            logger.info ( 'GoF %s [%s]: #%d parallel subjobs to run' % ( S.p_value_expr , goftype , njobs ) )

        ## efficiency counter (p-value) 
        p_counter = EffCounter ()
        ## complementary ECDF 
        t_ecdf    = ECDF       ( True )
        
        from ostap.parallel.parallel import WorkManager
        with WorkManager ( silent = silent ) as manager : 
            for result in manager.execute ( self.run_toys ,
                                            the_list      ,
                                            block_size    = min ( me , 2 * numcpu() ) , 
                                            progress      = progress         ,
                                            njobs         = njobs            ,
                                            description   = self.description ) :
                
                ## accumulate p-counter & ecdf 
                p_counter += result.p_counter
                t_ecdf    += result.t_ecdf      

        p_value   = p_counter.eff
        t_counter = t_ecdf.counter ()        
        return ComparisonResult ( symbol    = self.gof.symbol ,
                                  method    = self.gof.method ,
                                  t_value   = self.t_value    ,
                                  p_value   = p_value         ,
                                  t_counter = t_counter       ,
                                  p_counter = p_counter       ,                                  
                                  t_ecdf    = t_ecdf          )
    
    # =========================================================================
    ## run N-toys
    #  @code
    #  toys = ....
    #  result = toys.run_toys ( 1000 ) 
    #  @endcode     
    def run_toys ( self , N , * , silent = True , progress = False ) :
        """ Run N-toys
        >>> toys   = ....
        >>> result = toys.run_toys ( 1000 )         
        """
        
        ## use random seed 
        RS.random_RANDOM  ( self.random_state ) 

        import ROOT
        import ostap.fitting.dataset    
        ## 
        
        from   ostap.fitting.fithelpers import SETPARS
        
        ## efficiency counter (p-value) 
        p_counter = EffCounter ()
        ## observed t-value 
        t_value   = self.t_value
        
        tvalues   = [] 
        for i in safe_loop ( progress_bar ( N ,
                                            description = self.description ,
                                            silent       = not progress    ) ) : 
            
            ## keep consistency
            with SETPARS ( self.pdf , set_pars = self.parameters ) :

                dset      = self.pdf.generate ( self.N_data , sample = self.sample )
                tv        = self.gof.tvalue   ( self.pdf    , dset ) 
                tv        = float ( tv )
                
            ## accumulate the efficiency counter (p-value) 
            p_counter += bool ( self.t_value <= tv   ) 
            
            ## accumulate t-values  
            tvalues.append ( tv ) 
            
            if isinstance  ( dset , ROOT.RooDataSet ) :
                ROOT.SetOwnership ( dset , True )
                dset.clear ()
                del dset
                
        ## complementary ECDF 
        t_ecdf    = ECDF  ( data2vct ( tvalues ) , True ) 
        
        gc.collect() 
        
        p_value   = p_counter.eff
        t_counter = t_ecdf.counter () 
        return ComparisonResult ( symbol    = self.gof.symbol ,
                                  method    = self.gof.method ,
                                  t_value   = t_value         ,
                                  p_value   = p_value         ,
                                  t_counter = t_counter       ,
                                  p_counter = p_counter       ,                                  
                                  t_ecdf    = t_ecdf          )
    
# =============================================================================
## @class NTOYS
#  Helper base class to run several Goodness-of-Fit estimators 
#  - Usually it is more CPU efficient than runnig them one-by-one 
class NTOYS (TOYS_BASE) :
    """ Helper base class to run several Goodness-of-Fit estimators 
    - Usually it is more CPU efficient than runnig them one-by-one
    """
    def __init__ ( self    , 
                   gofs    , *         , 
                   t_values            ,
                   pdf                 ,
                   N_data              ,
                   sample      = True  , 
                   parameters  = {}    ,
                   random_state = None  ,
                   description = symbol_TOYS ) :
        
        from ostap.stats.gof import AGoF
        if isinstance ( gofs , AGoF ) : gofs , = gofs,
        
        if not isinstance ( gofs , sequence_types ) :
            raise TypeError ( "Invalid `gofs' type: %s" % typename ( gofs ) ) 
        
        if not gofs or any ( not isinstance ( gof , AGoF ) for gof in gofs ) :
            raise TypeError ( "Invalid `gofs' type: [%s]" %  ( ', '.join ( typename ( g ) for g in gofs ) ) ) 
        
        self.__gofs = tuple ( gofs      ) 
        self.__N    = len   ( self.gofs )

        if not isinstance ( t_values , sequence_types ) :
            raise TypeError ( "Invalid `t_values' type: %s" % typename ( t_values ) )
        
        if not self.N == len ( t_values ) :
            raise TypeError ( "Invalid `t_values' length: %s" % len ( t_values ) )

        self.__t_values = tuple ( t_values  ) 
        
        super().__init__ ( pdf         = pdf         ,
                           N_data      = N_data      ,
                           sample      = sample      , 
                           parameters  = parameters  ,
                           random_state = random_state ,                                                       
                           description = description )

    @property
    def gofs ( self ) :
        """`gofs` : actual Goodness-of-Fit estimators
        """
        return self.__gofs 

    @property
    def N  ( self ) :
        """`N` : number Goodness-of-Fit estimators
        """
        return self.__N 

    @property
    def t_values ( self ) :
        """`t_values` : tuple of observed t-values"""
        return self.__t_values
    
    # =========================================================================
    ## serialize the object 
    def __getstate__ ( self ) :
        """ Serialize the object
        """
        ## the base 
        state  = super().__getstate__ () 
        state [ 'gofs'     ] = self.gofs 
        state [ 't_values' ] = self.t_values 
        return state

    # =========================================================================
    ## de-serialize the object 
    def __setstate__ ( self , state ) :
        """ De-serialize the object
        """        
        self.__gofs     = state.pop ( 'gofs' )
        self.__t_values = state.pop ( 't_values' )
        self.__N        = len ( self.gofs  )
        super().__setstate__ ( state )

    # =========================================================================
    ## Execute toys
    #  @code
    #  toys = ....
    #  @endcode     
    def run ( self , N , * , parallel = True , silent = False , progress  = True ) :
        """ Execute toys
        >>> toys   = ....
        >>> result = toys.run ( 1000 ) 
        """
        if parallel and isinstance ( self.random_state , int ) :
            logger.warning ( "%s: Re-set random-seed to None for parallel proceessing!" % typename ( self ) )
            self.random_state = None
        
        # =====================================================================
        ## SEQUENTIAL processing
        # =====================================================================
        if not parallel : 
            return self.run_toys ( N        = N        ,
                                   silent   = silent   ,
                                   progress = progress )
        
        # =====================================================================
        ## PARALLEL processing
        # =====================================================================
        
        from ostap.utils.basic  import numcpu
        from ostap.utils.memory import memory_enough
        from ostap.utils.utils  import splitter
        ## 
        me       = math.floor ( memory_enough() ) + 1 
        njobs    = 5 * numcpu () + 1 
        the_list = [ n for n in splitter ( N , njobs ) ]
        njobs    = len ( the_list ) 

        if not silent :
            logger.info ( 'GoF %s: #%d parallel subjobs to run' % ( S.p_value_expr , njobs ) )

        ## efficiency counter (p-value) 
        p_counter = EffCounter ()
        
        ## collector of statistics from toys
        statistics = [ StatItem2 () for _ in range ( self.N ) ]

        from ostap.parallel.parallel import WorkManager
        with WorkManager ( silent = silent ) as manager : 
            for putputs, result in manager.execute ( self.run_toys ,
                                                     the_list      ,
                                                     block_size    = min ( me , 2 * numcpu() ) , 
                                                     progress      = progress         ,
                                                     njobs         = njobs            ,
                                                     description   = self.description ) :
                
                for s , o in zip ( statistics , outputs) :
                    s.p_counter += o.p_counter
                    s.t_ecdf    += o.t_ecdf 
                    
                ## accumulate global p-counter 
                p_counter       += result.p_counter

        # =====================================================================
        results = []
        for gof, item, t_value  in zip ( self.gofs , statistics , self.t_values ) :
            
            t_ecdf    = item.ecdf
            p_counter = item.p_counter
            p_value   = p_counter.eff
            t_counter = t_ecdf.counter() 
            
            results.append ( ComparisonResult ( symbol    = gof.symbol ,
                                                method    = gof.method ,
                                                t_value   = t_value    ,
                                                p_value   = p_value    ,
                                                t_counter = t_counter  ,
                                                p_counter = p_counter  ,                                  
                                                t_ecdf    = t_ecdf     ) )
            

        results  = tuple ( results )

        p_value  = p_counter.eff
        combined = ComparisonResult ( symbol    = symbol_COMBINE , 
                                      method    = method_COMBINE , 
                                      p_value   = p_value        ,
                                      p_counter = p_counter      ) 
        
        del statistics        
        return resuls, combined 
    
    # =========================================================================
    ## run N-toys
    #  @code
    #  toys = ....
    #  result = toys.run_toys ( 1000 ) 
    #  @endcode     
    def run_toys ( self , N , * , silent = True , progress = False ) :
        """ Run N-toys
        >>> toys   = ....
        >>> result = toys.run_toys ( 1000 )         
        """
        
        RS.random_RANDOM ( self.random_state ) 
        
        import ROOT
        import ostap.fitting.dataset    
        from   ostap.fitting.fithelpers import SETPARS

        ## global efficiency counter (p-value) 
        p_counter = EffCounter ()
        
        ## collector of statistics from toys
        statistics = [ StatItem1 () for _  in range ( self.N ) ]
        
        for i in safe_loop ( progress_bar ( N ,
                                            description = self.description ,
                                            silent       = not progress    ) ) : 

            
            with SETPARS ( self.pdf , set_pars = self.parameters ) :
                
                dset = self.pdf.generate ( self.N_data , sample = self.sample )

            at_least_one = False 
            for gof , item, t_value  in zip ( self.gofs , statistics , self.t_values ) :
                
                with SETPARS ( self.pdf , set_pars = self.parameters ) :
                    
                    tv = gof.tvalue ( self.pdf , dset ) 
                    tv = float ( tv ) 
                
                ok  = t_value <= tv
                
                ## accumulate efficiency counter
                pc  = item.p_counter 
                pc += ok
                
                ## accumulate t-values                  
                item.t_values  .append ( tv )
                
                if ok : at_least_one = True 
                
            ## accumulate the efficiency counter (p-value) 
            p_counter += at_least_one 

            if isinstance  ( dset , ROOT.RooDataSet ) :
                dset.clear ()
                ROOT.SetOwnership ( dset , True )
                del dset
                
        # =====================================================================
        ## post-processing
        # =====================================================================

        results = [] 
        for gof, item, t_value in zip ( self.gofs , statistics , self.t_values ) :
            
            ## complementary ECDF 
            t_ecdf    = ECDF  ( data2vct ( item.t_values ) , True ) 

            t_counter = t_ecdf.counter()
            p_counter = item.p_counter
            p_value   = p_counter.eff 
            
            results.append ( ComparisonResult ( symbol    = gof.symbol ,
                                                method    = gof.method ,
                                                t_value   = t_value    ,
                                                p_value   = p_value    ,
                                                t_counter = t_counter  ,
                                                p_counter = p_counter  ,                                  
                                                t_ecdf    = t_ecdf     ) )
        results = tuple ( results )

        p_value  = p_counter.eff        
        combined = ComparisonResult ( symbol    = symbol_COMBINE , 
                                      method    = method_COMBINE , 
                                      p_value   = p_value        ,
                                      p_counter = p_counter      ) 
        
        del statistics 
        gc.collect()
        
        return results, combined 
    
# ==============================================================================
if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
##                                                                      The END 
# =============================================================================
