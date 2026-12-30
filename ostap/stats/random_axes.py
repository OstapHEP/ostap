#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/random_axes.py
#  Implement Random Axes to probe
#  the difference between two (weighted) datasets
#  
# The theoretical justification for projecting multidimensional datasets 
# onto random axes lies in the Cramér–Wold Theorem.
# 
# Theorem Statement:
#
#  A multivariate probability distribution is uniquely determined by 
#  the set of all its one-dimensional linear projections. 
#  In other words, two random vectors $X$ and $Y$ have the same joint 
#  distribution if and only if their scalar projections 
#  $v^T X$ and $v^T Y$ have the same distribution
#  for all possible unit vectors $v \in \mathbb{R}^D$.
# 
#  @see Cramér, H., & Wold, H. (1936). 
#       "Some Theorems on Distribution Functions". 
#       Journal of the London Mathematical Society, 
#        s1-11(4), 290–294.Read on Wiley Online Library
#  @see  https://doi.org/10.1112/jlms/s1-11.4.290
#
#  Cramér–Wold Theorem on Wikipedia
#  @see https://en.wikipedia.org/wiki/Cram%C3%A9r%E2%80%93Wold_theorem
#  
#  @see Cuesta-Albertos, J. A., Escudero, L., & Matrán, C. (2007). 
#       "A-tests: Multivariate goodness-of-fit tests based on projections Test", 16(1), 21–42 
#  @see https://doi.org/10.1016/j.csda.2006.09.007
#
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
#  @date   2026-07-04
# =============================================================================
""" Implement Random Axes to probe
    the difference between two (weighted) datasets 
    
To estimate the p-value, permutations are used.

The theoretical justification for projecting multidimensional datasets 
onto random axes lies in the Cramér–Wold Theorem.
 
Theorem Statement:

A multivariate probability distribution is uniquely determined by 
the set of all its one-dimensional linear projections. 
In other words, two random vectors $X$ and $Y$ have the same joint 
distribution if and only if their scalar projections 
$v^T X$ and $v^T Y$ have the same distribution
for all possible unit vectors

- see Cramér, H., & Wold, H. (1936). 
        "Some Theorems on Distribution Functions". 
        Journal of the London Mathematical Society, 
         s1-11(4), 290–294.Read on Wiley Online Library
- see  https://doi.org/10.1112/jlms/s1-11.4.290

- Cramér–Wold Theorem on Wikipedia
- see https://en.wikipedia.org/wiki/Cram%C3%A9r%E2%80%93Wold_theorem

- see Cuesta-Albertos, J. A., Escudero, L., & Matrán, C. (2007). 
      "A-tests: Multivariate goodness-of-fit tests based on projections Test", 16(1), 21–42 
- see https://doi.org/10.1016/j.csda.2006.09.007

"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2026-11-15"
__all__     = (
    'RandomAxes' , ## Random Axes Cramer-Wold Two-Samples Tests 
) 
# =============================================================================
from   ostap.core.ostap_types   import sequence_types 
from   ostap.utils.core         import typename 
from   ostap.utils.basic        import classprop, LoopGC, GC  
from   ostap.stats.pvalue       import make_permutations
from   ostap.utils.config       import Config
from   ostap.stats.gof          import AGoFnp
from   ostap.stats.counters     import SE, EffCounter
from   ostap.stats.pvalues      import combine_methods , combine_pvalues
from   ostap.stats.gof_utils    import format_row
from   ostap.utils.random_seed  import seed_for_NUMPY
from   ostap.utils.timing       import timing
from   ostap.utils.progress_bar import progress_bar 
import ostap.stats.utils        as     U
import ostap.logger.symbols     as     S 
import math, numpy
# =============================================================================
# Logging setup
# =============================================================================
from ostap.logger.logger import getLogger
logger = getLogger ( 'ostap.stats.random_axes' )
# =============================================================================
logger.debug ( 'Implement Random Axes/Cramer-Wold Two-Samples Test' )
# =============================================================================
# Memory threshold for dense projection matrices (300 MB)
MAX_PROJECTION_BYTES = 300 * 1024 * 1024
# =============================================================================
## @class RandomAxes
# Two-Sample Test based on the Cramer-Wold theorem
#
# Theorem Statement:
#
#  A multivariate probability distribution is uniquely determined by 
#  the set of all its one-dimensional linear projections. 
#  In other words, two random vectors $X$ and $Y$ have the same joint 
#  distribution if and only if their scalar projections 
#  $v^T X$ and $v^T Y$ have the same distribution
#  for all possible unit vectors $v \in \mathbb{R}^D$.
# 
#  @see Cramér, H., & Wold, H. (1936). 
#       "Some Theorems on Distribution Functions". 
#       Journal of the London Mathematical Society, 
#        s1-11(4), 290–294.Read on Wiley Online Library
#  @see  https://doi.org/10.1112/jlms/s1-11.4.290
#
#  Cramér–Wold Theorem on Wikipedia
#  @see https://en.wikipedia.org/wiki/Cram%C3%A9r%E2%80%93Wold_theorem
#  
#  @see Cuesta-Albertos, J. A., Escudero, L., & Matrán, C. (2007). 
#       "A-tests: Multivariate goodness-of-fit tests based on projections Test", 16(1), 21–42 
#  @see https://doi.org/10.1016/j.csda.2006.09.007
#
class RandomAxes(AGoFnp,Config) :
    """ Two sample Test based on the Cramer-Wold theorem
    
    Theorem Statement:
    
    A multivariate probability distribution is uniquely determined by 
    the set of all its one-dimensional linear projections. 
    In other words, two random vectors $X$ and $Y$ have the same joint 
    distribution if and only if their scalar projections 
    $v^T X$ and $v^T Y$ have the same distribution
    for all possible unit vectors
    
    - see Cramér, H., & Wold, H. (1936). 
        "Some Theorems on Distribution Functions". 
        Journal of the London Mathematical Society, 
         s1-11(4), 290–294.Read on Wiley Online Library
    - see  https://doi.org/10.1112/jlms/s1-11.4.290

    - Cramér–Wold Theorem on Wikipedia
    - see https://en.wikipedia.org/wiki/Cram%C3%A9r%E2%80%93Wold_theorem

    - see Cuesta-Albertos, J. A., Escudero, L., & Matrán, C. (2007). 
      "A-tests: Multivariate goodness-of-fit tests based on projections Test", 16(1), 21–42 
    - see https://doi.org/10.1016/j.csda.2006.09.007

    """
    def __init__ ( self                 , * ,
                   comparators          ,   
                   nToys        =  100  ,
                   nAxes        =   50  , 
                   silent       = False ,
                   progress     = True  ,
                   parallel     = True  , 
                   random_state = None  , **params ) :

        if not isinstance ( nToys   , int ) : raise TypeError  ( "Invalid type  for `nToys` : %s" % typename ( nToys   ) )
        if not 0 <= nToys                   : raise ValueError ( "Invalid value for `nToys` : %d" %            nToys     )
        if not isinstance ( nAxes   , int ) : raise TypeError  ( "Invalid type  for `nAxes` : %s" % typename ( nAxes   ) )
        if not 2 <= nAxes                   : raise ValueError ( "Invalid value for `nAxes` : %d" %            nAxes     )
        
        self.__nToys        = nToys
        self.__nAxes        = nAxes 
        self.__parallel     = True if parallel else False

        if self.__parallel and isinstance ( random_state , int ) :
            logger.warning ( "%s: Re-set random state to `None' for parallel proceessing!" % typename ( self ) )
            random_state = None

        self.__random_state = random_state
        
        # Lazy cache of unit projection axes of shape (nAxes, nDim)
        self.__axes         = None   
        self.__rng          = numpy.random.default_rng ( random_state )

        if not isinstance ( comparators , sequence_types ) : comparators = [ comparators ] 
        
        bad = tuple ( c for c in comparators if  not isinstance ( c , AGoFnp ) or not c.two_samples )
        if bad : raise TypeError ( "Bad comparators are provided: [%s]" % ', '.join ( typename ( b ) for b in bad ) )
        
        self.__comparators       = tuple ( c for c in comparators if not c in bad )
        self.__weights_supported = all ( c.weights_supported  for c in self.comparators )
        
        self.__t_counters = tuple ( EffCounter () for _ in range ( self.nComps ) )
                
        ##
        self.__progress  = True if progress  else False
        self.__counter   = EffCounter  () 
        self.__pvalue    = None 
        
        Config.__init__ ( self, 
                          silent            = silent                   , 
                          progress          = self.__progress          ,
                          parallel          = self.__parallel          ,
                          nAxes             = self.__nAxes             ,
                          nToys             = self.__nToys             ,
                          weights_supported = self.__weights_supported ,
                          two_samples       = True                     , 
                          comparators       = '[ %s ]' % ( ', '.join ( sorted ( str ( c.method ) for c in self.__comparators ) ) )  ,
                          symbol            = self.symbol              , 
                          method            = self.method              ,                           
                          random_state      = random_state             )  

        if not self.silent : pass
                    
    # =========================================================================
    ## Symbol/tag associated with this estimator
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_RA

    # =========================================================================
    ## Actual method implemented by the estimator
    @property
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_RA
            
    # =========================================================================
    ## Are weights supported by this GoF estimator?
    @property
    def weights_supported ( self ) :
        """`weghts_supported`: Are weights supported by this estimator?
        """
        return self.__weights_supported

    # =========================================================================
    ## Good for two-samples comparison?
    #  Can this estimator be used for comparison of two samples?
    @property
    def two_samples ( self ) :
        """`two_samples`: Can this estimator be used for comparison of two samples?
        """
        return True
    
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
        return  ( 1 , None ) 

    # =========================================================================
    ## number of toys/permutations to get the p-value
    @property
    def nToys  ( self ) : 
        """`nToys`: number of toys/permutations to get the p-value
        """
        return self.__nToys
    
    # =========================================================================
    ## parallel processig ?
    @property
    def parallel ( self ) : 
        """`parallel`: parallel processing?
        """
        return self.__parallel 
    
    # =========================================================================
    ## Number of random axes/projections to probe
    @property
    def nAxes  ( self ) : 
        """`nAxes`: number of random axes/projections to probe
        """
        return self.__nAxes
    
    # =========================================================================
    @property
    def nComps ( self ) :
        """`nComps` : number of comparators for projected datasets
        """
        return len ( self.__comparators )
    
    # =========================================================================
    ## random state for random-axes and permutations 
    @property
    def random_state ( self ) :
        """`random_state` : random state for random-axes and permuttions
        """
        return self.__random_state
    
    # =========================================================================
    ## set of random axes/projection to probe or None  
    @property
    def axes ( self ) :
        """`axes` : set of random axes/projection to probe or None  
        """
        return self.__axes 
    
    # =========================================================================
    ## 1D-comparators to compate projected datasets
    @property
    def comparators ( self ) :
        """`comparators` : 1D-comparators to compate projected datasets
        """
        return self.__comparators 
        
    # =========================================================================
    ## global counter for p-value
    @property
    def counter ( self ) : 
        """`counter`: global counter for p-value
        """
        return self.__counter
    
    # =========================================================================
    ## show progress-bar? 
    @property
    def progress ( self ) : 
        """`progress`: show progress-bar? 
        """
        return self.__progress 

    # =========================================================================
    ## counters of t-values for each comparator
    @property
    def t_counters ( self ) : 
        """`t_counters`: counters of t-values for each comparator
        """
        return self.__t_counters

    @property
    def importance_features ( self ) :
        """`importance_features` : fictive empty dictionary for importance features
        - importance features are *NOT* supported for this comparator
        """
        return {}

    # =========================================================================
    ## Decide whether dense projection matrices fit under the memory budget
    def use_dense_projections ( self   ,
                                n1     ,
                                n2     ,
                                n_axes ,
                                dtype  = numpy.float64 ) :
        """ Check if (N1 + N2) * nAxes projection data stays below MAX_PROJECTION_BYTES.
        """
        elem_size   = numpy.dtype ( dtype ).itemsize
        total_bytes = ( n1 + n2 ) * n_axes * elem_size
        return total_bytes < MAX_PROJECTION_BYTES

    # =========================================================================
    ## Internal helper to compute t-matrix directly from precomputed projections
    def t_matrix_from_proj ( self    ,
                             proj1   ,
                             proj2   , * ,
                             weight1 = None ,
                             weight2 = None ) :
        """ Compute t-matrix from already projected 1D arrays per axis.
        """
        n_axes   = self.nAxes
        n_comps  = self.nComps
        t_matrix = numpy.empty ( ( n_comps , n_axes ) , dtype = numpy.float64 )

        silent = True ## self.silent ## or not self.progress
        for i in progress_bar ( n_axes , description = '#Axes:' , silent = silent ) :  
            u = proj1 [ : , i ]
            v = proj2 [ : , i ]
            t_matrix  [ : , i ] = self.t_vector ( u , v , weight1 = weight1 , weight2 = weight2 )
            
        return t_matrix

    # =========================================================================
    ## Internal helper to compute t-matrix by projecting onto each axis on the fly
    def t_matrix_on_the_fly ( self    ,
                              data1   ,
                              data2   , * ,
                              weight1 = None ,
                              weight2 = None ) :
        """ Project samples onto each axis one by one to avoid storing full (N, nAxes) matrices.
        """
        n_axes   = self.nAxes
        n_comps  = self.nComps
        t_matrix = numpy.empty ( ( n_comps , n_axes ) , dtype = numpy.float64 )

        silent = True ## self.silent ## or not self.progress
        for i in progress_bar ( n_axes , description = '#Axes:' , silent = silent ) :
            
            axis = self.axes [ i ]
            # Compute 1D projections only for the current axis and release them right after
            u    = numpy.dot ( data1 , axis )
            v    = numpy.dot ( data2 , axis )
            t_matrix [ : , i ] = self.t_vector ( u , v , weight1 = weight1 , weight2 = weight2 )
            del u , v

        return t_matrix

    # =========================================================================
    ## Internal helper to compute t-matrix by projecting onto each axis on the fly
    def t_matrix_parallel ( self    ,
                            data1   ,
                            data2   , * ,
                            weight1 = None ,
                            weight2 = None ) :
        
        """ Project samples onto each axis one by one to avoid storing full (N, nAxes) matrices.
        """
        n_axes   = self.nAxes
        n_comps  = self.nComps
        t_matrix = numpy.empty ( ( n_comps , n_axes ) , dtype = numpy.float64 )
        
        from ostap.utils.basic       import numcpu
        from ostap.utils.memory      import memory_enough
        from ostap.parallel.parallel import WorkManager
          
        me       = math.floor ( memory_enough() ) + 1 
    
        arguments = [] 
        ## loop over all axes and dprepare argument list
        for i in range ( n_axes ) :
            axis = self.axes [ i ]
            # Compute 1D projections
            u    = numpy.dot ( data1 , axis )
            v    = numpy.dot ( data2 , axis )
            data_item = u , v , weight1 , weight2                                 
            arguments.append ( data_item )
            
        arguments = tuple ( arguments )
        njobs     = len ( arguments )
        if not self.silent : logger.info ( 'RandomAxes %s : #%d parallel subjobs to run' % ( S.p_value_expr , njobs ) )
                
        with GC() , WorkManager ( silent = self.silent ) as manager :
            
            ## submit parallel jobs
            description = '#Calc'
            index       = 0 
            for t_array in manager.execute ( self.t_vector_star ,
                                             arguments     ,    
                                             block_size    = min ( me , 2 * numcpu () ) , 
                                             progress      = self.progress    ,
                                             njobs         = njobs            ,
                                             description   = description      ) :
        
                t_matrix [ : , index ] = t_array 
                index += 1   
                      
            del arguments 
                                   
        return t_matrix

    # ========================================================================    
    ## Get t-vector: t-value response of for each comparator
    def t_vector ( self , u , v , weight1 = None , weight2 = None  ) :
        """ Get t-vector: t-value response for each comparator
        """
        return numpy.fromiter ( ( comp.tvalue ( data1     = u       ,
                                                data2     = v       ,
                                                weight1   = weight1 ,
                                                weight2   = weight2 ,
                                                normalize = False   ) for comp in self.comparators ) ,
                               dtype = numpy.float64 ,
                               count = self.nComps   )
        
    ## Get t-vector: t-value response of for each comparator
    def t_vector_star ( self , args ) : return self.t_vector ( *args )
       
    # =========================================================================
    ## Calculate the matrix (#comparators x #axes) of t-values
    #  @code
    #  gof       = ...
    #  ds1 , ds2 = ...
    #  t_matrix  = gof.tvalue ( ds1 , ds2 , normalize = True )
    #  @endcode
    def tvalue ( self       ,
                 data1      ,
                 data2      , *     ,
                 weight1    = None  ,
                 weight2    = None  , 
                 normalize  = True  ,
                 importance = False ) :
        """ Calculate the t-value
        >>> gof = ...
        >>> ds1 , ds2 = ...
        >>> t   = gof.tvalue ( ds1 , ds2 , normalize = True )
        """

        U.check_all ( data1   = data1    , 
                      data2   = data2    , 
                      weight1 = weight1  , 
                      weight2 = weight2  , 
                      where   = typename ( self ) )
        
        if not self.weights_supported : 
            if not U.weight_trivial ( weight1 ) : raise ValueError  ( "Weights are not supprted!")
            if not U.weight_trivial ( weight2 ) : raise ValueError  ( "Weights are not supprted!")
           
        n_dim  = U.num_features ( data1 )
        n_axes = self.nAxes     
        
        if self.axes is None or self.axes.shape != ( n_axes , n_dim ) :
            self.__axes = self.generate_axes ( n_dim , n_axes )
        
        ## normalize input data is requested 
        if normalize : 
            data1 , data2 = U.normalize_pooled  ( data1   = data1   ,
                                                  data2   = data2   ,
                                                  weight1 = weight1 ,
                                                  weight2 = weight2 )

        proj_dtype = numpy.result_type ( numpy.asarray ( data1 ).dtype ,
                                         numpy.asarray ( data2 ).dtype ,
                                         self.axes.dtype )
        
        
        ## make a try to calculate it in parallel 
        if self.parallel : 
            return self.t_matrix_parallel ( data1     = data1   ,
                                            data2     = data2   ,
                                            weight1   = weight1 ,
                                            weight2   = weight2 )


        # Use dense projection matrices only when they stay within the budget
        if self.use_dense_projections ( len ( data1 ) , len ( data2 ) , n_axes , proj_dtype ) :
            
            proj1 = numpy.dot ( data1 , self.axes.T )
            proj2 = numpy.dot ( data2 , self.axes.T )
            res   = self.t_matrix_from_proj ( proj1     = proj1   ,
                                              proj2     = proj2   ,
                                              weight1   = weight1 ,
                                              weight2   = weight2 )
            del proj1 , proj2
            
            return res

        # Fall back to axis-by-axis projection for large datasets / many axes
        return self.t_matrix_on_the_fly ( data1     = data1   ,
                                          data2     = data2   ,
                                          weight1   = weight1 ,
                                          weight2   = weight2 )

    
    __call__ = tvalue
    
    # =========================================================================
    ## Calculate the t (matrix) & p (scalar) values using permutation test
    #  @code
    #  gof = ...
    #  ds1 , ds2 = ...
    #  t , p = gof.pvalue ( ds1 , ds2 )
    #  @endcode
    def pvalue ( self     ,
                 data1    ,
                 data2    , *    ,
                 weight1  = None ,
                 weight2  = None ,
                 tvalue   = None ) :
        """ Calculate the t (matrix) & p (scalar) values using permutation test
        >>> gof = ...
        >>> ds1 , ds2 = ...
        >>> t , p = gof.pvalue ( ds1 , ds2 , normalize = True )
        """

        ## reset/re-create the counters 
        self.__counter.reset()  
        for c in self.__t_counters : c.reset()
        self.__pvalue    = None 
        
        if not self.weights_supported : 
            if not U.weight_trivial ( weight1 ) : raise ValueError  ( "Weights are not supported!")
            if not U.weight_trivial ( weight2 ) : raise ValueError  ( "Weights are not supported!")
            weight1 , weight2 = None , None

        nc = self.nComps
        na = self.nAxes 

        U.check_all ( data1   = data1    , 
                      data2   = data2    , 
                      weight1 = weight1  , 
                      weight2 = weight2  , 
                      where   = typename ( self ) )
        
        data1 , data2 = U.normalize_pooled  ( data1   = data1   ,
                                              data2   = data2   ,
                                              weight1 = weight1 ,
                                              weight2 = weight2 )

        if tvalue is None or tvalue.shape != ( nc , na ) :
            
            with timing ( "Random Axes/Cramer-Wold 1st observed %s" % S.t_value_expr, logger = logger if not self.silent else None ) : 
                tvalue = self.tvalue (  data1     = data1   ,  
                                        data2     = data2   , 
                                        weight1   = weight1 , 
                                        weight2   = weight2 , 
                                        normalize = False   )
        
        tv_max      = numpy.max ( tvalue , axis = 1 )
        
        proj_dtype  = numpy.result_type ( numpy.asarray ( data1 ).dtype ,
                                          numpy.asarray ( data2 ).dtype ,
                                          self.axes.dtype )

        dense_proj  = self.use_dense_projections ( len ( data1 ) , len ( data2 ) , na , proj_dtype )
        
        if dense_proj :
            # Precompute full projection matrices once when memory budget allows
            proj1 = numpy.dot ( data1 , self.axes.T )
            proj2 = numpy.dot ( data2 , self.axes.T )
            perm1 , perm2 = proj1 , proj2
        else :
            # Keep original feature matrices and project per axis inside each toy
            proj1 = None
            proj2 = None 
            perm1 , perm2 = data1 , data2
            
        description = U.symbol_PERMUTATION + ' ' + S.fixed_width ( self.symbol , 4 ) + ':'        
        permutator  = RA_PERMUTATOR ( estimator    = self               ,
                                      t_values     = tv_max             ,
                                      dense_proj   = dense_proj         ,
                                      data1        = perm1              ,
                                      data2        = perm2              ,
                                      weight1      = weight1            ,
                                      weight2      = weight2            ,
                                      random_state = self.random_state  ,
                                      description  = description        )
        
        ## run permutations!!! 
        p_counters, p_counter = permutator.run ( self.nToys ,
                                                 parallel   = self.parallel ,
                                                 silent     = self.silent   ,
                                                 progress   = self.progress )
        
        
        if dense_proj : del proj1 , proj2

        ## update counters 
        for p1, p2 in zip ( self.t_counters , p_counters ) : p1 += p2 
        self.__counter += p_counter
        
        pvalue        = self.__counter.eff 
        self.__pvalue = pvalue 

        return tvalue , pvalue 
    
    # ========================================================================
    ## generate <code>n_axes</code>  random axes of dimension  <code>n_dim</code>
    def generate_axes ( self , n_dim  , n_axes ) :
        """  Generate `n_axes` random axes on dimension `dim` each  
        """
        axes   = self.__rng.normal  ( loc = 0.0 , scale = 1.0 , size = ( n_axes , n_dim ) )
        norms  = numpy.linalg.norm ( axes , axis = 1 , keepdims = True )
        norms [ norms == 0.0 ] = 1.0
        axes  /= norms
        ## 
        return axes

    # ==========================================================================
    ## Get results in form of the row in the table
    #  @code
    #  gof = ...
    #  header , row = gof.the_row ( ... ) 
    #  @endcode `
    def the_row ( self             ,
                  tvalue    = None ,
                  pvalue    = None ,
                  ecdf      = None ,
                  counter   = None ,                  
                  precision = 4    ,
                  width     = 6    ) :
        
        pvalue = self.__pvalue if pvalue is None else pvalue 
        return super().the_row ( pvalue    = pvalue    , 
                                 precision = precision ,      
                                 width     = width     )
 
    # ==========================================================================
    ## Get results in form of the table 
    def report ( self             ,
                 pvalue    = None , 
                 precision = 4    ,
                 width     = 6    , 
                 title     = ''   ,
                 prefix    = ''   ,
                 style     = ''   ) :
        """ Get results in form of the table
        """

        rows = []
        header =  ( '' , 'Method' )
        for cmp , pv in zip ( self.comparators ,
                              self.t_counters  ) :
                    
            hdr , row = format_row ( pvalue    = pv.eff      ,
                                     precision = precision   ,
                                     width     = width       )
            
            row = ( cmp.symbol , cmp.method ) + row
            
            rows.append ( row )

        ## combination methods
        crows = [] 
        pvals = tuple ( p.eff for p in self.t_counters )
        for method in combine_methods :
            pval    = combine_pvalues ( pvals  , method )
            _ , row = format_row ( pvalue = pval , precision = precision , width = width )
            m       = U.method_name ( method.title () ) 
            row     = ( S.o_plus , m )  + row
            crows.append ( row ) 

        pvalue = pvalue if not pvalue is None else self.__pvalue 
        _ , row = format_row ( pvalue = pvalue ,  precision = precision , width = width ) 
        
        first = header + hdr 
        last  = ( self.symbol , self.method ) + row        
        rows  = [ first ] + \
            sorted ( rows  , key = lambda row : row [ 1 ] ) +  \
            sorted ( crows , key = lambda row : row [ 1 ] ) + [ last ]
        
        import ostap.logger.table as T
        rows  = T.remove_empty_columns ( rows )
        title = title if title else '%s Random Axes/%s #axes=%d #comps=%d' % ( self.symbol, self.method , self.nAxes, self.nComps ) 
        return T.table ( rows , title = title , prefix = prefix , alignment = 'llcccccccc' , style = style )


# =============================================================================
## @class RA_HELPER
#  Helper base class for calculator & permutator for RandomAxis  estamator
class RA_HELPER(object) :
    """ Helper base class for calculator and permutator for RandomAxis  estamator
    """
    def __init__ ( self                ,
                   estimator           ,
                   data1               ,
                   data2               ,
                   weight1      = None ,
                   weight2      = None ,
                   random_state = None , 
                   description  = ''   ) :
                
        if not isinstance ( estimator , RandomAxes ) :
            raise TypeError ( "Invaid type for `estimator': %s" % typename ( estimator ) )

        self.__random_axes  = estimator        
        self.__random_state = random_state 
        self.__description  = description  
            
    # =========================================================================
    ## Serialize the object for multiprocessing
    def __getstate__ ( self ) :
        """ Serialize state dictionary
        """
        state = {} 
        state [ 'random_axes'  ] = self.random_axes 
        
        state [ 'random_state' ] = self.__random_state   
        state [ 'description'  ] = self.__description
        ##
        return state
    
    ## De-serialize the object
    def __setstate__ ( self , state ) :
        """ Restore object state from dictionary
        """
        self.__random_axes  = state.pop ( 'random_axes'  )
       
        self.__random_state = state.pop ( 'random_state' )
        self.__description  = state.pop ( 'description'  ) 

   
    @property
    def random_state ( self ) :
        """`random_state` :  random seed fo toys/permuattinos/bootstrapping
        """
        return self.__random_state 
    
    @property
    def description ( self ) :
        """`description` : progress-bar description 
        """
        return self.__description
                               
    @property
    def random_axes ( self ) :
        """`random_axes` : Actual Two-Samples-Test estimator 
        """
        return self.__random_axes 

# =============================================================================
## @class RA_PERMUTATOR
#  Helper class - permutator for RandomAxis  estamator
class RA_PERMUTATOR(RA_HELPER) :
    """ Helper class - permutator for RandomAxis  estamator
    """
    def __init__ ( self                ,
                   estimator           ,
                   t_values            , 
                   dense_proj          , 
                   data1               ,
                   data2               ,
                   weight1      = None ,
                   weight2      = None ,
                   random_state = None ,
                   description  = ''   ) :
                
        self.__t_values     = t_values 
        self.__dense_proj   = True if dense_proj else False 
        
        self.__data1        = data1
        self.__data2        = data2
        self.__weight1      = weight1 
        self.__weight2      = weight2
               
        if not description : description = U.symbol_PERMUTATION + ' ' + S.fixed_width ( estimator.symbol , 4 ) + ':'
      
        super().__init__ ( estimator    = estimator     , 
                           random_state = random_state  , 
                           description  = description   ) 

    # =========================================================================
    ## Serialize the object for multiprocessing
    def __getstate__ ( self ) :
        """ Serialize state dictionary without redundant original ds2
        """
        state = super().__getstate__() 
        state [ 't_values'     ] = self.__t_values  
        state [ 'dense_proj'   ] = self.__dense_proj
        state [ 'data1'        ] = self.__data1 
        state [ 'data2'        ] = self.__data2
        state [ 'weight1'      ] = self.__weight1 
        state [ 'weight2'      ] = self.__weight2 
        ##
        return state
    
    ## De-serialize the object
    def __setstate__ ( self , state ) :
        """ Restore object state from dictionary
        """ 
        self.__t_values     = state.pop ( 't_values'     )
        self.__dense_proj   = state.pop ( 'dense_proj'   )
        self.__data1        = state.pop ( 'data1'        )
        self.__data2        = state.pop ( 'data2'        )
        self.__weight1      = state.pop ( 'weight1'      )
        self.__weight2      = state.pop ( 'weight2'      )
        ##
        return super().__setstate__ ( state )
        
    @property
    def dense_proj ( self ) :
        """`dense_proj` : use `dense-projections' branch 
        """
        return self.__dense_proj
                               
    @property
    def t_values ( self ) :
        """`t_values` : observed t-values 
        """
        return self.__t_values 
      
      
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
        random_state = seed_for_NUMPY ( self.random_state ) 

        ## get the estiamtor
        random_axes  = self.random_axes

        ## p-value: GLOBAL efficiency counter
        p_counter  = EffCounter ()
        
        ## p-value efficiency counters for each estimator
        p_counters = tuple ( EffCounter () for _ in range ( random_axes.nComps ) )
        
        ## make permutations with LoopGC over toy stream
        for ds1, ds2, w1 , w2 in LoopGC ( make_permutations ( N            ,
                                                              data1        = self.data1       , 
                                                              data2        = self.data2       ,       
                                                              weight1      = self.weight1     , 
                                                              weight2      = self.weight2     ,
                                                              progress     = progress         , 
                                                              random_state = random_state     ,
                                                              description  = self.description ) ) : 
            
            ## get new matrix of t-values 
            if self.dense_proj : tmatrix = random_axes.t_matrix_from_proj  ( proj1 = ds1 , proj2 = ds2 , weight1 = w1 , weight2 = w2 )
            else               : tmatrix = random_axes.t_matrix_on_the_fly ( data1 = ds1 , data2 = ds2 , weight1 = w1 , weight2 = w2 )
            
            ## max t-value 
            tm_max = numpy.max ( tmatrix , axis = 1 )
            
            exceeds = self.t_values <= tm_max

            ## update counters 
            for exc, counter in zip ( exceeds , p_counters ) : counter += exc

            ## update counters
            
            ## update counter: any ? all ? 
            ## p_counter += numpy.any ( exceeds )
            p_counter += numpy.all ( exceeds )
            
            ## clean up per-toy temporaries
            del tmatrix , tm_max , exceeds , ds1 , ds2

        return p_counters, p_counter
    
    # =========================================================================
    ## Execute toys/permutations/bootstrap 
    #  @code
    #  toys                  = ....
    #  p_counters, p_counter = toys.toys ( 1000 ) 
    #  @endcode     
    def run ( self , N , * , parallel = True , silent = False , progress  = True ) :
        """ Execute toys/permutations/bootstrap in parallel using ostap' WorkManager
        >>> toys                  = ....
        >>> p_counters, p_counter = toys.run ( 1000 ) 
        """        
        if parallel and isinstance ( self.random_state , int ) :
            logger.warning ( "%s: Re-set random-seed to `None' for parallel processing!" % typename ( self ) )
            self.__random_state = None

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

        if not silent : logger.info ( 'RandomAxes %s : #%d parallel subjobs to run' % ( S.p_value_expr , njobs ) )
            
        ## p-value efficiency counters for each estimator
        p_counters = tuple ( EffCounter () for _ in range ( self.random_axes.nComps ) )
        p_counter  =         EffCounter ()

        from ostap.parallel.parallel import WorkManager
        with WorkManager ( silent = silent ) as manager : 
            for pcs, pc in manager.execute ( self.run_toys ,
                                             the_list      ,
                                             block_size    = min ( me , 2 * numcpu () ) , 
                                             progress      = progress         ,
                                             njobs         = njobs            ,
                                             description   = self.description ) :

                ## accumulate results 
                for p1, p2 in zip  ( p_counters , pcs ) : p1 += p2 
                p_counter += pc 

        ## final results 
        return p_counters, p_counter  
    

        
# =============================================================================
if '__main__' == __name__ :

    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
##                                                                      The END
# =============================================================================
