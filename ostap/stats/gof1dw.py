#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/stats/gof1dw.py
#  Set of utulities for classical Two-Samples & Goodness-of-Fit tests 
#  for 1D-weighted case 
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
#  @date   2024-09-16
# =============================================================================
""" Set of utulities for classical Two-Samples & Goodness-of-Fit tests for 1D-weighted case 
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2024-09-16"
__all__     = (
    # =========================================================================
    'KolmogorovSmirnov'  , ## Kolmogorov-Smitnov GoF/Two-Samples estimator 
    'Kuiper'             , ## Kuiper             GoF/Two-Samples estimator 
    'AndersonDarling'    , ## Anderson-Darling   GoF/Two-Samples estimator 
    'CramerVonMises'     , ## Cramer-von Mises   GoF/Two-Samples estimator 
    'BerkJones'          , ## Berk-Jones         GoF/Two-Samples estimator     
    'Wasserstein1'       , ## Wasserstein-1      GoF/Two-Samples estimator 
    'Wasserstein2'       , ## Wasserstein-2      GoF/Two-Samples estimator
    'Rosenblatt'         , ## Rosenblatt         GoF/Two-Samples estimator
    'Watson'             , ## Watson-U2          GoF/Two-Samples estimator
    ##N Zhang's estimators, no-weights! 
    'ZA'                 , ## ZA                 GoF/Two-Samples estimator  (no weights!)
    'ZC'                 , ## ZC                 GoF/Two-Samples estimator  (no weights!) 
    'ZK'                 , ## ZK                 GoF/Two-Samples estimator  (no weigths!)
    ## Rank-based
    'MannWhitney'        , ## Mann-Whitney       GoF/Two-Samples estimator
    'AnsariBradley'      , ## Ansari-Bradley     GoF/Two-Samples estimator
    'SiegelTukey'        , ## Siegel-Tukey       GoF/Two-Samples estimator
    'Mood'               , ## Mood               GoF/Two-Samples estimator
    'VanDerWaerden'      , ## Van der Waerden    GoF/Two-Samples estimator 
    'BrunnerMunzel'      , ## Brunner-Munzel     GoF/Two-Samples estimator 
    'EppsSingleton'      , ## Epps-singleton     GoF/Two-Samples estimator 
    ## Rank-based, *NON* weighted
    'Savage'             , ## Savage             GoF/Two-Samples estimator
    ## Pair-combined Lepage-like estimators
    'Lepage1'            , ## Lepage-1           GoF/Two-Samples estimator
    'Lepage2'            , ## Lepage-2           GoF/Two-Samples estimator
    'Lepage3'            , ## Lepage-3           GoF/Two-Samples estimator
    'Lepage4'            , ## Lepage-4           GoF/Two-Samples estimator
    'Lepage5'            , ## Lepage-5           GoF/Two-Samples estimator
    'Lepage6'            , ## Lepage-6           GoF/Two-Samples estimator
    'Lepage7'            , ## Lepage-7           GoF/Two-Samples estimator      
    # =========================================================================
) # ===========================================================================
# =============================================================================
from   ostap.utils.core        import typename, classprop 
from   ostap.stats.gof_np      import GoFnp
import ostap.stats.twosamples  as     TS  
import ostap.stats.utils       as     U 
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.gof1dw' )
# =============================================================================
logger.debug ( 'Two-sample & GoF 1D-weighted tests' )
# =============================================================================\
## @class ClassicalGoF 
#  Implementation of helper base class that converts
#  the classical (weighted-1D) Two-Sample tests into
#  Ostap GoF/Two-Sample infrastructure  
#  - p-value is obtained via permutation/bootstrapping technique  
#  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
class ClassicalGoF (GoFnp) :
    """ Helper base class that converts
    the classical (weighted-1D) Two-Sample tests into
    Ostap GoF/Two-Sample infrastructure
    
    - p-value is obtained via permutation/bootstrapping technique    
    """
    def __init__ ( self                  ,
                   estimator             ,
                   nToys     = 1000 , **kwargs ) :

        if not callable ( estimator ) :
            raise TypeError ( "Invalid `estimator' type %s" % typename ( estimator ) )
        
        self.__estimator = estimator        
        kwargs [ 'normalize' ] = False
        
        GoFnp.__init__ ( self , nToys  = nToys  , **kwargs )
    
    @property
    def estimator ( self ) :
        """`estimator` : actual classic t-value estimator
        """
        return self.__estimator
    
    # ==================================================================================
    @property
    def config ( self ) :
        """`config` : get all configuration parameters"""
        conf = {} 
        conf.update ( super().config  )
        conf [ 'estimator' ] = self.estimator
        return conf
            
    # =========================================================================
    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weights_supported`: Are weights supported by this estimator?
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
        return ( 1 , 1 )
        
    # =========================================================================
    ## Good for two-samples comparison?
    #  Can this estimator be used for Two Samples comparison ?
    @property 
    def two_samples ( self ) :
        """`two_samples`: Can this estimator be used for Two Samples comparison ?
        """
        return True 
       
    # =========================================================================
    ## Calculate t-value for Goodness-of-Fit
    #  @code
    #  data1   = ...
    #  data2   = ...
    #  weight1 = ...
    #  weight2 = ...
    #  tvalue  = gof.tvalue ( data1 , data2 , weight1 , weight2 )
    #  @endcode
    def tvalue ( self      ,
                 data1     ,
                 data2     ,
                 weight1   = None  ,
                 weight2   = None  ,
                 normalize = False ) :
        """ Calculate t-value for Goodness-of-Fit
        >>> data1   = ...
        >>> data2   = ...
        >>> weight1 = ...
        >>> weight2 = ...
        >>>> tvalue  = gof.tvalue ( data1 , data2 , weight1 , weight2 )
        """

        if not self.weights_supported :
            if not U.weight_trivial ( weight1 ) : raise TypeError ( "Weightes are not suppotted!")
            if not U.weight_trivial ( weight2 ) : raise TypeError ( "Weightes are not suppotted!")

        ## check overall consistency 
        U.check_all ( data1   = data1   ,
                      data2   = data2   ,
                      weight1 = weight1 ,
                      weight2 = weight2 , where = typename ( self ) )
        
        dimension  = U.num_features ( data1 )
        dmin, dmax = self.dimensionality
        if dimension < dmin or ( dmax and dmax < dimension ) :
            raise ValueError ( "Invalid dimension %d for the problem!" % dimension ) 
        
        return self.estimator ( data1   = data1   ,
                                data2   = data2   ,
                                weight1 = weight1 ,
                                weight2 = weight2 )
                       
# =============================================================================
## @class KolmogorovSmirnov
#  Two (weighted) sample test using Kolmogorov-Smirnov statistics
class KolmogorovSmirnov(ClassicalGoF) :
    """ T(weighted 1D) Two-Sample test using Kolmogorov-Smirnov' statistics """
    def __init__ ( self , **kwargs ) :
        """ (weighted 1D) Two-Sample test using Kolmogorov-Smirnov statistics
        """
        super().__init__ ( estimator = TS.kolmogorov_smirnov , **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_KS
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_KS 

# =============================================================================
## @class Kuiper
#  Two (weighted) sample test using Kuiperstatistics
class Kuiper(ClassicalGoF) :
    """ Two (weighted) sample test using Kuiper' statistics """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Kuiper' statistics
        """
        super().__init__ ( estimator = TS.kuiper , **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_K
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_K 

# =============================================================================
## @class CramerVonMises
#  Two (weighted) sample test using Kuiper' statistics
class CramerVonMises(ClassicalGoF) :
    """ Two (weighted) sample test using Cramer-von Mises statistics """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Cramer-von Mises' statistics
        """
        super().__init__ ( estimator = TS.cramer_von_mises , **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_CVM
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_CVM 
        
# =============================================================================
## @class AndersonDarling
#  Two (weighted) sample test using Anderson-Darling' statistics
class AndersonDarling(ClassicalGoF) :
    """ Two (weighted) sample test using Anderson-Darling statistics """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Anderson-Darling' statistics
        """
        super().__init__ ( estimator = TS.anderson_darling, **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_AD 
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_AD  

# =============================================================================
## @class BerkJones
#  Two (weighted) sample test using Berk-Jones' statistics
class BerkJones(ClassicalGoF) :
    """ Two (weighted) sample test using Berk-Jones statistics """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Berk-Jones statistics
        """
        super().__init__ ( estimator = TS.berk_jones, **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_BJ
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_BJ  
        
# =============================================================================
## @class ZA
#  Two sample test using Zhang' ZA statistics
class ZA(ClassicalGoF) :
    """ Two sample test using Zhang' ZA statistics """
    def __init__ ( self , **kwargs ) :
        """ Two sample test using Zhang's ZA statistics
        """
        super().__init__ ( estimator = TS.ZA      , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ZA
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_ZA 
     
    # =========================================================================
    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weights_supported`: Are weights supported by this estimator?
        """
        return False 
     
# =============================================================================
## @class ZC
#  Two sample test using Zhang' ZC statistics
class ZC(ClassicalGoF) :
    """ Two sample test using Zhang' ZC statistics """
    def __init__ ( self , **kwargs ) :
        """ Two sample test using Zhang's ZC statistics
        """
        super ().__init__ ( estimator = TS.ZC      , **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ZC
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_ZC
    
    # =========================================================================
    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weights_supported`: Are weights supported by this estimator?
        """
        return False 
    
# =============================================================================
## @class ZK
#  Two sample test using Zhang' ZK statistics
class ZK(ClassicalGoF) :
    """ Two sample test using Zhang' ZK statistics """
    def __init__ ( self , **kwargs ) :
        """ Two sample test using Zhang's ZK statistics
        """
        super().__init__ ( estimator = TS.ZK , **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ZK
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_ZK
    
    # =========================================================================
    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weights_supported`: Are weights supported by this estimator?
        """
        return False 
    
# =============================================================================
## @class Wasserstein1 
#  Two (weighted) sample test using the fitrst Wasserstein distance 
class Wasserstein1(ClassicalGoF) :
    """ Two (weighted) sample test using the First Wasserstein distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using the First Wasserstein distance
        """
        super () .__init__ ( estimator = TS.wasserstein1 , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_W1
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_W1

# =============================================================================
## @class Wasserstein2
#  Two (weighted) sample test using the second Wasserstein distance 
class Wasserstein2(ClassicalGoF) :
    """ Two (weighted) sample test using the second Wasserstein distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using the second Wasserstein distance
        """
        super () .__init__ ( estimator = TS.wasserstein2 , **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_W2
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_W2

# =============================================================================
## @class Rosenblatt 
#  Two (weighted) sample test using the Rosenblatt 
class Rosenblatt(ClassicalGoF) :
    """ Two (weighted) sample test using Rosenblatt distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using the Rosenblatt distance
        """
        super () .__init__ ( estimator = TS.rosenblatt , **kwargs )

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_R
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_R

# =============================================================================
## @class Watson
#  Two (weighted) sample test using the Watson U2
class Watson(ClassicalGoF) :
    """ Two (weighted) sample test using Watson U2 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using the Watson U2 distance
        """
        super () .__init__ (  estimator = TS.watson_u2 , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_U2
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_U2

# =============================================================================
## @class MannWhitney 
#  Two (weighted) sample test using the Mann-Whitney
class MannWhitney(ClassicalGoF) :
    """ Two (weighted) sample test using Mann-Whitney distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using the Mann-Whitney distance
        """
        super () .__init__ (  estimator = TS.mann_whitney , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_MW
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_MW
    
# =============================================================================
## @class Savage
#  Two (*NON*-weighted) sample test using the Savage score 
class Savage(ClassicalGoF) :
    """ Two (*NON*-weighted) sample test using Savage distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Savage distance
        """
        super () .__init__ (  estimator = TS.savage , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_S
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_S
    
    # =========================================================================
    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weights_supported`: Are weights supported by this estimator?
        """
        return False 

# =============================================================================
## @class AnsariBradley
#  Two-Samples Test using the Savage score 
class AnsariBradley(ClassicalGoF) :
    """ Two-Samples Test using Ansari-Bradley distance """
    def __init__ ( self , **kwargs ) :
        """ Two-Samples Test using Ansari-Bradley distance
        """
        super () .__init__ (  estimator = TS.ansari_bradley  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_AB
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_AB
    
# =============================================================================
## @class SiegelTukey
#  Two-Samples Test using the Siegel-Tukey score 
class SiegelTukey(ClassicalGoF) :
    """ Two-Samples Test using Siegel-Tukey distance """
    def __init__ ( self , **kwargs ) :
        """ Two-Samples Test using Sigel-Tukey distance
        """
        super () .__init__ (  estimator = TS.siegel_tukey  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ST
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_ST
    
# =============================================================================
## @class Mood
#  Two-Samples Test using the Mood score 
class Mood(ClassicalGoF) :
    """ Two-Sample Test using Mood distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Mood distance
        """
        super () .__init__ (  estimator = TS.mood  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_MD
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_MD
    
# =============================================================================
## @class VanDerWaerden
#  Two-Samples test using the Van der Waerden score 
class VanDerWaerden(ClassicalGoF) :
    """ Two-Samples test using Van der Waerden distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Van der Waerden distance
        """
        super () .__init__ (  estimator = TS.van_der_waerden  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_VDW
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_VDW
    
# =============================================================================
## @class BrunnerMunzel
#  Two-Samples test using the Brunner-Munzel score 
class BrunnerMunzel(ClassicalGoF) :
    """ Two-Samples test using Brunner-Munzel distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Brunner-Munzel distance
        """
        super () .__init__ (  estimator = TS.brunner_munzel  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_BM
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_BM
    
# =============================================================================
## @class Epps-Singleton
#  Two-Samples test using the Epps-Singleton score 
class EppsSingleton(ClassicalGoF) :
    """ Two-Samples test using Epps-singleton distance """
    def __init__ ( self , * , frequencies = TS.epps_singleton_frequencies () , **kwargs ) :
        """ Two (weighted) sample test using Epps-Singleton distance
        """
        self.__frequencies = tuple ( sorted ( set ( frequencies ) ) )  
        super () .__init__ ( estimator   = TS.epps_singleton ,
                             frequencies = self.frequencies   , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_ES
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_ES
 
    @property
    def frequencies ( self  ) :
        return self.__frequencies
    
    # =========================================================================
    ## Calculate t-value for Goodness-of-Fit
    #  @code
    #  data1   = ...
    #  data2   = ...
    #  weight1 = ...
    #  weight2 = ...
    #  tvalue  = gof.tvalue ( data1 , data2 , weight1 , weight2 )
    #  @endcode
    def tvalue ( self      ,
                 data1     ,
                 data2     ,
                 weight1   = None  ,
                 weight2   = None  ,
                 normalize = False ) :
            """ Calculate t-value for Goodness-of-Fit
            >>> data1   = ...
            >>> data2   = ...
            >>> weight1 = ...
            >>> weight2 = ...
            >>>> tvalue  = gof.tvalue ( data1 , data2 , weight1 , weight2 )
            """
            return self.estimator ( data1       = data1            ,
                                    data2       = data2            ,
                                    weight1     = weight1          ,
                                    weight2     = weight2          , 
                                    frequencies = self.frequencies )
            
            
            
            
# =============================================================================
## @class Lepage1
#  Two-Samples test using the Lepage-1 score 
class Lepage1(ClassicalGoF) :
    """ Two-Samples test using Lepage-1 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Lepage-1 distance
        """
        super () .__init__ (  estimator = TS.lepage_1  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L1
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_L1
    
    
# =============================================================================
## @class Lepage2
#  Two-Samples test using the Lepage-2 score 
class Lepage2(ClassicalGoF) :
    """ Two-Samples test using Lepage-2 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Lepage-2 distance
        """
        super () .__init__ (  estimator = TS.lepage_2  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L2
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_L2
               
               
# =============================================================================
## @class Lepage3
#  Two-Samples test using the Lepage-3 score 
class Lepage3(ClassicalGoF) :
    """ Two-Samples test using Lepage-3 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Lepage-3 distance
        """
        super () .__init__ (  estimator = TS.lepage_3  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L3
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_L3
               
# =============================================================================
## @class Lepage4
#  Two-Samples test using the Lepage-4 score 
class Lepage4(ClassicalGoF) :
    """ Two-Samples test using Lepage-4 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Lepage-2 distance
        """
        super () .__init__ (  estimator = TS.lepage_4  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L4
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_L4
               
                          
# =============================================================================
## @class Lepage5
#  Two-Samples test using the Lepage-2 score 
class Lepage5(ClassicalGoF) :
    """ Two-Samples test using Lepage-2 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Lepage-5 distance
        """
        super () .__init__ (  estimator = TS.lepage_5  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L5
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_L5
                                               
# =============================================================================
## @class Lepage6
#  Two-Samples test using the Lepage-6 score 
class Lepage6(ClassicalGoF) :
    """ Two-Samples test using Lepage-6 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Lepage-6 distance
        """
        super () .__init__ (  estimator = TS.lepage_6  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L6
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_L6
               
# =============================================================================
## @class Lepage7
#  Two-Samples test using the Lepage-7 score 
class Lepage7(ClassicalGoF) :
    """ Two-Samples test using Lepage-7 distance """
    def __init__ ( self , **kwargs ) :
        """ Two (weighted) sample test using Lepage-7 distance
        """
        super () .__init__ (  estimator = TS.lepage_7  , **kwargs )
        
    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_L7
                
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_L7
                             
# =============================================================================
if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
##                                                                      The END 
# =============================================================================
