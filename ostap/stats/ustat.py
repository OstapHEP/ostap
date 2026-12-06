#!/usr/bin/env python
# -*- coding: utf-8 -*-
# ============================================================================
# @f  e ostap/stats/ustat.py
#
# Helper module to get ``U-statistics'' useful for ``Goodnes-Of-Fit'' tests
#
# This is a simple translation of the original C++ lines written by Greig Cowan into python
#
# Usage is fairly trivial:
#
#  @code
# 
#   >>> pdf  = ...               ## pdf
#   >>> data = ...               ## dataset
#   >>> pdf.fitTo ( data , ... ) ## fit it!
#
#   >>> import ostap.stats.ustat as uStat
#
#   >>> r,histo = uStat.uPlot ( pdf , data ) 
#   >>> print ( r )              ## print fit results
#   >>> histo.Draw()             ## plot the results  
#
#  @endcode
#
# It is a numpy-free version of `Distance-t0-Nearedt-Neighbor" method
# described in M.Williams' paper
# @see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
# @see https://doi.org/10.1088/1748-0221/5/09/P09004
# @see http://arxiv.org/abs/arXiv:1003.1768
# @author Vanya Belyaev Ivan.Belyaev@cern.ch
# @date 2011-09-21
#
# ============================================================================
""" `U-statistics' useful for `Goodness-Of-Fit' tests

This is a simple translation of the original C++ lines written by Greig Cowan into Python
It is a numpy-free version of `Distance-t0-Nearedt-Neighbor" method described in M/williamns' paper
- see M.Williams, `How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics'
- see https://doi.org/10.1088/1748-0221/5/09/P09004
- see http://arxiv.org/abs/arXiv:1003.1768

Usage is fairly trivial:

   >>> pdf  = ...               ## pdf
   >>> data = ...               ## dataset
   >>> pdf.fitTo( data , ... )  ## fit it!

   >>> import ostap.stats.ustat as uStat

   >>> r,histo = uStat.uPlot ( pdf , data ) 
   >>> print ( r  )             ## print fit results
   >>> histo.Draw()             ## plot the results     
"""
# ============================================================================
__author__  = "Vanya BELYAEV Ivan.Belyaev@cern.ch"
__date__    = "2010-09-21"
__version__ = "$Revision:$"
# ============================================================================
__all__     = (
    "uPlot" ,  ## make  plot of U-statistics 
    "uCalc" ,  ## calculate U-statistics
    "uToys" ,  ## calculate p-value using toys
    "USTAT" ,  ## the same but using  a common GoF interface 
    )
# ============================================================================
from   ostap.core.ostap_types   import integer_types, num_types, string_types   
from   ostap.core.core          import Ostap, hID
from   ostap.utils.cidict       import cidict, cidict_fun 
from   ostap.utils.config       import Config 
from   ostap.stats.counters     import EffCounter
from   ostap.stats.gof          import AGoF
from   ostap.stats.gof_utils    import  draw_ecdf   
from   ostap.utils.progress_bar import progress_bar
from   ostap.utils.memory       import memory_enough 
from   ostap.utils.core         import typename 
from   ostap.utils.basic        import numcpu, classprop
from   ostap.fitting.fithelpers import SETPARS 
import ostap.stats.utils        as     U 
import ostap.histos.histos
import ROOT, ctypes
# =============================================================================
# logging 
# =============================================================================
from   ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.ustat' )
# =============================================================================
## Algooruthms to test uniformity of u-values 
algorithms = { 'Kolmogorov-Smirnov' : Ostap.UStat.Uniformity.KolmogorovSmirnov  , 
               'Kuiper'             : Ostap.UStat.Uniformity.Kuiper             ,
               'Anderson-Darling'   : Ostap.UStat.Uniformity.AndersonDarling    , 
               'Cramer-von-Mises'   : Ostap.UStat.Uniformity.CramerVonMises     , 
               'Watson-U2'          : Ostap.UStat.Uniformity.WatsonU2           , 
               'Rosenblatt'         : Ostap.UStat.Uniformity.Rosenblatt         , 
               'ZA'                 : Ostap.UStat.Uniformity.ZA                 , 
               'ZC'                 : Ostap.UStat.Uniformity.ZC                 , 
               'ZK'                 : Ostap.UStat.Uniformity.ZK                 ,              
               'Berk-Jones'         : Ostap.UStat.Uniformity.BerkJones          ,
               'Moran-spacing'      : Ostap.UStat.Uniformity.MoranSpacing       ,
               'Maximum-spacing'    : Ostap.UStat.Uniformity.MaximumSpacing     ,
               'Greenwood'          : Ostap.UStat.Uniformity.Greenwood          ,
               'Logarithmic Tail'   : Ostap.UStat.Uniformity.LogarithmicTail    }
# =============================================================================
algo_names  = tuple  ( k for k in algorithms ) 
algorithms  = cidict ( algorithms , transform = cidict_fun )               
# =============================================================================
##  calculate U-statistics
#   @param pdf    (input) PDF
#   @param args   (input) arguments/variables
#   @param data   (input) dataset 
#   @param histo  (input) the histogram to be filled 
#   @author Vanya Belyaev Ivan.Belyaev@cern.ch
#   @see Analysis::UStat
#   @see Analysis::UStat::calculate
#   @date 2011-09-21
def uCalc ( pdf       ,
            data      , *           , 
            args      = None        , 
            histo     = None        ,
            silent    = False       , 
            algorithm = 'Greenwood' ) :
    """ Calculate U-statistics 
    """
    if isinstance ( algorithm , string_types ) :
        algo = algorithms.get ( algorithm , None )
        if algo is None : raise TypeError  ( "Invalid `algorithm` type: '%s'" % algo )
        algorithm = algo 
                    
    if not isinstance ( algorithm , integer_types ) :
        raise TypeError  ( "Invalid `algorithm` type: %s" % typename ( algorithm ) )
    
    if not Ostap.UStat.Uniformity.First <= algorithm <= Ostap.UStat.Uniformity.Last :
        raise ValueError ( "Invalid `algorithm` value: %s" % algorithm )

    if not isinstance ( pdf , ROOT.RooAbsPdf ) or not pdf :
        from   ostap.fitting.pdfbasic import APDF1 
        assert pdf and isinstance ( pdf , APDF1 ) , "Invalid type of `pdf'!"
        pdf = pdf.pdf
        
    if not args  : args  = pdf.getObservables ( data )  
    if not histo : histo = ROOT.nullptr

    ##
    tStat = ctypes.c_double ( -1 )
    if silent : 
        sc = Ostap.UStat.calculate ( pdf       ,
                                     data      ,
                                     tStat     ,
                                     histo     ,
                                     args      ,
                                     algorithm )
    else :
        from ostap.utils.progress_conf import progress_conf
        sc = Ostap.UStat.calculate ( progress_conf ( description = 'Entries:') ,
                                     pdf       ,
                                     data      ,
                                     tStat     ,
                                     histo     ,
                                     args      ,
                                     algorithm )
    
    if sc.isFailure() : logger.error ( "Error from Ostap::UStat::calculate %s" % sc )

    if not histo : histo = None 
    
    tStat = float ( tStat.value  ) 
    return tStat, histo  
    
# =============================================================================
##  make the plot of U-statistics
#
#   @code
#
#    >>> pdf  = ...               ## pdf
#    >>> data = ...               ## dataset
#    >>> pdf.fitTo( data , ... )  ## fit it!
#    >>> vars = ...               ## get variables
#    
#    >>> import ostap.stats.ustat as uStat
#    
#    >>> t , res , histo = uStat.uPlot ( pdf , data ) 
#    >>> print ( res )            ## print fit results
#    >>> histo.Draw()             ## plot the results
#
#   @endcode
#
#   @param pdf    (input) PDF
#   @param args   (input) arguments/variables 
#   @param data   (input) dataset 
#   @param bins   (input) number  of bins in histogram 
#   @param silent (input) keep the silence 
def uPlot ( pdf       ,
            data      , * , 
            histo     = None        ,
            args      = None        ,
            silent    = False       , 
            algorithm = 'Greenwood' ) :
    """ Make the plot of U-statistics 
    
    >>> pdf  = ...               ## pdf
    >>> data = ...               ## dataset
    >>> pdf.fitTo( data , ... )  ## fit it!
    
    >>> import ostap.stats.ustat as uStat
    
    >>> t, res , histo = uStat.uPlot ( pdf , data ) 
    >>> print ( res )            ## print fit results
    >>> histo.Draw()             ## plot the results  
    """

    if   isinstance ( histo , ROOT.TH1 )                    : pass
    elif isinstance ( histo , integer_types ) and 1 < histo :
        histo = ROOT.TH1F ( hID () ,'U-statistics', histo , -0.1 , 1.1 )
        histo.Sumw2 ()         
    elif not histo :   
        nEntries = float ( len ( data ) )
        bins     = 10 
        for nbins in ( 1000 , 500 ,
                       200  , 100 ,
                       50   , 40  ,
                       25   , 20  ,
                       16   , 10  ,
                       8    , 5   ) :
            if nEntries / float ( nbins ) < 100 : continue  
            bins = nbins
            break
        histo = ROOT.TH1F ( hID () ,'U-statistics', bins , -0.1 , 1.1 )
        histo.Sumw2()         
    else :
        raise TypeError ( "Invalid type of `histo' : %s" % typename ( histo )  )
    
    histo.SetMinimum ( 0 )
    tStat , hh = uCalc ( pdf       ,
                         data      ,
                         args      =  args     ,
                         histo     = histo     ,
                         silent    = silent    ,
                         algorithm = algorithm )    
    
    res  = histo.Fit         ( 'pol0' , 'SLQ0+' )
    func = histo.GetFunction ( 'pol0' )
    if func :
        func.SetLineWidth ( 3 )
        func.SetLineColor ( 2 )
        func.ResetBit     ( 1 << 9 )
        
    return float ( tStat ) , histo , res  

# ===========================================================================
## get p-value for GoF using toys
#  @code
#  pdf  = ...
#  data = ...
#  t_value , p_value , histo = uToys ( pdf , data , nToys = 1000 )
#  @endcode 
def uToys ( pdf       ,
            data      , * , 
            nToys     = 1000        ,
            histo     = None        , 
            args      = None        ,
            silent    = False       ,
            sample    = True        ,
            algorithm = 'Greenwood' ) :
    """ Get p-value for GoF using toys
    >>> pdf  = ...
    >>> data = ...
    >>> t_value , p_value , histo = uToys ( pdf , data , nToys = 1000 )
    """
    t_value, histo, _ = uPlot ( pdf       ,
                                data      ,
                                histo     = histo     ,
                                args      = args      ,
                                silent    = silent    ,
                                algorithm = algorithm )
    
    N       = len ( data )
    counter = EffCounter()
    
    for i in progress_bar ( nToys , silent = silent , description = 'Toys: ' ) :
        
        ds       = pdf.generate ( N , sample = sample )
        ti , _   = uCalc ( pdf , ds , silent = True , algorithm = algorithm )
        counter += bool ( t_value < ti  )
    
        if isinstance ( ds , ROOT.RooDataSet ) :
            ROOT.SetOwnership ( ds ,True ) 
            
        del ds
        
    p_value = 1 - counter.eff
    return t_value, p_value, histo 

# ===========================================================================
## @class USTAT
# Goodness-of-Fit estimator for Distance-to-Nearest-Neighbor GoF test
# It is a numpy-free version of `Distance-t0-Nearedt-Neighbor" method
# described in M.Williams' paper
# @see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
# @see https://doi.org/10.1088/1748-0221/5/09/P09004
# @see http://arxiv.org/abs/arXiv:1003.1768
# @see Ostap::
class USTAT(AGoF,Config) :
    """ Goodness-of-Fit estimator for Distance-to-Nearest-Neighbor GoF test
    It is a numpy-free version of `Distance-to-Nearest-Neighbor" method described in M.Williams' paper
    - see M.Williams, "How good are your fits? Unbinned multivariate goodness-of-fit tests in high energy physics"
    - see https://doi.org/10.1088/1748-0221/5/09/P09004
    - see http://arxiv.org/abs/arXiv:1003.1768
    - see `Ostap.UStat`
    """
    def __init__ ( self             , * , 
                   histo     = None  ,
                   nToys     = 1000  ,
                   sample    = False ,
                   parallel  = False , 
                   silent    = False ,
                   progress  = True  ,
                   algorithm = "Greenwood" ) :
        
        self.__sample   = True if sample else False 
        self.__histo    = None 
        self.__bins     = histo
        self.__nToys    = nToys 
        self.__parallel = True if parallel else False
        self.__progress = True if progress else False

        if self.__parallel :
            me   = memory_enough () 
            ncpu = numcpu        () 
            if me < ncpu : 
                logger.warning ( 'Available/Used memory ratio: %.1f [%d]; switch-off parallel processing' % ( me , ncpu ) )           
                self.__parallel = False

        self.__p_value    = None
        self.__t_value    = None
        self.__t_counter  = None
        self.__p_counter  = None    
        self.__t_ecdf     = None
        #
        self.__algorithm  = algorithm
        
        Config.__init__ ( self , silent = silent or progress ) 

        
    ## Are weights supported by this GoF estimator?
    @property 
    def weights_supported ( self ) :
        """`weghts_supported`: Are weights supported by this estimator?
        """
        return False 
    
    ## show progress-bar?
    @property 
    def progress ( self ) :
        """`progress` : show progress bar?
        """
        return self.__progress 

    # =========================================================================
    ## Symbol/tag associated with this estimator 
    @classprop
    def symbol ( self ) :
        """`symbol`: Symbol/tag associated with this estimator
        """
        return U.symbol_USTAT 
    
    # =========================================================================
    ## Actual method implemented by the estimator 
    @property 
    def method ( self ) :
        """`method`: Actual method implemented by the estimator
        """
        return U.method_name ( U.method_USTAT + '/' + self.algorithm )
    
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
        conf [ 'nToys'             ] = self.__nToys   
        conf [ 'sample'            ] = self.__sample  
        conf [ 'parallel'          ] = self.__parallel
        conf [ 'sample'            ] = self.__sample  
        conf [ 'histo'             ] = self.__histo
        conf [ 'progress'          ] = self.__progress 
        conf [ 'algorithm'         ] = self.__algorithm
        conf [ 'weights_supported' ] = self.weights_supported
        conf [ 'symbol'            ] = self.symbol 
        conf [ 'method'            ] = self.method 
        return conf

    # =========================================================================
    ## Calculate T-value for Goodness-of-Git 
    #  @code
    #  ustat   = ...
    #  pdf     = ...  
    #  data    = ... 
    #  tvalue  = ustat ( pdf , data ) 
    #  @endcode
    def __call__ ( self , pdf , data ) :
        """ Calculate T-value for Goodness-of-Fit
        >>> ustat  = ...
        >>> pdf    = ... 
        >>> data   = ... 
        >>> tvalue = ustat ( pdf , data ) 
        """
        return self.tvalue ( pdf , data )

    # =========================================================================
    ## Calculate T-value for Goodness-of-Fit 
    #  @code
    #  ustat   = ...
    #  pdf     = ...  
    #  data    = ... 
    #  tvalue  = ustat ( pdf , data ) 
    #  @endcode
    def tvalue   ( self , pdf , data ) :
        """ Calculate T-value for Goodness-of-Fit
        >>> ustat  = ...
        >>> pdf    = ... 
        >>> data   = ... 
        >>> tvalue = ustat ( pdf , data ) 
        """
        assert not data.isWeighted() or self.weights_supported , \
            "Data is weighted but weights are not supported %s" % ( typename ( self ) )

        with SETPARS ( pdf , dataset = data ) : 
            ## get t-value 
            t_value , histo , _ = uPlot ( pdf       ,
                                          data      , 
                                          histo     = self.__bins , 
                                          silent    = self.silent or self.progress ,
                                          algorithm = self.algorithm ) 
            
        if histo and not self.__histo :
            self.__histo = histo.clone()
        
        return t_value
    
    # =========================================================================
    ## Calculate the t & p-values
    #  @code
    #  ustat = ...
    #  pdf   = ...
    #  data  = ... 
    #  t , p = ustat.pvalue ( pdf , data )
    #  @endcode 
    def pvalue ( self , pdf , data  , * , tvalue = None ) : 
        """ Calculate the t & p-values
        >>> ustat  = ...
        >>> pdf   = ... 
        >>> data  = ... 
        >>> t , p = ustat.pvalue ( pdf , data ) 
        """
        assert not data.isWeighted() or self.weights_supported , \
            "Data is weighted but weights are not supported %s" % ( typename ( self ) )

        old_silent = self.silent
        if self.progress : self.silent = True 

        with SETPARS ( pdf , dataset = data ) :
            
            ## get t-value         
            estimator = self 
            t_value   = estimator ( pdf , data ) if tvalue is None else tvalue 
            
            ## prepare toys
            from ostap.stats.pvalue import TOYS 
            toys = TOYS ( self                   ,
                          t_value = t_value      ,
                          pdf     = pdf          ,
                          N_data  = len ( data ) ,
                          sample  = self.sample  )
            
            result = toys.run ( self.nToys , parallel = self.parallel , progress = self.progress )            
                        
        self.silent = old_silent 
       
        ## get ECDF from toys
        self.__t_ecdf    = result.t_ecdf
        self.__t_value   = result.t_value 
        self.__p_value   = result.p_value 
        self.__t_counter = result.t_counter
        self.__p_counter = result.p_counter
        
        return result.t_value, result.p_value 

    @property
    def histo ( self )  :
        """`histo` : get histogram with U-values distribution"""
        return self.__histo

    @property
    def nToys ( self )  :
        """`nToys` : number of toys for p-value evaluation"""
        return self.__nToys
    
    @property
    def sample ( self ) :
        """`sample` : sample number of events for toys?"""
        return self.__sample

    @property
    def parallel ( self ) :
        """`parallel` : parallel processing where/when/if possible?"""
        return self.__parallel

    @property
    def algorithm( self )  :
        """`algorithm` : algorithm to test uniformity of u-values"""
        return self.__algorithm

    @property
    def t_ecdf ( self ) :
        """`t_ecdf` : empirical cumulative distribution function (from toys)
        """
        return self.__t_ecdf
    
    # =========================================================================
    ## Draw the empirical CDF from permutations or toys  
    def draw  ( self , tvalue = None , option = '' , *options , **kwargs ) :
        """ Draw empirical CDF from permutations or toys 
        """
        ## 
        ecdf = self.t_ecdf 
        if not ecdf : return ecdf 
        ## 
        has_tvalue = not tvalue is None and isinstance ( tvalue , num_types )
        ## 
        if not has_tvalue : return draw_ecdf ( ecdf , tvalue = None , option = option , *options , **kwargs )
        ## 
        result, vline, hline = draw_ecdf ( ecdf , tvalue = tvalue , option = option , *options , **kwargs )
        ## 
        self._vline = vline 
        self._hline = hline 
        ##
        return result, vline, hline  

    # =========================================================================
    ## Get results in a form of the table 
    def report ( self   ,
                 title  = ''   ,
                 prefix = ''   ,
                 style  = None ) :
        """ Get results in a form of the table 
        """
        return super().report ( tvalue   = self.__t_value   ,
                                pvalue   = self.__p_value   ,
                                tcounter = self.__t_counter ,
                                pcounter = self.__p_counter ,                                
                                tecdf    = self.__t_ecdf    , 
                                title    = title            ,
                                prefix   = prefix           ,
                                style    = style            ) 
    
# ===========================================================================

if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# ===========================================================================
##                                                                    The END 
# ===========================================================================
