#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file data_compare.py 
#  Function to compare datasets
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2026-07-05  
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2026-07-05"
__all__     = (
    ## 
    'numpy_compare'         , ## Compare two (numpy) arrays using Two-Samples comparators 
    'data_compare'          , ## Compare two datasets using Two-Samples comparators 
    'ecdf_compare'          , ## Cisual (&chi2) comparison of two (W)ECDFs 
    'compare_variable'      , ## detailed comparision of two variables
    'compare_projections'   , ## Use Random Axed/Cramer-Wold Two-Sample Test to compare datasets 
    ## 
    'ComparisonResult'      , ## helper class to report the comparison resuts 
    'HistoComparisonResult' , ## helper class to report the histogram comparison resuts 
)
# =============================================================================
from   ostap.core.ostap_types import sequence_types, sized_types, dictlike_types, integer_types   
from   ostap.utils.core       import typename 
from   ostap.math.math_base   import FIRST_ENTRY , LAST_ENTRY, axis_range 
from   ostap.stats.utils      import ( TwoDataSets             ,
                                       structured2unstructured ,  
                                       ComparisonResult        ,
                                       HistoComparisonResult   ,                                       
                                       prepare_data            , 
                                       weight_trivial          ,
                                       check_all               , 
                                       full_header             , 
                                       format_pvalue           , 
                                       format_nsigma           )

from   ostap.stats.gof_utils  import clip_pvalue 
from   ostap.stats.gof        import AGoFnp
from   ostap.stats.counters   import ECDF, WECDF
from   ostap.math.math_ve     import chi2_prob, significance
from   ostap.logger.symbols   import chi2ndf  as chi2ndf_symbol  
import ostap.logger.table     as     T 
import ostap.histos.histos 
import ostap.histos.graphs 
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger
logger = getLogger ( 'ostap.stats.data_compare' )
# =============================================================================##
## ECDF types 
ecdf_types = ECDF , WECDF
# =============================================================================
## Compare two datasets:
#  Each dataset is converted to numpy and then `numpy_compare` is invoked 
#  @see numpy_compare 
#  @code
#  data1       = ...
#  data2       = ...
#  comparatorsа = ... 
#  results , table = data_compare ( comparators , nd1 , nd2 , 'X,y,z' , 'pt>1' , importance = True )
#  @endcode 
def data_compare ( comparators  ,  
                   data         ,
                   data2        ,
                   expressions  ,                   ## variables in data1 
                   cuts         = ''          , * , ## cuts for data1
                   expressions2 = None        ,
                   cuts2        = ''          ,                            
                   first        = FIRST_ENTRY ,
                   last         =  LAST_ENTRY ,                                                                      
                   first2       = FIRST_ENTRY ,
                   last2        =  LAST_ENTRY ,                                                                      
                   cut_range    = ''          ,
                   cut_range2   = None        , 
                   prescale     = None        , 
                   prescale2    = None        , 
                   use_frame    = False       , 
                   use_frame2   = None        , 
                   parallel     = False       , 
                   parallel2    = None        , 
                   progress     = False       ,
                   progress2    = None        ,
                   importance   = False       ,
                   ## 
                   title        = ''          , 
                   silent       = False       ,
                   optimized    = False       , **config  ) :
    
    """ Compare two datasets:
    Each dataset is converted to numpy and then `numpy_compare` is invoked 
    - see numpy_compare 
    >>> data1      = ...
    >>> data2      = ...
    >>> comparator = ... 
    >>> results , table = data_compare( comparator , data1 , data2 , 'X,y,z' , 'pt>1' )
    """

    if     isinstance ( comparators , AGoFnp ) : comparators = comparators ,
    if not isinstance ( comparators , sequence_types ) :
        raise TypeError ( "Invalid `comparators' type: %s" % typename ( comparators ) )    
    if not comparators or any ( not isinstance ( cmp  , AGoFnp ) or not cmp.two_samples for cmp in comparators  ) :
            raise TypeError ( "Invalid `comparators' type: [%s]" %  ( ', '.join ( typename ( c ) for c in comparators ) ) ) 

    ## convert data into numpy arrays 
    datasets = prepare_data ( data        = data          ,
                              data2       = data2         ,
                              ## 
                              expressions  = expressions  ,
                              cuts         = cuts         , 
                              first        = first        ,
                              last         = last         ,
                              cut_range    = cut_range    ,
                              prescale     = prescale     ,
                              use_frame    = use_frame    ,
                              parallel     = parallel     ,
                              progress     = progress     ,
                              ## 
                              expressions2 = expressions2 ,
                              cuts2        = cuts2        , 
                              first2       = first2       ,
                              last2        = last2        ,
                              cut_range2   = cut_range2   ,
                              prescale2    = prescale2    ,
                              use_frame2   = use_frame2   ,
                              parallel2    = parallel2    ,
                              progress2    = progress     )
    
    ## use comparators to compare numpy datasets  
    results = numpy_compare ( comparators                   ,
                              data1      = datasets.data1   ,
                              data2      = datasets.data2   , 
                              weight1    = datasets.weight1 ,
                              weight2    = datasets.weight2 ,
                              importance = importance       ,
                              silent     = silent           ,
                              optimized  = optimized        )

    if datasets.data1.dtype.names : 
        varnames = tuple ( datasets.data1.dtype.names ) 
    else :        
        from   ostap.trees.cuts     import vars_and_cuts
        varnames , _ , _  = vars_and_cuts ( expressions  , cuts  ) 
        varnames = tuple ( varnames )
        
    # =====================================================================================
    for r in results: # ===================================================================
        # =================================================================================
        if importance and r.importance and isinstance ( r.importance , dictlike_types ) :            
            importance     = r.importance
            new_importance = {}
            for key, value in importance.items () :
                ## add it into new dictionary: 
                new_importance [ key ] = float ( value )
                if key.startswith ( 'f' ) :
                    # =====================================================================
                    try : # ===============================================================
                        # =================================================================
                        index = int ( key [ 1: ] )
                        if 0 <= index < len ( varnames ) :
                            name = varnames [ index ]
                            ## add proper name into dictionary 
                            new_importance [ name ] = float ( value )
                            ## remove old name 
                            del new_importance [ key ]
                        # =================================================================
                    except : # ============================================================
                        # =================================================================
                        pass
            ## replace 
            r.importance.clear()
            r.importance.update ( new_importance )

    return results 

# =============================================================================
## Compare two numpy datasets 
#  @code
#  data1 = ...
#  data2 = ...
#  comparator = ...
#  results    = numpy_compare ( comparators , data1 , data2 , importance = True ) 
#  @endcode 
def numpy_compare ( comparators ,
                    data1       ,
                    data2       , *     ,
                    weight1     = None  ,
                    weight2     = None  ,
                    importance  = False ,
                    silent      = False ,
                    progress    = True  ,
                    optimized   = False ) : 
    """ Compare two numpy arrays
    >>> data1      = ...
    >>> data2      = ...
    >>> comparator = ...
    >>> results    = numpy_compare ( comparators , data1 , data2 )
    """
    from ostap.stats.gofnp  import TwoSamplesTest1, TwoSamplesTest2    
    TSTEST = TwoSamplesTest2 if optimized else TwoSamplesTest1     
    tstest = TSTEST( comparators , silent = silent , progress = progress )
    results , combined = tstest.run ( data1   = data1   ,
                                      data2   = data2   ,
                                      weight1 = weight1 ,
                                      weight2 = weight2 )
    
    return results + combined
                              
# =============================================================================
## Visual & Chi2 comparison of (W)ECDFs
#  - create pooled sample  (with equal treatment of input ECDFs)
#  - find equidistant quantiles
#  - create two histograms according to quantiles of pooled sample
#  - project (W)ECDFs into histogram
#  - normalize them as "density" (optional)
#  - draw them superimposed (optional)
#  - decorate & return the histograms
#  - calculate chi2-probability and convert it to #sigmas 
#  @code
#  ecdf1  = ...
#  ecdf2  = ...
#  result = ecdf_compare ( ecdf1 , ecdf2 , N = 50 ) 
#  @encode
def ecdf_compare ( ecdf1   ,
                   ecdf2   , *    ,
                   N       = 40   ,
                   density = True ,
                   fill    = True , 
                   draw    = True ) :
    """ Visual compare (W)ECDFs
    - create pooled sample (with equal treatment of input ECDFs)
    - find equaidistant quantiles
    - create two histograms according to quantiles of pooled sample
    - project (W)ECDFs into histogram
    - normalize them as "density" (optional)
    - draw them superimposed      (optional)
    - decorate & return the histograms
    - calculate chi2-probability and convert it to #sigmas 

    >>> ecdf1  = ...
    >>> ecdf2  = ...
    >>> result = ecdf_compare ( ecdf1 , ecdf2 , N = 50 ) 
    """
    if not isinstance ( ecdf1 , ecdf_types ) : raise TypeError  ( "Invalid `ecdf1` type: %s" % typename ( ecdf1 ) )
    if not isinstance ( ecdf2 , ecdf_types ) : raise TypeError  ( "Invalid `ecdf2` type: %s" % typename ( ecdf2 ) )
    if not ecdf1 . ok ()                     : raise ValueError ( "Invalid `ecdf1`!" )
    if not ecdf2 . ok ()                     : raise ValueError ( "Invalid `ecdf2`!" )
    if not isinstance ( N , integer_types  ) : raise TypeError  ( "Invalid `N' type: %s"     % typename ( N     ) )
    if not 2 <= N                            : raise ValueError ( "Invalid `N'!"     )
    
    N = int ( N )
    
    pooled = WECDF ( False )
    sumw1  = ecdf1.sumw ()
    sumw2  = ecdf2.sumw ()
    
    pooled.add ( ecdf1 )
    pooled.add ( ecdf2 , sumw1 / sumw2 ) ## normalize to the same sum 
    
    quantiles = pooled.quantiles_[N-1] ()
    
    import ostap.histos.axes      as     AXES
    axis      = AXES.axis_from_edges ( quantiles )
    
    total     = pooled.high_edge() - pooled.low_edge () 
    if total :
        ## avoid too wide bins 
        if 4 <= N : axis = axis.split_while ( total /  min ( N , 4 ) )
        ## avoid too narrow bins 
        axis             = axis.merge_while ( total / ( N * 10 ) )
        
    h1        = AXES.h1_axis ( axis , title = 'First dataset'  )
    h2        = AXES.h1_axis ( axis , title = 'Second dataset' )

    ecdf1.project ( h1 )
    ecdf2.project ( h2 )

    if density :
        
        h1 = h1.density ( silent = True )
        h2 = h2.density ( silent = True )
        
    if not fill :
        
        h1.red  () 
        h2.blue ()
         
    else :
         
        h1.red  ( fill = True , opacity = 0.20 ) 
        h2.blue ( fill = True , opacity = 0.30 ) 
        
    if draw :

        min1 , max1 = h1.minmax ( errors = True )
        min2 , max2 = h2.minmax ( errors = True ) 
        minv , maxv = axis_range ( min ( min1, min2 ) , max ( max1, max2 ) , delta = 0.1 )
        
        for h in ( h1, h2 ) : 
            h.SetMinimum ( minv )
            h.SetMaximum ( maxv )
        
        h1.draw () 
        h2.draw ('same')
            
        if fill :
            
            h1.draw ( 'same hist' )
            h2.draw ( 'same hist' )


    chi2 = 0
    n    = 0 
    for i , _  , y1 in h1.items ()  :
        y2 = h2 [ i ]
        cov = y1.cov2() + y2.cov2()
        if 0 < cov :
            dy    = y1.value () - y2.value ()
            chi2 += dy * dy / cov
            n    += 1
            
    ## # of degrees of freedom 
    nDoF = ( n - 1 ) if density else n
    
    if 0 <= chi2 and 1 <= nDoF :        
        pvalue = chi2_prob    ( chi2   , nDoF )
        nsigma = significance ( pvalue )
    else :
        pvalue , nsigma = float ( 'NaN' ) , float ( 'NaN' )
    
    return HistoComparisonResult ( histo1  = h1      ,
                                   histo2  = h2      ,
                                   chi2    = chi2    ,
                                   nDoF    = nDoF    ,   
                                   pvalue  = pvalue  , 
                                   nsigma  = nsigma  ) 

# ============================================================================
## Compare two variables from (presumably two) sources
#  @param what        (INPUT) the first variable name/expression
#  @param data        (INPUT) the first source:  TTree, TChain, RooDataSet,...
#  @param cuts        (INPUT) selection criteria 
#  @param cut_range   (INPUT) cut-range (for RooDataSet)
#  @param first       (INPUT) the first event in data to process 
#  @param last        (INPUT) the last  event in data to process 
#  @param var2        (INPUT) the second variable name/expression
#  @param data2       (INPUT) the second source:  TTree, TChain, RooDataSet,...
#  @param cuts2       (INPUT) selection criteria 
#  @param cut_range2  (INPUT) cut-range (for RooDataSet)
#  @param first2      (INPUT) the first event in data2 to process 
#  @param last2       (INPUT) the last  event in data2 to process 
#  @param N           (INPUT) number of bins in the histogram
#  @param draw        (INPUT) draw the comarion results ?
#  @param fill        (INPUT) fill the histogram area ?
#  @param density     (INPUT) convert historrams into density representaton?
#  @param comparators (INPUT) the list of Two-Sample/GoF estimators
#  @param progress    (INPUT) show the progress bar(s) ?
#  @param parallel    (INPUT) use parallelization if/when possible?
def compare_variable ( what        ,
                       data        , *           , 
                       cuts        = ''          , 
                       cut_range   = ''          ,
                       first       = FIRST_ENTRY ,
                       last        = LAST_ENTRY  ,
                       ## 
                       what2       = None        , 
                       data2       = None        ,
                       cuts2       = ''          ,
                       cut_range2  = ''          ,
                       first2      = FIRST_ENTRY ,
                       last2       = LAST_ENTRY  ,
                       ## 
                       comparators = ()          , ## COMPARATORS
                       ## (W)ECDF comparison 
                       N           = 30          , ## number of bins
                       draw        = True        , ## visualze results ?
                       fill        = True        ,
                       density     = True        ,
                       ##
                       optimized   = False       , 
                       ##
                       silent      = False       ,
                       title       = ''          ,
                       progress    = False       ,
                       parallel    = False       ) :

    
    from   ostap.trees.cuts     import vars_and_cuts
    varlst , cuts  , _  = vars_and_cuts ( what , cuts )
    if 1 != len ( varlst ) : raise ValueError  ( "Invalid `what`: %s" % what )
    what = varlst [ 0 ]
    
    if not what2 and \
       data2      is None and \
       cuts2      is None and \
       cut_range2 is None and \
       first2 == first    and \
       last2  == last        :  logger.error ( "Nothing to compare!" )

    if not what2          : what2      = what 
    if data2      is None : data2      = data  
    if cuts2      is None : cuts2      = cuts 
    if cut_range2 is None : cut_range2 = cut_range
                    
    varlst , cuts2 , _  = vars_and_cuts ( what2 , cuts2 )
    if 1 != len ( varlst ) : raise ValueError  ( "Invalid `what2`: %s" % what2 )
    what2 = varlst [ 0 ]

    from   ostap.stats.statvars import data_ECDF
          
    ecdf1 = data_ECDF      ( data       = data       ,
                             expression = what       ,
                             cuts       = cuts       ,
                             cut_range  = cut_range  , 
                             first      = first      ,
                             last       = last       ,
                             progress   = progress   ,
                             parallel   = parallel   ) 
    
    ecdf2 = data_ECDF      ( data       = data2      ,
                             expression = what2      ,
                             cuts       = cuts2      ,
                             cut_range  = cut_range2 , 
                             first      = first2     ,
                             last       = last2      ,
                             progress   = progress   ,
                             parallel   = parallel   )

    if hasattr ( data  , 'soft_copy' ) : data  = data .soft_copy() 
    if hasattr ( data2 , 'soft_copy' ) : data2 = data2.soft_copy() 

    ## (1) vizual comparison of distributions 
    histos = ecdf_compare ( ecdf1   = ecdf1   ,
                            ecdf2   = ecdf2   ,
                            N       = N       , 
                            density = density ,
                            fill    = fill    ,
                            draw    = draw    )
    
    ## unpack (W)ECDFs 
    raw_data1 , weight1 = ecdf1.raw_data ()
    raw_data2 , weight2 = ecdf2.raw_data ()
    
    ## run comparators
    with_weight  = not weight_trivial ( weight1 ) or not weight_trivial ( weight2 )
    
    if isinstance ( comparators , AGoFnp ) : comparators = ( comparators , )
    comparators  = tuple (  c for c in comparators if isinstance ( c , AGoFnp ) and c.two_samples )
    if with_weight : comparators =  tuple ( c for c in comparators if c.weights_supported )


    
    from ostap.stats.gofnp  import TwoSamplesTest1, TwoSamplesTest2    
    TSTEST  = TwoSamplesTest2 if optimized else TwoSamplesTest1     
    tstest  = TSTEST ( comparators , silent    = True    , progress = progress )
    results , combined = tstest.run ( data1   = data1   ,
                                      data2   = data2   ,
                                      weight1 = weight1 ,
                                      weight2 = weight2 )
    
    
    if not silent :
        
        header   = ( '' , 'Method' , ) + full_header 
        rows     = []
        ## chi2-row 
        chi2ndf  = '%.2f/%s'    % ( histos.chi2   , histos.nDoF)         
        pvalue   = format_pvalue  ( histos.pvalue )
        nsigma   = format_nsigma  ( histos.nsigma )
        
        chi2_row = chi2ndf_symbol , chi2ndf_symbol , chi2ndf  ,  '' , '' , '' , '' , '' , pvalue , nsigma

        rows.append ( chi2_row ) 
        
        if   what2 == what : title = title if title else "Two-Samples Test for %s variable"               %   what 
        else               : title = title if title else "Two-Samples Test for [ %s ] vs [ %s ] variable" % ( what , what2 ) 

               
        for r in ( results + combined ) :

            _ ,row = format_result ( r ) 
            row = ( r.symbol, r.method ) + row 
            rows.append ( row ) 
        
        rows   = [ header ] + [ rows ]        
        rows   = T.remove_empty_columns ( rows )
        table  = T.table ( rows , title = title , prefix = "# " , alignment = 'llcccccccccccc' )
        logger.info ( "%s:\n%s" % ( title , table ) )

    return histos , ( results + combined )

# =============================================================================
## Use Random Axes/Cramer-Wold Two-Sample Test to compare two datasets
## Compare two datasets:
#  Each dataset is converted to numpy and then `numpy_compare` is invoked 
#  @see numpy_compare 
#  @code
#  data1       = ...
#  data2       = ...
#  comparators = ... 
#  results , table = data_compare ( comparators , nd1 , nd2 , 'X,y,z' , 'pt>1' , importance = True )
#  @endcode 
def compare_projections ( comparator   ,  
                          data         ,
                          data2        ,
                          expressions  ,                   ## variables in data1 
                          cuts         = ''          , * , ## cuts for data1
                          expressions2 = None        ,
                          cuts2        = ''          ,                            
                          first        = FIRST_ENTRY ,
                          last         =  LAST_ENTRY ,                                                                      
                          first2       = FIRST_ENTRY ,
                          last2        =  LAST_ENTRY ,                                                                      
                          cut_range    = ''          ,
                          cut_range2   = None        , 
                          prescale     = None        , 
                          prescale2    = None        , 
                          use_frame    = False       , 
                          use_frame2   = None        , 
                          parallel     = False       , 
                          parallel2    = None        , 
                          progress     = False       ,
                          progress2    = None        ,
                          ## 
                          title        = ''          , 
                          silent       = False       , **config  ) :
    """ Compare two datasets:
    Each dataset is converted to numpy and then `numpy_compare` is invoked 
    - see numpy_compare 
    >>> data1      = ...
    >>> data2      = ...
    >>> comparator = ... 
    >>> results , table = data_compare( comparator , data1 , data2 , 'X,y,z' , 'pt>1' )
    """
    import ostap.stats.random_axes as RA
    if not isinstance ( comparator , RA.RandomAxes ) :
        raise TypeError ( "Invalid comparator type : %s" % typename ( comparator ) )
    
    ## convert data into numpy arrays 
    datasets = prepare_data ( data        = data          ,
                              data2       = data2         ,
                              ## 
                              expressions  = expressions  ,
                              cuts         = cuts         , 
                              first        = first        ,
                              last         = last         ,
                              cut_range    = cut_range    ,
                              prescale     = prescale     ,
                              use_frame    = use_frame    ,
                              parallel     = parallel     ,
                              progress     = progress     ,
                              ## 
                              expressions2 = expressions2 ,
                              cuts2        = cuts2        , 
                              first2       = first2       ,
                              last2        = last2        ,
                              cut_range2   = cut_range2   ,
                              prescale2    = prescale2    ,
                              use_frame2   = use_frame2   ,
                              parallel2    = parallel2    ,
                              progress2    = progress     )
    
    data1 = structured2unstructured ( datasets.data1 , copy = False ) 
    data2 = structured2unstructured ( datasets.data2 , copy = False ) 
    
    ## use comparator
    _ , pvalue = comparator.pvalue ( data1   = data1            ,
                                     data2   = data2            ,
                                     weight1 = datasets.weight1 ,
                                     weight2 = datasets.weight2 )
    
    if not silent :
        title = title if title else '%s Random Axes/%s ' % ( comparator.symbol, comparator.method ) 
        logger.info ( '%s:\n%s' % ( title , comparator.report ( pvalue = pvalue , title = title , prefix = '# ' ) ) ) 
        
    ## 
    pv     = clip_pvalue  ( pvalue )
    nsigma = significance ( pv     )
    ##
    ## row = ('',) * 8 + tuple ( comparator.the_row () [ 1 ] ) 
    row = comparator.the_row () [ 1 ]
    
    return ComparisonResult ( symbol    = comparator.symbol ,
                              method    = comparator.method ,
                              t_value   = None              ,
                              p_value   = pvalue            ,                              
                              n_sigma   = nsigma            ,
                              table_row = row               ) 

# =============================================================================
if '__main__' == __name__ :
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

# =============================================================================
##                                                                      The END 
# =============================================================================
  
