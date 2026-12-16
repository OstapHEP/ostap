#!/usr/bin/env python
# -*- coding: utf-8 -*-
# ==============================================================================
# @file ostap/stats/tests/test_stats_gof1d.py 
# Test Goddness-of-fits 1D 
# Copyright (c) Ostap developpers.
# ==============================================================================
""" # Test averages for inconsistend data 
"""
# ==============================================================================
## ATTENTION! 
import os 
os.environ [ "OMP_NUM_THREADS"      ]  = "1"
os.environ [ "MKL_NUM_THREADS"      ]  = "1"
os.environ [ "OPENBLAS_NUM_THREADS" ]  = "1"
# ==============================================================================
from   packaging.version        import Version
from   ostap.plotting.canvas    import use_canvas
from   ostap.utils.timing       import timing
from   ostap.logger.pretty      import pretty_float
from   ostap.plotting.canvas    import use_canvas
from   ostap.math.math_ve       import significance
from   ostap.utils.root_utils   import batch_env
from   ostap.utils.core         import typename 
from   ostap.utils.basic        import numcpu
from   ostap.logger.symbols     import plus_minus , greek_lower_sigma , likelihood 
from   ostap.stats.gof_utils    import clip_pvalue
from   ostap.stats.uniformity   import algo_names as uniformity_algos 
from   ostap.stats.tools        import ( hasLightGBM , hasXGBoost ,
                                         hasCatBoost , hasSkLearn , 
                                         hasPyTorch  )
from   ostap.fitting.fithelpers import SETPARS
from   ostap.utils.utils4tests  import light_tests, active_test 
import ostap.stats.gofnd        as     GnD 
import ostap.fitting.models     as     M 
import ostap.logger.table       as     T 
import ROOT, random, math    
# ==============================================================================
from   ostap.logger.logger import getLogger 
if '__main__' ==  __name__ : logger = getLogger ( 'tests_stats_gofnd' )
else                       : logger = getLogger ( __name__            )
# ==============================================================================
batch_env ( logger ) 
# =============================================================================
light , weak = light_tests ()
random_freq  = 0.25
# =============================================================================
if   light : logger.warning ( "CONTINUOUS_INTEGRATION: run *LIGHT* version of tests" ) 
elif weak  : logger.warning ( "Machine is not powerful enough: reduce some tests" )
# =============================================================================

xvar   = ROOT.RooRealVar ( 'x', '', 0, 10)
yvar   = ROOT.RooRealVar ( 'y', '', 0, 10)
varset = ROOT.RooArgSet  ( xvar , yvar   )

xgauss = M.Gauss_pdf     ( 'GX' , xvar = xvar , mean = ( 5 , 4 , 6 ) , sigma = ( 0.5 , 0.1 , 2.5 ) )
ygauss = M.Gauss_pdf     ( 'GY' , xvar = yvar , mean = ( 5 , 4 , 6 ) , sigma = ( 0.5 , 0.1 , 2.5 ) )
gauss2 = xgauss * ygauss

NG        = 100 
NG2       = 100
data_good = gauss2.generate ( NG + NG2 , sample = False )
data_bad  = gauss2.generate ( NG       , sample = False )
for i in range ( NG2 ) :
    x = random.uniform ( 0 , 10 )
    y = random.uniform ( 0 , 10 )    
    xvar.setVal ( x )
    yvar.setVal ( y )
    data_bad.add ( varset )

xgauss.sigma.fix()
ygauss.sigma.fix()
    
pdf       = gauss2 
rgood , _ = pdf.fitTo  ( data_good , quiet = True , refit = 5 )
rbad  , _ = pdf.fitTo  ( data_bad  , quiet = True , refit = 5 )

keep_it = [] 
# ===============================================================================
def probe_GOF ( gof1 , gof2 ) :

    logger = getLogger ("test_GOF/%s" % gof1.method  )

    tag = gof1.method 
    if gof1 is gof2 :  logger.info ( 'Testing %s (GOOD&BAD) \n%s' % ( tag , gof1.table ( prefix = '# ' ) ) )
    
    ## presumably good fit
    tag = gof1.method 
    with timing ( "Good fit GOF/%s" % tag , logger = logger ) :
        if not gof1 is gof2 : logger.info ( 'Testing %s (GOOD)\n%s' % ( tag , gof1.table ( prefix = '# ' ) ) )
        pdf.load_params ( rgood , silent = True ) 
        tgood, pgood = gof1.pvalue ( pdf , data_good )        
        logger.info ( 'Report %s (GOOD)\n%s' % ( tag , gof1.report ( prefix = '# ' ) ) )
        
    with use_canvas ( 'GoF-toys %s/%s (GOOD)'  % ( typename ( gof1 ) , tag  ) ) :
        keep_it.append ( gof1.draw ( tvalue = tgood ) )
        
    ## presumably bad fit 
    tag = gof2.method 
    with timing ( "Bad  fit GOF/%s" % tag , logger = logger ) : 
        if not gof1 is gof2 : logger.info ( 'Testing %s (BAD)\n%s' % ( tag , gof2.table ( prefix = '# ' ) ) )
        pdf.load_params ( rbad  , silent = True ) 
        tbad, pbad  = gof2.pvalue ( pdf , data_bad )
        logger.info ( 'Report %s (BAD)\n%s' % ( tag , gof2.report ( prefix = '# ' )  ) )

    with use_canvas ( 'GoF-toys %s/%s (BAD)'  % ( typename ( gof2 ) , tag  ) ) :
        keep_it.append ( gof2.draw ( tvalue = tbad ) ) 
    
    gp = pgood * 100 
    bp = pbad  * 100
    
    gt , ge = pretty_float ( tgood )
    bt , be = pretty_float ( tbad  )
    
    pvg     = clip_pvalue  ( pgood )
    pvb     = clip_pvalue  ( pbad  )        
    nsg     = significance ( pvg   )
    nsb     = significance ( pvb   )
    
    nsg    = '%.2f %s %.2f' % ( nsg.value() , plus_minus , nsg.error () )
    nsb    = '%.2f %s %.2f' % ( nsb.value() , plus_minus , nsb.error () )
    
    return gof1.symbol, tag , \
        '%5.2f %s %.2f' % ( gp.value() , plus_minus , gp.error () ) , \
        '%5.2f %s %.2f' % ( bp.value() , plus_minus , bp.error () ) , nsg , nsb

# ===============================================================================
def test_GOF () :
    
    to_test = []

    nToys = 20 if ( light or weak )  else 100
    
    tconf = { 'nToys' : nToys , 'parallel' : True , 'silent' : True }

    gof_list = [
        GnD.Chi2              ( binning =  ( 30 , 30 ) , **tconf ) ,
        GnD.KullbackLeibler   ( **tconf ) ,
        GnD.Jeffrey           ( **tconf ) ,
        GnD.JensenShannon     ( **tconf ) ,
        GnD.Mahalanobis       ( **tconf ) ,
        GnD.Hotelling         ( **tconf ) ,
        GnD.Bhattacharyya     ( **tconf ) ,
        GnD.Wasserstein       ( **tconf ) ,
        GnD.Hellinger         ( **tconf ) ,
        ]

    to_test = [ ( g , g ) for g in gof_list ] 
    
    # ===========================================================================
    ## MIX 
    # ===========================================================================
    mix   = GnD.MIX  ( **tconf )
    entry = mix , mix 
    to_test.append ( entry )

    
    for conf in ( { 'psi' : 'linear'     } ,
                  { 'psi' : 'logarithm'  } ,
                  { 'psi' : 'chebyshev'  } ,   
                  { 'psi' : 'coulomb'    } ,
                  ##
                  { 'psi' : 'inverse2'   } ,   
                  { 'psi' : 'squared'    } ,   
                  { 'psi' : 'cosine'     } ,   
                  { 'psi' : 'canberra'   } ,
                  ## 
                  { 'psi' : 'braycurtis' } ,   
                  { 'psi' : 'cityblock'  } ,
                  ## 
                  { 'psi' : 'gaussian' , 'sigma' : 5.00 } ,
                  { 'psi' : 'gaussian' , 'sigma' : 2.00 } ,
                  { 'psi' : 'gaussian' , 'sigma' : 1.00 } ,
                  { 'psi' : 'gaussian' , 'sigma' : 0.50 } ,
                  { 'psi' : 'gaussian' , 'sigma' : 0.10 } ,
                  { 'psi' : 'gaussian' , 'sigma' : 0.05 } ,
                  { 'psi' : 'gaussian' , 'sigma' : 0.02 } ,
                  { 'psi' : 'gaussian' , 'sigma' : 0.01 }
                 ) : 
        
        tag = 'PPD:%s' % conf['psi']
        if 'sigma' in conf : tag = '%s/%s=%s' % ( tag , greek_lower_sigma , conf['sigma'] ) 
        conf.update ( tconf )        
        ppd = GnD.PPD ( **conf )
        entry = ppd , ppd 
        to_test.append ( entry )
        
    # ===========================================================================
    ## DNN 
    # ===========================================================================

    """
    for algo in uniformity_algos  : 
        dnn   = GnD.DNN ( nToys = nToys , histo = 50  , algorithm = algo )
        entry = dnn , dnn
        to_test.append ( entry )
    
    # ===========================================================================
    ## U-stat 
    # ===========================================================================
    from ostap.stats.ustat import USTAT
    
    for algo in uniformity_algos  : 
        ust   = USTAT ( nToys = nToys  , histo = 50 , algorithm = algo )
        entry = ust , ust 
        to_test.append ( entry )
        
    # ===========================================================================
    ## ADVAL-based tests:
    # ===========================================================================
    
    config  = { 'nToys' : nToys , 'parallel' : True , 'progress' : True }

    # ===========================================================================
    if hasLightGBM () :  # ======================================================
        # =======================================================================
        from   ostap.stats.gofnd import ADVAL_LightGBM as GOF 
        ## 
        gof    = GOF ( **config )
        test   = gof , gof 
        to_test.append ( test )

    # ===========================================================================
    if hasXGBoost () : # ========================================================
        # =======================================================================
        from   ostap.stats.gofnd import ADVAL_XGBoost as GOF 
        ## 
        gof    = GOF ( **config )
        test   = gof , gof 
        to_test.append ( test )             
    
    # ==========================================================================
    if hasCatBoost() : # =======================================================
        # ======================================================================
        from   ostap.stats.gofnd import ADVAL_CatBoost as GOF 
        ## 
        gof    = GOF ( **config )
        test   = gof , gof 
        to_test.append ( test ) 
    
    # ==========================================================================
    if hasSkLearn () : # =======================================================
        # ======================================================================
        from   ostap.stats.gofnd import ADVAL_HistoGBoost as GOF 
        ##            
        gof    = GOF ( **config )
        test   = gof , gof 
        ## 
        if not small : to_test.append ( test )
        else         : logger.warning ( "skip HistGradientBoost" )            

    # ==========================================================================
    if hasSkLearn () : # =======================================================
        # ======================================================================
        ## 
        from   ostap.stats.gofnd import ADVAL_GBoost as GOF 
        ## 
        gof    = GOF ( **config )
        test   = gof , gof 
        ## 
        if not small : to_test.append ( test ) 
        else         : logger.warning ( "skip GradientBoost" )
        
    # ==========================================================================
    if hasSkLearn () : # =======================================================
        # ======================================================================
        import sklearn
        from   ostap.stats.gofnd import ADVAL_RandomForest as GOF 
        ## 
        gof    = GOF (  **config   )
        test   = gof , gof 
        ##
        if not small : to_test.append ( test ) 
        else         : logger.warning ( "skip RandomForest" )

    # ==========================================================================
    if hasPyTorch () : # =======================================================
        # ======================================================================
        from   ostap.stats.gofnd import ADVAL_PyTorch_Adam as GOF 
        ##
        config [ 'parallel' ] = False 
        config [ 'n_splits' ] =  2 ## ATTENTION !! 
        config [ 'nToys'    ] = 20 ## ATTENTION !!  
        gof    = GOF ( **config )
        test   = gof , gof 
        to_test.append ( test ) 

    # ==========================================================================
    if hasPyTorch () : # =======================================================
        # ======================================================================
        from   ostap.stats.gofnd import ADVAL_PyTorch_LBFGS as GOF 
        ##
        config [ 'parallel' ] = False 
        config [ 'n_splits' ] =  2 ## ATTENTION !! 
        config [ 'nToys'    ] = 20 ## ATTENTION !!  
        gof    = GOF ( **config )
        test   = gof , gof 
        to_test.append ( test ) 

    # ===========================================================================
    ## -log L 
    # ===========================================================================
    nll_good = GnD.NLL ( nToys = nToys , fitresult = rgood , parallel = True )
    nll_bad  = GnD.NLL ( nToys = nToys , fitresult = rbad  , parallel = True )
    entry    = nll_good , nll_bad 
    to_test.append ( entry )

    # ===========================================================================
    ## Akaike IC 
    # ===========================================================================
    aic_good = GnD.AkaikeIC ( nToys = nToys , fitresult = rgood , parallel = True )
    aic_bad  = GnD.AkaikeIC ( nToys = nToys , fitresult = rbad  , parallel = True )
    entry    = aic_good , aic_bad 
    to_test.append ( entry )

    """
    
    # ===========================================================================
    ## Bayesian IC 
    # ===========================================================================
    bic_good = GnD.BayesianIC ( nToys = nToys , fitresult = rgood , parallel = True )
    bic_bad  = GnD.BayesianIC ( nToys = nToys , fitresult = rbad  , parallel = True )
    entry    = bic_good , bic_bad 
    to_test.append ( entry )
    
    ## prescale the tests 
    if light or weak : to_test = random.sample ( to_test , k = math.ceil ( random_freq * len ( to_test ) ) ) 
    
    # ===========================================================================
    ## Run the test and build the table
    # ===========================================================================
    
    rows  = [ ( '' , 'Estimator' ,
                'GOOD-FIT:p-value[%]' ,
                'BAD-FIT:p-value[%]'  ,
                'GOOD-FIT:#%s' % greek_lower_sigma ,
                'BAD-FIT:#%s'  % greek_lower_sigma , 'time [s]' ) ] 

    for item in to_test :
        if 1 == len ( item )  : item = item [ 0 ] , item [ 0 ]
        tag = item [ 0 ].method 
        with timing ( 'Processing GoF/%s' % tag , logger = logger ) as timer :
            row = probe_GOF ( *item )
        row = list ( row ) + [ '%.1f' % timer.delta ] 
        rows.append ( row )
        
        title = 'Goodness-of-Fit tests'
        table = T.remove_empty_columns ( rows )     
        table = T.table ( table , title = title , prefix = '# ' , alignment = 'llcccccccccccccccc' )
        logger.info ( '%s:\n%s' % ( title , table ) )

    # ===========================================================================
    ## Run several tests at once 
    # ===========================================================================
    
    gofs_good = tuple ( g [ 0 ] for g in to_test ) 
    gofs_bad  = tuple ( g [ 1 ] for g in to_test ) 

    test_good1  = GnD.GoodnessOfFitTest1 ( gofs_good )
    with timing ( "Goodness-Of-FitTest-1" , logger = logger ) : 
        with SETPARS ( pdf , dataset = data_good , set_pars = rgood ) : 
            test_good1.run   ( pdf , data_good )
        
    test_good2  = GnD.GoodnessOfFitTest2 ( gofs_good )    
    with timing ( "Goodness-Of-FitTest-2" , logger = logger ) : 
        with SETPARS ( pdf , dataset = data_good , set_pars = rgood ) : 
            test_good2.run   ( pdf , data_good )
    
    test_good3  = GnD.GoodnessOfFitTest3 ( gofs_good )    
    with timing ( "Goodness-Of-FitTest-3" , logger = logger ) : 
        with SETPARS ( pdf , dataset = data_good , set_pars = rgood ) : 
            test_good3.run   ( pdf , data_good )
            
# ===============================================================================
if '__main__' == __name__ :

    test_GOF  ()    

# ===============================================================================
##                                                                        The END 
# ===============================================================================
                   
    
