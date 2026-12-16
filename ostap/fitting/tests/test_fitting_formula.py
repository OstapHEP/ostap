#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
# Copyright (c) Ostap developers.
# ============================================================================= 
# @file test_fitting_formula.py
# Test module for ostap/fitting/formula.py
# ============================================================================= 
""" Test module for ostap/fitting/formula.py
- It tests serialization for various "formula-like" objects 
"""
# ============================================================================= 
__author__ = "Ostap developers"
__all__    = () ## nothing to import
# =============================================================================
from   ostap.core.core          import Ostap
from   ostap.core.core_base     import rootID
from   ostap.utils.root_utils   import batch_env 
import ostap.fitting.roofit 
import ostap.fitting.variables 
import ROOT, pickle 
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger
logger = getLogger ( 'ostap.test_fitting_formula' )
# =============================================================================
## set batch from environment 
batch_env ( logger )
# =============================================================================
a    = ROOT.RooRealVar ( 'a' , 'a-variable' , 0 , 10 )
b    = ROOT.RooRealVar ( 'b' , 'b-variable' , 0 , 10 )
c    = ROOT.RooRealVar ( 'c' , 'c-variable' , 0 , 10 )
vlst = ROOT.RooArgList ( a , b , c ) 


# =============================================================================
def test_formulae () :
    
    FTYPES = ROOT.RooFormulaVar , Ostap.FormulaVar 

    
    for FT in FTYPES :

        f1   = FT ( rootID  ( 'fun' )  , '' , ' a * b * c ' , vlst , True )
        f2   = FT ( rootID  ( 'fun' )  , '' , ' a + b + c ' , vlst , True )

        r1   = pickle.dumps ( f1 )
        r2   = pickle.dumps ( f2 )

        fun1 = pickle.loads ( r1 )
        fun2 = pickle.loads ( r2 )

        for f in ( f1 , fun1 ) :            
            logger.info ( 'f=%s name=%s title=%s e=%s' % ( f , f.name , f.title , f.expression () ) )
            
        for f in ( f2 , fun2 ) :            
            logger.info ( 'f=%s name=%s title=%s e=%s' % ( f , f.name , f.title , f.expression () ) )
            
        
# =============================================================================
if '__main__' == __name__ :

    test_formulae () 

# =============================================================================
##                                                                      The END 
# =============================================================================
