#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file Utilities for getting the environmen varibakles 
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2013-02-10
# =============================================================================
""" Utilities for getting the environmen varibakles 
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2013-02-10"
# =============================================================================
__all__     = (
    ## 
    'has_env'            , ## case-insensitive check for environment variable   
    'get_env'            , ## case-insensitive access to environment variable
    ##
    'boolean_true'       , ## Helper function to check if the value rerpesents boolean true 
    'boolean_false'      , ## Helper function to check if the value rerpesents boolean false 
    ##
    'OSTAP_CONFIG'       , ## config files 
    'OSTAP_ARGPARSE'     , ## parse command-ilne arguments?
    'OSTAP_BATCH'        , ## batch   processing?
    ##
    'OSTAP_SILENT'       , ## silent  processing?
    'OSTAP_QUIET'        , ## quiet   processing?
    'OSTAP_DEBUG'        , ## debug   processing?
    'OSTAP_VERBOSE'      , ## verbose processing?
    'OSTAP_LEVEL'        , ## print   level
    'OSTAP_LOG2STDOUT'   , ## redirect logging to sys.stdout ? 
    'OSTAP_COLOR'        , ## use colors?
    'OSTAP_UNICODE'      , ## show unicode in log-files? 
    #
    'OSTAP_DUMP_CONFIG'  , ## dump file for configuration
    ##
    'OSTAP_BUILD_DIR'    , ## environment varianle for build-dir
    'OSTAP_CACHE_DIR'    , ## Ostap cache directory
    'OSTAP_TMP_DIR'      , ## ostap TMP dir 
    ## 
    'OSTAP_WEB_DISPLAY'  , ## Ostap display 
    ## 
    'OSTAP_PARALLEL'     , ## Ostap parallel worker 
    'OSTAP_SEQUENTIAL'   , ## Force sequential processing? 
    'OSTAP_NCPUS'        , ## max number of paralell workers 
    'OSTAP_IMPLICITMT'   , ## Enable Implicit MT?
    'OSTAP_PROFILE'      , ## Profiel the processing? 
    ## 
    'OSTAP_TABLE'        , ## Ostap table style
    ## 
    'OSTAP_DBTYPES'      , ## preferred DB-types for new databases 
    ##
    'OSTAP_STARTUP'      , ## startup files to be (pre)execucted
    ##
    'OSTAP_LOG_FILE'     , ## Log-file for stap
    ##
    'OSTAP_PROTOCOL'     , ## Ostap pickling protocol
    'OSTAP_RANDOM_SEED'  , ## Ostap random seed 
    'OSTAP_LIGHT_TESTS'  , ## run "light" version of Ostap tests  
    'OSTAP_FULL_TESTS'   , ## fice "full" version of Ostap tests  
)
# =============================================================================
import os
# =============================================================================
OSTAP_CONFIG        = 'OSTAP_CONFIG'
OSTAP_BATCH         = 'OSTAP_BATCH'
OSTAP_ARGPARSE      = 'OSTAP_ARGPARSE' 
##
OSTAP_SILENT        = 'OSTAP_SILENT'       ## silent  processing ? 
OSTAP_QUIET         = 'OSTAP_QUIET'        ## quiet   processing ? 
OSTAP_DEBUG         = 'OSTAP_DEBUG'        ## debug   processing ? 
OSTAP_VERBOSE       = 'OSTAP_VERBOSE'      ## verbose processing ? 
OSTAP_LEVEL         = 'OSTAP_LEVEL'        ## print   level 
OSTAP_LOG2STDOUT    = 'OSTAP_LOG2STDOUT'   ## redirect logging to sys.stdout? 
OSTAP_COLOR         = 'OSTAP_COLOR'        ## use colors ? 
OSTAP_UNICODE       = 'OSTAP_UNICODE'      ## show unicode in log-files?
#
OSTAP_DUMP_CONFIG   = 'OSTAP_DUMP_CONFIG'
#
OSTAP_BUILD_DIR     = 'OSTAP_BUILD_DIR'
OSTAP_CACHE_DIR     = 'OSTAP_CACHE_DIR'    ## Ostap cache dir
OSTAP_TMP_DIR       = 'OSTAP_TMP_DIR'      ## Ostap TMP   dir 
##
OSTAP_WEB_DISPLAY   = 'OSTAP_WEB_DISPLAY'
#
OSTAP_PARALLEL      = 'OSTAP_PARALLEL'     ## Ostap parallel worker 
OSTAP_SEQUENTIAL    = 'OSTAP_SEQUENTIAL'   ## force sequential processing? 
OSTAP_NCPUS         = 'OSTAP_NCPUS'        ## Max number of parallel workers
OSTAP_IMPLICITMT    = 'OSTAP_IMPLICITMT'   ## Enable  ImplicitMT ?
OSTAP_PROFILE       = 'OSTAP_PROFILE'      ## Profile the execution ? 
##
OSTAP_TABLE         = 'OSTAP_TABLE'        ## table style
##
OSTAP_STARTUP       = 'OSTAP_STARTUP'      ## list of startup files to be (pre)execucted
## 
OSTAP_PROTOCOL      = 'OSTAP_PROTOCOL'     ## pickling protocol 
OSTAP_RANDOM_SEED   = 'OSTAP_RANDOM_SEED'  ## Ostap random seed 
##
OSTAP_DIR           = 'OSTAP_DIR'
## 
OSTAP_DBTYPES       = 'OSTAP_DBTYPES'      ## preferred DB types for newly created databases 
##
OSTAP_LIGHT_TESTS   = 'OSTAP_LIGHT_TESTS'  ## run light version of Ostap tests  
OSTAP_FULL_TESTS    = 'OSTAP_FULL_TESTS'   ## force  "full" version of Ostap tests
OSTAP_LOG_FILE      = 'OSTAP_LOG_FILE'     ## log-file for ostap 
# =============================================================================
## list of "boolean false" values 
boolean_false_values = frozenset ( ( '0' , 'false' , 'no'  , 'not' , 'none' , 'nope' , 'off' , '' , 'disable' , 'disabled' ) ) 
## list of "boolean true"  values
boolean_true_values  = frozenset ( ( '1' , 'true'  , 'yes' , 'sure' , 'yep' ,           'on' , 'enable' , 'enabled' ) ) 
# =============================================================================
## transformation:  no blanks, no understores, no dashes 
#  - case-insensitive
#  - space ignored
#  - underline ignored
#  - dashes ignored 
transform = lambda v : v.replace(' ','').replace('_','').replace('-','').lower()
# =============================================================================
## Can the value be intepreted as "boolean true"?
#  - bool 
#  - in lst  of "true"  values
#  - not in lst of "false" values and True  
def boolean_true ( value )  :
    """ Can the value be interpreted as "boolean true"?
    - bool 
    - in lst  of "true"  values
    - not in lst of "false" values and True  
    """
    if   value is None                  : return False
    elif isinstance ( value , bool )    : return True if value else False
    value_ = transform ( value ) 
    if   value_ in boolean_true_values  : return True 
    elif value_ in boolean_false_values : return False
    return True if value_ else False
# =============================================================================
## Can the value be interpreted as "boolean false"?
#  - bool
#  - in lst  of "false" values
#  - not in lst of "true" values or False
def boolean_false ( value )  :
    """ Can the value be interprted as "boolean false"?
    - bool
    - in lst  of "false" values
    - not in lst of "true" values or False
    """
    if   value is None                   : return True 
    elif isinstance ( value , bool )     : return True if not value else False 
    value_ = transform ( value )
    if   value_  in boolean_false_values : return True  
    elif value_  in boolean_true_values  : return False 
    return True  if not value_ else False  
# =============================================================================
## case-insensitive check for existence of the environment variable
#  - case-insensitive
#  - space ignored
#  - underline ignored
#  @code
#  has_env ( 'Ostap_Table_Style' ) 
#  @endcode
def has_env ( variable ) :
    """ Case-insensitive check for existence of the environment variable    
    - case-insensitive
    - space ignored
    - underline ignored    
    - dashes ignored 
    >>> has_env ( 'Ostap_Table_Style' )    
    """
    new_var = transform ( variable )
    for key in os.environ  :
        if transform ( key ) == new_var  : return True
    return False
# =============================================================================
## case-insensitive access for the environment variable
#  - case-insensitive
#  - space ignored
#  - underline ignored
#  - dashes ignored 
#  @code
#  var = get_env ( 'Ostap_Table_Style' , '' ) 
#  @endcode
#  In ambiguous case warning message is printed and the last value is returned 
def get_env ( variable , default , silent = False ) :
    """ Case-insensitive access for the environment variable    
    - case-insensitive
    - space ignored
    - underline ignored    
    >>> var = has_env ( 'Ostap_Table_Style' , 'empty' )
    In ambiguous case  warning message is printed and the last value is returned 
    """
    new_var   = transform ( variable )
    found     = [] 
    for key, value in os.environ.items()  :
        if transform ( key ) == new_var  :
            item  = key, value
            found.append  ( item )
            
    if not found : return default

    if 1 < len ( found )  and not silent :
        rows = [ ( 'Variable' , 'value' ) ]
        for k, v in found  :
            row = '%s' % k , '%s' % v
            rows.append ( row )
        title  = "'%s' matches" % variable
        import ostap.logger.table as T 
        table = T.table ( rows,  title = title  , prefix = '# ' , alignment = 'll' )
        from ostap.logger.logger import getLogger
        logger = getLogger ( 'ostap.utils.env' ) 
        title2 = "Found %s matches for '%s', the last is taken" % ( len ( found ) , variable )  
        logger.warning ( '%s\n%s' %  ( title2 , table ) ) 
    
    return found [ -1] [ 1 ] 

# =============================================================================
## print enviroments as a table 
def show_env ( title = 'Environment' ) :
    """ Print enviroments as a table 
    """
    rows = [  ( '#' , 'Variable' , 'Value' ) ]

    keys = sorted ( os.environ.keys() )
    for i , key in enumerate ( keys , start = 1 ) : 
        value = os.environ [ key ] 
        if 'PATH' in key :
            vv  = value.split(':')
            vv  =  '\n'.join ( vv ) 
            row = '%d' % i , key , vv 
        else : 
            row = '%d' % i , key , value 
        rows.append ( row )
    import ostap.logger.table as T
    return T.table ( rows , title = title , prefix = '# ' , alignment = 'rlw' )
    
# =============================================================================
if __name__ == '__main__' :

    from ostap.logger.logger import getLogger
    logger = getLogger ( 'ostap.utils.env' )
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

    title = 'Environment'
    logger.info ( '%s:\n%s' % ( title , show_env ( title = title ) ) )
    
# =============================================================================
##                                                                      The END 
# =============================================================================
