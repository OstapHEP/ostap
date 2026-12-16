#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file
#  Module with simple core utilities 
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2026-07-30
# =============================================================================
""" Module with some simple core utilities for Ostap 
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2026-07-20"
# =============================================================================
__all__     = (
    ##
    'is_cpp_class' , ## true for pure C++ classes
    'typename'     , ## the typename of the object
    ##
    'isfunction'   , ## is it a function (or lambda) ?
    'islambda'     , ## is it a lambda?
    'ismethod'     , ## is it a method? (taked frmo inspecr)
    #
    'classprop'    , ## decorator to get (READ-ONLY) class property 
    #
    'ensure'       , ## ensure  that a condition is met
    'require'      , ## require that a value satisfies a predicate  
    'verify'       , ## verify  that a condition is met
    # =========================================================================
) # ===========================================================================
# =============================================================================
import inspect
from   types   import FunctionType, LambdaType
from   inspect import ismethod
import cppyy, functools, sys 
# =============================================================================
## Determine whether `cls` is a pure C++ class/struct registered in cppyy/ROOT.
#  
#  @param cls: Object/type to inspect.
#  @return True if `cls` is a native C++ class, False otherwise.
def is_cpp_class ( cls ) -> bool :
    """ Determine whether `cls` is a pure C++ class/struct registered in cppyy/ROOT.
    
    :param cls: Object/type to inspect.
    :return: True if `cls` is a native C++ class, False otherwise.
    """
    if not isinstance ( cls, type ) : return False

    # =======================================================================
    # 1. In ROOT >= 6.26, __cpp_name__ is a string property containing the full C++ path
    # (e.g., "Ostap::Kinematics::Dalitz" or "TH1F")
    # =======================================================================
    cpp_name = getattr ( cls, '__cpp_name__'  , None )
    if not cpp_name or not isinstance ( cpp_name , str ) : return False

    # =======================================================================
    # Strip leading global scope operator '::' if present
    # =======================================================================
    clean_name = cpp_name[2:] if cpp_name.startswith('::') else cpp_name

    # =======================================================================
    # 2. Resolve the full namespace path inside C++ global scope (cppyy.gbl)
    # =======================================================================
    try: # ==================================================================
        # ===================================================================
        resolved_cls = functools.reduce ( getattr , clean_name.split ( '::' ), cppyy.gbl )
        # ===================================================================
        # Identity match holds ONLY for pure C++ classes.
        # For a Python subclass, `resolved_cls` points to the C++ parent class instead.
        # ==================================================================
        return resolved_cls is cls
        # ==================================================================
    except  ( AttributeError , TypeError ) : # =============================
        # ==================================================================
        return False

# =============================================================================
## is it a function (or lambda) ?
#  @code
#  obj = ...
#  print ( 'function?' , isfunction ( obj ) ) 
#  @endcode 
def isfunction ( func ) :
    """ Is it a function (or lambda) ?
    """
    return isinstance ( func , ( FunctionType , LambdaType ) )
# =============================================================================
## is it a lambda ?
#  @code
#  obj = ...
#  print ( 'lambda?' , islambda ( obj ) ) 
#  @endcode 
def islambda  ( func ) :
    """ Is it a lambda?
    """
    return isinstance ( func , LambdaType ) and '<lambda>' == func.__name__ 

# ==========================================================================
## Get the type name
#  @code
#  obj = ...
#  print ( 'Object type name is %s' % typename ( obj ) ) 
#  @endcode 
def typename ( o ) :
    """ Get the type name
    >>> obj = ...
    >>> print ( 'Object type name is %s' % typename ( obj ) )
    """
    if callable ( o ) and isfunction ( o ) :
        return 'lambda' if islambda ( o ) else ( getattr ( o , '__qualname__' , None ) or getattr ( o , '__name__' ) ) 

    to = type ( o ) 
    if is_cpp_class ( to )  :        
        tname = ( getattr ( to , '__cpp_name__' , None ) or                  
                  getattr ( to , '__qualname__' , None ) or 
                  getattr ( to , '__name__'     , None ) )
        if tname : return tname

    qname = getattr ( to , '__qualname__' , None )
    if qname and qname != 'CPPOverload': return qname
    return getattr ( o , '__name__'  , None ) or getattr ( to , '__name__' ) 

# =============================================================================
## Verify that the condition evaluates to True. 
#  Unlike the built-in `assert` statement, 
#  this check is never stripped when running with `python -O`.
#  @code
#  ensure ( x > 0 , "x must be positive" )
#  @endcode
def ensure ( condition , 
             message   = "Check failed" , 
             exc_type  = AssertionError ) :
    """ Verify that the condition evaluates to True. 
    Unlike the built-in `assert` statement, this check is never stripped when running with `python -O`.
    
    >>> ensure ( x > 0 , "x must be positive" )
    """
    if not condition:
        # Raise the specified exception class (defaults to AssertionError).
        # A custom exception type such as ValueError or RuntimeError can be passed.
        raise exc_type ( message )

# =============================================================================
## Validate `value` using the provided predicate function 
#  (defaults to `bool`, which checks truthiness). 
#  Any callable or lambda can be passed, e.g. `lambda x: x > 0`.
#  @code
#  positive = require ( number , lambda x: x > 0, "Value must be positive")  # Passes
#  @endcode
def require ( value     , 
              predicate = bool            , 
              message   = "Invalid value" , 
              exc_type  = AssertionError  ):
    """ Validate `value` using the provided predicate function 
    (defaults to `bool`, which checks truthiness). 
    
    Any callable or lambda can be passed, e.g. `lambda x: x > 0`.
    
    >>> positive = require ( number , lambda x: x > 0, "Value must be positive")  # Passes
    """
    if not predicate(value):
        # Include the repr of `value` (`!r`) in the error message so the exact
        # offending value (e.g., '', None, or NaN) is immediately visible in tracebacks.
        raise exc_type(f"{message}: {value!r}")

# =============================================================================
## Verify that the condition evaluates to True.
#  Unlike the built-in `assert` statement, this check is never stripped when running with `python -O`.
#
#  If the condition fails, it raises the specified exception type (defaults to AssertionError).
#  @code
#  verify ( x > 0 , "x must be positive" )
#  @endcode
def verify ( condition , 
             message   = None           , 
             exc_type  = AssertionError ) :
    """ Verify that the condition evaluates to True.
    Unlike the built-in `assert` statement, this check is never stripped when running with `python -O`.
    
    If the condition fails, it raises the specified exception type (defaults to AssertionError).   
    
    >>> verify ( x > 0 , "x must be positive" )  
    """
    # Fast-path: exit immediately when the condition holds, avoiding the overhead
    # of inspecting call frames on the happy path.
    if condition: return

    if message is None:
        # Walk one step up the call stack to locate the caller's frame.
        frame = inspect.currentframe()
        caller = frame.f_back if frame is not None else None
        try:
            if caller is not None:
                # Extract source location and the exact line of code that failed
                # (similar to how standard `assert` displays the failing expression).
                info = inspect.getframeinfo(caller)
                code_line = info.code_context[0].strip() if info.code_context else "<unavailable>"
                message = f"Verification failed at {info.filename}:{info.lineno} -> {code_line}"
            else:
                message = "Verification failed at <unknown location>"
        finally:
            # Explicitly break reference cycles involving frame objects to prevent
            # delayed garbage collection in CPython.
            del frame, caller

    raise exc_type( message )

# =============================================================================
if ( 3 , 12 ) <= sys.version_info : # =========================================
    # =========================================================================
    ## (READONLY) class property decorator
    #  @see https://stackoverflow.com/questions/76249636/class-properties-in-python-3-11
    class classprop :
        """ (READONLY) Class property decorator
        - see https://stackoverflow.com/questions/76249636/class-properties-in-python-3-11
        """
        def __init__(self, func):
            self.fget = func
        def __get__(self, instance, owner):
            return self.fget(owner)
    # =========================================================================
else : # ( 3 , 9 ) <= python_info : # ========================================
    # =========================================================================
    ## class property decorator
    #  @code
    #  @classprop
    #  def A ( cls ) : ...  
    #  @endcode
    def classprop ( func ) :
        """ Class property
        @classprop
        def A ( cls ) : ...
        """
        return classmethod ( property ( func ) ) 

# =============================================================================
if __name__ == '__main__' :

    from ostap.logger.logger import getLogger
    logger = getLogger ( 'ostap.utils.core' )
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )
    
# =============================================================================
##                                                                      The END 
# =============================================================================
