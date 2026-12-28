#!/usr/bin/env python
# -*- coding: utf-8 -*-
# ============================================================================= 
# Copyright (c) Ostap developpers.
# =============================================================================
# @file ostap/math/ve.py
# Simple ``value-with-error'' concept
# @code
# a = VE (1,0.1**2)
# b = VE (2,0.2**2)
# c = a + b 
# @endcode
# @see Ostap::Math::ValueWithError
# ============================================================================= 
""" Simple `value-with-error' concept

>>> a = VE (1,0.1**2) 
>>> b = VE (2,0.2**2)
>>> c = a + b

"""
# ============================================================================= 
__all__     = (
    'VE'       ,  # Value with error  
    'VVE'      ,  # vector of values with errors
    'Interval' ,  # interval of values 
    'VR'       ,  # Value with range 
    )
# ============================================================================= 
from   ostap.math.math_base  import Ostap, std , iszero, isequal
from   ostap.utils.core      import typename 
from   ostap.logger.symbols  import plus_minus, times 
from   ostap.math.random_ext import poisson as _poisson 
import ROOT
# ============================================================================= 
# logging 
# ============================================================================= 
from ostap.logger.logger import getLogger
logger = getLogger ( 'ostap.math.ve' )
# ============================================================================= 

VE        = Ostap.Math.ValueWithError
Interval  = Ostap.Math.Interval
VR        = Ostap.Math.ValueRange 
VVE       = std.vector ( VE )

VE.Vector = VVE
VE.Vector .__str__   = lambda s : str( [ i for i in s ])
VE.Vector .__repr__  = lambda s : str( [ i for i in s ])

VVVE = std.vector( VVE )
VVE.Vector = VVVE 
VVE.Vector . __str__  = lambda s : str( [ i for i in s ] )
VVE.Vector . __repr__ = lambda s : str( [ i for i in s ] )
VVE.Vector . __len__  = lambda s : s.size ()

# ============================================================================= 
## Sum the contents of the vector
def _ve_sum_ ( s ) :
    """Sum the contents of the vector.
    >>> v = ...
    >>> s = v.sum()
    """
    return Ostap.Math.sum ( s )

# ============================================================================= 
## Sum the contents of the vector
def _ve_asum_ ( s ) :
    """Sum the contents of the vector.
    >>> v = ...
    >>> s = v.abssum()
    """
    return Ostap.Math.abssum ( s )

_ve_sum_  . __doc__ += '\n' + Ostap.Math.sum    .__doc__
_ve_asum_ . __doc__ += '\n' + Ostap.Math.abssum .__doc__


for t in ( Ostap.Math.ValueWithError         ,
           Ostap.Math.Point3DWithError       ,
           Ostap.Math.Vector3DWithError      ,
           Ostap.Math.LorentzVectorWithError ) :
    
    if not hasattr ( t , '_new_str_' ) :
        t._new_str_ = t.toString
        t.__str__   = t.toString
        t.__repr__  = t.toString

# ============================================================================= 
## Calculate the "effective" background-to-signal ratio from the valeu 
#  and its uncertainty using the identity
#  \f$ \frac{\sigma(S)}{S} = \frac{\sqrt{S}}{S}\sqrt{1+\frac{B}{S}}\f$.
#  From this identity one gets
#  \f$ \left.\frac{B}{S}\right|_{\mathrm{eff}} \equiv \frac{\sigma^2(S)}{S} -1 \f$
#  @param v the value 
#  @return the effective backround-to-signal ratio or -1 
#  @code
#  v = VE( ... )
#  print 'B/S=', v.b2s() 
#  @endcode
#  @see Ostap::Math::b2s 
def _ve_b2s_ ( s )  :
    """ Get background-over-signal ratio B/S estimate from the equation:
    error(S) = 1/sqrt(S) * sqrt ( 1 + B/S).
    >>> v = ...
    >>> b2s = v.b2s() ## get B/S estimate
    - see `Ostap.Math/b2s`
    """
    return Ostap.Math.b2s ( VE ( s ) ) 

# =============================================================================
## Calculate Punzi's figure of merit
#
#  P(alpha) = efficiency / ( 0.5 * alpha * sqrt ( B ) )
#
#  where
#  - efficiency is (MC) efficiency
#  - alpha is a target significnace
#  - B is an effective background.
#
#  Here we use the signal instead of efficiency
#  and we derive the background from the signal uncertainty
#
#  @param s     (INPUT) signal (with uncertainty)
#  @param alpha (INPUT) the target significance in number of stantard deviations
#  @return      Punzi's Figure-of-merit 
#  @see Ostap::Math::punzi
def _ve_punzi_ ( s , alpha = 5.0 ) :
    """ Calculate Punzi's figure of meritЖ

      P(alpha) = efficiency / ( 0.5 * alpha * sqrt ( B ) )

      where
    - efficiency is (MC) efficiency
    - alpha is a target significnace
    - B is an effective background.
    
    Here we use the signal instead of efficiency
    and we derive the background from the signal uncertainty
    - see `Ostap.Math.punzi`
    
    - s     : (INPUT) signal (with uncertainty)
    - alpha : (INPUT) the target significance in number of stantard deviations
    - return Punzi's Figure-of-merit 
    """
    return Ostap.Math.punzi ( VE ( s ) , float ( alpha ) ) 

# =============================================================================
## Get the effective background
#
#  \f$ B \equiv \sigma^2_S - S \f$ 
#
#  @param s     (INPUT) signal (with uncertainty)
#  @return      effective background 
#  @see Ostap::Math::background 
def _ve_background_ ( s ) :
    """ Get the effective background

    B = sigma^2 - S 

    - see `Ostap.Math.background`
    """
    return Ostap.Math.backgound ( VE ( s )  )

# =============================================================================
## Calculate the "effective purity" ratio using the identity
#  \f$ p_{\mathrm{eff}} = \frac{S}{S+B} = \frac{1}{1+\frac{B}{S}}\f$
#  and the effective "background-to-signal" ratio is estimated as 
#  \f$ \left.\frac{B}{S}\right|_{\mathrm{eff}} = \frac{\sigma^2(S)}{S} -1 \f$, 
#  finally one gets 
#  \f$ p_{\mathrm{eff}} \equiv \frac{S}{\sigma^2(S)}\f$
#  @see Ostap::Math::b2s 
#  @see Ostap::Math::purity 
#  @param v the value 
#  @return the effective purity or -1
#  @see Ostap.Math.purity 
def _ve_purity_ ( s ) :
    """ Calculate the `effective purity' ratio using the identity
    p = S/(S+B) = 1/( 1 + B/S ), 
    - and the effective `background-to-signal' ratio B/S is estimated as
    B/S = sigma^2(S)/S - 1
    - Finally one gets
    p = S / sigma^2(S) 
    - see `Ostap.Math.b2s` 
    - see `Ostap.Math.purity`
    """
    return Ostap.Math.purity  ( VE ( s ) ) 

# ============================================================================= 
## Get precision with ``some'' error estimate.
#  @see Ostap::Math::precision 
def _ve_precision_ ( s )  :
    """ Get `precision' with `some' error estimate.
    >>> v = ...
    >>> p = v.prec()
    - see `Ostap.Math.precision`
    """
    return Ostap.Math.precision ( VE ( s ) )

# =============================================================================
## Calculate the useful Figure-of-merit, aka "significance" :  S/(S+B)
#  @see Ostap::Math::FoM
def _ve_fom_  ( s ) :
    """ Calculate the useful Figure-of-merit, aka "significance" :  S/(S+B)
    - see `Ostap.Math.FoM`
    """
    return Ostap.Math.FoM ( VE ( s ) )

# =============================================================================
## Calculate the useful Figure-of-merit, aka "significance times purity" 
#  @see Ostap::Math::FoM2
def _ve_fom2_  ( s ) :
    """ Calculate the useful Figure-of-merit, aka "significance times purity" 
    - see `Ostap.Math.FoM2`
    """
    return Ostap.Math.FoM2 ( VE ( s ) )

VE . b2s        = _ve_b2s_
VE . B2S        = _ve_b2s_
VE . purity     = _ve_purity_
VE . punzi      = _ve_punzi_
VE . precision  = _ve_precision_
VE . prec       = _ve_precision_
VE . FoM        = _ve_fom_
VE . FoM1       = _ve_fom_
VE . FoM2       = _ve_fom2_
VE . background = _ve_background_

_is_le_    = Ostap.Math.LessOrEqual ( 'double' )()

# =============================================================================
## Comparison of ValueWithError object with other objects
#  @attention it is comparison by value only, errors are ignored 
def _ve_lt_ ( self , other ) :
    """ Comparison of ValueWithError object with other objects
    >>> a = VE( ... )
    >>> print a < b 
    Attention: comparison by value only!
    """
    return float(self) < float(other)

# =============================================================================
## Comparison of ValueWithError object with other objects
#  @attention it is comparison by value only, errors are ignored 
def _ve_le_ ( self , other ) :
    """ Comparison of ValueWithError object with other objects
    >>> a = VE( ... )
    >>> print a <= b 
    Attention: comparison by value only!
    """
    return _is_le_ ( float(self) , float(other) )

# =============================================================================
## Comparison of ValueWithError object with other objects
#  @attention it is comparison by value only, errors are ignored 
def _ve_gt_ ( self , other ) :
    """ Comparison of ValueWithError object with other objects
    >>> a = VE( ... )
    >>> print a > b 
    Attention: comparison by value only!
    """
    return float(self) > float(other)

# =============================================================================
## Comparison of ValueWithError object with other objects
#  @attention it is comparison by value only, errors are ignored 
def _ve_ge_ ( self , other ) :
    """ Comparison of ValueWithError object with other objects
    >>> a = VE( ... )
    >>> print a >= b 
    Attention: comparison by value only!
    """
    return _is_le_ ( float(other) , float(self) )
    
VE.__lt__ = _ve_lt_
VE.__le__ = _ve_le_ 
VE.__gt__ = _ve_gt_ 
VE.__ge__ = _ve_ge_


_is_equal_ = Ostap.Math.Equal_To    ( 'double' )()
_is_zero_  = Ostap.Math.Zero        ( 'double' )()

if not hasattr ( VE ,  '__truediv__' ) : VE. __truediv__  = VE. __div__ 
if not hasattr ( VE , '__itruediv__' ) : VE.__itruediv__  = VE.__idiv__ 
if not hasattr ( VE , '__rtruediv__' ) : VE.__rtruediv__  = VE.__rdiv__ 

# =============================================================================
## Equality for ValueWithError objects
def _ve_eq_ ( self , other ) :
    """Equality for ValueWithError objects
    >>> a = VE( ... )
    >>> b = VE( ... )
    >>> print a == b 
    """
    if isinstance ( other , VE ) :
        v1 = self .value()
        v2 = other.value()
        return _is_equal_ ( v1 , v2 ) and _is_equal_ ( self.cov2() , other.cov2() )
    elif _is_zero_ ( self.cov2() )  :
        return _is_equal_ ( float ( self ) ,  float ( other )  ) 
    else :
        raise NotImplementedError ( ' Equality for %s and  %s is not implemented' % ( self , other ) ) 

# =============================================================================
## inequality for ValueWithError objects
def _ve_ne_ ( self , other ) :
    """ Inequality for ValueWithError objects
    >>> a = VE( ... )
    >>> b = VE( ... )
    >>> print a != b 
    """
    try: 
        return not self == other
    except NotImplementedError :
        raise NotImplementedError ( ' Inequality for %s and  %s is not implemented' % ( self , other ) ) 

VE . __eq__ = _ve_eq_
VE . __ne__ = _ve_ne_

# ==============================================================================
## get easy (and coherent)  way  to access min/max for
#  the value with error object: (value-n*error,value+n*error)
#  @code
#  ve = VE(2,2)
#  print ve.minmax()
#  print ve.minmax(2)
#  @endcode 
def _ve_minmax_ ( s , n = 1 ) :
    """ Get an easy and coherent way to access `min/max' for
    the value with error object:  (value-n*error,value+n*error)
    >>> ve = VE(2,2) 
    >>> print ve.minmax()
    >>> print ve.minmax(2)
    """
    v = s.value()
    e = s.error() 
    if e <= 0 : return v,v
    v1 = v + e * n
    v2 = v - e * n
    if v1 <= v2 : return v1 , v2
    return v2,v1 

VE.minmax = _ve_minmax_

# =============================================================================
## hashing for VE object
#  @code
#  v = VE   ( ... )
#  h = hash ( v   ) 
#  @endcode
def _ve_hash_ ( v ) :
    """ Hashing function for VE objecte
    >>> v = VE   ( ... )
    >>> h = hash ( v   ) 
    """
    return  hash ( ( v.value() , v.cov2() ) )

VE.__hash__ = _ve_hash_

# =============================================================================
## Get the "positive" error
#  @code
#  ve = ...
#  pos_error = ve.pos_error
#  @endcode 
def _ve_pos_error_ ( v ) :
    """ Get the "positive" error
    >>> ve = ...
    >>> pos_error = ve.pos_error
    """
    err = v.error()
    return err if 0 <= err else 0 

# =============================================================================
## Get the "negative" error
#  @code
#  ve = ...
#  neg_error = ve.neg_error
#  @endcode 
def _ve_neg_error_ ( v ) :
    """ Get the "negative" error
    >>> ve = ...
    >>> neg_error = ve.neg_error
    """
    err = v.error()
    return -err if 0 <= err else 0 

# =============================================================================
## Get "negative&positive" errors
#  @code
#  ve = ...
#  neg, pos = ve.errors () 
#  @endcode  
def _ve_errors_  ( v ) :
    """ Get `negative&positive' errors
    >>> ve = ...
    >>> neg, pos = ve.errors () 
    """
    err = v.error()
    return (-err,err) if 0 <= err else (0,0)

VE.pos_error = property ( _ve_pos_error_ , None , None , _ve_pos_error_ .__doc__ ) 
VE.neg_error = property ( _ve_neg_error_ , None , None , _ve_neg_error_ .__doc__ ) 
VE.errors    = property ( _ve_errors_    , None , None , _ve_errors_    .__doc__ ) 

# =============================================================================
from random import gauss as _gauss     
# =============================================================================
## get the (gaussian) random number according to parameters
#
#  @code
#    >>> v = ...  ## the number with error
#
#    ## get 100 random numbers 
#    >>> for i in range ( 0, 100 ) : print v.gauss()
#    
#    ## get only non-negative numbers 
#    >>> for j in range ( 0, 100 ) : print v.gauss( lambda s : s > 0 )
#
#  @endcode
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2013-08-10
# 
def _ve_gauss_ ( s , accept = lambda a : True , nmax = 1000 ) : 
    """ Get the gaussian random number
    >>> v = ...  ## the number with error
    ## get 100 random numbers 
    >>> for i in range ( 0, 100 ) : print v.gauss()    
    ## get only non-negative numbers 
    >>> for j in range ( 0, 100 ) : print v.gauss( lambda s : s > 0 )
    """
    #
    if 0 >= s.cov2() or iszero ( s.cov2 () ) : return s.value() ## return
    #
    v  = s.value ()
    e  = s.error ()
    c2 = s.cov2  () 
    #
    for i in range ( nmax  ) :
        r = _gauss  ( v , e ) 
        if accept   ( r     ) : return r 
        
    logger.warning("Can'n generate proper random number %s" % s )
    return v

# =============================================================================
## generate poisson random number according to parameters 
#  @code
#    >>> v = ...  ## the number with error
#
#    ## get 100 random numbers 
#    >>> for i in range ( 0, 100 ) : print v.poisson ( fluctuate = True )
#    
#    ## get only odd numbers 
#    >>> for j in range ( 0, 100 ) : print v.poisson ( fluctuate = True , accept = lambda s : 1 ==s%2 )
#
#    ## do not fluctuate the mean of poisson:    
#    >>> for j in range ( 0, 100 ) : print v.poisson ( fluctuate = False  )
#
#  @endcode
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2013-08-10   
def _ve_poisson_ ( s , fluctuate , accept = lambda s : True ) :
    """ Generate poisson random number according to parameters 
    >>> v = ...  ## the number with error    
    ## get 100 random numbers 
    >>> for i in range ( 0, 100 ) : print v.poisson()    
    ## get only odd numbers 
    >>> for j in range ( 0, 100 ) : print v.poisson ( accept = lambda s : 1 ==s%2 )    
    ## do not fluctuate the mean of poisson:    
    >>> for j in range ( 0, 100 ) : print v.poisson ( fluctuate = False  )
    """
    s = VE( s ) 
    v = s.value() 
    if v < 0 and not fluctuate : raise TypeError ( 'Negative mean without fluctuations (1)' )
    if v < 0 and s.cov2() <= 0 : raise TypeError ( 'Negative mean without fluctuations (2)' )

    e = s.error() 
    if v < 0 and abs(v) > 3 * e  :
        logger.warning ( "Very inefficient mean fluctuations: %s" % s ) 

    mu = v
    if fluctuate :
        mu = s.gauss ()
        while mu < 0 :
            mu = s.gauss ()
    
    return _poisson ( mu ) 

VE.gauss   = _ve_gauss_
VE.poisson = _ve_poisson_ 

# ===================================================================================
## Formats for nice printout of the ValueWithError object  ( string + exponent)
#  @code
#  fmt , fmtv , fmte , expo = fmt_pretty_ve ( number ) 
#  @endcode
#  @return nice string and the separate exponent 
def fmt_pretty_ve ( value               , * , 
                    width       = 6     ,
                    precision   = 4     ,
                    parentheses = True  ,
                    with_sign   = True  ,
                    latex       = False ) :
    """ Formats for nice printout of the ValueWithError object  ( string + exponent)
    >>> fmt , fmtv , fmte , expo = fmt_pretty_ve ( number ) 
    """
    if not isinstance ( value , VE ) : raise TypeError ( "Invalid `value' parameter: %s" % typename ( value ) ) 
    ## decode object           
    v , e = value.value () , max ( 0 , value.error () )
    from ostap.logger.pretty import fmt_pretty_error 
    return fmt_pretty_error ( v , e ,
                              width       = width       ,
                              precision   = precision   ,
                              parentheses = parentheses ,
                              with_sign   = with_sign   ,
                              latex       = latex       )

# ===================================================================================
## Formats for nice printout of the Interval object  ( string + exponent)
#  @code
#  fmt , expo = fmt_pretty_interval ( number ) 
#  @endcode
#  @return nice string and the separate exponent 
def fmt_pretty_interval ( value               , * , 
                          width       = 6     ,
                          precision   = 4     ,
                          with_sign   = True  ,
                          latex       = False ) :
    """ Formats for nice printout of the ValueWithError object  ( string + exponent)
    >>> fmt , expo = fmt_pretty_interval ( number ) 
    """
    if not isinstance ( value , Interval ) : raise TypeError ( "Invalid `value' parameter: %s" % typename ( value ) ) 
    ## decode object
    l , h = value 
    from ostap.logger.pretty import fmt_pretty_values 
    return fmt_pretty_values ( l , h , 
                               width       = width       ,
                               precision   = precision   ,
                               with_sign   = with_sign   ,
                               latex       = latex       )

# ===================================================================================
## Formats for nice printout of the ValueRange object  ( string + exponent)
#  @code
#  fmt , expo = fmt_pretty_value_range ( number ) 
#  @endcode
#  @return nice string and the separate exponent 
def fmt_pretty_value_range ( value               , * , 
                             width       = 6     ,
                             precision   = 4     ,
                             with_sign   = True  ,
                             latex       = False ) :
    """ Formats for nice printout of the ValueRange object  ( string + exponent)
    >>> fmt , expo = fmt_pretty_value_range ( number ) 
    """
    if not isinstance ( value , VR ) : raise TypeError ( "Invalid `value' parameter: %s" % typename ( value ) ) 
    ## decode object
    v , l , h = value 
    from ostap.logger.pretty import fmt_pretty_values 
    return fmt_pretty_values ( v , l , h , 
                               width       = width       ,
                               precision   = precision   ,
                               with_sign   = with_sign   ,
                               latex       = latex       )

# =============================================================================
## Formats for nice printout of several ValueWithError object  ( string + exponent)
#  @code
#  fmt , fmtv , fmte , expo = fmt_pretty_ves ( number1 , number2  , number3  ) 
#  @endcode
#  @return nice string and the separate exponent 
def fmt_pretty_ves ( *values   , 
                     width       = 6     ,
                     precision   = 4     ,
                     parentheses = True  ,
                     with_sign   = True  ,
                     latex       = False ) :
    """ Formats for nice printout of several ValueWithError objects  ( string + exponent)
    >>> fmt , fmtv , fmte , expo = fmt_pretty_ves ( v1 , v2 , ... ) 
    """
    assert 2 <= len ( values ) and all ( isinstance ( v , VE ) for v in values ) , \
        "Invalid `value' parameter: %s" % typename ( values )
    
    ## decode object 
    vmean = sum ( float ( v ) for v in values )
    cov2  = max ( v.cov2()    for v in values )
    cov2  = max ( cov2 , sum ( ( v.value() - vmean ) ** 2  for v in values ) / len ( values ) )
    value = VE  ( vmean , cov2 ) 
    return fmt_pretty_ve ( value ,
                           width       = width       ,  
                           precision   = precision   ,                           
                           parentheses = parentheses ,
                           with_sign   = with_sign   ,
                           latex       = latex       )
# =============================================================================

# =============================================================================
## nice printout of the ValueWithError object  ( string + exponent)
#  @code
#  s , expo = pretty_ve ( number ) 
#  @endcode
#  @return nice string and the separate exponent 
def pretty_ve ( value               , * , 
                width       = 7     ,
                precision   = 5     ,
                with_sign   = True  , 
                parentheses = True  ,
                latex       = False ,
                PDG         = False ,
                strip       = False ) :
    """ Nice printout of the ValueWithError object  ( string + exponent)
    - return nice stirng and the separate exponent 
    >>> s , expo = pretty_ve ( number ) 
    """
    if not isinstance ( value , VE ) : raise TypeError ( "Invalid `value' parameter: %s" % typename ( value ) ) 
    ## decode object
    v , e =  value.value () , max ( 0 , value.error () )
    
    if PDG :
        import ostap.utils.pdg_format as pdg
        return pdg.pdg_format_ ( v , e , latex = latex ) 
        
    ## delegate
    from ostap.logger.pretty import pretty_error 
    return pretty_error ( v , e ,
                          width       = width       ,
                          precision   = precision   ,
                          with_sign   = True        , 
                          parentheses = parentheses ,
                          latex       = latex       ,
                          strip       = strip       )


# =============================================================================
## nice printout of the Interval object  ( string + exponent)
#  @code
#  s , expo = pretty_interval ( number ) 
#  @endcode
#  @return nice string and the separate exponent 
def pretty_interval ( value               , * , 
                      width       = 7     ,
                      precision   = 5     ,
                      with_sign   = True  , 
                      parentheses = True  ,
                      latex       = False ,
                      strip       = False ) :
    """ Nice printout of the Interval object  ( string + exponent)
    - return nice stirng and the separate exponent 
    >>> s , expo = pretty_interval ( number ) 
    """
    if not isinstance ( value , Interval ) : raise TypeError ( "Invalid `value' parameter: %s" % typename ( value ) )
    ##
    fmt , expo = fmt_pretty_interval ( value       = value       ,
                                       width       = width       ,
                                       precision   = precision   ,
                                       with_sign   = with_sign   , 
                                       latex       = latex       )
    ## unpack 
    l , h = value
    if expo :
        l = l / 10 ** expo 
        h = h / 10 ** expo
    ##
    l = fmt % l 
    h = fmt % h
    ##
    if parentheses : result = '(%s,%s)' % ( l , h )
    else           : result = '%s,%s'   % ( l , h )
    # 
    return result , expo 

# =============================================================================
## nice printout of the ValueRange object  ( string + exponent)
#  @code
#  s , expo = pretty_value_range( number ) 
#  @endcode
#  @return nice string and the separate exponent 
def pretty_value_range ( value               , * , 
                         width       = 7     ,
                         precision   = 5     ,
                         with_sign   = True  , 
                         parentheses = True  ,
                         latex       = False ,
                         strip       = False ) :
    """ Nice printout of the ValueRange object  ( string + exponent)
    - return nice stirng and the separate exponent 
    >>> s , expo = pretty_value_range ( number ) 
    """
    if not isinstance ( value , VR ) : raise TypeError ( "Invalid `value' parameter: %s" % typename ( value ) )
    ##
    fmt , expo = fmt_pretty_value_range ( value       = value       ,
                                          width       = width       ,
                                          precision   = precision   ,
                                          with_sign   = with_sign   , 
                                          latex       = latex       )
    ## unpack 
    v , l , h = value
    if expo :
        v = v / 10 ** expo 
        l = l / 10 ** expo 
        h = h / 10 ** expo
    ##
    v = fmt % v 
    l = fmt % l 
    h = fmt % h
    ##
    if parentheses : result = '(%s,low=%s,high=%s)' % ( v , l , h )
    else           : result = '%s,low=%s,high=%s'   % ( v , l , h )
    # 
    return result , expo 

pretty_vr = pretty_value_range

# =============================================================================
## nice ready-to-use printout of the ValueWithError object  ( string + exponent)
#  @code
#  result =  nice_ve ( number ) 
#  @endcode
#  @return nice string 
def nice_ve ( value               , * , 
              width       = 7     ,
              precision   = 5     ,
              with_sign   = True  , 
              parentheses = True  ,
              latex       = False ,
              PDG         = False ,
              strip       = False ) :
    """ Nice ready-to-use printout of the ValueWithError object  ( string + exponent)
    >>> result =  nice_ve ( number ) 
    """
    result, expo = pretty_ve ( value                     ,
                               width       = width       ,
                               precision   = precision   ,
                               with_sign   = with_sign   , 
                               parentheses = parentheses ,
                               latex       = latex       ,
                               PDG         = PDG         )
    
    from ostap.logger.pretty import format_pow10 
    if   expo and latex : result = '%s %s 10^{%+d}' % ( result , '\\times' , expo                  )
    elif expo           : result = '%s %s %s'       % ( result , times     , format_pow10 ( expo ) )
    ##
    return result.strip() if strip else result 

# =============================================================================
## nice ready-to-use printout of the Interval object  ( string + exponent)
#  @code
#  result =  nice_interval ( number ) 
#  @endcode
#  @return nice string 
def nice_interval ( value               , * , 
                    width       = 7     ,
                    precision   = 5     ,
                    with_sign   = True  , 
                    parentheses = True  ,
                    latex       = False ,
                    strip       = False ) :
    """ Nice ready-to-use printout of the Interval object  ( string + exponent)
    >>> result =  nice_interval ( number ) 
    """    
    result, expo = pretty_interval ( value                     ,
                                     width       = width       ,
                                     precision   = precision   ,
                                     with_sign   = with_sign   , 
                                     parentheses = parentheses ,
                                     latex       = latex       )
    
    from ostap.logger.pretty import format_pow10 
    if   expo and latex : result = '%s %s 10^{%+d}' % ( result , '\\times' , expo                  )
    elif expo           : result = '%s %s %s'       % ( result , times     , format_pow10 ( expo ) )
    ##
    return result.strip() if strip else result 

# =============================================================================
## nice ready-to-use printout of the ValueRange object  ( string + exponent)
#  @code
#  result =  nice_value_range( number ) 
#  @endcode
#  @return nice string 
def nice_value_range ( value               , * , 
                       width       = 7     ,
                       precision   = 5     ,
                       with_sign   = True  , 
                       parentheses = True  ,
                       latex       = False ,
                       strip       = False ) :
    """ Nice ready-to-use printout of the ValueRange object  ( string + exponent)
    >>> result =  nice_value_range ( number ) 
    """    
    result, expo = pretty_value_range  ( value                     ,
                                         width       = width       ,
                                         precision   = precision   ,
                                         with_sign   = with_sign   , 
                                         parentheses = parentheses ,
                                         latex       = latex       )
    
    from ostap.logger.pretty import format_pow10 
    if   expo and latex : result = '%s %s 10^{%+d}' % ( result , '\\times' , expo                  )
    elif expo           : result = '%s %s %s'       % ( result , times     , format_pow10 ( expo ) )
    ##
    return result.strip() if strip else result 


nice_vr = nice_value_range

def _ve_str_       ( ve ) : return nice_ve       ( ve , precision = 3 , width = 4 ) 
def _interval_str_ ( ve ) : return nice_interval ( ve , precision = 3 , width = 4 ) 
def _vr_str_       ( ve ) : return nice_vr       ( ve , precision = 3 , width = 4 ) 

Ostap.Math.ValueWithError .__str__  = _ve_str_
Ostap.Math.ValueWithError .__repr__ = _ve_str_
Ostap.Math.Interval       .__str__  = _interval_str_
Ostap.Math.Interval       .__repr__ = _interval_str_
Ostap.Math.ValueRange     .__str__  = _vr_str_
Ostap.Math.ValueRange     .__repr__ = _vr_str_


# ==============================================================================
Ostap.Math.ValueWithError.pretty_print = pretty_ve 
Ostap.Math.ValueWithError.nice_print   = nice_ve 
Ostap.Math.Interval      .pretty_print = pretty_interval 
Ostap.Math.Interval      .nice_print   = nice_interval 
Ostap.Math.ValueRange    .pretty_print = pretty_value_range 
Ostap.Math.ValueRange    .nice_print   = nice_value_range

# ====================================================================================
## make a rounding according to PDG prescription
#  @see http://pdg.lbl.gov/2010/reviews/rpp2010-rev-rpp-intro.pdf
#  @see section 5.3 of doi:10.1088/0954-3899/33/1/001
#  
#  The basic rule states that if the three highest order digits of the error
#  lie between 100 and 354, we round to two significant digits. If they lie between
#  355 and 949, we round to one significant digit. Finally,
#   if they lie between 950 and 999, we round up to 1000 and keep two significant digits.
#  In all cases, the central value is given with a precision that matches that of the error.
#
#  @code
#  ve  = VE( ...
#  vr  = ve.pdg()
#  print ' Rounded value with error is  %s ' % vr 
#  @endcode
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date 2015-07-20 
def _ve_pdg_ ( ve ) :
    """ Make a rounding according to PDG prescription
    @see http://pdg.lbl.gov/2010/reviews/rpp2010-rev-rpp-intro.pdf
    @see section 5.3 of doi:10.1088/0954-3899/33/1/001
      
    Quote:
    The basic rule states that if the three highest order digits of the error
    lie between 100 and 354, we round to two significant digits. If they lie between
    355 and 949, we round to one significant digit. Finally,
    if they lie between 950 and 999, we round up to 1000 and keep two significant digits.
    In all cases, the central value is given with a precision that matches that of the error.

    >>> ve  = VE( ...
    >>> vr  = ve.pdg()
    >>> print 'Rounded value with error is  %s ' % vr
    """
    #
    from ostap.utils.pdg_format import pdg_round 
    v , e  = pdg_round  ( ve.value() , ve.error() )
    # 
    return VE ( v , e * e )


# =============================================================================
## Round value/error accoridng to PDG prescription and format it for print
#  @see http://pdg.lbl.gov/2010/reviews/rpp2010-rev-rpp-intro.pdf
#  @see section 5.3 of doi:10.1088/0954-3899/33/1/001
#  
#  The basic rule states that if the three highest order digits of the error
#  lie between 100 and 354, we round to two significant digits. If they lie between
#  355 and 949, we round to one significant digit. Finally,
#   if they lie between 950 and 999, we round up to 1000 and keep two significant digits.
#  In all cases, the central value is given with a precision that matches that of the error.
#
#  @code
#  ve = VE( ... ) 
#  print ' Rounded value/error is %s ' % ve.pdg_format ()
#  @endcode
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date 2015-07-20 
def _ve_pdg_format_ ( ve , latex = False ) :
    """ Round value/error according to PDG prescription and format it for print
    @see http://pdg.lbl.gov/2010/reviews/rpp2010-rev-rpp-intro.pdf
    @see section 5.3 of doi:10.1088/0954-3899/33/1/001
      
    Quote:
    The basic rule states that if the three highest order digits of the error
    lie between 100 and 354, we round to two significant digits. If they lie between
    355 and 949, we round to one significant digit. Finally,
    if they lie between 950 and 999, we round up to 1000 and keep two significant digits.
    In all cases, the central value is given with a precision that matches that of the error.
    
    >>> ve = VE(... ) 
    >>> print ( ' Rounded value/error is %s ' % ve.pdg_format () )
    """
    from ostap.utils.pdg_format import pdg_format      
    return pdg_format ( ve.value () , ve.error() , latex = latex ) 

VE.pdg        = _ve_pdg_
VE.pdg_format = _ve_pdg_format_ 


# ==============================================================================
## iterator for unpacking interval
#  @code
#  interval = ...
#  low ,high = interval 
#  @endcode
#  @see Ostap::Math::Interval 
def _interval_iter_ ( v ) :
    """ Iterator for unpacking interval
    - see `Ostap.Math.Interval`
    >>> interval = ...
    >>> low ,high = interval
    """
    yield v.low  ()
    yield v.high ()

# ==============================================================================
## iterator for unpacking ValueRange 
#  @code
#  vrng = ...
#  value , low ,high = vrng 
#  @endcode 
#  @see Ostap::Math::ValueRange 
def _vr_iter_ ( v ) :
    """ Iterator for unpacking ValueRange 
    - see `Ostap.Math.ValueRange`
    >>> vrng = ...
    >>> value , low ,high = vrng 
    """
    yield v.value ()
    yield v.low   ()
    yield v.high  ()
    
Interval.__iter__ = _interval_iter_
VR      .__iter__ = _vr_iter_

# ==============================================================================
## factory for unpickling of <code>Ostap::Math::ValueWithError</code>
#  @see Ostap::Math::ValueWithError
def ve_factory ( value , cov2 ) :
    """ Factory for unpickling of <code>Ostap::Math::ValueWithError</code>
    - see Ostap::Math::ValueWithError
    """
    return VE ( value , cov2 ) 
    
# =============================================================================
## reduce <code>Ostap::Math::ValueWithError</code>
#  @see Ostap::Math::ValueWithError
def ve_reduce ( v ) :
    """ Reduce `Ostap.Math.ValueWithError`
    - see Ostap.Math.ValueWithError
    """
    return ve_factory , ( v.value() , v.cov2() )

# ==============================================================================
## factory for unpickling of <code>Ostap::Math::Interval</code>
#  @see Ostap::Math::Interval 
def interval_factory ( low , high ) :
    """ Factory for unpickling of <code>Ostap::Math::Interval</code>
    - see Ostap::Math::Interval
    """
    return  Interval ( low , high ) 
    
# =============================================================================
## reduce <code>Ostap::Math::Interval</code>
#  @see Ostap::Math::Interval
def interval_reduce ( v ) :
    """ Reduce `Ostap.Math.Interval`
    - see Ostap.Math.Interval
    """
    return interval_factory , ( v.low () , v.high () )

# ==============================================================================
## factory for unpickling of <code>Ostap::Math::ValueRange</code>
#  @see Ostap::Math::ValueRange 
def vr_factory ( value , low , high ) :
    """ Factory for unpickling of <code>Ostap::Math::ValueRange</code>
    - see Ostap::Math::ValueRange
    """
    return VR ( value , low , high ) 
    
# =============================================================================
## reduce <code>Ostap::Math::ValueRange</code>
#  @see Ostap::Math::ValueRange
def vr_reduce ( v ) :
    """ Reduce `Ostap.Math.ValueRange`
    - see Ostap.Math.ValueRange 
    """
    return vr_factory , ( v.value() , v.low() , v.high () )


Ostap.Math.ValueWithError .__reduce__ = ve_reduce
Ostap.Math.Interval       .__reduce__ = interval_reduce
Ostap.Math.ValueRange     .__reduce__ = vr_reduce

# =============================================================================
## decorated classes 
_decorated_classes_  = (
    Ostap.Math.ValueWithError         ,
    Ostap.Math.ValueWithError.Vector  ,
    Ostap.Math.Point3DWithError       ,
    Ostap.Math.Vector3DWithError      ,
    Ostap.Math.LorentzVectorWithError ,
    ##
    Ostap.Math.Interval               ,
    Ostap.Math.ValueRange             )

# =============================================================================

# =============================================================================
## decorated methods 
_new_methods_ = (
    VE.Vector  . __str__   ,
    VE.Vector  . __repr__  , 
    VVE.Vector . __str__   ,
    VVE.Vector . __repr__  , 
    VVE.Vector . __len__   , 
    VE . b2s               , 
    VE . B2S               , 
    VE . purity            ,  
    VE . punzi             ,  
    VE . precision         , 
    VE . prec              , 
    VE . FoM               , 
    VE . FoM1              , 
    VE . FoM2              , 
    VE . background        , 
    VE . __lt__            ,
    VE . __le__            , 
    VE . __gt__            , 
    VE . __ge__            , 
    VE . __eq__            , 
    VE . __ne__            , 
    VE . __hash__          , 
    VE . minmax            ,
    VE . gauss             , 
    VE . poisson           ,
    VE . pretty_print      ,
    ##
    VE       . __reduce__  ,
    Interval . __reduce__  ,
    VR       . __reduce__  ,
    ##
    Interval .__iter__     , 
    VR       .__iter__     , 
   )

# =============================================================================
if '__main__' == __name__ :
    
    from ostap.utils.docme  import docme
    docme ( __name__ , logger = logger )
    
    a = VE(100,100)
    b = VE(400,400)
    
    logger.info ( 'a=%s, b=%s' % ( a , b ) )
    
    logger.info ( 'a+b         %s' % ( a + b ) )
    logger.info ( 'a-b         %s' % ( a - b ) )
    logger.info ( 'a*b         %s' % ( a * b ) )
    logger.info ( 'a/b         %s' % ( a / b ) )
    logger.info ( 'a/(a+b)     %s' % ( a.frac ( b ) ) )
    logger.info ( '(a-b)/(a+b) %s' % ( a.asym ( b ) ) )

    logger.info ( 80*'*')
    
# =============================================================================
##                                                                      The END
# =============================================================================
