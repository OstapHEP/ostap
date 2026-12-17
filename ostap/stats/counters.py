#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file
#  @see Ostap::StatEntity
#  @see Ostap::WStatEntity
#  @see Ostap::NStatEntity
#  @author Vanya BELYAEV Ivan.Belyaev@nikhef.nl
#  @date 2009-09-12
# =============================================================================
""" Simple counters 
"""
# =============================================================================
__author__  = "Vanya BELYAEV Ivan.Belyaev@nikhef.nl"
__date__    = "2009-09-12"
__version__ = ""
# =============================================================================
__all__     = (
    'SE'             , ## simple smart counter (1-bi histo)      C++ Ostap::StatEntity 
    'WSE'            , ## simple smart counter with weight :     C++ Ostap::WStatEntity 
    'NSE'            , ## simple smart running counter     :     C++ Ostap::NStatEntity
    'EE'             , ## simple (binomial)   efficiency counter C++ Ostap::EffEntity
    'WEE'            , ## weighted versiso of efficiency counter C++ Ostap::WEffEntity
    ## 
    'EffCounter'     , ## simple counter for efficiency
    'ECDF'           , ##          empirical cumulative distribution function 
    'WECDF'          , ## weighted empirical cumulative distribution function
    ##
    'table_counters' , ## make table of counters
    ) 
# =============================================================================
from   ostap.math.ve          import Ostap, VE
from   ostap.math.math_base   import std, isequal, isequalf, iszero
from   ostap.utils.core       import typename 
from   ostap.core.ostap_types import ( dictlike_types , sequence_types ,
                                       integer_types  , sized_types    )
from   ostap.logger.symbols   import times 
import ROOT, cppyy, math, sys  
# =============================================================================
_new_methods_ = []
# =============================================================================
SE    = Ostap.StatEntity 
WSE   = Ostap.WStatEntity 
NSE   = Ostap.NStatEntity 
EE    = Ostap.EffEntity
WEE   = Ostap.WEffEntity

# =============================================================================
# minor decoration for StatEntity 
# ============================================================================= 
if not hasattr ( SE , 'cpp_sum'  ) : 
    _cpp_sum_se = SE.sum
    SE.cpp_sum  = _cpp_sum_se 
    
if not hasattr ( SE , 'cpp_mean' ) : 
    _cpp_mean_se = SE.mean
    SE.cpp_mean  = _cpp_mean_se 

SE. sum     = lambda s : VE ( s.cpp_sum  () , s.sum2    ()      )
SE. minmax  = lambda s :    ( s.min      () , s.max     ()     ) 
SE. mean    = lambda s : VE ( s.cpp_mean () , s.meanErr () **2 )

# ==============================================================================
## Update the counter
#  @code
#  >>> cnt  = ...
#  >>> cnt += value
#  @endcode
def _se_iadd_ ( self , other ) :
    """ Update the counter
    >>> cnt  = ...
    >>> cnt += value 
    """
    return self.add ( other )

# ==============================================================================
## Update the counter
#  @code
#  >>> cnt  = ...
#  >>> cnt -= value
#  @endcode
def _se_isub_ ( self , other ) :
    """ Update the counter
    >>> cnt  = ...
    >>> cnt -= value 
    """
    return self.add ( -other )

# ==============================================================================
## add two counters
#  @code
#  >>> cnt1 = ...
#  >>> cnt2 = ...
#  >>> cnt  = cnt1 +  cnt2 
#  @endcode
def _se_add_ ( self , other ) :
    """ Update the counter
    >>> cnt  = ...
    >>> cnt += value 
    """
    r  = SE ( self )
    r.add ( other )
    return r

# ==============================================================================
## add two counters
#  @code
#  >>> cnt1 = ...
#  >>> cnt2 = ...
#  >>> cnt  = cnt1 +  cnt2 
#  @endcode
def _wse_add_ ( self , other ) :
    """ Update the counter
    >>> cnt  = ...
    >>> cnt += value 
    """
    r = WSE ( self )
    r.add ( other )
    return r
# =============================================================================

SE  .__iadd__ =  _se_iadd_
SE  .__add__  =  _se_add_
WSE .__add__  = _wse_add_

# ==============================================================================
## numbers are close enough?
def closef ( a , b , N = 1000 ) :
    return ( a == b ) or isequalf ( a , b ) or abs ( a - b ) * N <= abs ( a ) + abs ( b )
    
# =============================================================================
## equal counters?
def _se_eq_ ( s1 , s2 ) :
    """ Numerically equal counters?"""
    ##
    if not isinstance ( s2 , SE ) : return NotImplemented
    ## 
    ## closef   ( s1.mu2 () , s2.mu2 () ) and \
    return s1.n     () == s2.n   ()           and \
           isequalf ( s1.mu  () , s2.mu  () ) and \
           isequalf ( s1.mu2 () , s2.mu2 () ) and \
           s1.min () == s2.min ()             and \
           s1.max () == s2.max ()
# =============================================================================
## non-equal counters?
def _se_ne_ ( s1 , s2 ) :
    """ Numerically non-equal counters?
    """
    if not isinstance ( s2 , SE ) : return NotImplemented 
    return not ( s1 == s2 )

SE.__eq__ = _se_eq_
SE.__ne__ = _se_ne_

_new_methods_ += [
    SE.sum       ,
    SE.mean      ,
    SE.minmax    ,
    SE.__add__   ,
    SE.__iadd__  ,    
    SE.__isub__  ,    
    SE.__eq__    , 
    SE.__ne__    ,
    ]

# =============================================================================
## equal counters?
def _wse_eq_ ( s1 , s2 ) :
    """ Numerically equal counters?
    """
    ##
    if not isinstance ( s2 , WSE ) : return NotImplemented
    ##
    ## closef     ( s1.mu2 () , s2.mu2 () ) and \
    return s1.n       () == s2.n       ()       and \
           isequalf   ( s1.mu  () , s2.mu  () ) and \
           isequalf   ( s1.mu2 () , s2.mu2 () ) and \
           s1.weights () == s2.weights ()       and \
           s1.values  () == s2.values  ()

# =============================================================================
## non-equal counters?
def _wse_ne_ ( s1 , s2 ) :
    """ Numerically non-equal counters?
    """
    ##
    if not isinstance ( s2 , WSE ) : return NotImplemented
    ##    
    return not ( s1 == s2 )

WSE.__eq__ = _wse_eq_
WSE.__ne__ = _wse_ne_

# =============================================================================
# minor decoration for WStatEntity 
# ============================================================================= 
if not hasattr ( WSE , 'cpp_sum'  ) : 
    _cpp_sum_wse = WSE.sum
    WSE.cpp_sum  = _cpp_sum_wse

if not hasattr ( WSE , 'cpp_mean' ) : 
    _cpp_mean_wse = WSE.mean
    WSE.cpp_mean  = _cpp_mean_wse
    
WSE. sum     = lambda s : VE ( s.cpp_sum  () , s.wsum2()      )
WSE. mean    = lambda s : VE ( s.cpp_mean () , s.meanErr()**2 )
WSE. minmax  = lambda s : ( s.min  () , s. max () ) ## value  min/max 
WSE.vminmax  = lambda s : ( s.min  () , s. max () ) ## value  min/max 
WSE.wminmax  = lambda s : ( s.wmin () , s.wmax () ) ## weight min/max 

_new_methods_ += [
    WSE.sum         ,
    WSE.mean        ,
    WSE. minmax     ,
    WSE.vminmax     ,
    WSE.wminmax     ,
    WSE.__add__     ,
    WSE.__eq__      ,
    WSE.__ne__      ,
]

# =============================================================================
## Count iterable
#  @code
#  c = SE.count ( [1,2,3,4] )  
#  @endcode
def se_count ( values ) :
    """ Count iterable
    >>> c = SE.count ( [1,2,3,4] )  
    """
    cnt = SE ()
    for v in values : cnt.add ( v ) 
    return cnt
SE.count = staticmethod ( se_count )

_new_methods_ += [
    SE.count ,
]

# ============================================================================== 
## Build the single row from the counter 
def cnt_row ( counter , key = '' ) :
    """ Build the single row from the SE-counter 
    """
    mean        = counter.mean   ()
    rms         = counter.rms    ()
    minv, maxv  = counter.minmax () 
    vsum        = counter.sum    ()    
    nEff        = counter.nEff   ()

    from ostap.logger.pretty  import pretty_float, fmt_pretty_values, format_pow10 

    if isinstance ( nEff , integer_types ) : nEff , expo0 = '%d' % nEff , 0 
    else                                   : nEff , expo0 = pretty_float ( nEff )

    vsum , expo1  = vsum.pretty_print ( parentheses = False , precision = 4 ) 
    mean , expo2  = mean.pretty_print ( parentheses = False , precision = 4 ) 
    rms  , expo3  = pretty_float      ( rms                 , precision = 4 )
    fmtx , expo4  = fmt_pretty_values ( minv , maxv         , precision = 4 , with_sign = True )
    
    mnmx          = '%s/%s' % ( fmtx , fmtx )
    if expo4 : scale = 1.0/(10**expo4)
    else     : scale = 1 
    mnmx = mnmx % ( minv * scale , maxv * scale  )

    from   ostap.logger.symbols   import times
    
    return '%s' % key , \
        nEff  , ( '[%s]' % format_pow10 ( expo0 ) ) if expo0 else ''  , \
        vsum  , ( '[%s]' % format_pow10 ( expo1 ) ) if expo1 else ''  , \
        mean  , ( '[%s]' % format_pow10 ( expo2 ) ) if expo2 else ''  , \
        rms   , ( '[%s]' % format_pow10 ( expo3 ) ) if expo3 else ''  , \
        mnmx  , ( '[%s]' % format_pow10 ( expo4 ) ) if expo4 else '' 

# =============================================================================
## Build 1 or 3 rows in the table for the counter :
def cnt_rows ( cnt , key = '' ) :
    """ Build 1 or 3 rows in the table for the counter """
    
    if   isinstance ( cnt , WSE ) :
        weights = cnt.weights () 
        trivial = weights.min() == 1 and weights.max() == 1
        name    = '%s' % key if key else ''
        if trivial : name += " trivial"
        result  = cnt_row ( cnt , name ) ,
        if trivial : return result 
        return result + ( cnt_row ( cnt.values  () , ( '%s/values'  %   key ) if key else 'values'  ) , \
                          cnt_row ( cnt.weights () , ( '%s/weights' %   key ) if key else 'weights' ) , 
                          cnt_row ( cnt.vtimesw () , ( '%s/v %s w'  % ( key , times ) if key else 'v %s w' % times ) ) ) 
    
    elif isinstance ( cnt , NSE ) :
        return \
            cnt_row ( cnt             , ( '%s'         % key ) if key else ''       ) , \
            cnt_row ( cnt.counter1 () , ( '%s/first'   % key ) if key else 'first'  ) , \
            cnt_row ( cnt.counter2 () , ( '%s/second'  % key ) if key else 'second' ) ,
    
    return cnt_row ( cnt  , '%s' % key  ) , 
    
VSE  = std.vector(SE)
VWSE = std.vector(WSE)
counter_types = SE, WSE, NSE 
# =============================================================================
## Make table of counters
#  @code
#  counters = .... ## sequence or mapping for counters
#  table    = table_counters ( counters , prrefix = '# ' )
#  logger.info ( 'Table is \n%s' % table )
#  @endcode
def table_counters ( counters , prefix = '' , title = '' , style = None ) :
    """ Make table of counters
    >>> counters = .... ## sequence or mapping for counters
    >>> table     = counters_table ( counters , prrefix = '# ' )
    >>> logger.info ( 'Table is \n%s' % table )
    """
                              
    if   isinstance ( counters , dictlike_types ) and \
         all ( isinstance ( v  , counter_types  ) for v in counters.values() ) : pass
    
    elif isinstance ( counters , sequence_types ) and \
         isinstance ( counters , sized_types )    and \
         all ( isinstance ( v  , counter_types  ) for v in counters  ) :
        
        cnts = {}
        n = len ( counters )
        from ostap.logger.symbols import labels 
        for l , c in zip ( labels ( n ) , counters ) : cnts [ l ] = c
        counters = cnts 
    
    elif isinstance ( counters , sequence_types ) and \
         all ( isinstance ( v  , counter_types  ) for v in counters  ) :
        
        cnts = {}
        for c , i  in enumerate ( counters , start = 1 ) : cnts [ i ] = c
        counters = cnts 
        
    elif isinstance ( counters , counter_types ) :
        
        counters = { 1 : counters }
        
    ## vectors of counters 
    elif  isinstance ( counters , ( VSE , VWSE ) ) :        
        cnts = tuple ( v for v in counters )
        return table_counters ( cnts , prefix = prefix , title = title , style = style )
    
    else :
        
        raise TypeError ( "counter_table: Invalid type for 'counters' %s" % typename ( counters ) )

    from   ostap.logger.symbols  import sum_symbol, rms_symbol  
    rows = [ ( 'Counter'  ,        \
               '#'        , 'unit' , 
               sum_symbol , 'unit' , 
               'mean'     , 'unit' ,
               rms_symbol , 'unit' , 
               'min/max'  , 'unit' ) ]
    
    for key in counters :
        cnt = counters [ key ]        
        for row in cnt_rows ( cnt , key ) : rows.append ( row )
        
    import ostap.logger.table as T
    rows  = T.remove_empty_columns ( rows ) 
    title = title if title else 'Table of %d counters' % len ( counters ) 
    table = T.table ( rows , prefix = prefix , title = title , alignment = "lcccccccccccc" , style = style )
    #
    return table 

# =============================================================================
SE   .__repr__ = lambda s : table_counters ( { '' : s } , title = 'Counter' )
SE   .__str__  = lambda s : table_counters ( { '' : s } , title = 'Counter' )  
NSE  .__repr__ = lambda s : table_counters ( { '' : s } , title = 'Counter' )
NSE  .__str__  = lambda s : table_counters ( { '' : s } , title = 'Counter' )  

# ============================================================================

# ============================================================================
## nice print for Ostap::EffEntity 
def _ee_table_ ( cnt              ,
                 title     = ''   ,
                 prefix    = ''   ,
                 precision = 4    ,
                 width     = 6    ,
                 style     = None ) :
    """ Nice print for Ostap.EffEntity 
    """
    from   ostap.logger.symbols  import sum_symbol, eff_symbol        
    rows = [ ( '#' , '%s accepted' % sum_symbol , '%s rejected' % sum_symbol , '%s [%%]' % eff_symbol , '' ) ]
    
    e        = cnt.efficiency () * 100
    accepted = cnt.accepted   ()
    rejected = cnt.rejected   ()
    
    e , expo = e.pretty_print ( width = width , precision = precision , parentheses = False )
    n = '%d' % cnt.nEntries   ()
    
    from ostap.logger.pretty import format_pow10 
    row  = n , '%s' % accepted , '%s' % rejected , e , ( '[%s]' % format_pow10  ( expo ) ) if expo else '' 
    rows.append ( row )

    import ostap.logger.table as T
    rows = T.remove_empty_columns ( rows ) 
    if not title : title = 'Efficiency counter' 
    table = T.table ( rows , prefix = prefix , title = title , alignment = "cccccc" , style = style )
    #
    return table 

EE.table    = _ee_table_
EE.__str__  = _ee_table_
EE.__repr__ = _ee_table_

# ============================================================================
## nice print for Ostap::WEffEntity 
def _wee_table_ ( cnt              ,
                  title     = ''   ,
                  prefix    = ''   ,
                  precision = 4    ,
                  width     = 6    ,
                  style     = None ) :
    """ Nice print for Ostap.WEffEntity 
    """
    from   ostap.logger.symbols  import sum_symbol, eff_symbol 
    rows = [ ( '#' , '%s accepted' % sum_symbol , '' ,
               '%s rejected' % sum_symbol , '' ,  '%s [%%]' % eff_symbol , '' ) ]
    
    efficiency = cnt.efficiency   () * 100
    accepted   = cnt.accepted_sum ()
    rejected   = cnt.rejected_sum ()
    
    e , expo_e = efficiency.pretty_print ( width = width , precision = precision , parentheses = False )
    a , expo_a = accepted  .pretty_print ( width = width , precision = precision , parentheses = False )
    r , expo_r = rejected  .pretty_print ( width = width , precision = precision , parentheses = False )

    from ostap.logger.pretty import format_pow10 
    expo_e = '[%s]' % format_pow10 ( expo_e ) if expo_e else ''
    expo_a = '[%s]' % format_pow10 ( expo_a ) if expo_a else ''
    expo_r = '[%s]' % format_pow10 ( expo_r ) if expo_r else ''

    n   = '%d' % cnt.nEntries () 
    row = n , a , expo_a , r , expo_r , e , expo_e
    rows.append ( row )

    import ostap.logger.table as T
    rows = T.remove_empty_columns ( rows ) 
    if not title : title = '(W)Efficiency counter' 
    table = T.table ( rows , prefix = prefix , title = title , alignment = "cccccccccccc" , style = style )
    #
    return table 

WEE.table    = _wee_table_
WEE.__str__  = _wee_table_
WEE.__repr__ = _wee_table_

_new_methods_ += [
    SE    .__repr__   ,
    SE    .__str__    ,
    NSE   .__repr__   ,
    NSE   .__str__    ,
    table_counters    ,
    EE    . table     ,
    EE    .__repr__   ,
    EE    .__str__    , 
    WEE   .table      , 
    WEE   .__str__    , 
    WEE   .__repr__   ]
    
# ============================================================================
## Efficiency for Ostap::(W)EffEntity (as python property)
#  @code
#  cnt = ...
#  cnt.eff
#  @endcode
#  @see Ostap::EffEntity::efficiency
#  @see Ostap::EEffEntity::efficiency
def _ee_eff_ ( counter ) :
    """ Efficiency for `Ostap.(W)EffEntity` (as python property)
    >>> cnt = ...
    >>> cnt.eff
    - see `Ostap.EffEntity.efficiency`
    - see `Ostap.WEffEntity.efficiency`
    """
    return counter.efficiency () 

EE .eff     = property ( _ee_eff_  , None , None , _ee_eff_.__doc__ )
WEE.eff     = property ( _ee_eff_  , None , None , _ee_eff_.__doc__ )

_new_methods_ += [
    EE    .eff        , 
    WEE   .eff        ]
    ## 

# =============================================================================
WSE .__repr__ = lambda s : table_counters ( { '' : s } , title = 'Counter' )
WSE .__str__  = lambda s : table_counters ( { '' : s } , title = 'Counter' )  

VSE .__str__  = lambda s : table_counters ( s , title = 'Counters' )
VSE .__repr__ = lambda s : table_counters ( s , title = 'Counters' )
VWSE.__str__  = lambda s : table_counters ( s , title = 'Counters' )
VWSE.__repr__ = lambda s : table_counters ( s , title = 'Counters' )


_new_methods_ += [
    WSE.__repr__    ,
    WSE.__str__     ,
    ##
    VWSE.__repr__   ,
    VWSE.__str__    ,
    VSE .__repr__   ,
    VSE .__str__    ]

# ==============================================================================
## @class EffCounter
#  A primitive "efficiency" counter
#  - It keeps number of `accepted` and `rejected` entries
#  and allows to calcuale the (binomial) efficiency
#  @code
#  import random
#  cnt = EffCounter
#  for i in range ( 1000 ) :
#      x = random.uniform ( 0 , 1 ) 
#      cnt += ( x < 0.5 ) 
#  eff = cnt.eff 
#  @endcode 
class EffCounter(object):
    """ A primitive `efficiency' counter
    - It keeps number of `accepted` and `rejected` entries
    and allows to calcuale the (binomial) efficiency

    >>> import random
    >>> cnt = EffCounter
    >>> for i in range ( 1000 ) :
    ...     x = random.uniform ( 0 , 1 ) 
    ...     cnt += ( x < 0.5 )
    >>> eff = cnt.eff 
    """
    __slots__ = '__A' , '__R'
    # =========================================================================
    def __init__ ( self         ,
                   accepted = 0 ,
                   rejected = 0 ) :

        assert isinstance ( accepted , integer_types ) and 0 <= accepted , \
            "Invalid `accepted' value %s" % accepted
        assert isinstance ( rejected , integer_types ) and 0 <= rejected , \
            "Invalid `rejected' value %s" % rejected
        
        ## accepted 
        self.__A = accepted ## acccepted
        ## rejected          
        self.__R = rejected ## rejected 
    # =========================================================================
    @property
    def accepted ( self ) :
        """`accepted` : number of `accepted' cases (same as `success`)"""
        return self.__A
    # =========================================================================
    @property
    def rejected ( self ) :
        """`rejected` : number of `rejected' cases"""
        return self.__R
    @property
    def success  ( self ) :
        """`success` : number of `success' cases (same as `accepted')"""
        return self.accepted 
    # =========================================================================
    @property
    def failure  ( self ) :
        """`failure` : number of `failed' cases (same as `rejected')"""
        return self.rejected 
    # =========================================================================
    @property
    def total    ( self ) :
        """`total`    : total number of entries """
        return self.__A + self.__R
    # ==========================================================================
    ## empty counter ?
    def empty    (  self ) :
        """ Empty counter?
        """
        return 0 == self.__A and 0 == self.__R 
    # ==========================================================================
    ## Increment the counter 
    def add ( self , other ) :
        """ Increment the counter """
        self += other    
        return self 
    # =========================================================================
    ## Increment the counter 
    def __iadd__  ( self , other ) :
        """ Increment the counter
        """
        if isinstance   ( other , EffCounter ) :
            self.__A += other.accepted
            self.__R += other.rejected
            return self
        elif isinstance ( other , EE ) :
            self.__A += other.accepted () 
            self.__R += other.rejected () 
            return self
        if other : self.__A += 1
        else     : self.__R += 1 
        return self
    # ========================================================================
    ## Add two counters 
    def __add__ ( self , other ) :
        """ Add two counters """
        if isinstance ( other , ( EE , EffCounter ) ) : 
            newc  = EffCounter()
            newc += self
            newc += other 
            return newc
        return NotImplemented
    # ==========================================================================
    ## Get (binomial) efficiency
    #  @see Ostap::Math::binomEff 
    @property 
    def efficiency ( self ) :
        """`efficiency` : get (binomial) efficiency
        - see `Ostap.Math.binomEff`         
        """
        return Ostap.Math.binomEff ( self.accepted , self.total )
    # ==========================================================================
    @property 
    def eff        ( self ) :
        """`eff` : get (binomial) efficiency"""
        return self.efficiency
    # ==========================================================================
    def __getstate__ ( self ) : return self.__A , self.__R 
    def __setstate__ ( self , state ) :
        self.__A , self.__R = state
    # ==========================================================================
    ## reset the content 
    def reset ( self ) :
        """ Reset the content of th eocunter
        """
        self.__A = 0
        self.__R = 0
        return self
    
# ============================================================================
## nice print for EffEntity 
def _ec_table_ ( cnt              ,
                 title     = ''   ,
                 prefix    = ''   ,
                 precision = 4    ,
                 width     = 6    ,
                 style     = None ) :
    """ Nice print for EffCounter  
    """
    rows = [ ( '#accepted' , '#rejected' , 'eff [%]' , '' ) ]

    efficinecy = cnt.efficiency * 100
    accepted   = cnt.accepted
    rejected   = cnt.rejected 
    
    e , expo_e = efficiency.pretty_print ( width = width , precision = precision , parentheses = False )

    n = '%d' % cnt.total
    
    from ostap.logger.pretty import format_pow10     
    row  = n , '%s' % accepted , '%s' % rejected , e , ( '[%s]' % format_pow10  ( expo ) ) if expo else '' 
    rows.append ( row )
    
    import ostap.logger.table as T
    rows = T.remove_empty_columns ( rows ) 
    if not title : title = 'Efficiency counter'
    table = T.table ( rows , prefix = prefix , title = title , alignment = "ccccccc" , style = style )
    #
    return table 

EffCounter.table    = _ec_table_
EffCounter.__str__  = _ec_table_
EffCounter.__repr__ = _ec_table_

_new_methods_ += [
    EffCounter.table     , 
    EffCounter.__str__   , 
    EffCounter.__repr__  ] 

# ==============================================================================
## Prints for Ostap.Math.(W)Covariance(s)
# ==============================================================================
## Print Ostap.Math.(W)Covariance as table
def _cov_table_ ( cov , title = '' , prefix = '' , style = None ) :
    """" Print Ostap.Math.(W)Covariance as table
    """
    title    = title if title else typename ( cov ) 
    title1   = '%s:Counters'   % title 
    title2   = '%s:Covariance' % title 
    counters = cov.counter1() , cov.counter2 () 
    table1   = table_counters ( counters , title = title1 , prefix = prefix , style = style )
    ##
    import ostap.math.linalg
    cov2      = cov.cov2() 
    table2, expo = cov2.pretty_print ( prefix = prefix , style = style , title = title2 )
    ##
    ## merge two tables
    return '%s\n%s' % ( table1 , table2 )

# ==============================================================================
## Print Ostap.Math.(W)Covariance as table
def _covs_table_ ( cov , title = '' , prefix = '' , style = None ) :
    """" Print Ostap.Math.(W)Covariances as table
    """
    title    = title if title else typename ( cov ) 
    title1   = '%s:Counters'   % title 
    title2   = '%s:Covariance' % title 
    counters = tuple ( c for c in cov.counters() ) 
    table1   = table_counters ( counters , title = title1 , prefix = prefix , style = style )
    ##
    import ostap.math.linalg
    cov2      = cov.cov2() 
    table2, expo = cov2.pretty_print ( prefix = prefix , style = style , title = title2 )
    ##
    ## merge two tables
    return '%s\n%s' % ( table1 , table2 )
# ==============================================================================

Ostap.Math.Covariance.table      = _cov_table_
Ostap.Math.Covariance.__str__    = _cov_table_
Ostap.Math.Covariance.__repr__   = _cov_table_

Ostap.Math.WCovariance.table     = _cov_table_
Ostap.Math.WCovariance.__str__   = _cov_table_
Ostap.Math.WCovariance.__repr__  = _cov_table_


Ostap.Math.Covariances.table     = _covs_table_
Ostap.Math.Covariances.__str__   = _covs_table_
Ostap.Math.Covariances.__repr__  = _covs_table_

Ostap.Math.WCovariances.table    = _covs_table_
Ostap.Math.WCovariances.__str__  = _covs_table_
Ostap.Math.WCovariances.__repr__ = _covs_table_

_new_methods_ += [
    Ostap.Math.Covariance.table      ,
    Ostap.Math.Covariance.__str__    ,
    Ostap.Math.Covariance.__repr__   ,
    ## 
    Ostap.Math.WCovariance.table     ,
    Ostap.Math.WCovariance.__str__   ,
    Ostap.Math.WCovariance.__repr__  , 
    ## 
    Ostap.Math.Covariances.table     , 
    Ostap.Math.Covariances.__str__   , 
    Ostap.Math.Covariances.__repr__  , 
    ## 
    Ostap.Math.WCovariances.table    , 
    Ostap.Math.WCovariances.__str__  , 
    Ostap.Math.WCovariances.__repr__ ,
]


# ==============================================================================
## Update WEffCounter 
def _wee_iadd_ ( wee , other ) :
    """ Update WEffCounter
    """
    if isinstance ( other , EffCounter ) :
        other = EE ( other.accepted , other.rejected )
    return wee.add ( other ) 

WEE.__iadd__ = _wee_iadd_

# ==============================================================================
## REDUCE 
# ==============================================================================
from ostap.math.reduce import root_factory

# =============================================================================
## Reduce Ostap::StatEntity 
def  _se_reduce_ ( cnt ) :
    """ Reduce `Ostap.StatEntity` object
    """
    return  root_factory , ( type ( cnt ) ,
                             cnt.n   () ,
                             cnt.mu  () ,
                             cnt.mu2 () ,
                             cnt.min () ,
                             cnt.max () )

# =============================================================================
## Reduce Ostap::WStatEntity 
def  _wse_reduce_ ( cnt ) :
    """ "Reduce `Ostap.WStatEntity` object
    """
    return  root_factory , ( type ( cnt )   ,
                             cnt.mu      () ,
                             cnt.mu2     () ,
                             cnt.values  () ,
                             cnt.weights () , 
                             cnt.vtimesw () )
# =============================================================================
## Reduce Ostap::NStatEntity 
def  _nse_reduce_ ( cnt ) :
    """ Reduce `Ostap.NStatEntity` object
    """
    return  root_factory , ( type ( cnt ) ,
                             cnt.N    ()  ,
                             cnt.cnt1 ()  , 
                             cnt.cnt2 () )

SE .__reduce__ =  _se_reduce_
WSE.__reduce__ = _wse_reduce_
NSE.__reduce__ = _nse_reduce_

# =============================================================================
## Reduce Ostap::(W)EffEntity 
def _ee_reduce_ ( cnt ) :
    """ Reduce `Ostap.(W)EffEntity` object
    """
    return  root_factory , ( type ( cnt )            ,
                             cnt.accepted_counter () ,
                             cnt.rejected_counter () )

EE  .__reduce__ =  _ee_reduce_
WEE .__reduce__ =  _ee_reduce_

_new_methods_ += [
    SE  .__reduce__ , 
    WSE .__reduce__ , 
    NSE .__reduce__ , 
    EE  .__reduce__ , 
    WEE .__reduce__ , 
]

# ==============================================================================
## reduce vectors of counters
def _vse_reduce_ ( cnts ) :
    """ Reduce vector of counters 
    """
    content = ( type ( cnts ) , ) + tuple ( c for c in cnts )
    return root_factory, content 

VSE .__reduce__ = _vse_reduce_
VWSE.__reduce__ = _vse_reduce_

_new_methods_ += [
    VSE .__reduce__ , 
    VWSE.__reduce__ , 
]

# ===============================================================================
## reduce covariance counters 
def _cov_reduce_ ( cov ) :
    """ Reduce covariance counters  
    """
    return root_factory, ( type ( cov )       ,
                           cov.counter1    () ,
                           cov.counter2    () ,
                           cov.correlation () )

# ===============================================================================
## reduce covariance counters 
def _covs_reduce_ ( cov ) :
    """ Reduce covariance counters  
    """
    import ostap.math.linalg
    return root_factory, ( type ( cov )     ,
                           covs.counters () , 
                           covs.cov2     () )

Ostap.Math.Covariance   .__reduce__ = _cov_reduce_
Ostap.Math.WCovariance  .__reduce__ = _cov_reduce_
Ostap.Math.Covariances  .__reduce__ = _covs_reduce_
Ostap.Math.WCovariances .__reduce__ = _covs_reduce_

_new_methods_ += [
    Ostap.Math.Covariance   .__reduce__ , 
    Ostap.Math.WCovariance  .__reduce__ ,
    Ostap.Math.Covariances  .__reduce__ , 
    Ostap.Math.WCovariances .__reduce__ ,
]


ECDF  = Ostap.Math. ECDF
WECDF = Ostap.Math.WECDF 
WE    = Ostap.Math.WeightedEntry


# =============================================================================
## project (W)ECDF into 1D histogram 
#  @code
#  ecdf = ...
#  histo = ... 
#  ecdf >> histo 
#  @endcode
def _ecdf_project_ ( ecdf , histo ) :
    """ Project (W)ECDF into 1D histogram 
    >>> ecdf  = ...
    >>> histo = ...
    >>> ecdf  >> histo 
    """
    if isinstance ( histo , ROOT.TH1 ) and 1 == histo.GetDimenstion () : 
        ecdf.project ( histo )
        return ecdf 
    return NotImplemented 

# =================================================================================
## Get raw-data as numpy arrays from (W)ECDF
#  @code
#  ecdf = ...
#  data , weight = ecdf.raw_data () 
#  @encode 
def _ecdf_raw_data_ ( ecdf ) :
    """ Get raw-data as contiguous numpy float copies from (W)ECDF
    >>> ecdf = ...
    >>> data , weight = ecdf.raw_data () 
    """
    import numpy
    
    if isinstance ( ecdf , WECDF ) :
        
        # Collect values and weights in one pass; numpy.array with copy=True
        # already produces C-contiguous float64 arrays
        v_vals   = []
        w_vals   = []
        
        v_append = v_vals.append
        w_append = w_vals.append
        
        for v , w in ecdf :
            v_append ( float ( v ) )
            w_append ( float ( w ) )
            
        value  = numpy.array ( v_vals , dtype = numpy.float64 , copy = True )
        weight = numpy.array ( w_vals , dtype = numpy.float64 , copy = True )
        
        return value, weight
    
    elif isinstance ( ecdf , ECDF ) :
        
        # Fetch raw data once and materialize a C-contiguous float64 copy
        raw     = ecdf.data ()
        value   = numpy.array ( raw , dtype = numpy.float64 , copy = True )
        weight  = None
        
        return value, weight
    
    raise TypeError ( "Invalid (W)ECDF type: %s" % typename ( ecdf  ) ) 


for t in ( ECDF , WECDF ) :
    t.__rshift__ = _ecdf_project_  
    t.raw_data   = _ecdf_raw_data_ 
    
_new_methods_ += [
    ECDF  .__rshift__ , 
    WECDF .__rshift__ ,
]
                      
# =================================================================================
## Iterate over (value, weight) pair for unpacking in Python
def _we_iter_ ( self ) :
    """ Iterate over (value, weight) pair for unpacking in Python
    """
    yield self.value  ()
    yield self.weight ()

# =================================================================================
## length of WeightedEntry 
def _we_len_ ( self ) : return 2

# =================================================================================
## getitem for WeightedEntry 
def _we_getitem_ ( self , idx ) :
    if   0 == idx : return self.value  ()
    elif 1 == idx : return self.weight ()
    raise IndexError ( "Ostap.Math.WeightedEntry index %s out of range [0,1]" % index )

WE.__len__     = _we_len_
WE.__getitem__ = _we_getitem_
WE.__iter__    = _we_iter_

_new_methods_ += [
    WE.__len__     , 
    WE.__getitem__ , 
    WE.__iter__    ,
]
                      
# ==============================================================================
_new_methods_ = tuple ( _new_methods_ )
   
# =============================================================================
_decorated_classes_ = (
    SE    ,
    WSE   ,
    NSE   ,
    EE    ,
    ECDF  , 
    WECDF ,
    WE    , 
    Ostap.Math.Covariance   ,
    Ostap.Math.WCovariance  ,
    Ostap.Math.Covariances  ,
    Ostap.Math.WCovariances ,    
    )

# =============================================================================
if '__main__' == __name__  :

    from ostap.logger.logger import getLogger
    logger = getLogger ( 'ostap.stats.counters' )
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

    import random
    
    cnt = SE() 
    for i in range(10000) :
        cnt += random.gauss(1,1)
        
    logger.info ( 'Counter: %s' % cnt        ) 
    logger.info ( 'Mean   : %s' % cnt.mean() ) 
    logger.info ( 'RMS    : %s' % cnt.rms () ) 
    
    logger.info (80*'*')
    
# =============================================================================
##                                                                      The END 
# =============================================================================
