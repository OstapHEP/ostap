// ============================================================================
#ifndef OSTAP_UNIFORMITY_H 
#define OSTAP_UNIFORMITY_H 1
// ============================================================================
namespace Ostap
{
  // ==========================================================================
  namespace Math
  {
    // ========================================================================
    /** @enum Uniformity
     *  Enum to classify uniformity estimators
     *  @see Ostap/Uniform.h
     */
    enum class Uniformity 
    {
      //
      KolmogorovSmirnov           , 
      Kuiper                      , 
      AndersonDarling             , 
      CramerVonMises              , 
      WatsonU2                    , 
      Rosenblatt                  , 
      ZA                          , 
      ZC                          , 
      ZK                          , 
      BerkJones                   , 
      MoranSpacing                , 
      MaximumSpacing              , 
      Greenwood                   ,
      LogarithmicTail             , // the most CPU efficient - no sorting involved 
      //
      First   = KolmogorovSmirnov , 
      Last    = LogarithmicTail   ,  
    } ;         
    // ========================================================================    
  } //                                         The end of namespace Ostap::Math
  // ==========================================================================
} //                                                 The end of namespace Ostap
// ============================================================================
//                                                                      The END 
// ============================================================================
#endif // OSTAP_UNIFORMITY_H
// ============================================================================
