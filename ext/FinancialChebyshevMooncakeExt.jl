module FinancialChebyshevMooncakeExt

using FinancialChebyshev
import Mooncake
using Mooncake: DefaultCtx

# What is @non_differentiable for ChainRules: the fit of a maturity, a lock and an atomic field that Mooncake would otherwise
# trace (its slice is an AbstractPlanStructure, without a tangent), and the validations.
Mooncake.@zero_derivative DefaultCtx Tuple{typeof(FinancialChebyshev.fitted_slice), Any, Any, Any}
Mooncake.@zero_derivative DefaultCtx Tuple{typeof(FinancialChebyshev.check_pricing_inputs), Any, Any, Any, Any, Any}
Mooncake.@zero_derivative DefaultCtx Tuple{typeof(FinancialChebyshev.check_box), Any, Any, Any, Any, Any}
Mooncake.@zero_derivative DefaultCtx Tuple{typeof(FinancialChebyshev.check_lengths), Any, Any}

end
