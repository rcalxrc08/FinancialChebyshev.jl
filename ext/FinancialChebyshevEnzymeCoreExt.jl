module FinancialChebyshevEnzymeCoreExt

using FinancialChebyshev
using EnzymeCore: EnzymeRules

# What is @non_differentiable for ChainRules: the fit of a maturity (its slice is an AbstractPlanStructure, an inactive
# type), which Enzyme would otherwise trace into the inner method, and the validations.
EnzymeRules.inactive(::typeof(FinancialChebyshev.fitted_slice), args...) = nothing
EnzymeRules.inactive(::typeof(FinancialChebyshev.check_pricing_inputs), args...) = nothing
EnzymeRules.inactive(::typeof(FinancialChebyshev.check_box), args...) = nothing
EnzymeRules.inactive(::typeof(FinancialChebyshev.check_lengths), args...) = nothing

end
