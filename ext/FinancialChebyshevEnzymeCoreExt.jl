module FinancialChebyshevEnzymeCoreExt

using FinancialChebyshev
using EnzymeCore: EnzymeRules

# The constants of the package, the list of src/constants.jl: without a rule Enzyme would trace the fit of a maturity into the inner method.
for f in FinancialChebyshev.CONSTANTS
    @eval EnzymeRules.inactive(::$(typeof(f)), args...) = nothing
end

end
