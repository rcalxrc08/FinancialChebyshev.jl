module FinancialChebyshevMooncakeExt

using FinancialChebyshev
import Mooncake
using Mooncake: DefaultCtx

# The constants of the package, the list of src/constants.jl: without a rule Mooncake would trace the fit of a maturity, a lock and an atomic field
# (its slice is an AbstractPlanStructure, without a tangent).
for f in FinancialChebyshev.CONSTANTS
    @eval Mooncake.@zero_derivative DefaultCtx Tuple{$(typeof(f)), Vararg}
end

end
