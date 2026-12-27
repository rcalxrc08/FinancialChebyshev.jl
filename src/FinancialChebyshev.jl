"""
    FinancialChebyshev

Chebyshev proxies of option pricers: [`ChebyshevProxyMethod`](@ref) wraps any pricing method of the FinancialMonteCarlo
ecosystem and replaces it, inside a box of model parameters and log-moneyness, by a Chebyshev interpolant fitted once
([`init`](@ref)) and evaluated with the Clenshaw recurrence (Gaß, Glau, Mahlstedt, Mair, Finance and Stochastics 22,
2018). It prices through FinancialMonteCarlo's plans: `solve(with_model(plan, model), payoff)`.
"""
module FinancialChebyshev

using FinancialMonteCarlo
using FinancialMonteCarlo: AbstractMethod, AbstractPlanStructure, BaseProcess, AbstractUnderlying, AbstractZeroRateCurve, AbstractPayoff, AbstractSmile, MonteCarloConfiguration, EuropeanOptionSmile, PricingPlan, SerialMode, integral, dividend, maturity, plan_structure, plan_values, price_type, scales_with_forward
using FinancialToolbox: blsimpv, blsvega
using FastChebInterp: ChebPoly, chebpoints, chebinterp, chebgradient
using ChainRulesCore
using MuladdMacro: @muladd
using StaticArrays: SVector
using Statistics: median
using Random: MersenneTwister

include("method.jl")
include("clenshaw.jl")
include("fit.jl")
include("pricer.jl")
include("constants.jl")

export ChebyshevProxyMethod
# the verbs of the plans, for `using FinancialChebyshev` alone
export init, solve, with_model, with_market

end
