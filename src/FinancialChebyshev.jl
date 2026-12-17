"""
    FinancialChebyshev

Chebyshev proxies of option pricers: [`ChebyshevProxyMethod`](@ref) wraps any pricing method of the FinancialMonteCarlo
ecosystem and replaces it, inside a box of model parameters and log-moneyness, by a Chebyshev interpolant fitted once
([`fit`](@ref)) and evaluated with the Clenshaw recurrence (Gaß, Glau, Mahlstedt, Mair, Finance and Stochastics 22,
2018). The fitted proxy is a pricing method: `pricer(model, underlying, zero_rate, proxy, payoff)`.
"""
module FinancialChebyshev

using FinancialMonteCarlo
using FinancialMonteCarlo: AbstractMethod, BaseProcess, AbstractUnderlying, AbstractZeroRateCurve, AbstractPayoff, AbstractSmile, MonteCarloConfiguration, EuropeanOptionSmile, SerialMode, integral, dividend, maturity
using FinancialToolbox: blsimpv, blsvega
using FastChebInterp: ChebPoly, chebpoints, chebinterp
using ChainRulesCore
using MuladdMacro: @muladd
using StaticArrays: SVector
using Accessors: setproperties
using Random: MersenneTwister

include("method.jl")
include("clenshaw.jl")
include("fit.jl")
include("pricer.jl")

export ChebyshevProxyMethod, FittedChebyshevProxy, fit

end
