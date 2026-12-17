"""
    FinancialChebyshev

Chebyshev proxies of option pricers: `ChebyshevProxyMethod` wraps any pricing method of the FinancialMonteCarlo
ecosystem and replaces it, inside a box of model parameters and log-moneyness, by a Chebyshev interpolant fitted once
and evaluated with the Clenshaw recurrence (Gaß, Glau, Mahlstedt, Mair, Finance and Stochastics 22, 2018).
Work in progress: no public API yet (rcalxrc08/FinancialCalibrator.jl#71).
"""
module FinancialChebyshev

end
