# The constants for differentiation (#23, D-014): one list for the three rule systems, which do not read each other's
# marks (as in FinancialFFT and FinancialCalibrator). Included last, since it names functions of every file. ChainRules
# (Zygote) reads the @non_differentiable next to each function; the extensions of Enzyme and Mooncake define their rules
# in a loop over this list. test/runtests.jl compares the list with the marks and with the rules of the extensions: a
# function missing here is slow or wrong there without an error. The rules are for any number and type of arguments: a
# function of the list has no method to be differentiated.
const CONSTANTS = (
    # the fit of a maturity: its result is an AbstractPlanStructure, the interpolants, which hold no parameter of a model
    fitted_slice,
    # validations
    check_method_settings,
    check_inner,
    check_dimensions,
    check_model_parameters,
    check_maturities,
    check_pricing_inputs,
    check_box,
    check_float_type,
    check_lengths
)
