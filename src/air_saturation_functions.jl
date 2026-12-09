export liquid_fraction
export liquid_fraction_ramp
export has_condensate
export saturation_vapor_pressure
export q_vap_saturation
export q_vap_saturation_from_pressure
export ∂q_vap_sat_∂T
export supersaturation
export saturation_excess
export condensate_partition
export vapor_pressure_deficit

# Latent heat functions
export latent_heat_vapor
export latent_heat_sublim
export latent_heat_fusion
export latent_heat_mixed
export latent_heat
export humidity_weighted_latent_heat

"""
    liquid_fraction(param_set, T, q_liq, q_ice)

The fraction of condensate that is liquid.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]
 - `q_liq`: liquid specific humidity [kg/kg]
 - `q_ice`: ice specific humidity [kg/kg]

# Returns
 - `λ`: liquid fraction [dimensionless], 0 ≤ λ ≤ 1

The liquid fraction is computed from `q_liq` and `q_ice`.
If `q_liq + q_ice` exceeds a small threshold (see [`has_condensate`](@ref)), `q_liq / (q_liq + q_ice)`
is returned. If there is effectively no condensate, a smooth temperature-dependent partitioning is used:
a linear ramp from 0 to 1 over the 0.2 K interval `[T_freeze - 0.2, T_freeze]`, so that the liquid
fraction is exactly 1 at `T_freeze`.
"""
@inline function liquid_fraction(param_set::APS, T, q_liq, q_ice)
    FT = eltype(param_set)
    q_c = condensate_specific_humidity(q_liq, q_ice)

    # If no condensate, use sharp temperature dependent partitioning
    Tᶠ = TP.T_freeze(param_set)
    ΔT = FT(0.1) # Smooth over +/- 0.1 K around Tᶠ - ΔT
    # Linear ramp from 0 to 1 over [Tᶠ - 2ΔT, Tᶠ]
    # This ensures that liquid_fraction is exactly 1.0 at Tᶠ
    λ_T = clamp((T - (Tᶠ - 2 * ΔT)) / (2 * ΔT), zero(T), one(T))

    # Both branches must share a type. Keying off `λ_T` rather than converting to `FT`
    # keeps the result wide enough for arguments wider than `FT` (Float64 inputs with a
    # Float32 parameter set, or ForwardDiff duals), while still normalizing the `0/0`
    # that integer-literal humidities would otherwise widen to Float64.
    λ_c = oftype(λ_T, q_liq / q_c)
    return ifelse(has_condensate(param_set, q_c), λ_c, λ_T)
end

"""
    ∂λ_∂T_liquid_fraction(param_set, T, q_liq, q_ice)

Internal function. Temperature derivative of [`liquid_fraction`](@ref).

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `q_liq`: liquid specific humidity [kg/kg]
 - `q_ice`: ice specific humidity [kg/kg]

# Returns
 - `∂λ/∂T`: derivative of the liquid fraction with respect to temperature [1/K]

When condensate is present the liquid fraction is `q_liq / (q_liq + q_ice)`, which is
independent of temperature, so the derivative is zero. Otherwise it is the slope of the
linear ramp below freezing.
"""
@inline function ∂λ_∂T_liquid_fraction(param_set::APS, T, q_liq, q_ice)
    FT = eltype(param_set)
    q_c = condensate_specific_humidity(q_liq, q_ice)

    Tᶠ = TP.T_freeze(param_set)
    ΔT = FT(0.1)
    in_ramp = (T > Tᶠ - 2 * ΔT) & (T < Tᶠ)
    slope = ifelse(in_ramp, one(T) / (2 * ΔT), zero(T))

    return ifelse(has_condensate(param_set, q_c), zero(slope), slope)
end

"""
    liquid_fraction_ramp(param_set, T)

The liquid fraction computed from temperature using a power law interpolation
between `T_icenuc` and `T_freeze`.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]

# Returns
 - `λ`: liquid fraction [dimensionless], 0 ≤ λ ≤ 1

Edge cases:
- For `T > T_freeze`, this returns `1`; for `T ≤ T_icenuc`, it returns `0`.

# Reference
Kaul et al. (2015), "Sensitivities in large-eddy simulations of mixed-phase Arctic stratocumulus
clouds using a simple microphysics approach," *Monthly Weather Review*, **143**, 4393-4421,
doi:[10.1175/MWR-D-14-00319.1](https://doi.org/10.1175/MWR-D-14-00319.1).
"""
@inline function liquid_fraction_ramp(param_set::APS, T)
    # Interpolation between homogeneous nucleation and freezing temperatures
    Tᶠ = TP.T_freeze(param_set)   # freezing temperature
    Tⁱ = TP.T_icenuc(param_set)   # temperature of homogeneous ice nucleation
    n = TP.pow_icenuc(param_set)  # power law partial ice nucleation parameter
    # Clamp before exponentiation: a negative base raised to a non-integer
    # `pow_icenuc` throws a DomainError, which is unrecoverable in a GPU kernel.
    x = clamp((T - Tⁱ) / (Tᶠ - Tⁱ), zero(T), one(T))
    λᵖ = x^n

    above_freezing = T > Tᶠ
    supercooled_liquid = (T ≤ Tᶠ) & (T > Tⁱ)

    return ifelse(
        above_freezing,
        one(λᵖ),
        ifelse(supercooled_liquid, λᵖ, zero(λᵖ)),
    )
end

"""
    ∂λ_∂T_ramp(param_set, T)

Internal function. Temperature derivative of [`liquid_fraction_ramp`](@ref).

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]

# Returns
 - `∂λ/∂T`: derivative of the liquid fraction with respect to temperature [1/K]

The derivative is zero outside the ramp interval `(T_icenuc, T_freeze)`, where the
liquid fraction is constant.
"""
@inline function ∂λ_∂T_ramp(param_set::APS, T)
    Tᶠ = TP.T_freeze(param_set)
    Tⁱ = TP.T_icenuc(param_set)
    n = TP.pow_icenuc(param_set)
    x = clamp((T - Tⁱ) / (Tᶠ - Tⁱ), zero(T), one(T))
    ∂λ_∂T = n / (Tᶠ - Tⁱ) * x^(n - 1)
    return ifelse((Tⁱ < T) & (T < Tᶠ), ∂λ_∂T, zero(∂λ_∂T))
end

"""
    log_saturation_vapor_pressure_ratio(param_set, T)

Internal function. Compute `log(p_v^*(liquid) / p_v^*(ice))` in closed form.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]

# Returns
 - `log(p_liq^* / p_ice^*)` [dimensionless]

Because the mixed-phase saturation vapor pressure is the geometric mean
`p_v^* = (p_liq^*)^λ (p_ice^*)^(1-λ)` (see [`saturation_vapor_pressure_mixture`](@ref)),
this ratio is `∂ log p_v^* / ∂λ`, needed when differentiating with respect to
temperature through the liquid fraction. Evaluating it directly avoids the two
`exp` calls that forming the ratio explicitly would require.
"""
@inline function log_saturation_vapor_pressure_ratio(param_set::APS, T)
    FT = eltype(param_set)
    R_v = TP.R_v(param_set)
    T_triple = TP.T_triple(param_set)
    T_0 = TP.T_0(param_set)
    LH_f0 = TP.LH_f0(param_set)
    cp_l = TP.cp_l(param_set)
    cp_i = TP.cp_i(param_set)

    # Guarded like `saturation_vapor_pressure_calc`: `log` of a non-positive temperature
    # throws, and this function multiplies a `∂λ/∂T` that is zero outside the mixed-phase
    # ramp anyway, so the guarded value is never physically consulted.
    T_pos = max(T, T_positive_floor(FT))

    Δcp = cp_i - cp_l
    return (Δcp / R_v) * log(T_pos / T_triple) +
           (-LH_f0 - Δcp * T_0) / R_v * (1 / T_triple - 1 / T_pos)
end

"""
    has_condensate(param_set, q_c)

Bool indicating if condensate exists, i.e., `q_c > q_min`.

We use the small threshold `q_min` rather than `0` to avoid division by zero in functions
such as [`liquid_fraction`](@ref) and to robustly handle numerical noise.
"""
@inline function has_condensate(param_set::APS, q_c)
    q_min = TP.q_min(param_set)
    return q_c > q_min
end

"""
    saturation_vapor_pressure(param_set, T, ::Liquid)
    saturation_vapor_pressure(param_set, T, ::Ice)

The saturation vapor pressure over a plane surface of condensate.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `Liquid()` or `Ice()` to dispatch over the condensate type

# Returns
 - `p_v^*`: saturation vapor pressure [Pa]

The saturation vapor pressure is computed by integration of the Clausius-Clapeyron
relation, assuming constant specific heat capacities in the so-called Rankine-Kirchhoff
approximation.
"""
@inline function saturation_vapor_pressure(param_set::APS, T, ::Liquid)
    LH_v0 = TP.LH_v0(param_set)
    cp_v = TP.cp_v(param_set)
    cp_l = TP.cp_l(param_set)
    return saturation_vapor_pressure_calc(param_set, T, LH_v0, cp_v - cp_l)
end

@inline function saturation_vapor_pressure(param_set::APS, T, ::Ice)
    LH_s0 = TP.LH_s0(param_set)
    cp_v = TP.cp_v(param_set)
    cp_i = TP.cp_i(param_set)
    return saturation_vapor_pressure_calc(param_set, T, LH_s0, cp_v - cp_i)
end

"""
    saturation_vapor_pressure_calc(param_set, T, LH_0, Δcp)

Internal function. Computes the saturation vapor pressure using the Rankine-Kirchhoff
approximation.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `LH_0`: latent heat at reference temperature `T_0` [J/kg]
 - `Δcp`: difference in isobaric specific heat capacity between the two phases [J/(kg·K)]

# Returns
 - `p_v^*`: saturation vapor pressure [Pa]

The computed value is:

``p_v^*(T) = p_{tr} \\left( \\frac{T}{T_{tr}} \\right)^{\\Delta c_{p} / R_v} \\exp \\left[ \\frac{L_0 - \\Delta c_{p} T_0}{R_v} \\left( \\frac{1}{T_{tr}} - \\frac{1}{T} \\right) \\right]``

where ``T_{tr}`` is the triple point temperature, ``p_{tr}`` is the triple point pressure,
``T_0`` is the reference temperature, and ``R_v`` is the gas constant for water vapor.

The arguments are promoted to a common type first. Without that, differentiating with
respect to `LH_0` or `Δcp` leaves `T` a plain float while the result is a dual number, and
the two branches of the zero-temperature guard below then have different types, which makes
the return type a `Union`.
"""
@inline saturation_vapor_pressure_calc(param_set::APS, T, LH_0, Δcp) =
    _saturation_vapor_pressure_calc(param_set, promote(T, LH_0, Δcp)...)

@inline function _saturation_vapor_pressure_calc(param_set::APS, T, LH_0, Δcp)
    FT = eltype(param_set)
    press_triple = TP.press_triple(param_set)
    R_v = TP.R_v(param_set)
    T_triple = TP.T_triple(param_set)
    T_0 = TP.T_0(param_set)

    # Evaluate at a strictly positive temperature. `log` of a non-positive `T` throws a
    # DomainError, which is unrecoverable inside a GPU kernel, and a solver iterate can
    # transiently go non-positive. A tiny positive temperature is harmless: the `-1/T`
    # term dominates, the exponent underflows, and the result is 0 — the physical limit.
    T_pos = max(T, ϵ_numerics(FT))

    # Combine the power-law and exponential factors of the Clausius-Clapeyron relation
    # into a single exp() call:
    #   p_tr * (T/T_tr)^(Δcp/Rv) * exp[...]  →  p_tr * exp( (Δcp/Rv)*log(T/T_tr) + ... )
    # This avoids computing a separate pow, which is less efficient on GPUs,
    # and reduces floating-point rounding by summing the exponents before exponentiation.
    p_v_sat =
        press_triple * exp(
            (Δcp / R_v) * log(T_pos / T_triple) +
            (LH_0 - Δcp * T_0) / R_v * (1 / T_triple - 1 / T_pos),
        )
    return ifelse(T <= 0, zero(p_v_sat), p_v_sat)
end

"""
    saturation_vapor_pressure(param_set, T)
    saturation_vapor_pressure(param_set, T, q_liq, q_ice)

The saturation vapor pressure over liquid, ice, or a mixture of liquid and ice.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `q_liq`: (optional) liquid specific humidity [kg/kg]
 - `q_ice`: (optional) ice specific humidity [kg/kg]

# Returns
 - `p_v^*`: saturation vapor pressure [Pa]

## Important: two different liquid fraction parameterizations are used

The two-argument form `saturation_vapor_pressure(param_set, T)` uses
[`liquid_fraction_ramp`](@ref), a power-law interpolation between `T_icenuc` and `T_freeze`.

The four-argument form `saturation_vapor_pressure(param_set, T, q_liq, q_ice)` uses
[`liquid_fraction`](@ref), which returns `q_liq / (q_liq + q_ice)` when condensate is
present, or a linear ramp over `[T_freeze - 0.2 K, T_freeze]` when there is no condensate.

As a result, `saturation_vapor_pressure(param_set, T, 0, 0)` and
`saturation_vapor_pressure(param_set, T)` give the same value at `T_freeze` (both λ=1)
but can differ away from freezing. Use the two-argument form when no condensate information
is available; use the four-argument form when condensate fractions are known.
"""
@inline function saturation_vapor_pressure(param_set::APS, T, q_liq, q_ice)
    λ = liquid_fraction(param_set, T, q_liq, q_ice)
    return saturation_vapor_pressure_mixture(param_set, T, λ)
end

@inline function saturation_vapor_pressure(param_set::APS, T)
    λ = liquid_fraction_ramp(param_set, T)
    return saturation_vapor_pressure_mixture(param_set, T, λ)
end

"""
    saturation_vapor_pressure_mixture(param_set, T, λ)

Internal function. Compute the saturation vapor pressure over a mixture of liquid
and/or ice.

The computation uses a weighted mean of the temperature-dependent latent heats of
vaporization and sublimation, weighted by the liquid fraction, following [Pressel2015](@cite).

Because the latent heats enter the Rankine-Kirchhoff expression linearly in the exponent,
this is equivalent to the geometric mean of the single-phase saturation vapor pressures,
`p_v^* = (p_liq^*)^λ (p_ice^*)^(1-λ)`. Differentiating that identity with respect to `λ`
gives `log_saturation_vapor_pressure_ratio`, which is used when differentiating
the saturation specific humidity with respect to temperature.
"""
@inline function saturation_vapor_pressure_mixture(param_set::APS, T, λ)
    LH_v0 = TP.LH_v0(param_set)
    LH_s0 = TP.LH_s0(param_set)
    cp_v = TP.cp_v(param_set)
    cp_l = TP.cp_l(param_set)
    cp_i = TP.cp_i(param_set)

    # Effective latent heat at T_0 and effective difference in isobaric specific
    # heats of the mixture, which combined yield the effective (temperature-dependent)
    # latent heat
    LH_0 = λ * LH_v0 + (1 - λ) * LH_s0
    Δcp = λ * (cp_v - cp_l) + (1 - λ) * (cp_v - cp_i)

    # Saturation vapor pressure over possible mixture of liquid and ice
    return saturation_vapor_pressure_calc(param_set, T, LH_0, Δcp)
end

"""
    q_vap_saturation(param_set, T, ρ)
    q_vap_saturation(param_set, T, ρ, q_liq, q_ice)

The saturation specific humidity.

# Arguments
- `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
- `T`: temperature [K]
- `ρ`: air density [kg/m³]
- (optional) `q_liq`: liquid specific humidity [kg/kg]
- (optional) `q_ice`: ice specific humidity [kg/kg]

# Returns
- `q_v^*`: saturation specific humidity [kg/kg]

If `q_liq` and `q_ice` are provided, the saturation specific humidity is that over a
mixture of liquid and ice, computed in a thermodynamically consistent way from the
weighted sum of the latent heats of the respective phase transitions. That is, the 
saturation vapor pressure and from it the saturation specific humidity are computed 
from a weighted mean of the latent heats of vaporization and sublimation, with the 
weights given by the liquid fraction (see [`liquid_fraction`](@ref)). If `q_liq` and 
`q_ice` are 0, the saturation specific humidity is that over liquid above freezing and 
over ice below freezing.
 
Otherwise, the fraction of liquid is given by the temperature dependent
`liquid_fraction_ramp(param_set, T)`.

# Reference
Thermodynamically consistent mixed-phase saturation following [Pressel2015](@cite).
"""
@inline function q_vap_saturation(param_set::APS, T, ρ, q_liq, q_ice)
    p_v_sat = saturation_vapor_pressure(param_set, T, q_liq, q_ice)
    return q_vap_from_p_vap(param_set, T, ρ, p_v_sat)
end

@inline function q_vap_saturation(param_set::APS, T, ρ)
    p_v_sat = saturation_vapor_pressure(param_set, T)
    return q_vap_from_p_vap(param_set, T, ρ, p_v_sat)
end

"""
    q_vap_saturation(param_set, T, ρ, phase::Phase)

The saturation specific humidity.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `ρ`: (moist-)air density [kg/m³]
 - `phase`: the phase to compute saturation over (either `Liquid()` or `Ice()`)

# Returns
 - `q_v^*`: saturation specific humidity [kg/kg]
"""
@inline function q_vap_saturation(param_set::APS, T, ρ, phase::Phase)
    p_v_sat = saturation_vapor_pressure(param_set, T, phase)
    return q_vap_from_p_vap(param_set, T, ρ, p_v_sat)
end

"""
    q_vap_saturation_seawater(param_set, T, ρ)

The saturation specific humidity over seawater.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `ρ`: (moist-)air density [kg/m³]

# Returns
 - `q_v^*`: saturation specific humidity [kg/kg]

By Raoult's law, the saturation vapor pressure over seawater is that over liquid water
times the mole fraction of water in seawater.
"""
@inline function q_vap_saturation_seawater(param_set::APS, T, ρ)
    p_v_sat =
        TP.mole_fraction_of_water_in_seawater(param_set) *
        saturation_vapor_pressure(param_set, T, Liquid())
    return q_vap_from_p_vap(param_set, T, ρ, p_v_sat)
end

"""
    q_vap_saturation_from_pressure(param_set, q_tot, p, T)
    q_vap_saturation_from_pressure(param_set, q_tot, p, T, q_liq, q_ice)

The saturation specific humidity.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `q_tot`: total water specific humidity [kg/kg]
 - `p`: air pressure [Pa]
 - `T`: air temperature [K]
 - (optional) `q_liq`: liquid specific humidity [kg/kg]
 - (optional) `q_ice`: ice specific humidity [kg/kg]

# Returns
 - `q_v^*`: saturation specific humidity [kg/kg]

If `q_liq` and `q_ice` are provided, the saturation vapor pressure is computed
from a weighted mean of the latent heats of vaporization and sublimation, with
the weights given by the liquid fraction (see [`liquid_fraction`](@ref)).
If `q_liq` and `q_ice` are 0, the saturation vapor pressure is that over liquid
above freezing and over ice below freezing.

Otherwise, the liquid fraction is computed from a temperature dependent parameterization
`liquid_fraction_ramp(param_set, T)`.

The saturation specific humidity is computed as:
``q_v^* = (R_d / R_v) * (1 - q_{tot}) * p_v^* / (p - p_v^*)``
where `p_v^*` is the saturation vapor pressure.

Edge case: this expression assumes `p > p_v^*(T)`; if `p ≤ p_v^*(T)` the denominator changes sign.
"""
@inline function q_vap_saturation_from_pressure(
    param_set::APS,
    q_tot,
    p,
    T,
    q_liq,
    q_ice,
)
    p_v_sat = saturation_vapor_pressure(param_set, T, q_liq, q_ice)
    return q_vap_saturation_from_pressure_calc(param_set, q_tot, p, p_v_sat)
end

@inline function q_vap_saturation_from_pressure(param_set::APS, q_tot, p, T)
    p_v_sat = saturation_vapor_pressure(param_set, T)
    return q_vap_saturation_from_pressure_calc(param_set, q_tot, p, p_v_sat)
end

"""
    q_vap_saturation_from_pressure_calc(param_set, q_tot, p, p_v_sat)

Internal function. Compute the saturation specific humidity from the saturation vapor pressure.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `q_tot`: total specific humidity [kg/kg]
 - `p`: air pressure [Pa]
 - `p_v_sat`: saturation vapor pressure [Pa]

# Returns
 - `q_v^*`: saturation specific humidity [kg/kg]

The saturation specific humidity is computed as:
``q_v^* = (R_d / R_v) * (1 - q_{tot}) * p_v^* / (p - p_v^*)``
and is set to 1 if `p - p_v_sat` is less than machine epsilon.
"""
@inline function q_vap_saturation_from_pressure_calc(
    param_set::APS,
    q_tot,
    p,
    p_v_sat,
)
    FT = eltype(param_set)
    R_v = TP.R_v(param_set)
    R_d = TP.R_d(param_set)
    q_v_sat_uncapped = R_d / R_v * (1 - q_tot) * p_v_sat / (p - p_v_sat)
    # Both branches must share a type: a bare `FT(1)` makes the return type a Union when
    # the arguments are wider than `FT` (Float64 inputs with a Float32 parameter set).
    q_v_sat = ifelse(
        p - p_v_sat ≥ ϵ_numerics(FT),
        q_v_sat_uncapped,
        oftype(q_v_sat_uncapped, 1),
    )
    return q_v_sat
end

"""
    ∂q_vap_sat_∂T(param_set, T, ρ)
    ∂q_vap_sat_∂T(param_set, T, ρ, q_liq, q_ice)
    ∂q_vap_sat_∂T(param_set, T, ρ, phase::Phase)

Derivative of saturation vapor specific humidity with respect to temperature.

# Arguments
- `param_set`: Parameter set.
- `T`: Temperature [K].
- `ρ`: Density [kg/m³].
- `q_liq`: (Optional) Liquid specific humidity [kg/kg].
- `q_ice`: (Optional) Ice specific humidity [kg/kg].
- `phase`: (Optional) Phase (Liquid() or Ice()).

# Returns
- `∂q_vap_sat / ∂T`: Derivative of saturation specific humidity with respect to temperature [kg/kg/K].

Computed as
```math
\\frac{\\partial q_v^*}{\\partial T} = q_v^* \\left( \\frac{L}{R_v T^2} - \\frac{1}{T} \\right),
```
which follows from the definition of saturation specific humidity and the ideal gas law,
```math
q_v^* = \\frac{p_v^*}{\\rho R_v T},
```
(where `` q_v^* `` is `q_vap_sat` and `` p_v^* `` is saturation vapor pressure) and the Clausius-Clapeyron relation
```math
\\frac{\\partial \\ln p_v^*}{\\partial T} = \\frac{L}{R_v T^2}
```
by differentiation with respect to `` T `` while holding `` \\rho `` constant.

If `q_liq` and `q_ice` are provided, the saturation specific humidity derivative is computed
assuming a phase mixture defined by the liquid fraction (see [`liquid_fraction`](@ref)).

If `phase` is provided, the derivative is computed for saturation over that specific phase.

If neither are provided, the saturation specific humidity derivative is computed assuming
phase equilibrium, where the liquid fraction is determined by a temperature-dependent
parameterization (see [`liquid_fraction_ramp`](@ref)).
"""
@inline function ∂q_vap_sat_∂T(param_set::APS, T, ρ)
    q_vap_sat = q_vap_saturation(param_set, T, ρ)
    λ = liquid_fraction_ramp(param_set, T)
    L = latent_heat_mixed(param_set, T, λ)
    ∂λ_∂T = ∂λ_∂T_ramp(param_set, T)
    return ∂q_vap_sat_∂T_from_L(param_set, q_vap_sat, L, T, ∂λ_∂T)
end

@inline function ∂q_vap_sat_∂T(param_set::APS, T, ρ, q_liq, q_ice)
    q_vap_sat = q_vap_saturation(param_set, T, ρ, q_liq, q_ice)
    λ = liquid_fraction(param_set, T, q_liq, q_ice)
    L = latent_heat_mixed(param_set, T, λ)
    ∂λ_∂T = ∂λ_∂T_liquid_fraction(param_set, T, q_liq, q_ice)
    return ∂q_vap_sat_∂T_from_L(param_set, q_vap_sat, L, T, ∂λ_∂T)
end

@inline function ∂q_vap_sat_∂T(param_set::APS, T, ρ, phase::Phase)
    q_vap_sat = q_vap_saturation(param_set, T, ρ, phase)
    L = ifelse(
        phase isa Liquid,
        latent_heat_vapor(param_set, T),
        latent_heat_sublim(param_set, T),
    )
    return ∂q_vap_sat_∂T_from_L(param_set, q_vap_sat, L, T)
end

"""
    ∂q_vap_sat_∂T_from_L(param_set, q_vap_sat, L, T, ∂λ_∂T = 0)

Internal function. Assemble `∂q_v^*/∂T` at fixed density from the saturation specific
humidity and the latent heat.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `q_vap_sat`: saturation specific humidity [kg/kg]
 - `L`: latent heat appropriate to the phase or mixture [J/kg]
 - `T`: temperature [K]
 - `∂λ_∂T`: (optional) temperature derivative of the liquid fraction [1/K]

# Returns
 - `∂q_v^*/∂T`: derivative of saturation specific humidity at fixed density [kg/kg/K]

The `∂λ_∂T` term accounts for the temperature dependence of the phase partitioning in
the mixed-phase regime. It vanishes for saturation over a single phase and outside the
liquid-fraction ramp.
"""
@inline function ∂q_vap_sat_∂T_from_L(
    param_set::APS,
    q_vap_sat,
    L,
    T,
    ∂λ_∂T = zero(T),
)
    R_v = TP.R_v(param_set)
    # The mixed-phase saturation vapor pressure is the geometric mean
    # (p_liq^*)^λ (p_ice^*)^(1-λ), so ∂ log p_v^*/∂λ = log(p_liq^*/p_ice^*).
    ∂lnp_∂λ = log_saturation_vapor_pressure_ratio(param_set, T)
    return q_vap_sat * (L / (R_v * T^2) - 1 / T + ∂lnp_∂λ * ∂λ_∂T)
end

"""
    supersaturation(param_set, q_vap, ρ, T[, phase::Phase = Liquid()])

The supersaturation over water or ice.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `q_vap`: vapor specific humidity [kg/kg]
 - `ρ`: air density [kg/m³]
 - `T`: air temperature [K]
 - `phase`: (optional) liquid or ice phase to dispatch over (default: `Liquid()`)

# Returns
 - `S`: supersaturation [dimensionless], defined as `p_v/p_v^* - 1`
"""
@inline function supersaturation(
    param_set::APS,
    q_vap,
    ρ,
    T,
    phase::Phase = Liquid(),
)
    p_v_sat = saturation_vapor_pressure(param_set, T, phase)

    return supersaturation(param_set, q_vap, ρ, T, p_v_sat)
end

"""
    supersaturation(param_set, q_vap, ρ, T, p_v_sat)

The supersaturation given the saturation vapor pressure.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `q_vap`: vapor specific humidity [kg/kg]
 - `ρ`: air density [kg/m³]
 - `T`: temperature [K]
 - `p_v_sat`: saturation vapor pressure [Pa]

# Returns
 - `S`: supersaturation [dimensionless], defined as `p_v/p_v_sat - 1`
"""
@inline function supersaturation(param_set::APS, q_vap, ρ, T, p_v_sat)
    p_v = q_vap * (ρ * TP.R_v(param_set) * T)

    return p_v / p_v_sat - 1
end

"""
    saturation_excess(param_set, T, ρ, q_tot)
    saturation_excess(param_set, T, ρ, q_tot, q_liq, q_ice)

The saturation excess in equilibrium.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `ρ`: (moist-)air density [kg/m³]
 - `q_tot`: total specific humidity [kg/kg]
 - (optional) `q_liq`: liquid specific humidity [kg/kg]
 - (optional) `q_ice`: ice specific humidity [kg/kg]

# Returns
 - `q_ex`: saturation excess [kg/kg]

The saturation excess is the difference between the total specific humidity `q_tot`
and the saturation specific humidity in equilibrium, and it is defined to be
nonzero only if this difference is positive: `q_ex = max(0, q_tot - q_v^*)`.
"""
@inline function saturation_excess(param_set::APS, T, ρ, q_tot, q_liq, q_ice)
    p_vap_sat = saturation_vapor_pressure(param_set, T, q_liq, q_ice)
    return saturation_excess(param_set, T, ρ, q_tot, p_vap_sat)
end

@inline function saturation_excess(
    param_set::APS,
    T,
    ρ,
    q_tot,
    clamped::Val = Val(true),
)
    p_vap_sat = saturation_vapor_pressure(param_set, T)
    return saturation_excess(param_set, T, ρ, q_tot, p_vap_sat, clamped)
end

"""
    saturation_excess(param_set, T, ρ, q_tot, p_vap_sat)

The saturation excess given the saturation vapor pressure.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: temperature [K]
 - `ρ`: air density [kg/m³]
 - `q_tot`: total specific humidity [kg/kg]
 - `p_vap_sat`: saturation vapor pressure [Pa]

# Returns
 - `q_ex`: saturation excess [kg/kg]

The saturation excess is the difference between the total specific humidity `q_tot`
and the saturation specific humidity, and it is defined to be nonzero only if
this difference is positive: `q_ex = max(0, q_tot - q_v^*)`.
"""
@inline function saturation_excess(
    param_set::APS,
    T,
    ρ,
    q_tot,
    p_vap_sat,
    clamped::Val = Val(true),
)
    q_vap_sat = q_vap_from_p_vap(param_set, T, ρ, p_vap_sat)
    return _clamp_excess(clamped, q_tot - q_vap_sat)
end

"""
    _clamp_excess(clamped, q_ex)

Internal function. Apply, or omit, the nonnegativity constraint on the saturation excess.

`Val(true)` gives the physical excess `max(0, q_ex)`. `Val(false)` returns `q_ex`
unchanged, permitting the negative values that continue the saturated branch smoothly
into subsaturated air; the fixed-iteration solvers rely on that continuation, since
clamping introduces the kink whose one-sided derivative makes Newton oscillate.
"""
@inline _clamp_excess(::Val{true}, q_ex) = max(zero(q_ex), q_ex)
@inline _clamp_excess(::Val{false}, q_ex) = q_ex

"""
    condensate_partition(param_set, T, ρ, q_tot)

Compute the equilibrium liquid and ice specific humidities from the condensate
in thermodynamic equilibrium, returning a tuple `(q_liq, q_ice)`.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]
 - `ρ`: (moist-)air density [kg/m³]
 - `q_tot`: total specific humidity [kg/kg]

# Returns
 - `(q_liq, q_ice)`: tuple of liquid and ice specific humidities [kg/kg]

The condensate is partitioned into liquid and ice using the temperature-dependent
liquid fraction from [`liquid_fraction_ramp`](@ref) (a power-law interpolation between
`T_icenuc` and `T_freeze`) and the saturation excess (see [`saturation_excess`](@ref)).
"""
@inline function condensate_partition(
    param_set::APS,
    T,
    ρ,
    q_tot,
    clamped::Val = Val(true),
)
    λ = liquid_fraction_ramp(param_set, T)
    p_vap_sat = saturation_vapor_pressure_mixture(param_set, T, λ)
    q_c = saturation_excess(param_set, T, ρ, q_tot, p_vap_sat, clamped)
    q_liq = λ * q_c
    q_ice = (1 - λ) * q_c
    return (q_liq, q_ice)
end

"""
    vapor_pressure_deficit(param_set, T, p, q_tot, q_liq, q_ice, phase::Phase)

The vapor pressure deficit (saturation vapor pressure minus actual vapor pressure, 
truncated to be non-negative) over a specific phase (Liquid or Ice).

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: air temperature [K]
 - `p`: air pressure [Pa]
 - `q_tot`: total specific humidity [kg/kg]
 - `q_liq`: liquid specific humidity [kg/kg]
 - `q_ice`: ice specific humidity [kg/kg]
 - `phase`: phase to compute saturation over (`Liquid()` or `Ice()`)

# Returns
 - `VPD`: vapor pressure deficit [Pa]
"""
@inline function vapor_pressure_deficit(
    param_set::APS,
    T,
    p,
    q_tot,
    q_liq,
    q_ice,
    phase::Phase,
)
    es = saturation_vapor_pressure(param_set, T, phase)
    ea = partial_pressure_vapor(param_set, p, q_tot, q_liq, q_ice)
    return ReLU(es - ea)
end

"""
    vapor_pressure_deficit(param_set, T, p, q_tot=0, q_liq=0, q_ice=0)

The vapor pressure deficit (saturation vapor pressure minus actual vapor pressure, 
truncated to be non-negative) over liquid water for temperatures above freezing 
and over ice for temperatures below freezing.

# Arguments
 - `param_set`: thermodynamics parameter set, see [`Thermodynamics`](@ref)
 - `T`: air temperature [K]
 - `p`: air pressure [Pa]
 - `q_tot`: total specific humidity [kg/kg]
 - `q_liq`: liquid specific humidity [kg/kg]
 - `q_ice`: ice specific humidity [kg/kg]

# Returns
 - `VPD`: vapor pressure deficit [Pa]

If the specific humidities are not given, the result is the saturation vapor pressure.
"""
@inline function vapor_pressure_deficit(
    param_set::APS,
    T,
    p,
    q_tot = 0,
    q_liq = 0,
    q_ice = 0,
)
    Tᶠ = TP.T_freeze(param_set)
    cp_v = TP.cp_v(param_set)
    above_freezing = T > Tᶠ

    # Select the phase's parameters rather than the two results, so that only one
    # saturation vapor pressure is evaluated.
    LH_0 = ifelse(above_freezing, TP.LH_v0(param_set), TP.LH_s0(param_set))
    Δcp = ifelse(
        above_freezing,
        cp_v - TP.cp_l(param_set),
        cp_v - TP.cp_i(param_set),
    )

    es = saturation_vapor_pressure_calc(param_set, T, LH_0, Δcp)
    ea = partial_pressure_vapor(param_set, p, q_tot, q_liq, q_ice)
    return ReLU(es - ea)
end

"""
    latent_heat_vapor(param_set, T)

The specific latent heat of vaporization `L_v`.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]

# Returns
 - `L_v`: latent heat of vaporization [J/kg]

Because the specific heats are assumed constant, the latent heats are linear functions of
temperature by Kirchhoff's law.
"""
@inline function latent_heat_vapor(param_set::APS, T)
    cp_l = TP.cp_l(param_set)
    cp_v = TP.cp_v(param_set)
    LH_v0 = TP.LH_v0(param_set)
    return latent_heat_generic(param_set, T, LH_v0, cp_v - cp_l)
end

"""
    latent_heat_sublim(param_set, T)

The specific latent heat of sublimation `L_s`.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]

# Returns
 - `L_s`: latent heat of sublimation [J/kg]

Because the specific heats are assumed constant, the latent heats are linear functions of
temperature by Kirchhoff's law.
"""
@inline function latent_heat_sublim(param_set::APS, T)
    LH_s0 = TP.LH_s0(param_set)
    cp_v = TP.cp_v(param_set)
    cp_i = TP.cp_i(param_set)
    return latent_heat_generic(param_set, T, LH_s0, cp_v - cp_i)
end

"""
    latent_heat_fusion(param_set, T)

The specific latent heat of fusion `L_f`.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]

# Returns
 - `L_f`: latent heat of fusion [J/kg]

Because the specific heats are assumed constant, the latent heats are linear functions of
temperature by Kirchhoff's law.
"""
@inline function latent_heat_fusion(param_set::APS, T)
    LH_f0 = TP.LH_f0(param_set)
    cp_l = TP.cp_l(param_set)
    cp_i = TP.cp_i(param_set)
    return latent_heat_generic(param_set, T, LH_f0, cp_l - cp_i)
end

"""
    latent_heat_generic(param_set, T, LH_0, Δcp)

Internal function. The specific latent heat of a generic phase transition between
two phases, computed using Kirchhoff's law.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]
 - `LH_0`: latent heat at the reference temperature `T_0` [J/kg]
 - `Δcp`: difference in isobaric specific heat capacities between the two phases [J/(kg·K)]

# Returns
 - `L`: latent heat [J/kg]

Because the specific heats are assumed constant, the latent heats are linear functions of
temperature by Kirchhoff's law: `L(T) = LH_0 + Δcp * (T - T_0)`.
"""
@inline function latent_heat_generic(param_set::APS, T, LH_0, Δcp)
    T_0 = TP.T_0(param_set)
    return LH_0 + Δcp * (T - T_0)
end

"""
    latent_heat_mixed(param_set, T, λ)

The specific latent heat of a mixed phase, weighted by the liquid fraction `λ`.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: air temperature [K]
 - `λ`: liquid fraction [dimensionless], 0 ≤ λ ≤ 1

# Returns
 - `L`: latent heat of the mixed phase [J/kg]

Computed as `L = λ * L_v(T) + (1 - λ) * L_s(T)`.
"""
@inline function latent_heat_mixed(param_set::APS, T, λ)
    L_v = latent_heat_vapor(param_set, T)
    L_s = latent_heat_sublim(param_set, T)
    return λ * L_v + (1 - λ) * L_s
end

"""
    humidity_weighted_latent_heat(param_set, q_liq=0, q_ice=0)

Specific-humidity weighted sum of latent heats of liquid and ice evaluated at reference
temperature `T_0`.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `q_liq`: liquid specific humidity [kg/kg]
 - `q_ice`: ice specific humidity [kg/kg]

# Returns
 - `L_q`: humidity-weighted latent heat [J/kg]

Computed as `L_q = LH_v0 * q_liq + LH_s0 * q_ice`. If `q_liq` and `q_ice` are not
provided, this returns zero. Used in liquid-ice potential temperature computations.
"""
@inline function humidity_weighted_latent_heat(
    param_set::APS,
    q_liq = 0,
    q_ice = 0,
)
    LH_v0 = TP.LH_v0(param_set)
    LH_s0 = TP.LH_s0(param_set)
    return LH_v0 * q_liq + LH_s0 * q_ice
end

"""
    latent_heat(param_set, T)
    latent_heat(param_set, T, q_liq, q_ice)

The specific latent heat of phase change for a mixed-phase condensate.

# Arguments
 - `param_set`: thermodynamics parameter set, see the [`Thermodynamics`](@ref) for more details
 - `T`: temperature [K]
 - `q_liq`: (optional) liquid specific humidity [kg/kg]
 - `q_ice`: (optional) ice specific humidity [kg/kg]

# Returns
 - `L`: latent heat [J/kg]

If `q_liq` and `q_ice` are provided, the liquid fraction is computed from these 
(see [`liquid_fraction`](@ref)). If there is no condensate, a temperature-dependent 
partitioning similar to [`liquid_fraction_ramp`](@ref) is used.

If `q_liq` and `q_ice` are not provided, the liquid fraction is computed from a 
temperature-dependent parameterization [`liquid_fraction_ramp`](@ref).

See also [`latent_heat_mixed`](@ref) for the underlying computation.
"""
@inline function latent_heat(param_set::APS, T, q_liq, q_ice)
    λ = liquid_fraction(param_set, T, q_liq, q_ice)
    return latent_heat_mixed(param_set, T, λ)
end

@inline function latent_heat(param_set::APS, T)
    λ = liquid_fraction_ramp(param_set, T)
    return latent_heat_mixed(param_set, T, λ)
end
