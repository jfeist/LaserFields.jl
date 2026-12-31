"""
    PolarizedLaserField(pulse::LaserField, polarization)

Laser field with the time dependence given by the (scalar) field `pulse`, and a polarization that is described by a complex
unit vector p,

    E(t) = 2 Re[p E⁺(t)] = Re(p) E₁(t) + Im(p) E₂(t),

where E⁺(t) is the positive-frequency part of `pulse` (see [`E_posfreq`](@ref)), E₁(t) is the field of `pulse`, and E₂(t) is
the same with a phase ϕ0 - π/2. For linear polarization, p is real and E(t) = p E₁(t). Usually created with the argument
`polarization` of [`LaserField`](@ref).

`polarization` can be
- `"x"`, `"y"`, or `"z"`,
- a real vector for linear polarization, e.g., `[1,0,1]`,
- a complex vector for elliptical polarization, e.g., `[1,im,0]` (circular) or `[1,0.5im,0]`,
- a string with three components, separated by commas or spaces, e.g., `"1,0,1"` or `"1,0.5i,0"`. The components can also be
  strings, e.g., `[1,"0.5i",0]`.
Vectors are normalized. For `[1,im,0]`, the field rotates counterclockwise in the xy plane (from x to y), such that absorption
of a photon changes the magnetic quantum number by +1.

The phase of p adds to the phase of the pulse: `cis(α)*p` gives the same field as p with ϕ0 - α. E.g., `[im,0,0]` is linear
polarization along x with a phase ϕ0 - π/2. If Re(p) and Im(p) are the major and minor axes of the polarization ellipse, ϕ0 is
the phase of the field along the major axis. For an ellipse in the xy plane with the major axis at an angle θ and a ratio ε of
the axes, this is given by `[cos(θ)-im*ε*sin(θ), sin(θ)+im*ε*cos(θ), 0]`.

Since p is normalized, the cycle-averaged intensity does not depend on the polarization. `E0` (and `intensity_Wcm2`) are those
of a linearly polarized field with the same cycle-averaged intensity, and the peak field strength is E0/√(1+ε²).

For fields without oscillation (`ω0 = 0`) and those read from a file, p has to be real.

The field is obtained as a vector (x,y,z) with [`E_field_vec`](@ref), [`A_field_vec`](@ref), etc. The functions that
return a number (`lf(t)`, `E_field`, `A_field`, ...) are only defined for fields along z, and throw an error otherwise.
The parameters of the pulse (`lf.E0`, `lf.ω0`, `lf.t0`, ...) can be accessed directly.
"""
struct PolarizedLaserField{L<:LaserField,T<:Union{Float64,ComplexF64}} <: LaserField
    pulse::L
    pol::SVector{3,T}
    # T is Float64 if and only if the vector is real, so that the type determines how the field is evaluated
    function PolarizedLaserField(pulse::LaserField, polarization)
        pol = polarization_vector(polarization)
        _has_polarization(pulse) && throw(ArgumentError("the pulse of a PolarizedLaserField cannot have a polarization itself"))
        if eltype(pol) <: Complex && !_has_carrier(pulse)
            throw(ArgumentError("the polarization vector has to be real for readin laser fields and fields without oscillation (ω0 = 0)"))
        end
        new{typeof(pulse),eltype(pol)}(pulse, pol)
    end
end

_has_polarization(::LaserField) = false
_has_polarization(::PolarizedLaserField) = true
_has_polarization(lf::LaserFieldCollection) = any(_has_polarization, lf.lfs)

# can the field be split into E⁺(t) and E⁻(t), such that the polarization vector can be complex?
_has_carrier(lf::LaserField) = !iszero(lf.ω0)
_has_carrier(::InterpolatingLaserField) = false
_has_carrier(lf::LaserFieldCollection) = all(_has_carrier, lf.lfs)

"""
    polarization_vector(polarization)

Unit vector p (an `SVector`, real or complex) for the argument `polarization` described in [`PolarizedLaserField`](@ref).
"""
polarization_vector(polarization) = _normalize_polarization(_parse_polarization(polarization))

function _parse_polarization(pol::Union{AbstractString,Symbol})
    s = lowercase(strip(string(pol)))
    s == "x" && return SVector(1.,0.,0.)
    s == "y" && return SVector(0.,1.,0.)
    s == "z" && return SVector(0.,0.,1.)
    v = split(s, r"[\s,]+"; keepempty=false)
    length(v) == 3 || _throw_polarization(pol)
    return _parse_polarization(v)
end
function _parse_polarization(pol)
    length(pol) == 3 || _throw_polarization(pol)
    v = SVector{3}(Tuple(_parse_component(x, pol) for x in pol))
    all(isfinite, v) && !all(iszero, v) || throw(ArgumentError("polarization must be finite and nonzero, is $pol"))
    return v
end
_throw_polarization(pol) =
    throw(ArgumentError("polarization = $pol is not known, must be x, y, z, or a vector with three components like 1,0,1 or 1,0.5i,0"))

# a number, or a string like "1", "-0.5i", "i", "1-i", "1e-1+2.5i", where the imaginary unit can be i, j, or im
const _COMPONENT_REGEX = let num = raw"(?:\d+\.?\d*|\.\d+)(?:[ed][+-]?\d+)?"
    Regex("^(?:([+-]?$num)|([+-]?$num)?((?:(?<=.)[+-]|^[+-]?)(?:$num)?)(?:im|i|j))\$")
end
_parse_component(x::Number, pol) = x
function _parse_component(x::AbstractString, pol)
    m = match(_COMPONENT_REGEX, lowercase(strip(x)))
    isnothing(m) && _throw_polarization(pol)
    num(s) = parse(Float64, replace(s, 'd'=>'e'))
    isnothing(m[1]) || return complex(num(m[1]))
    im_ = m[3] in ("","+") ? 1. : (m[3] == "-" ? -1. : num(m[3]))
    return complex(isnothing(m[2]) ? 0. : num(m[2]), im_)
end

function _normalize_polarization(pol::SVector{3})
    # normalize the largest component first, to keep vectors along the axes exact
    pol = pol / maximum(abs, pol)
    pol = pol / norm(pol)
    # remove components that are only rounding errors, as they would change the symmetry of the field
    clean(x) = abs(x) < 4eps() ? 0. : Float64(x)
    re, im_ = clean.(real.(pol)), clean.(imag.(pol))
    return all(iszero, im_) ? re : complex.(re, im_)
end

Base.getproperty(lf::PolarizedLaserField, s::Symbol) = s in (:pulse,:pol) ? getfield(lf,s) : getproperty(getfield(lf,:pulse),s)
Base.propertynames(lf::PolarizedLaserField) = (:pulse, :pol, propertynames(lf.pulse)...)

# these do not depend on the polarization, as the cycle-averaged intensity is that of the pulse
start_time(lf::PolarizedLaserField) = start_time(lf.pulse)
end_time(lf::PolarizedLaserField) = end_time(lf.pulse)
TX(lf::PolarizedLaserField) = TX(lf.pulse)
envelope(lf::PolarizedLaserField,t) = envelope(lf.pulse,t)
Teff(lf::PolarizedLaserField,n_photon) = Teff(lf.pulse,n_photon)

# is the field along z?
_is_z_field(::LaserField) = true
_is_z_field(lf::PolarizedLaserField) = iszero(lf.pol[1]) && iszero(lf.pol[2])
_is_z_field(lf::LaserFieldCollection) = all(_is_z_field, lf.lfs)

# fields without polarization are along z
_zvec(x) = SVector(zero(x), zero(x), x)

for (f,fpos) in ((:E_field,:E_posfreq), (:A_field,:A_posfreq))
    fvec, fposvec = Symbol(f,:_vec), Symbol(fpos,:_vec)
    @eval begin
        $fvec(lf::LaserField,t) = _zvec($f(lf,t))
        $fvec(lf::PolarizedLaserField{<:LaserField,Float64},t) = lf.pol * $f(lf.pulse,t)
        $fvec(lf::PolarizedLaserField{<:LaserField,ComplexF64},t) = 2 * real(lf.pol * $fpos(lf.pulse,t))
        $fposvec(lf::LaserField,t) = _zvec($fpos(lf,t))
        $fposvec(lf::PolarizedLaserField,t) = lf.pol * $fpos(lf.pulse,t)
    end
end

E_fourier_vec(lf::LaserField,ω) = _zvec(E_fourier(lf,ω))
E_fourier_vec(lf::PolarizedLaserField{<:LaserField,Float64},ω) = lf.pol * E_fourier(lf.pulse,ω)
function E_fourier_vec(lf::PolarizedLaserField{<:LaserField,ComplexF64},ω)
    # E(t) = p E⁺(t) + p* E⁻(t)
    Epos, Eneg = _E_fourier_parts(lf.pulse,ω)
    return lf.pol * Epos + conj(lf.pol) * Eneg
end
A_fourier_vec(lf::LaserField,ω) = E_fourier_vec(lf,ω) / (-1im*ω)

for f in (:E_field, :A_field, :E_posfreq, :A_posfreq, :E_fourier, :A_fourier)
    fvec = Symbol(f,:_vec)
    @eval begin
        function $f(lf::PolarizedLaserField,t)
            _is_z_field(lf) || _throw_not_z($(string(f)),lf)
            return $fvec(lf,t)[3]
        end
        $fvec(lf::LaserFieldCollection,t) = sum(Base.Fix2($fvec,t), lf.lfs)
    end
end
@noinline _throw_not_z(f,lf) = throw(ArgumentError(
    "$f is only defined for laser fields along z, but the field has polarization $(lf.pol). Use $(f)_vec to get the field " *
    "as a vector (x,y,z), or lf.pulse for the pulse without polarization."))

"""
    E_field_vec(lf,t)
    A_field_vec(lf,t)

Electric field and vector potential as vectors (x,y,z) (an `SVector`). Fields without polarization are along z.
"""
E_field_vec, A_field_vec

"""
    E_posfreq_vec(lf,t)
    A_posfreq_vec(lf,t)

Positive-frequency parts of the electric field and vector potential as (complex) vectors (x,y,z), see
[`E_posfreq`](@ref).
"""
E_posfreq_vec, A_posfreq_vec

"""
    E_fourier_vec(lf,ω)
    A_fourier_vec(lf,ω)

Fourier transforms of the components (x,y,z) of the electric field and vector potential.
"""
E_fourier_vec, A_fourier_vec

"""
    polarization_symmetry(lf)
    polarization_symmetry(lfs)

Symmetry of the polarization of a laser field, a `LaserFieldCollection`, or several fields (a vector or tuple). Returns
a named tuple with
- `z_fields`, `xy_fields`: there are fields with components along z / in the xy plane,
- `single_axis`: all fields are linearly polarized along the same axis,
- `coplanar`: all fields are in the same plane.
"""
polarization_symmetry(lf::LaserField) = polarization_symmetry((lf,))
polarization_symmetry(lfs) = _polarization_symmetry(reduce(vcat, (_polarization_vectors(lf) for lf in lfs)))

_polarization_vectors(::LaserField) = [SVector{3,ComplexF64}(0,0,1)]
_polarization_vectors(lf::PolarizedLaserField) = [SVector{3,ComplexF64}(lf.pol)]
_polarization_vectors(lf::LaserFieldCollection) = reduce(vcat, (_polarization_vectors(l) for l in lf.lfs))

function _polarization_symmetry(pols; tol=1e-14)
    z_fields  = any(p -> !iszero(p[3]), pols)
    xy_fields = any(p -> !(iszero(p[1]) && iszero(p[2])), pols)
    # directions (real unit vectors) that span the polarization of the fields
    axes = SVector{3,Float64}[]
    for p in pols
        # if the real and imaginary parts are parallel (linear polarization), only use the longer one, as the other one can be very
        # small, with a direction that is only given by rounding errors
        a, b = norm(real(p)) >= norm(imag(p)) ? (real(p),imag(p)) : (imag(p),real(p))
        push!(axes, normalize(a))
        norm(cross(a,b)) > tol && push!(axes, normalize(b))
    end
    # normal vector of the plane given by the first axis and the one that is furthest away from it
    normals = [cross(axes[1],v) for v in axes]
    n = normals[argmax(norm.(normals))]
    single_axis = norm(n) <= tol
    coplanar = single_axis || all(v -> abs(dot(normalize(n),v)) <= tol, axes)
    return (; z_fields, xy_fields, single_axis, coplanar)
end
