module LaserFields

using SpecialFunctions
using DelimitedFiles
using DataInterpolations
using LinearAlgebra
using StaticArrays

export LaserField, LaserFieldCollection, make_laserfield
export E_field, A_field, E_fourier, A_fourier, E_posfreq, A_posfreq
export PolarizedLaserField, polarization_symmetry
export start_time, end_time, envelope, Teff

include("constants.jl")
include("typedef.jl")
include("fielddefs.jl")
include("polarization.jl")
include("make_field.jl")
include("precompile.jl")

end