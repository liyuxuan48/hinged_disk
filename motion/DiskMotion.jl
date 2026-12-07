module DiskMotion

using LinearAlgebra, SparseArrays
using ..HingedDisk: CENTER, R, ALPHA, DELTA, CAPACITY, TWALL, TINITIAL,
    Moment, FULL, ZERO, G, W, basis, shift_moments, cutcell_geometry,
    heated_operator, radial_reference, disk_cell_mean
using OrdinaryDiffEqSDIRK: KenCarp4
using SciMLBase: ODEFunction, ODEProblem, solve, successful_retcode, DiscreteCallback, u_modified!

const PIVOT = (CENTER[1] - R, CENTER[2])
const ARC = deg2rad(40.0)
angle(t) = ARC * (1 - cospi(2t)) / 2
center(θ) = PIVOT .+ (R*cos(θ), R*sin(θ))
rotate(p,c,s) = (c*p[1]-s*p[2], s*p[1]+c*p[2])
move(p,c,s) = PIVOT .+ rotate(p.-PIVOT,c,s)

include("PolygonGeometry.jl")
include("DonorFit.jl")
include("Remap.jl")
include("MovingSolve.jl")

end
