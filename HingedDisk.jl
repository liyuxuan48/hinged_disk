module HingedDisk

using LinearAlgebra, SparseArrays

const CENTER = (0.468, 0.365)
const R = 0.203
const ALPHA = 0.008
const TINITIAL = 0.0
const TWALL = 1.0
const DELTA = TWALL - TINITIAL
const CAPACITY = pi * R^2 * DELTA

include("CutCellGeometry.jl")
include("Reconstruction.jl")
include("HeatDiffusion.jl")
include("AnalyticalSolution.jl")

end
