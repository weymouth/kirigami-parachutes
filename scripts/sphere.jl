# Flow around a sphere at Re=U2R/ν=3700 on four domain sizes (validation case in the appendix).
# Output: sphere_*.jld2 (pressure and total drag histories) and the final flow state of each domain
# (sphere_*_t200.jld2); the 320x176x176 state is used by figure_A2 in figures/figures.jl
include(joinpath(@__DIR__,"..","src","sphere.jl"))
using CUDA,JLD2
mkpath(datadir); cd(datadir)

# size and sphere centre; the first domain is too narrow, the others scale 320x176x176 by 1.5 and 2
params = [((256,128,128),SA[64,64,64]) ((320,176,176),SA[64,88,88]) ((480,264,264),SA[96,132,132]) ((640,352,352),SA[128,176,176])]
for (domain,center) in params
    # make the sim
    sim = make_sphere(domain;center,R=44,mem=CUDA.CuArray)
    sim_step!(sim;remeasure=false)
    time = 0.1:0.1:200
    t = map(i->string(i),domain)
    # run
    drag = map(time) do tᵢ
        sim_step!(sim,tᵢ;remeasure=false)
        @show tᵢ
        -[WaterLily.pressure_force(sim)[1],WaterLily.total_force(sim)[1]]/(0.5π*sim.L^2)
    end
    save!("sphere_$(t[1])x$(t[2])x$(t[3])_t200.jld2",sim)
    jldsave("sphere_$(t[1])x$(t[2])x$(t[3]).jld2"; time, pressure=first.(drag), total=last.(drag))
end
