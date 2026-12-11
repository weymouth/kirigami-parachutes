include("common.jl")

function make_sphere(domain; N=2^6, R=N÷3, U=1, Re=3700, T=Float32, mem = Array, center=domain[2]÷2)
    body = AutoBody((x,t)->√sum(abs2,x .- center)-R)
    BiotSimulation(domain, (U,0,0), R; ν=U*2R/Re, body, T, mem)
end
