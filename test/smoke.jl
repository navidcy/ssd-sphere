# Tiny CPU smoke test: hydrostatic model on a lat-lon grid, a few time steps.
using Oceananigans
using Oceananigans.Units

@info "Oceananigans" pkgversion(Oceananigans) VERSION Threads.nthreads()

grid = LatitudeLongitudeGrid(CPU();
                             size = (36, 18, 4),
                             longitude = (0, 360),
                             latitude = (-80, 80),
                             z = (-1000, 0),
                             halo = (3, 3, 3))

model = HydrostaticFreeSurfaceModel(grid;
                                    momentum_advection = VectorInvariant(),
                                    coriolis = HydrostaticSphericalCoriolis(),
                                    buoyancy = BuoyancyTracer(),
                                    tracers = :b)

set!(model, b = (λ, φ, z) -> 1e-3 * exp(-((λ - 180)^2 + φ^2) / 200))

Δt = 10minutes
@time time_step!(model, Δt)          # includes compilation
@time for _ in 1:10
    time_step!(model, Δt)
end

@info "Done" model.clock.iteration model.clock.time maximum(abs, model.velocities.u) maximum(abs, model.tracers.b)
@assert model.clock.iteration == 11
@assert all(isfinite, interior(model.tracers.b))
println("SMOKE TEST PASSED")
