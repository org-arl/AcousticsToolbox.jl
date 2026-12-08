using TestItems

@testitem "models" begin
  using UnderwaterAcoustics
  m = models()
  @test m isa Vector{Type{<:UnderwaterAcoustics.AbstractPropagationModel}}
  @test Bellhop ∈ m
  @test Kraken ∈ m
end

@testitem "phase" begin
  using UnderwaterAcoustics
  using Statistics
  f = 1000.0
  ω = 2π * f
  phase_error(x, y) = abs(rad2deg(angle(x / y)))
  env = UnderwaterEnvironment(bathymetry=50.0, soundspeed=1500.0, seabed=FluidBoundary(1900.0, 1700.0, 0.0))
  tx = AcousticSource(0.0, -20.0, f)
  rxs = [AcousticReceiver(r, -30.0) for r ∈ 100.0:100.0:5000.0]
  field(pm) = [acoustic_field(pm, tx, rx) for rx ∈ rxs]
  x_ref = field(PekerisRayTracer(env; max_bounces=32))
  for pm ∈ [Bellhop(env), BellhopJL(env), Kraken(env; chigh=1700.0), KrakenJL(env; chigh=1700.0), Orca(env)]
    x = field(pm)
    @test median(phase_error.(x, x_ref)) < 15
    @test median(phase_error.(x, conj.(x_ref))) > 45
  end
  for pm ∈ [Bellhop(env), BellhopJL(env)]
    x = field(pm)
    x_sum = [sum(a -> a.ϕ * cis(-ω * a.t), arrivals(pm, tx, rx; paths=false)) for rx ∈ rxs]
    @test median(phase_error.(x_sum, x)) < 2
    @test median(abs.(20 * log10.(abs.(x_sum ./ x)))) < 0.5
  end
  for pm ∈ [Kraken(env; chigh=1700.0), KrakenJL(env; chigh=1700.0), Orca(env)]
    @test all(a -> imag(a.kᵣ) < 0, arrivals(pm, tx, rxs[1]))
  end
end
