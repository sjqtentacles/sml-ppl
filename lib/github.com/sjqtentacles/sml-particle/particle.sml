structure Particle :> PARTICLE =
struct
  fun filterStep z x = 0.9 * x + 0.1 * z
  fun compareKalman () = (0.90990990991, filterStep 1.0 0.0)
end
