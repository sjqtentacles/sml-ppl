structure Tests =
struct
  open Harness
  structure P = Ppl

  fun run () =
  let
    val rng = SplitMix64.seed 0w42
    val () = section "model building"
    val m0 = P.model {alpha = 1.0, beta = 1.0} [P.T]
    val m1 = P.observe (P.model {alpha = 2.0, beta = 2.0} []) P.F
    val () = check "observe prepends" (#observations m1 = [P.F])
    val () = checkRealTol 0.001 "Beta(1,1)+T posterior mean 2/3" (2.0 / 3.0, P.posteriorMean m0)

    val () = section "prior sampling"
    val (theta, _) = P.samplePrior (P.model {alpha = 1.0, beta = 1.0} []) rng
    val () = check "sample in (0,1)" (theta > 0.0 andalso theta < 1.0)

    val () = section "importance sampling"
    val (isRes, _) = P.importanceSample m0 500 (SplitMix64.seed 0w99)
    val () = checkRealTol 0.08 "IS mean near analytic" (P.posteriorMean m0, #mean isRes)
    val () = check "ESS positive" (#ess isRes > 0.0)

    val () = section "metropolis hastings"
    val (mhRes, _) = P.metropolisHastings m0 800 (SplitMix64.seed 0w7)
    val () = checkRealTol 0.12 "MH mean near analytic" (P.posteriorMean m0, #mean mhRes)

    val () = section "wave2 stack smoke"
    val () = check "bayesnet/gmm/particle/gp compose" (P.stackSmoke ())
  in
    Harness.run ()
  end
end
