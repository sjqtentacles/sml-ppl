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

    fun raisesPpl f = (ignore (f ()); false) handle P.Ppl _ => true | _ => false
    val flat = {alpha = 1.0, beta = 1.0}

    val () = section "importance weights in the log domain"
    fun alternating n = List.concat (List.tabulate (n, fn _ => [P.T, P.F]))
    fun longRun n =
      let
        val m = P.model flat (alternating n)
        val ({mean, ess}, _) = P.importanceSample m 500 (SplitMix64.seed 0w99)
        val name = Int.toString (2 * n) ^ " observations"
      in
        checkRealTol 0.02 (name ^ ": mean near 1/2") (0.5, mean);
        check (name ^ ": ESS in [1, 500]") (ess >= 1.0 andalso ess <= 500.0)
      end
    (* linear weights: w * w underflows; w is denormal; w is zero *)
    val () = List.app longRun [300, 537, 538, 2000]
    val ({mean = mean1, ess = ess1}, _) = P.importanceSample m0 1 (SplitMix64.seed 0w99)
    val (theta1, _) = P.samplePrior m0 (SplitMix64.seed 0w99)
    val () = checkRealTol 1E~12 "one draw: mean is the draw" (theta1, mean1)
    val () = checkRealTol 1E~12 "one draw: ESS 1" (1.0, ess1)

    val () = section "invalid arguments"
    val () = check "importanceSample n <= 0"
               (List.all (fn n => raisesPpl (fn () => P.importanceSample m0 n rng)) [0, ~1])
    val () = check "metropolisHastings steps <= 0"
               (List.all (fn n => raisesPpl (fn () => P.metropolisHastings m0 n rng)) [0, ~5])
    (* nearly all prior mass at exactly 0.0 and 1.0, where [T, F] is impossible *)
    val () = check "importanceSample with every weight zero"
               (raisesPpl (fn () => P.importanceSample
                  (P.model {alpha = 1E~5, beta = 1E~5} [P.T, P.F]) 10 rng))
    val () = check "non-finite prior draw (denormal alpha and beta)"
               (raisesPpl (fn () => P.samplePrior
                  (P.model {alpha = 1E~310, beta = 1E~310} []) rng))
    val badReals = [0.0, ~1.0, ~1.0E17, Real.posInf, Real.negInf, 0.0 * Real.posInf]
    fun badModels obs =
      List.concat
        (List.map (fn x => [ {alpha = x, beta = 1.0, observations = obs}
                           , {alpha = 1.0, beta = x, observations = obs} ]) badReals)
    val () = check "model checks alpha and beta"
               (List.all (fn {alpha, beta, observations} =>
                            raisesPpl (fn () => P.model {alpha = alpha, beta = beta} observations))
                         (badModels []))
    fun allReject f = List.all (fn m => raisesPpl (fn () => f m)) (badModels [P.T])
    val () = check "posteriorMean checks the record" (allReject P.posteriorMean)
    val () = check "samplePrior checks the record" (allReject (fn m => P.samplePrior m rng))
    val () = check "importanceSample checks the record"
               (allReject (fn m => P.importanceSample m 10 rng))
    val () = check "metropolisHastings checks the record"
               (allReject (fn m => P.metropolisHastings m 10 rng))

    val () = section "wave2 stack smoke"
    val () = check "bayesnet/gmm/particle/gp compose" (P.stackSmoke ())
  in
    Harness.run ()
  end
end
