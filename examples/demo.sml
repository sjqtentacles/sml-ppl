(* demo.sml - a tiny Beta-Bernoulli probabilistic program: build a model,
   observe fixed evidence, compute the exact posterior mean in closed form,
   and compare it against seeded importance-sampling and Metropolis-Hastings
   estimates. Deterministic: fixed literal seeds for every sampler, so
   output is identical on every run and both compilers. *)

structure P = Ppl

fun fmt n x =
  let val x = if Real.== (x, 0.0) then 0.0 else x
  in Real.fmt (StringCvt.FIX (SOME n)) x
  end

val () = print "Probabilistic programming worked example\n"

val () = print "\nBeta-Bernoulli model: prior Beta(alpha=2.0, beta=2.0)\n"
val m0 = P.model {alpha = 2.0, beta = 2.0} []
val obs = [P.T, P.T, P.T, P.F, P.T, P.F, P.T, P.T]
val m = List.foldl (fn (ob, acc) => P.observe acc ob) m0 obs
val () = print ("  observations: " ^ Int.toString (length obs) ^ " flips (6 heads, 2 tails)\n")

val () = print "\nExact posterior mean (conjugate closed form):\n"
val () = print ("  E[theta | data] = " ^ fmt 6 (P.posteriorMean m) ^ "\n")

val rng0 = SplitMix64.seed 0w42

val () = print "\nOne sample from the prior (seed=42):\n"
val (thetaPrior, rng1) = P.samplePrior m rng0
val () = print ("  theta ~ prior -> " ^ fmt 6 thetaPrior ^ "\n")

val () = print "\nImportance sampling estimate (n=2000, seed continues from prior draw):\n"
val (isRes, rng2) = P.importanceSample m 2000 rng1
val () = print ("  mean = " ^ fmt 6 (#mean isRes) ^ "   ess = " ^ fmt 4 (#ess isRes) ^ "\n")

val () = print "\nMetropolis-Hastings estimate (steps=2000, seed continues from IS draw):\n"
val (mhRes, _) = P.metropolisHastings m 2000 rng2
val () = print ("  mean = " ^ fmt 6 (#mean mhRes) ^ "\n")

val () = print "\nWave 2 probabilistic stack smoke test (BayesNet/Gmm/Particle/Gp compose):\n"
val () = print ("  stackSmoke () = " ^ Bool.toString (P.stackSmoke ()) ^ "\n")
