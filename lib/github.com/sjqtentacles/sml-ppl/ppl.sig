(* ppl.sig — tiny probabilistic programming DSL over Wave 2 inference stubs.

   Wave 2 vendors (BayesNet, Gmm, Particle, Gp) are intentionally minimal;
   this library composes Distrib sampling with a small observe/sample model
   language and documents those limits in README. *)

signature PPL =
sig
  type rng = Distrib.rng

  datatype obs = T | F

  type model = {
    alpha : real,
    beta : real,
    observations : obs list
  }

  val model : { alpha : real, beta : real } -> obs list -> model
  val observe : model -> obs -> model

  (* Conjugate Beta-Bernoulli posterior mean. *)
  val posteriorMean : model -> real

  val samplePrior : model -> rng -> real * rng

  type isResult = { mean : real, ess : real }
  val importanceSample : model -> int -> rng -> isResult * rng

  type mhResult = { mean : real }
  val metropolisHastings : model -> int -> rng -> mhResult * rng

  (* Smoke-test Wave 2 probabilistic stack APIs. *)
  val stackSmoke : unit -> bool
end
