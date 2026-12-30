(* ppl.sig — tiny probabilistic programming DSL over Wave 2 inference stubs.

   Wave 2 vendors (BayesNet, Gmm, Particle, Gp) are intentionally minimal;
   this library composes Distrib sampling with a small observe/sample model
   language and documents those limits in README. *)

signature PPL =
sig
  type rng = Distrib.rng

  (* Raised by `model` and by every function below that uses a prior, unless
     alpha and beta are finite and > 0; by `importanceSample` and
     `metropolisHastings` for a count below 1; and by `importanceSample` when
     every draw has likelihood zero. *)
  exception Ppl of string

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

  (* Self-normalized importance sampling with the prior as proposal. The
     weights are normalized in the log domain, so long observation lists do
     not underflow; `ess` is between 1 and the number of draws. *)
  type isResult = { mean : real, ess : real }
  val importanceSample : model -> int -> rng -> isResult * rng

  type mhResult = { mean : real }
  val metropolisHastings : model -> int -> rng -> mhResult * rng

  (* Smoke-test Wave 2 probabilistic stack APIs. *)
  val stackSmoke : unit -> bool
end
