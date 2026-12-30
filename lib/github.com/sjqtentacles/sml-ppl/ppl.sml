structure Ppl :> PPL =
struct
  type rng = Distrib.rng
  datatype obs = T | F
  type model = { alpha : real, beta : real, observations : obs list }
  type isResult = { mean : real, ess : real }
  type mhResult = { mean : real }

  exception Ppl of string

  fun checkPos name x =
      if Real.isFinite x andalso x > 0.0 then ()
      else raise Ppl (name ^ " must be finite and > 0")
  (* `model` is a plain record type, so functions check again. *)
  fun checkPrior ({alpha, beta, ...} : model) =
      (checkPos "alpha" alpha; checkPos "beta" beta)

  fun model {alpha, beta} observations =
      let val m = { alpha = alpha, beta = beta, observations = observations }
      in checkPrior m; m end
  fun observe m obsVal =
      let val {alpha, beta, observations} = m
      in {alpha = alpha, beta = beta, observations = obsVal :: observations} end

  fun count obs =
      List.foldl (fn (T, (t, f)) => (t + 1, f) | (F, (t, f)) => (t, f + 1)) (0, 0) obs

  fun posteriorMean m =
      let
        val () = checkPrior m
        val {alpha, beta, observations} = m
        val (t, f) = count observations
      in (alpha + real t) / (alpha + beta + real (t + f)) end

  fun logLik theta obs =
      let
        fun step (T, l) = if theta <= 0.0 then Real.negInf else l + Math.ln theta
          | step (F, l) = if theta >= 1.0 then Real.negInf else l + Math.ln (1.0 - theta)
      in List.foldl step 0.0 obs end

  (* With denormal alpha and beta the draw can be NaN. *)
  fun samplePrior (m : model) rng =
      let
        val () = checkPrior m
        val draw as (theta, _) =
          Distrib.Beta.sample {alpha = #alpha m, beta = #beta m} rng
      in
        if Real.isFinite theta then draw
        else raise Ppl "prior draw is not finite"
      end

  fun importanceSample (m : model) n rng0 =
      let
        val () = checkPrior m
        val () = if n > 0 then () else raise Ppl "number of draws must be > 0"
        (* draws as (log-weight, theta), and the largest log-weight *)
        fun draw (i, rng, acc, top) =
          if i >= n then (acc, top, rng)
          else
            let
              val (theta, rng') = samplePrior m rng
              val lw = logLik theta (#observations m)
            in draw (i + 1, rng', (lw, theta) :: acc, if lw > top then lw else top) end
        val (draws, top, rng) = draw (0, rng0, [], Real.negInf)
        val () = if top > Real.negInf then () else raise Ppl "every importance weight is zero"
        (* weights relative to the largest one, which becomes 1 *)
        fun add ((lw, theta), (wSum, wSqSum, meanAcc)) =
          let val w = Math.exp (lw - top)
          in (wSum + w, wSqSum + w * w, meanAcc + w * theta) end
        val (wSum, wSqSum, meanAcc) = List.foldl add (0.0, 0.0, 0.0) draws
      in ({ mean = meanAcc / wSum, ess = (wSum * wSum) / wSqSum }, rng) end

  fun clamp01 x = if x < 0.0 then 0.0 else if x > 1.0 then 1.0 else x

  fun metropolisHastings (m : model) steps rng0 =
      let
        val () = checkPrior m
        val () = if steps > 0 then () else raise Ppl "steps must be > 0"
        val {alpha, beta, observations} = m
        fun logPrior theta =
          if theta <= 0.0 orelse theta >= 1.0 then Real.negInf
          else (alpha - 1.0) * Math.ln theta + (beta - 1.0) * Math.ln (1.0 - theta)
        fun logPost theta = logPrior theta + logLik theta observations
        val (theta0, rng1) = samplePrior m rng0
        fun mh (i, theta, rng, sum) =
          if i >= steps then ({ mean = sum / real steps }, rng)
          else
            let
              val (eps, rng') = Distrib.Normal.sample {mu = 0.0, sigma = 0.15} rng
              val prop = clamp01 (theta + eps)
              val ratio = Math.exp (logPost prop - logPost theta)
              val (u, rng''') = SplitMix64.real01 rng'
              val (theta', rng'') = if u <= ratio then (prop, rng''') else (theta, rng''')
            in mh (i + 1, theta', rng'', sum + theta') end
      in mh (0, theta0, rng1, 0.0) end

  fun stackSmoke () =
      let
        val net = BayesNet.sprinkler ()
        val _ = BayesNet.query net "Rain" true
        val gmm = Gmm.em [1.0, 1.1, 5.0, 5.1] 2
        val _ = #means gmm
        val _ = Particle.filterStep 1.0 0.0
        val _ = Gp.rbf 0.0 0.0 1.0
        val _ = Gp.predict [0.0, 1.0] [0.0, 1.0] [1.0] 1.0
      in true end
end
