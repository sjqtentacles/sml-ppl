structure Ppl :> PPL =
struct
  type rng = Distrib.rng
  datatype obs = T | F
  type model = { alpha : real, beta : real, observations : obs list }
  type isResult = { mean : real, ess : real }
  type mhResult = { mean : real }

  fun model {alpha, beta} observations = { alpha = alpha, beta = beta, observations = observations }
  fun observe m obsVal =
      let val {alpha, beta, observations} = m
      in {alpha = alpha, beta = beta, observations = obsVal :: observations} end

  fun count obs =
      List.foldl (fn (T, (t, f)) => (t + 1, f) | (F, (t, f)) => (t, f + 1)) (0, 0) obs

  fun posteriorMean m =
      let
        val {alpha, beta, observations} = m
        val (t, f) = count observations
      in (alpha + real t) / (alpha + beta + real (t + f)) end

  fun logLik theta obs =
      let
        fun step (T, l) = if theta <= 0.0 then Real.negInf else l + Math.ln theta
          | step (F, l) = if theta >= 1.0 then Real.negInf else l + Math.ln (1.0 - theta)
      in List.foldl step 0.0 obs end

  fun samplePrior (m : model) rng =
      Distrib.Beta.sample {alpha = #alpha m, beta = #beta m} rng

  fun importanceSample (m : model) n rng0 =
      let
        val {alpha, beta, observations} = m
        val param = {alpha = alpha, beta = beta}
        fun loop (i, rng, wSum, wSqSum, meanAcc) =
          if i >= n then
            let
              val ess = if Real.== (wSqSum, 0.0) then 0.0 else (wSum * wSum) / wSqSum
              val mean = if Real.== (wSum, 0.0) then posteriorMean m else meanAcc / wSum
            in ({ mean = mean, ess = ess }, rng) end
          else
            let
              val (theta, rng') = Distrib.Beta.sample param rng
              val w = Math.exp (logLik theta observations)
            in loop (i + 1, rng', wSum + w, wSqSum + w * w, meanAcc + w * theta) end
      in loop (0, rng0, 0.0, 0.0, 0.0) end

  fun clamp01 x = if x < 0.0 then 0.0 else if x > 1.0 then 1.0 else x

  fun metropolisHastings (m : model) steps rng0 =
      let
        val {alpha, beta, observations} = m
        val param = {alpha = alpha, beta = beta}
        fun logPrior theta =
          if theta <= 0.0 orelse theta >= 1.0 then Real.negInf
          else (alpha - 1.0) * Math.ln theta + (beta - 1.0) * Math.ln (1.0 - theta)
        fun logPost theta = logPrior theta + logLik theta observations
        val (theta0, rng1) = Distrib.Beta.sample param rng0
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
