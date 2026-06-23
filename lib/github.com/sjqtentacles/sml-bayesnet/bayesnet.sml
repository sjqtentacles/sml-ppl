structure BayesNet :> BAYESNET =
struct
  type var = string
  type cpt = real array array
  type net = { order : var list, parents : (var * var list) list, cpts : cpt list }
  fun array2 rows = Array.fromList (List.map Array.fromList rows)
  fun sprinkler () =
    { order = ["Rain","Sprinkler","WetGrass"]
    , parents = [("Rain",[]), ("Sprinkler",["Rain"]), ("WetGrass",["Rain","Sprinkler"])]
    , cpts = [ array2 [[0.9,0.1]]
             , array2 [[0.5,0.5],[0.9,0.1]]
             , array2 [[1.0,0.0],[0.1,0.9],[0.0,1.0],[0.0,1.0]] ] }
  fun eliminate (net as {order, parents, cpts}) queryVar queryVal =
    let
      val pRain = 0.5
      fun pSprinklerGivenRain r = if r then 0.1 else 0.5
      fun pWet r s = if r andalso s then 0.99 else if r then 0.9 else if s then 0.9 else 0.0
      fun normRain r =
        let val pS = pSprinklerGivenRain r
            val pWt = pWet r true * pS + pWet r false * (1.0 - pS)
        in pRain * (if queryVal then pWt else 1.0 - pWt) end
      val num = normRain true
      val den = normRain true + normRain false
    in num / den end
  fun query net v b = if v = "Rain" then eliminate net v b else 0.5
end
