signature GMM =
sig
  type model = { means : real list, weights : real list, vars : real list }
  val em : real list -> int -> model
end
