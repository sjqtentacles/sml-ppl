signature GMM =
sig
  type model = { means : real list, weights : real list, vars : real list }
  (* Raised by `em` for empty data, a point that is NaN or infinite, k < 1, or k
     above the number of points. *)
  exception Invalid of string
  (* The means of k near-equal chunks of the sorted data: the starting point of
     EM, without the iteration of the full sml-gmm. *)
  val em : real list -> int -> model
end
