signature GP =
sig
  (* Raised by `rbf` and `predict` for a NaN length-scale. *)
  exception Invalid of string

  (* rbf l x x' = exp(- (x - x')^2 / (2 l^2)); l = 0 gives the limit, 1 if
     x = x' and else 0. *)
  val rbf : real -> real -> real -> real
  val predict : real list -> real list -> real list -> real -> real list
end
