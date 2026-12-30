structure Gmm :> GMM =
struct
  type model = { means : real list, weights : real list, vars : real list }
  exception Invalid of string

  fun checkFit data k =
    let
      val n = List.length data
      val () = if n = 0 then raise Invalid "data must be non-empty" else ()
      val () = if k < 1 then raise Invalid "k must be at least 1" else ()
      val () = if k > n then raise Invalid "k must not exceed the data size"
               else ()
    in
      if List.all Real.isFinite data then ()
      else raise Invalid "data points must be finite"
    end

  fun sortReals (xs : real list) =
    let
      fun merge ([], ys, acc) = List.revAppend (acc, ys)
        | merge (xs, [], acc) = List.revAppend (acc, xs)
        | merge (x :: xs, y :: ys, acc) =
            if x <= y then merge (xs, y :: ys, x :: acc)
            else merge (x :: xs, ys, y :: acc)
      fun sort [] = []
        | sort [x] = [x]
        | sort xs =
            let val h = List.length xs div 2
            in merge (sort (List.take (xs, h)), sort (List.drop (xs, h)), []) end
    in sort xs end

  (* The first n mod k chunks are one longer, so every point is in a chunk. *)
  fun em data k =
    let
      val () = checkFit data k
      val sorted = sortReals data
      val n = List.length sorted
      val (q, r) = (n div k, n mod k)
      fun start i = i * q + Int.min (i, r)
      fun chunk i = List.take (List.drop (sorted, start i), start (i + 1) - start i)
      val means0 = List.tabulate (k, fn i =>
        let val c = chunk i in List.foldl op+ 0.0 c / real (List.length c) end)
    in { means = means0, weights = List.tabulate (k, fn _ => 1.0/real k), vars = List.tabulate (k, fn _ => 1.0) } end
end
