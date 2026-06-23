structure Gmm :> GMM =
struct
  type model = { means : real list, weights : real list, vars : real list }
  fun em data k =
    let val split = (List.length data) div k
        fun chunk i = List.take (List.drop (data, i * split), split)
        val means0 = List.tabulate (k, fn i =>
          let val c = chunk i in List.foldl op+ 0.0 c / real (List.length c) end)
    in { means = means0, weights = List.tabulate (k, fn _ => 1.0/real k), vars = List.tabulate (k, fn _ => 1.0) } end
end
