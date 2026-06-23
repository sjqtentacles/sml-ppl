# sml-ppl

[![CI](https://github.com/sjqtentacles/sml-ppl/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-ppl/actions/workflows/ci.yml)

Wave 3 probabilistic programming DSL over the Wave 2 inference stack.

## Scope and limitations

This library composes **sml-distrib** sampling with a tiny observe/sample model
language. Vendored Wave 2 libs (**BayesNet**, **Gmm**, **Particle**, **Gp**) are
intentional stubs — `stackSmoke` exercises their APIs but does not perform full
inference. Importance sampling and a simple random-walk Metropolis–Hastings
sampler are provided for conjugate Beta–Bernoulli models only.

## API sketch

```sml
val m = Ppl.model {alpha = 1.0, beta = 1.0} [Ppl.T]
val mean = Ppl.posteriorMean m                      (* analytic 2/3 *)
val (is, rng') = Ppl.importanceSample m 1000 rng
val (mh, rng'') = Ppl.metropolisHastings m 500 rng
```

## Building

```sh
make all-tests   # MLton + Poly/ML
```

## Layout

LIB-canonical (`lib/github.com/sjqtentacles/sml-ppl/`). Vendors distrib, prng,
bayesnet, gmm, particle, gp, matrix, kalman.

## License

MIT. See [LICENSE](LICENSE).
