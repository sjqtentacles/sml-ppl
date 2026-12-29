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

`Ppl.Ppl` is raised when `alpha` or `beta` is not finite and > 0, when the
number of draws or steps is below 1, and when every importance weight is zero.

## Example

`make example` builds and runs [`examples/demo.sml`](examples/demo.sml), which
builds a Beta-Bernoulli model, observes fixed evidence, computes the exact
posterior mean in closed form, and compares it against seeded importance-
sampling and Metropolis-Hastings estimates (output is byte-identical under
MLton and Poly/ML):

```
Probabilistic programming worked example

Beta-Bernoulli model: prior Beta(alpha=2.0, beta=2.0)
  observations: 8 flips (6 heads, 2 tails)

Exact posterior mean (conjugate closed form):
  E[theta | data] = 0.666667

One sample from the prior (seed=42):
  theta ~ prior -> 0.347207

Importance sampling estimate (n=2000, seed continues from prior draw):
  mean = 0.666340   ess = 1143.3275

Metropolis-Hastings estimate (steps=2000, seed continues from IS draw):
  mean = 0.665405

Wave 2 probabilistic stack smoke test (BayesNet/Gmm/Particle/Gp compose):
  stackSmoke () = true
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
