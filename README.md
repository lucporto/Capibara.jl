[![Banner](https://lucporto.github.io/Capibara.jl/dev/assets/capibara-logo.png)](https://lucporto.github.io/Capibara.jl/dev/)

# Capibara.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://lucporto.github.io/Capibara.jl/dev/)

This is a package for studying entanglement, steering, and Bell nonlocality of two-qubit states under projective measurements. It includes methods for constructing local hidden-state (LHS) and local hidden-variable (LHV) models, as well as for certifying that a state demonstrates steering and nonlocality. One of the main goals of this project is to be user-friendly and simple to use.

## Visibility bounds

Consider any given two-qubit state `ρ`. We want to compute the minimum value of `η` for which the state

```text
η * ρ + (1 - η) * noise,    0 ≤ η ≤ 1
```

exhibits steering or Bell nonlocality. Here, `noise` can be any separable two-qubit state. For most methods, it can be chosen by the user via the `noise` keyword argument. The default noise is the maximally mixed state `I₄ / 4`.

The methods in the package compute lower and upper bounds on such critical visibilities. 

## Installation

Install directly from GitHub in Julia:

```julia
using Pkg
Pkg.add(url = "https://github.com/lucporto/Capibara.jl")
```

## Quick start

Supply a two-qubit density matrix to the function `capibara` to print several visibility bounds using the default methods:

```julia
using Capibara

ρ = [0.5 0.0 0.0 0.5;
     0.0 0.0 0.0 0.0;
     0.0 0.0 0.0 0.0;
     0.5 0.0 0.0 0.5] #two-qubit maximally entangled state

capibara(ρ)
```

Individual methods can also be called directly:

```julia
visibility_entanglement(ρ)  # ≈ 1/3
max_chsh(ρ)                # ≈ 2√2
visibility_chsh(ρ)         # ≈ 1/√2

# Lower and upper bounds on the steering visibility
η_lower = visibility_steering_lp(ρ)
η_upper = visibility_steering_lp(ρ; upper = true)
```

## Available methods

| Task | Functions |
| --- | --- |
| Separability and entanglement visibility | `is_separable`, `visibility_entanglement` |
| Steering under all projective measurements | `visibility_steering_lp`, `visibility_steering_sdp`, `visibility_steering_radius` |
| Steering with a finite number of measurement settings | `visibility_steering_finite`, `visibility_steering_seesaw` |
| Bell nonlocality under all projective measurements | `visibility_nonlocality_lp`, `visibility_nonlocality_fw`, `visibility_nonlocality_posmap` |
| Bell nonlocality with a finite number of settings | `visibility_nonlocality_finite` |
| Violations of the Clauser-Horne-Shimony-Holt (CHSH) inequality | `max_chsh`, `visibility_chsh` |
| Steering and Bell inequalities | `inequality_score_steering`, `inequality_score_seesaw`, `inequality_score_outer`, `visibility_inequality_seesaw`, `visibility_inequality_outer` |

These methods are briefly explained in the paper, and function docstrings describe the arguments, assumptions, and references.
For example, enter `?visibility_steering_lp` in the Julia REPL.

## Measurements and polytopes

Several methods make use of polytopes on the Bloch sphere or finite sets of qubit projective measurements to compute the desired visibilities. These polytopes and sets of measurements can be given as arguments of the respective methods, as documented in the docstrings.

The package provides simple constructions of polytopes and measurements.
The simplest way to construct these is to specify the desired number of vertices or measurements:

```julia
pol = polytope(90)       # 90 three-dimensional unit vectors
M = measurements(100)   # 100 measurements, each of which consists of a vector of two 2×2 projectors summing up to identity
```

Both functions choose a construction based on the requested size.
More specialized methods let you choose the construction explicitly:

| Construction | Polytope function | Measurement function |
| --- | --- | --- |
| Icosahedron | `polytope_icosahedron()` — 12 vertices | `measurements_icosahedron()` — 6 measurements |
| Fibonacci lattice on the sphere | `polytope_fibonacci(m)` | — |
| Fibonacci construction on a hemisphere | `polytope_half_fibonacci(m)` | `measurements_half_fibonacci(m)` |
| Spherical coverings | `polytope_spherical_covering(m)` | — |
| Latitudinal grid with `p` circles, `q` points per circle, and two poles | `polytope_symmetric(p, q)` | — |
| Polyhedronisme constructions | — | `measurements_polyhedronisme(m)` |
| Random measurements sampled according to the Haar measure | — | `measurements_projective_random(m)` |

For a single random measurement, use `random_projective_measurement()`.

Function docstrings list the supported sizes and references. For example, enter `?polytope_spherical_covering` or `?measurements_polyhedronisme` in the Julia REPL.
