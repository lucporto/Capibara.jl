# Capibara.jl

This is a package for studying entanglement, steering, and Bell nonlocality of two-qubit states under projective measurements. It includes methods for constructing local hidden-state (LHS) and local hidden-variable (LHV) models, as well as for certifying that a state demonstrates steering and nonlocality. One of the main goals of this project is to be user-friendly and simple to use.

## Visibility bounds

Consider any given two-qubit state `ρ`. We want to compute the maximum value of `η` for which the state

```text
η * ρ + (1 - η) * noise,    0 ≤ η ≤ 1
```

where `noise` can also be any noisy state, exhibits steering or Bell nonlocality.

The methods in the package aim at computing lower and upper bounds on such critical visibilities. The default noise is the maximally mixed state `I₄ / 4`. For most methods, a custom separable density matrix can be supplied with the `noise` keyword argument.

## Installation

Install directly from GitHub in Julia:

```julia
using Pkg
Pkg.add(url = "https://github.com/lucporto/CAPIBARA.jl")
```

## Quick start

Supply a two-qubit density matrix to the function `capibara` to print several visibility bounds using the default methods:

```julia
using CAPIBARA, Ket

ρ = state_phiplus()
capibara(ρ)
```

Individual methods can also be called directly:

```julia
ρ = state_partially_entangled(π / 4)  # |Φ⁺⟩⟨Φ⁺|

visibility_entanglement(ρ)  # ≈ 1/3
max_chsh(ρ)                # ≈ 2√2
visibility_chsh(ρ)         # ≈ 1/√2

# Lower and upper bounds on the steering visibility.
η_lower = visibility_steering_lp(ρ)
η_upper = visibility_steering_lp(ρ; upper = true)
```

## Available methods

| Task | Functions |
| --- | --- |
| Separability and entanglement visibility | `is_separable`, `visibility_entanglement` |
| Steering under all projective measurements | `visibility_steering_lp`, `visibility_steering_sdp`, `visibility_steering_cr` |
| Steering with a bounded number of measurement settings | `visibility_steering_finite`, `visibility_steering_seesaw` |
| Bell nonlocality under all projective measurements | `visibility_nonlocality_lp`, `visibility_nonlocality_fw`, `visibility_nonlocality_cc` |
| Bell nonlocality with a bounded number of settings | `visibility_nonlocality_finite` |
| Violations of the Clauser-Horne-Shimony-Holt (CHSH) inequality | `max_chsh`, `visibility_chsh` |
| Steering and Bell inequalities | `inequality_score_steering`, `inequality_score_seesaw`, `inequality_score_outer` |

The package also provides state families, measurement sets, and Bloch-sphere polytopes, which are useful for several methods. Function docstrings describe the arguments, assumptions, and references.
For example, enter `?visibility_steering_lp` in the Julia REPL.
