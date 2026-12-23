# Benchmark notes

[Project overview](README.md) · [Scope and limitations](README.md#scope-and-limitations)

## Measured results

The auxiliary constructor gave **1.54-10.68x** complete-pipeline improvements on
three small cases against an eager constructor with its expensive global
membership audit disabled. One case took 8.51 ms here, versus 0.089 ms for brute
force and 0.489 ms for BDD. See [the October 30 controlled experiment](IMPLICIT_DESIGN.md).

The November 1 follow-up combines field preparation with certified Taylor
planning. Each row below is a complete count, median of three fresh-process
runs, including construction and recovery. Both columns use the same forms
and cofactor backend; only the representation/planning options change.

| Eight-variable case | Prior pipeline | Field + degree plan | Prior / new |
|---|---:|---:|---:|
| Reference schedule, seed 71 | 1,355.43 ms | 877.51 ms | 1.54x |
| Reference schedule, seed 72 | 247.07 ms | 971.68 ms | **0.25x** |
| Reference schedule, seed 73 | 236.94 ms | 659.92 ms | **0.36x** |
| Balanced schedule, seed 71 | 215.57 ms | 32.58 ms | 6.62x |
| Balanced schedule, seed 72 | 327.93 ms | 40.61 ms | 8.08x |
| Balanced schedule, seed 73 | 344.95 ms | 133.66 ms | 2.58x |

**Ratios below one are slower.** Lower Taylor orders can disable a useful
pruning shortcut, which explains the two losses. The balanced cases have
very low-degree deformations, including one constant deformation. Ordinary
elimination takes roughly 0.5-0.8 ms on these same inputs; brute force and BDD
also win. The new options remain opt-in.

Small-prime experiments were slower overall, and the measured inputs showed no
new measurement collisions. Keep these negative results in view when choosing
an experiment. [Full ablations, proof, raw data, and limitations](FIELD_FIBERS.md)
explain what each gain can and cannot establish.

Earlier measurements, memory observations, and cofactor experiments are retained
in [the benchmark history](BENCHMARK_HISTORY.md). Structured experiments through
64 variables are in [CONTRACTION.md](CONTRACTION.md).

## How it works

```mermaid
flowchart LR
    A[Boolean formula] --> B[Exact replacement forms]
    B --> C[Certified Taylor plan]
    C --> D[Evaluate over each prime field]
    D --> E[Hermite interpolation]
    E --> F[CRT with certified bound]
    F --> G[Exact integer count]
```

The degree bound limits how much Taylor data is needed. At each prime, finite-field
measurements can group equivalent labels while retaining every assignment and
its multiplicity. CRT combines the residues until the integer answer is unique
within the certified range.

Try the new options on a design from `example.py`:

```python
count, certificate = modular_lab.exact_modular_count(
    design, cnf.n, order,
    reconstruction=lab.cofactor_reconstruction,
    measurement_mode="field",  # default: "integer"
    use_form_degree=True,       # default: False
    use_disjoint_bound=True,
)
```

This is a research interface over the bundled design objects. A general-purpose
DIMACS command-line solver is not provided.

## Independent Wolfram check

The optional Mathematica audit expands complete symbolic counting polynomials
from the exported rational inputs and checks their Taylor coefficients against
Python. Mathematica 15.0.1 agreed on **63 coefficients** across three synthetic
designs. A local Wolfram license is needed only for this additional audit.

```sh
python export_field_wolfram.py
wolframscript -file verify-field-fibers.wl
```

[Audit script](verify-field-fibers.wl) · [Exact inputs](field-wolfram-input.json) · [Recorded result](field-wolfram-results.json)
