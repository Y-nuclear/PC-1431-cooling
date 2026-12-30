# Optimal parity-preserving cooling with a damped qubit

**YNuclear · Independent Researcher**  
[Physics Commons PC-1431](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/) · Research draft · 30 December 2026

[Read the proof](cooling.pdf) · [LaTeX source](cooling.tex) · [Exact benchmark](certify.py) · [Solver](cooling.py) · [Checks](audit.py) · [Research log](log.md)

## What is resolved

The question allows the hardware to be specified. We use the two-qubit parity-preserving model of [Denis Titov, submission #8968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8968). Titov proved the exchange value and the threshold for its optimality, including a strict improvement below the threshold. The unresolved part was the optimum and a usable attaining protocol below it, together with the damping dependence there.

The proposed solution covers every positive finite deadline and every auxiliary damping rate in this model. The main proof is in Sections 4–10. It reduces the low-damping optimization over measurable controls to one scalar. It proves strict decrease of the best attainable overlap with increasing auxiliary damping. The derivative statement uses optimality. An arbitrary fixed waveform can behave differently.

* The plant starts in thermal equilibrium with excited population 0 < p ≤ 1/2. Its upward and downward rates are γp and γ(1−p). The auxiliary starts in the ground state and relaxes at rate κ ≥ 0. Both baths stay on.
* The interaction can be any measurable Hamiltonian preserving parity with operator norm at most g, for 0 < γ ≤ g/10. Bounded local Z detunings are allowed. No ancillary replacements, measurements or extra qubits are used. The target is the plant ground state.
* These assumptions exclude parity-breaking controls and independent transverse local drives. No result for arbitrary plants or auxiliary dimensions is claimed.

## How to use the answer

Divide rates by g and multiply the time budget by g. Compute D₀ in equation (1). If D₀ ≥ 0 use exchange up to the first zero of A₁ or the deadline, whichever comes first. Otherwise keep exchange at full strength. On the even block use strength 0, then +1, then −1, for times w, v, u in that order. Equations (2) and (3) specify the durations and value. An optimum has w > 0 and v > u > 0. Use Pauli Y on the ordered odd basis (01, 10) and on the ordered even basis (00, 11). The two blocks can run simultaneously within one operator-norm bound. Restore units by dividing durations by g and multiplying the drive by g.

The optimum is exactly a one-variable maximum on a compact interval. Section 10 gives the analytic derivative, a rule converging to the least maximizer and an explicit bound on probability error. It assumes no uniqueness or single-peak property.

## Reproduction

Run from this directory with Python 3.10 or later. The certificate needs the standard library only.

```sh
python -I -B certify.py
```

See [certificate-output.txt](certificate-output.txt). For g = T = 1, p = 1/3, γ = 1/10, κ = 1/100, the interval proof gives the following probabilities.

| Quantity | Lower | Upper |
| --- | ---: | ---: |
| Best exchange | 0.8909739812645 | 0.8909739812646 |
| Best parity-preserving drive | 0.8910049648266 | 0.8910049649188 |
| Gain | 0.0000309835620 | 0.0000309836542 |

The exact rational pulse on page 13 is within 1e-10 of the optimum. The script proves this using interval Taylor series, checked meeting-time brackets and subdivision with the analytic interpolation error. Floating-point calculations propose brackets only. This is a certificate for the example conditional on the proof, with no reliance on a floating-point optimum.

For the general numerical solver and the independent checks, use NumPy, SciPy and SymPy. Tested with Python 3.13.5, NumPy 2.2.6, SciPy 1.16.3 and SymPy 1.13.3.

```sh
python -B cooling.py
python -B cooling.py --p 0.5 --gamma 0.1 --kappa 0 --T 5 --grid 256
python -B audit.py
```

The solver samples a grid and refines bracketed stationary points. The displayed grid bound excludes rounding. Close to thresholds or for very small gains, floating-point errors can hide a switch. The solver may print slightly different near-optimal durations from the rational witness. Only the benchmark script produces a rigorous numerical enclosure. [audit-output.txt](audit-output.txt) records the symbolic, rational, full density-matrix and derivative checks.

To rebuild the paper with a TeX installation including newtx and TikZ, run the following command twice.

```sh
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape cooling.tex
```

## Relation to prior work

* [PC-1431](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/) and [Titov's Commons record](https://openrsi.foundation/openrsi-physics/commons/r/PCR-8968/). The [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/6a56f69e9dce7e02810e822caa0e9e13803fab5a/pc-1431-damped-qubit/proof.md) supplies the model, backward reduction, exchange solution and threshold. Sections 11–12 of the paper present the exchange comparison with our conventions.
* [Jacobs, Problem 14](https://arxiv.org/abs/1304.0819) gives the broader motivation.
* [Wang et al., Fig. 2](https://arxiv.org/abs/1205.3456) discuss first-order cooling and numeric optimization with auxiliary damping.
* [Fischer et al., Eq. (22)](https://arxiv.org/abs/1901.05756) give the noiseless-plant resonant time.

## Review status

OpenAI Codex assisted with the derivation, implementation, writing and two additional AI checks. Physics Commons requires expert review for this entry. There is no official checking program or acceptance verdict. The research log summarizes work on this problem. A full agent trajectory is separate and is not included.
