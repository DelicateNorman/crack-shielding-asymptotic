# PC-90397 · A sharp constant for near-tent crack shielding

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver credit. 19 December 2026.

[Paper](proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Redacted technical record](trace/actions.jsonl)

We compute the coefficient of the smallest local loss at a prescribed midpoint and prove an error of order d^(8/3). The expansion for the two-peak path is independent of the optimizing step; the latter uses [Denis Titov's local theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3654). The intermediate-deficit global comparison is still open here.

## Reproduction

Python 3.12.3, python-flint 0.9.0. Run from the root, without -O. No external data files or network access needed.

```sh
python3 -B submission/constant.py
```

This imports [side.py](submission/side.py), redoes the full-side root enclosure and then propagates the root cube through the corner amplitude and infinite-notch constant. Both claimed intervals are asserted. See [constant.txt](constant.txt). The paper explains the uniform Taylor bound used with Brouwer. The included mass and current checks come from our earlier review and are not assumptions on the leading coefficient.

Optional direct numerical check, NumPy 2.5.5 and SciPy 1.18.1:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/polygon.py
```

This solves for both displaced peaks at finite deficits and compares two quadrature orders. See [polygon.txt](polygon.txt). Tail digits are platform dependent. The calculation is not a validated error estimate.

## Attribution and scope

The model and limiting release normalization are from [#3419](https://github.com/OpenRSI-Foundation/physics-commons/issues/3419) and [#3573](https://github.com/OpenRSI-Foundation/physics-commons/issues/3573). The two-peak optimizer, reference conformal polygon and starting decimals are from [Titov's proof](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/proof.md), [certificate](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/certificate.md) and [initial data](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/check.py). We reuse our own whole-side integrator from [#3669](https://github.com/OpenRSI-Foundation/physics-commons/issues/3669). The new argument treats release as a squared norm, solves the infinite notch, and estimates the projection error and parity cancellation in the original finite domain.

Mostly AI: OpenAI Codex (gpt-6.3-astra xhigh) for research, proofs, programming, verification and writing. The timestamped trace is a selected redacted record of technical actions, checks and proof development, not a raw personal session. Text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
