# Steady wall-to-wall heat transport

Two no-slip flows carry heat across a unit-depth layer. Each uses one large roll pair in the interior. Within each half-period, the flow divides into two main fingers near the walls at $\mathrm{Pe}=10^6$ and four at $\mathrm{Pe}=10^7$.

| Pe | Period | Fourier cutoff | Vertical terms | Certified Nu | Part |
|---:|---:|---:|---:|---:|:---:|
| 1,000,000 | 0.0776422001302241 | 108 | 256 | 364.292065 | L3 |
| 10,000,000 | 0.038811831991457914 | 112 | 508 | 1368.294503 | L2 |

The unmodified official checker reports **overall L3**, a standalone weighted total of **$T = 31.4687$** ($0.4 \times 33.6718 + 0.6 \times 30.0000$, rounded down to four decimals), and corresponding official Judge points of **$P = 20 + 8(T - 30)/7 = 189687/8750 \approx 21.6785$** (under the L3 cap of 50). Both parts exceed the published reference values of Alben (2023) ($362$ at $\mathrm{Pe}=10^6$ and $1353.6$ at $\mathrm{Pe}=10^7$); the $\mathrm{Pe}=10^6$ part clears the uncertainty-adjusted L3 threshold $363.81$ ($+2.292065$ over $362$), while the $\mathrm{Pe}=10^7$ part reaches L2 ($+14.694503$ over $1353.6$, below the uncertainty-adjusted L3 line $1380.672$). Full diagnostics are in `check_output.txt`.

## References

- S. Alben, *Transition to branching flows in optimal planar convection*, Phys. Rev. Fluids **8**, 074502 (2023), doi:10.1103/PhysRevFluids.8.074502, arXiv:2303.16324.
- A. N. Souza, I. Tobasco, and C. R. Doering, *Wall-to-wall optimal transport in two dimensions*, J. Fluid Mech. **889**, A34 (2020), doi:10.1017/jfm.2020.42, arXiv:1908.02896.

## Verify the supplied coefficients

Set `CHECKER` to the official `tests/check.py` file. Run from the package root:

```sh
VECLIB_MAXIMUM_THREADS=1 RSI_CHECK_THREADS=1 python3 -I "$CHECKER" submission
```

The checker needs only `submission/pe1e6.json` and `submission/pe1e7.json`. It reconstructs, normalizes and certifies both fields independently. See [Proof.md](Proof.md) for the bound and [log.md](log.md) for search diagnostics.

## Rebuild the flows

The numerical environment used Python 3.13.13, NumPy 2.5.5 and SciPy 1.18.1 on arm64 with Accelerate. With these dependencies available, run:

```sh
PYTHON=python3 sh reproduce.sh rebuilt
VECLIB_MAXIMUM_THREADS=1 RSI_CHECK_THREADS=1 python3 -I "$CHECKER" rebuilt
```

`reproduce.sh` starts from analytic profiles, saves intermediate coefficients in a new `stages.*` directory and writes the two final JSON files in `rebuilt`. The search is deterministic on the recorded setup. Floating-point differences in factorizations and line searches can change the trajectory on other systems.

For a small directional derivative test, run:

```sh
python3 optimize.py --sym --branch 3 --test --steps 1 --out trial.json
```

`--width` counts horizontal cells in the simulated span, `--depth` controls the nodes per half-height, and `--modes` and `--degree` set the Fourier cutoff and vertical basis count. `--sym` imposes rotation symmetry. The default uses reflecting sides on half a period; `--full` enables both sine and cosine modes across a full period. With `--src`, `--repeat` multiplies the period and Fourier indices together before perturbation by `--noise`.
