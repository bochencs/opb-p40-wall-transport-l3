# Search log

## Initialization

For distance $d=\min(y,1-y)$ from the nearer wall, the base sine profile was $(1-\exp(-d/(0.16L_x)))^2$. A wall perturbation in harmonic $j$ had profile $r^2\exp(-r)/j$, with $r=jd/(0.16L_x)$. The profiles were projected into the no-slip basis by least squares. The final runs used $j=3$ and $j=7$ respectively.

## Selection and refinement

Weak random perturbations at the lower power repeatedly converged to simple rolls. Seeding a third harmonic produced the two-finger branch. A doubled period with subharmonic noise and a separate sine-plus-cosine relaxation gave no improvement in the search runs. In exploratory lower-power refinements, increasing the Fourier cutoff from 36 to 72 and then 108 raised the certificates from 364.2279 to 364.2866 and 364.2921; the final streamlined reproduction trajectory in `reproduce.sh` uses the ladder $20 \to 44 \to 108$.

At the higher power, a stretched grid concentrated too many points near the walls and missed oscillations in the interior. One coarse estimate of 1394.46 certified at only 1064.48. Adding an angular coordinate to the vertical mesh density resolved the interior. The four-finger flow then certified at 1364.4701 with 36 modes and 1367.7254 with 54 modes. Harmonics 8, 9, 11 and 13 were also tested. The large apparent gain from harmonic 8 disappeared under refinement.

The final high-power search increased the Fourier cutoff to 112. The local checker process stopped during field evaluation with 512 vertical terms. Restriction to 508 terms and a further 55 L-BFGS iterations produced the certified file. The direct 508-term truncation certified at 1368.294011 before reoptimization.

## Verification

The four-point centered directional difference at step 0.001 agreed with the analytic derivative of negative log flux to within $4.0\times10^{-12}$ in the small test in `README.md`. Repeating the initial high-power stage reproduced its JSON byte for byte.

| Pe | Checker grid | FV estimate | Optimized dual value | Margin | Certified lower bound |
|---:|:---:|---:|---:|---:|---:|
| 1,000,000 | 576 × 1024 | 364.320798 | 364.293187 | 0.001122 | 364.292065 |
| 10,000,000 | 832 × 2048 | 1368.339097 | 1368.299449 | 0.004946 | 1368.294503 |

Relative to the published reference values of Alben (2023) ($362$ at $\mathrm{Pe}=10^6$ and $1353.6$ at $\mathrm{Pe}=10^7$), the certified lower bounds improve by $2.292065$ and $14.694503$, respectively. The $\mathrm{Pe}=10^6$ certificate exceeds the uncertainty-adjusted L3 threshold ($363.81$, part score $33.6718$, L3), while the $\mathrm{Pe}=10^7$ certificate reaches L2 ($30.0000$, below $1380.672$). Overall, the unmodified checker reports **L3**, standalone weighted total $T = 31.4687$, and corresponding official Judge points $P = 20 + 8(T - 30)/7 = 189687/8750 \approx 21.6785$. The FV estimates are diagnostics, not bounds.

## References

- S. Alben, *Transition to branching flows in optimal planar convection*, Phys. Rev. Fluids **8**, 074502 (2023), doi:10.1103/PhysRevFluids.8.074502, arXiv:2303.16324.
- A. N. Souza, I. Tobasco, and C. R. Doering, *Wall-to-wall optimal transport in two dimensions*, J. Fluid Mech. **889**, A34 (2020), doi:10.1017/jfm.2020.42, arXiv:1908.02896.
