# AFMPC-MIMO: adaptive Takagi–Sugeno fuzzy MPC of a coupled three-tank system with advanced population-based solvers

Code accompanying the article (simulation study, MIMO extension of Taieb, Salhi, Chaari, ISA Transactions 131, 2022).

## Contents
| Folder | Content |
|---|---|
| `matlab/` | Plant simulator, TS identification (Gustafson–Kessel + LS), online RLS, MPC cost, 9+ solvers (PSO, CS, GWO, HHO, CMA-ES IPOP, L-SHADE, jSO, PSOCS, L-SHADE–PSOCS), SQP reference, benchmark, closed-loop, ablation and sensitivity scripts, LMI terminal design (YALMIP), `bench_*` files (real bench, reserved for a second article) |
| `verify/` | `verify_terminal_ingredients.py`: independent numerical check of Proposition 1 (Python, numpy + scipy). Output of the reported run in `verify_output.txt` |
| `paper/` | LaTeX source, bibliography, table generator and the generated tables/figures |

## Reproduction
1. MATLAB R2020a or later (Statistics and Optimization toolboxes recommended; YALMIP + an SDP solver for the LMI design).
2. `matlab/test_optimizers.m` checks every solver (budget, bounds, consistency).
3. `matlab/run_all.m` (set `QUICK=false` for the full protocol) runs identification, benchmark, closed-loop tests and writes `results.mat`.
4. `python3 paper/make_results_from_mat.py` regenerates the LaTeX tables.
5. Terminal ingredients: `matlab/run_terminal_check.m` (YALMIP) and `python3 -I verify/verify_terminal_ingredients.py full.mat`.
Random seeds are fixed in the scripts.

## Notes and limitations
- L-SHADE and jSO are re-implementations from the published descriptions, not the official code. The direction of the jSO parameter `p` is ambiguous in the original paper; both variants are provided (`opts.pDecreasing`) and compared in `run_jso_p_check.m`.
- The benchmark is a 8-function test set with budget 2000·D, not the official CEC-2017 suite.
- The plant parameters in `threetank_params.m` come from the bench used in the thesis cited in the article; the pump dead zone and the sensor noise are assumptions.
- The terminal-ingredient result is nominal and local (assumption A1 in the article) and is not activated in the reported closed-loop runs.
- Files `bench_*` are for the experimental study and are not used by the simulation results.

## Citation
See `CITATION.cff`. Please also cite the original SISO article (DOI 10.1016/j.isatra.2022.05.018).

## License
MIT (see `LICENSE`).
