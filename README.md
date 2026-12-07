# Overview

This repository contains the MatLab programs to simulate the results in the paper "Two-dimensional Entanglement-assisted Quantum  Low-density Parity-check Codes" authored by Pavan Kumar, Karthik Bharadwaj, and Shayan Srinivasa Garani, submitted to PRA.

# Affiliations

Dr. Pavan Kumar, Institute Post-doctoral Fellow, DESE, IISc

Karthik Bharadwaj, PhD student, DESE, IISc

Prof. Shayan Srinivasa Garani, Professor, DESE, IISc

# MATLAB simulations of QC and SC quantum LDPC codes

MATLAB programs used for the performance evaluation of quasi-cyclic (QC) and spatially coupled (SC)
entanglement-assisted quantum LDPC codes. The codes are decoded with the quaternary block-layered
normalized min-sum decoder (QBLNMS) followed by ordered-statistics decoding of order zero (OSD-0).
The SC code uses a sliding-window version of QBLNMS (SW-QBLNMS).

> **AI assistance.** The MATLAB programs in this repository were written and refined with the help of an
> AI assistant (Claude, by Anthropic). The author ran the simulations and is responsible for the results.

## Contents

```
simulations/
  qc_qldpc_qblnms_osd0_p24.m          QC code, p = 24, n = 5184
  sc_qldpc_sw_qblnms_osd0_p12.m       SC code, p = 12, L = 4, n = 5184
  qc_qldpc_girth6_qblnms_osd0_p29.m   QC code, girth 6, p = 29, n = 5046
  qc_qldpc_girth8_qblnms_osd0_p29.m   QC code, girth 8, p = 29, n = 5046
  construct_H_qc_comp_two.m           QC parity-check tensor (used by the p = 24 and SC programs)
  flatten_H_sc.m                      tensor-to-matrix flattening (required; not included, see below)
plots/
  plot_qc_vs_sc.m                     LER of the QC and SC codes
  plot_g6_vs_g8.m                     LER of the girth-6 and girth-8 codes
  plot_bp_vs_osd.m                    BP vs BP + OSD-0 and number of OSD invocations
```

## Requirements

- MATLAB with the Parallel Computing Toolbox (`parpool`, `parfor`) and the Communications Toolbox (`randsrc`).
- `flatten_H_sc.m` must be in the `simulations/` folder. It is called by all four simulation programs.

## Simulations

Run a program from inside `simulations/`. Each program simulates two error models for a list of
depolarizing probabilities `p_d`:

- random depolarizing errors,
- random depolarizing errors plus a `p x p` Markovian burst (correlation weight 0.5).

For every point the program stores the logical error rate (LER) and the BP/OSD statistics: frames on which BP
failed (OSD invoked), frames corrected by OSD, frames with a residual error after OSD, and frames on which BP
converged to a wrong estimate. If no logical error is seen, the number of frames is increased 10 times,
up to 10^6.

| Program | Code | Decoder | Burst |
|---|---|---|---|
| `qc_qldpc_qblnms_osd0_p24.m` | p = 24, c = b = 3, h = 144, n = 5184 | QBLNMS (100 iterations) + OSD-0 | 24 x 24 |
| `sc_qldpc_sw_qblnms_osd0_p12.m` | p = 12, c = b = 3, h = 72, L = 4, n = 5184 | SW-QBLNMS (W = 2, m_s = 1, 25 iterations per window, up to 4 laps) + OSD-0 | 12 x 12 |
| `qc_qldpc_girth6_qblnms_osd0_p29.m` | p = 29, c = 2, b = 3, h = 116, n = 5046, girth 6 | QBLNMS (100 iterations) + OSD-0 | 29 x 29 |
| `qc_qldpc_girth8_qblnms_osd0_p29.m` | p = 29, c = 2, b = 3, h = 116, n = 5046, girth 8 | QBLNMS (100 iterations) + OSD-0 | 29 x 29 |

**Notation.** In the programs, `w1xp` and `w2xp` are the numbers of single `p x p x p` tensor blocks along `k` taken for `H_x` and `H_z`.
In the paper, `w1` and `w2` count block layers of `p` such blocks, so `w1xp = w1*p` and `w2xp = w2*p`.

All decoders use layers of `p` checks and the adaptation ranges alpha in [0.625, 1], beta in [0.7, 0.98].
The two girth programs also check the stacked matrix `[H_x; H_z]` for 4-cycles and 6-cycles before decoding.

The SC, girth-6 and girth-8 programs write a checkpoint after every chunk of frames
(`ckpt_*.mat`); if a run is interrupted, start the same script again and it resumes from the checkpoints.
The p = 24 QC program does not use checkpoints. Each program also writes a diary log (`cwo_*.txt`)
and the final results as `.mat` files; these files are listed in `.gitignore`.

## Plots

The scripts in `plots/` do not run any decoding. They contain the results as plain tables at the top of each file:

- `plot_qc_vs_sc.m`: rows `[p_d, frames, log_err]` for each curve, with LER = `log_err / frames`.
- `plot_g6_vs_g8.m`: LER values for each curve.
- `plot_bp_vs_osd.m`: rows `[p_d, frames, BPfail, OSDcorr, BPwrong, log_err]` taken from the `BREAKDOWN` lines of the simulation logs.

Update the tables when new points are available and re-run the script. Each script saves a `.png` and a `.fig` file.

## Citation

If you use this code, please cite the accompanying paper: .
