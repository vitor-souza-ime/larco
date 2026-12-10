# LARCO — public release 0

**Localization Ambiguity Recovery via Common-Motion Optimization**

LARCO is a model-based recovery planner for map-based mobile robot navigation with ambiguous localization and intermittent LiDAR observations. It searches bounded common displacements across retained weighted pose hypotheses, rewards predicted scan distinguishability during recovery, and screens each executed primitive against continuous geometric clearance.

## Reproduce in MATLAB Online

Upload `run_larco.m` from this repository to the current MATLAB folder. No additional toolbox or external dataset is required.

```matlab
clear functions; clc; close all;
run_larco(60);
```

This generates 180 maps, 7,200 comparative missions and 2,340 sensitivity/ablation missions (9,540 total). The `_numeric.zip` is the backup; send/use `_complete.zip` only after the program reports `graphics failures: 0`. It contains maps, raw trajectory and sensor logs, consolidated CSV/MAT files, statistical tests, code, eight PNG images, eleven SVG plots and a GIF. A smoke test with `run_larco(3)` produces 477 missions. To regenerate graphics from an extracted results directory, use `run_larco('figures',folder)`. Planning times vary by machine and load.

## Experimental evidence

Reference blackout, 180 paired maps per policy:

| Method | Confirmed success | Collision rate | Mean waits |
|---|---:|---:|---:|
| MAP | 73.33% | 18.89% | 0.00 |
| Robust Wait | 78.89% | 1.67% | 13.71 |
| Robust Active | 83.89% | 2.22% | 6.16 |
| Recovery Progress | 83.33% | 3.33% | 5.84 |
| LARCO | 87.78% | 3.33% | 1.83 |

Primary paired success comparison versus Recovery Progress: eight additional completed missions and no lost successes; exact McNemar p = 0.0078125. Both had six contacts; the conservative 95% paired-difference interval is −0.70 to +9.22 percentage points. Waiting decreased by approximately 68.6%. These are simulated outcomes, not guarantees of safety.

## Paper figures

The following charts are deterministic visualizations of the MATLAB summary table, also used in the journal manuscript.

### Recovery information ablation

![Recovery-information weight and success](figures/paper/weight_success.svg)

### Recovery horizon

![Recovery horizon and mean waits](figures/paper/horizon_waits.svg)

### Clearance trade-off

![Safety margin versus success and collision](figures/paper/margin_tradeoff.svg)

The native MATLAB graphics additionally include six 3D environments, the graphical robot and close-up, entropy plots, trajectory comparison, robustness intervals and navigation animation. Run the full benchmark to generate them; the render/case manifests identify the illustrated seeds and snapshots.

## Scope and limitations

The implementation is a hybrid grid planner with continuous differential-drive kinematics, 72 simulated planar LiDAR beams (24 used for matching), noisy encoders and three weighted point hypotheses. The rendered environment is 3D, not a full rigid-body physics simulation. The method uses no LLM or API inference. Comparisons are matched internal policy variants; external published baselines, independent benchmark environments, physical trials and formal safety guarantees remain future work. Encoder drift can increase collisions and false goal declarations. Future work includes Python SDK integration for wheeled, quadruped and humanoid robots with morphology-specific motion and safety constraints.

## Citation and data

Manuscript title: *LARCO: Localization Ambiguity Recovery via Common-Motion Optimization for Autonomous Mobile Robots*. Journal submission details will be added when confirmed. The complete raw experimental archive can be regenerated from the MATLAB implementation; availability of a deposited archive should be checked separately.

Project: https://github.com/vitor-souza-ime/larco
