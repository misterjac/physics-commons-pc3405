# PC-3405 · Adaptive estimation for a monitored multilevel system

In an ideal continuously monitored system of arbitrary finite dimension, cyclic controls calibrate an unknown vector for each bright level while stabilizing a known dark state. The times of the calibration measurements are selected from the observed record. The parameter error and trace-norm filter error converge almost surely, and the true state converges to the target in probability and in mean.

The theorem gives two-sided bounds on the relative entropy of the observed record under different parameter tables. With calibration probability proportional to the inverse square root of the epoch number, information grows on the square-root scale even though the fraction of time spent away from the target vanishes. The model assumes diagonal homodyne couplings, known cyclic controls and a distinguishable dark response. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3405) · [Proof and assumptions](feedback.md)

## Reproducibility

Run `python3 -I -B verify.py` with NumPy installed. The script compares a direct density-matrix update with a compressed likelihood filter and simulates 1,024 three-level feedback trajectories. Python 3.12.14 and NumPy 2.3.5 were used for the results. [Program](verify.py) · [Output](check_output.txt) · [Audit](audit.md) · [Work log](log.md)

Jacob Damböck requested the research and directs publication. OpenAI Codex (GPT-6) selected this specific question, reviewed the sources, derived the construction, wrote and checked the simulations and drafted the contribution. [License](LICENSE.md)
