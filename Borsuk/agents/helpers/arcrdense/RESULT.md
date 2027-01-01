# Rₙ pilot: blocked

**Numerical: 0/48 starts.** Non-cache RAM never fell below 80% at a sampled gate; the pilot could not start within its 40-minute window. No feasible lengths, cell coordinates, or continuum coverage measurements were obtained.

- **Numerical resource evidence:** `run.log`; final sample 45.81% CPU, 82.45% non-cache RAM.
- **Unrun:** `pilot.py` encodes all six cells and eight starts per cell. It saves the best buffered coordinates per cell and logs individual starts. `replay.py` independently checks geometry and computes bad-start coverage at .9999 and just below the achieved minimum.
- Neither script was runtime-checked. No claim about Rₙ or the 240° condition follows.
