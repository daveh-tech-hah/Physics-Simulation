# Gravity vs. Electromagnetism

Compare the gravitational and electric forces between two bodies in VPython and see their ratio (`F_e/F_g`) on a live graph.

Dang Ho, PHYS 2325 Honors Contract, San Jacinto College, Fall 2026

**Play it in your browser (no install):** https://glowscript.org/#/user/dhVpython/folder/MyPrograms/program/forcessim  
`web_sim.py` is the Web VPython 3.2 version of `forces_sim.py`.

## Features

- Presets for two protons, a proton and an electron, Earth–Moon, and oppositely charged 1 kg balls.
- Adjustable particle counts and separation, with optional circular-orbit initialization.
- Velocity Verlet integration and a live graph of `F_e/F_g` versus separation for charged pairs.

## Run locally

Run these commands from the directory containing `forces_sim.py`.

```sh
pip install vpython
python forces_sim.py
```

The simulation opens in your web browser. Select a preset and click **Run**.

## Validation

- Two protons give `F_e/F_g = 1.236e36`, matching theory.
- Doubling `r` gives `0.25x` the original magnitude for both forces.
- The Earth–Moon orbital period is 27.29 days versus the observed 27.32 days.
- Relative energy drift stays below `1e-10` over 10 Earth–Moon orbits.

Full paper: https://sjcdedu-my.sharepoint.com/:b:/g/personal/ho_d273857_stu_sanjac_edu/IQBqF39IxlyXRIAjFFcf-EQjAYcEaw9ZfWq9zadIL1P7YGo?e=m5Bfx1
