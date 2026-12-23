# Faraday-effect optical isolator

Design of an optical isolator (polarizer at 0°, Faraday medium, polarizer at 45°) with Jones calculus, numerical maps in the (B, L) plane and a tolerance study.

**Report (in French):** [Rapport du projet electro avancé.pdf](Rapport%20du%20projet%20electro%20avanc%C3%A9.pdf)

## Objective and result

Forward transmission of at least 0.75 and backward transmission of at most 1e-3. The chosen design (B = 1 T, L = 7.85 mm) gives 0.961 forward and 9.6e-5 backward.

## Run

Python 3.9 or later:

    pip install -r requirements.txt
    python isolateur_faraday.py

It takes about 10 s, is deterministic, and writes the figures to `figures/` and the numbers to `resultats.json`.

## Contents

| Path | Content |
|---|---|
| `isolateur_faraday.py` | Figures and numbers of the main report, with built-in checks |
| `figures/` | Generated figures (PDF and PNG) |
| `rapport/` | LaTeX source of the report |
| `prolongement/` | Optional extension: real isolator at 1064 nm (TGG crystal, NdFeB magnet), FEMM 4.2 scripts and exported results, 3D field computation in NumPy |
