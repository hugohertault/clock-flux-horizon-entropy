# A clock-flux identity for null hypersurfaces and a single time quantum for horizon entropy

Reproducibility repository for the paper by Hugo Hertault (2026).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25091129.svg)](https://doi.org/10.5281/zenodo.25091129)

The paper is archived on Zenodo: <https://doi.org/10.5281/zenodo.25091129> (DOI of all versions).

**Summary.** For a scalar field $X$ with unit timelike gradient, $g^{ab}\nabla_aX\nabla_bX=-1$, the proper volume of the slices
$X=$ const that crosses any null hypersurface, per unit $X$, equals the area of its cross-section, pointwise and exactly. Counted in
the quanta of volume of Chamseddine, Connes and Mukhanov ($v_q=4\pi^2/3$ in units $\ell^3$), the Bekenstein–Hawking entropy of every
horizon is the number of quanta crossing it in one clock interval $\tau_*=v_q\ell^3/(4\ell_P^2c)$, that is $(\pi^2/3)\,t_P$ for
$\ell=\ell_P$. The construction's natural time quantum is $\tau_q=2\ell/c$, and $\tau_*/\tau_q=(\pi^2/6)(\ell/\ell_P)^2$.

## Contents

| Path | What it is |
|---|---|
| `paper/clock_flux.tex`, `paper/clock_flux.pdf` | The paper (LaTeX source and compiled PDF) |
| `checks/clock_flux_checks.py` | Script that checks every result and number quoted in the paper |
| `checks/expected_output.txt` | Output of the script, for comparison |
| `requirements.txt` | Python dependencies |

## Running the checks

```sh
pip install -r requirements.txt
python3 checks/clock_flux_checks.py
```

The script runs in about a minute and prints `PASS` or `FAIL` for each check, then `ALL CHECKS PASS`. It verifies:

1. the lemma in a local null frame, for 2000 random boosts, null directions and gradient norms (the rate is $1/N$ for a gradient of norm $N$);
2. Schwarzschild, Reissner–Nordström (both horizons) and de Sitter horizons with clocks of free-fall energy $E=1/2,1,3$;
3. Kerr–Newman in Doran's coordinates: $g^{tt}=-1$, $\sqrt{-g}=\rho^2\sin\theta$, exact cancellation of the angular dependence, flux $=A$;
4. the values of $\tau_*$ and $\tau_*/\tau_q$ for $\ell=\ell_P$ and $\ell=\sqrt{8\pi}\,\ell_P$;
5. the density of coprime pairs, the primitive fraction of cells of $w$ quanta, and the scale ($\gtrsim10^3$ quanta) at which uniform cells reach $6/\pi^2$;
6. the absence of a limit for cells of fixed size, with uniform splittings and with splittings concentrated around half the volume, and the created fractions of Poisson cells with uniform and binomial splittings (within 1% of $6/\pi^2$ from about $10^2$ quanta, and from about $10$ quanta for splittings concentrated around half the volume).

## Building the paper

```sh
cd paper
pdflatex clock_flux && pdflatex clock_flux
```

## Licence

Code: MIT (see `LICENSE`). Paper text: CC BY 4.0.

© Hugo Hertault, 2026.
