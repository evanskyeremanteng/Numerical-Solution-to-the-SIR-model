# Numerical Solution of the SIR Epidemic Model

MATLAB implementation and comparison of four fixed-step ODE solvers (**Euler, RK2, RK4, RK6**) on the SIR epidemic model, with `ode45` (tolerances `1e-10`) as the reference solution.

Developed as a Group 15 project in the Department of Mathematics, Kwame Nkrumah University of Science and Technology (KNUST), March 2025.

## The model

With total population N = S + I + R held constant:

```
dS/dt = -β S I / N
dI/dt =  β S I / N - γ I
dR/dt =  γ I
```

| Symbol | Meaning | Value used |
|---|---|---|
| β | transmission rate | 0.3 |
| γ | recovery rate | 0.1 |
| N | total population | 1000 |
| S(0), I(0), R(0) | initial conditions | 990, 10, 0 |
| R₀ = β/γ | basic reproduction number | 3 |

The infected class grows while S > S* = Nγ/β ≈ 333.3, so it peaks on the day S falls to S*.

## Methods

| Method | Order | Notes |
|---|---|---|
| Euler | 1 | `X(n+1) = X(n) + h f(X(n))` |
| RK2 | 2 | Heun's method |
| RK4 | 4 | classical Runge–Kutta |
| RK6 | 6 | Butcher's 7-stage scheme |

## Repository structure

```
.
├── src/
│   └── Numerical_Solution_to_SIR_Model.m   # full script: solvers, reference, analysis, plots
├── figures/                                # plots produced by the script
├── docs/
│   ├── sir_slides.tex                      # Beamer presentation
│   └── sir_thesis.tex                      # short write-up
├── LICENSE
└── README.md
```

## How to run

1. Open `src/Numerical_Solution_to_SIR_Model.m` in MATLAB.
2. Choose the step size on line 4 (`h = 3.0;`). The results below use `h = 0.1, 0.5, 1, 2, 3`.
3. Run the script. It prints the numerical vectors, the key outbreak quantities, error tables, and opens five figures.

Only base MATLAB functions are used (`ode45`, `fzero`, `trapz`, `odeset`).

To build the documents (requires a LaTeX distribution):

```
cd docs
pdflatex sir_slides.tex
pdflatex sir_thesis.tex
```

## What the script does

- Solves the SIR system with the four methods on the grid `t = 0:h:100`.
- Computes the reference solution with `ode45` on the same grid (for errors) and on a fine 2001-point grid (for smooth curves and the exact peak).
- Reports the peak of I, its day, the error against the reference, the final size of the epidemic from the final-size equation (solved with `fzero`), and a check that `R(0) + γ∫I dt` reproduces `R(100)`.
- Plots the infected class, all compartments, the error over time (log scale), and the S and R classes.

## Results

Reference solution (β = 0.3, γ = 0.1):

- Peak infected: **303.8 people** (30.4% of N) on day **26.6**
- Final size: S(∞) = 58.8, R(∞) = 941.2, so about **94%** of the population is infected at some point

Largest error over S, I, R against `ode45`:

| h | Euler | RK2 | RK4 | RK6 |
|---|---|---|---|---|
| 0.1 | 5.22 | 3.0e-2 | 4.7e-7 | 5.5e-10 |
| 0.5 | 26.1 | 0.72 | 2.8e-4 | 1.1e-7 |
| 1.0 | 52.0 | 2.70 | 4.2e-3 | 6.4e-6 |
| 2.0 | 102.9 | 9.66 | 5.8e-2 | 3.5e-4 |
| 3.0 | 148.8 | 19.5 | 0.258 | 3.2e-3 |

The errors scale like h, h², h⁴ and h⁶, as theory predicts. At h = 3, Euler overestimates the peak by about 37 people (12%) and places it on day 30 instead of 26.6.

![All compartments, h = 3](figures/Numerical_solution_vrs_ODE45.jpeg)
![Infected class, h = 3](figures/fig_Error_analyis_for_the_Infected_class.jpg.jpeg)
![Susceptible class, h = 3](figures/fig_Analysis_on_S_and_R.jpg.jpg.jpeg)
![Susceptible and recovered classes, h = 3 (figures/Error_analysis_on_the_Susceptible_and_recovered_class.jpg.jpeg)
![Error against ode45, h = 3](figures/Error_Of_each_method_against_ODE45.jpg.jpeg)

## Notes

- In the script, `R0` is the initial recovered count and `R0num` is the reproduction number β/γ.
- The peak for each numerical method is read from grid points, so its day is a multiple of `h`.

## References

- W. O. Kermack and A. G. McKendrick, *A contribution to the mathematical theory of epidemics*, Proc. R. Soc. A, 1927.
- H. W. Hethcote, *The mathematics of infectious diseases*, SIAM Review, 2000.
- H. W. Hethcote, *Three basic epidemiological models*, Applied Mathematical Ecology, 1989.

## License

Released under the [MIT License](LICENSE).
