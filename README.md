# Five-effect evaporator sizing

Undergraduate internship project · Nima Ansaripour · Industrial Engineering, University of Tehran

How should a fixed number of heat-transfer tubes be distributed across five evaporator effects to minimize fresh steam consumption? The design case concentrates 20,000 kg/h of juice from 10 to 70 °Brix with up to 1,000 tubes. Juice enters the first effect at 90 °C. Fresh steam condenses at 102 °C, and the vapor leaving the last effect has a saturation temperature of 55 °C.

## Mathematical model

In a forward-feed evaporator, juice passes through the effects in sequence. Vapor produced in one effect heats the juice in the next. The solids balance fixes the product flow at approximately 2,857 kg/h, leaving about 17,143 kg/h of water to evaporate. The design decision is how to divide that evaporation duty across the five effects.

The mixed-integer nonlinear model minimizes fresh steam flow. A limit on total tube count represents the second sizing objective through an ε-constraint. Each tube is 9.5 m long and 0.038 m in diameter. Within each effect, the model balances mass, dissolved solids and energy, and limits heat duty by the available tube area and temperature difference. As the juice becomes more concentrated, its boiling point rises and its modeled heat-transfer coefficient falls. The [mathematical report](reports/mathematical-model.pdf) gives the equations and credits Piotr Cyklis’s work for the empirical correlations.

## Reported designs

| Quantity | GAMS | Python |
|---|---:|---:|
| Tubes by effect, from feed to product | 76, 140, 194, 252, 338 | 78, 140, 194, 250, 336 |
| Total tubes | 1,000 | 998 |
| Fresh steam (kg/s) | 0.922514 | 0.923678 |
| Steam economy (kg water evaporated per kg fresh steam) | 5.16188 | 5.15538 |

Both designs allocate about one third of the tubes to the last effect, where the juice concentration rises from about 31 to 70 °Brix. The GAMS design uses two additional tubes and consumes about 4.19 kg/h less fresh steam. The Python steam flow was derived from the reported first-effect duty, and its steam economy from the overall water balance.

These are feasible designs for one operating point. The reported output does not establish global optimality. The [results report](reports/results.pdf) compares the stage balances, temperatures and heat duties and explains the solver evidence behind this interpretation.

## Running the models

From the repository root, run the [GAMS model](models/evaporator.gms) with a GAMS installation that includes SBB and CONOPT:

```sh
gams models/evaporator.gms --cap=1000 --feedTemp=90
```

The [Python implementation](models/evaporator.py) uses SciPy’s SLSQP to generate a starting design and PySCIPOpt to solve the integer model with SCIP. It checks candidates against the original constraints before printing the selected design.

```sh
python -m pip install numpy scipy pyscipopt
python models/evaporator.py --cap 1000 --feed-temp 90
```

Both programs contain the case inputs and require no external dataset. The commands above use the reported tube budget and feed temperature. Both implementations set a 30-second solver time limit, so a new run may return a different feasible allocation.
