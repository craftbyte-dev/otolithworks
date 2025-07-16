# otolithworks

Fish stock assessment from the samples a fisheries laboratory actually holds:
otolith ages and radii, length measurements, catch at age, commercial logbooks,
research surveys and tagging. One program, one command for each step, plain
comma separated sheets in and plain tables (or JSON) out.

## Commands

```sh
otolithworks growth --model all examples/north-shoal-whiting/fish.csv
otolithworks lw examples/north-shoal-whiting/fish.csv
otolithworks maturity examples/north-shoal-whiting/fish.csv
otolithworks alk --fill examples/north-shoal-whiting/fish.csv examples/north-shoal-whiting/market-lengths.csv
otolithworks lengths --mls 27 examples/north-shoal-whiting/market-lengths.csv
otolithworks precision examples/otoliths/readings.csv
otolithworks backcalc --method fraser-lee examples/otoliths/radii.csv
otolithworks mortality --stock examples/north-shoal-whiting/whiting.ini --temperature 9
otolithworks catchcurve --m 0.25 examples/north-shoal-whiting/catch-2024.csv
otolithworks lbi --stock examples/north-shoal-whiting/whiting.ini examples/north-shoal-whiting/market-lengths.csv
otolithworks ypr examples/north-shoal-whiting/whiting.ini
otolithworks check examples/north-shoal-whiting/whiting.ini
otolithworks sr examples/north-shoal-whiting/recruitment.csv
otolithworks msy examples/north-shoal-whiting/whiting.ini
otolithworks vpa --stock examples/north-shoal-whiting/whiting.ini --index examples/north-shoal-whiting/survey.csv@0.6 --retro 5 examples/north-shoal-whiting/catch.csv
otolithworks status --stock examples/north-shoal-whiting/whiting.ini --index examples/north-shoal-whiting/survey.csv@0.6 examples/north-shoal-whiting/catch.csv
otolithworks forecast --stock examples/north-shoal-whiting/whiting.ini --index examples/north-shoal-whiting/survey.csv@0.6 examples/north-shoal-whiting/catch.csv
otolithworks consistency examples/north-shoal-whiting/survey.csv
otolithworks production examples/fisheries/production.csv
otolithworks cpue --factors vessel,month --delta examples/fisheries/logbook.csv
otolithworks survey --strata examples/surveys/strata.csv --allocate 40 examples/surveys/tows.csv
otolithworks mark examples/surveys/census.csv
otolithworks depletion --removal examples/surveys/removal.csv
otolithworks project --stock examples/north-shoal-whiting/whiting.ini --from-f 0.6 --rule ices --f 0.29 --btrigger 150000 --blim 100000 --replicates 200
```

Most commands take `--json`, and those that print one main table take
`--csv`, so their results can feed a report or a spreadsheet.

`otolithworks help` lists every command, `otolithworks COMMAND --help` its
options and `otolithworks help files` the sheets and stock file each reads.
Commands exit 0 when they ran, 3 when a check warns, 1 when an input cannot be read or cannot
support the estimate (with the file line where there is one) and 2 for a
command line that cannot be run.

## What it works out

* **Age and growth**: von Bertalanffy, Gompertz and logistic curves fitted to
  aged fish with standard errors, a bootstrap and AIC to compare them;
  Ford-Walford, Gulland-Holt and Fabens's method for tag returns; growth
  performance phi'.
* **Otoliths**: precision between readers (agreement, APE, CV), the age bias
  table and Bowker's and Evans and Hoenig's tests of symmetry; length at each
  annulus back-calculated by Dahl-Lea, Fraser-Lee, the scale and body
  proportional hypotheses and the biological intercept, with Lee's
  phenomenon flagged.
* **Weight and maturity**: W = a L^b with the bias correction, allometry tests
  and outlier screening; Fulton's K, relative weight and condition; maturity
  and selectivity ogives by binomial regression with L50 and its limits.
* **Lengths to ages**: length frequencies with modes and raising to landings;
  age-length keys with the two-stage standard errors of the age composition.
* **Mortality**: the empirical estimators of M (Then, Hoenig, Pauly, Jensen and
  more) and M at length; catch curves, weighted catch curves and
  Chapman-Robson; Beverton-Holt Z from mean length and Pauly's
  length-converted catch curve with Froese's indicators.
* **Per recruit and equilibrium**: yield and spawning stock per recruit,
  Fmax, F0.1 and F at an SPR target; Beverton-Holt, Ricker and hockey stick
  recruitment; MSY, Bmsy, B0 and Fcrash.
* **Assessment**: virtual population analysis tuned to survey and fleet
  indices, with Pope's approximation, a plus group and retrospective peels
  with Mohn's rho; Blim, Bpa, Flim, Fpa and Fmsy with the stock's status
  against them; Schaefer, Fox and Pella-Tomlinson production models fitted
  to an index.
* **Indices**: catch rates standardised by year and fleet factors, with the
  delta-lognormal option; the internal consistency of a survey's cohorts;
  stratified random surveys with swept area totals
  and Neyman allocation.
* **Closed populations**: Petersen (Chapman and Bailey), Schnabel and
  Schumacher-Eschmeyer estimates; Leslie, DeLury and removal depletion.
* **Checks**: `check` looks over a stock file for settings nothing reads and
  values that do not hang together; every input error names its file and
  line.
* **Management**: the short-term forecast of catch options for the advice
  year; projections under constant F, constant catch, the ICES
  advice rule and the 40-10 rule, with limits on the change in catch, and
  stochastic recruitment for the risk of falling below Blim; an operating
  model that simulates a stock and the data its sampling would give.

## Building

C++20 and CMake 3.25. The tests use Catch2 3.8, fetched at configure time.
`cmake --install build` installs the program and the library, which another
CMake project finds with `find_package(otolithworks)` and links as
`otolithworks::otolithworks_core`.

```
cmake -S . -B build
cmake --build build
ctest --test-dir build
```
