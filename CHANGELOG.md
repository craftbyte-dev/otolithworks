# Changelog

## 0.2.0

* Reference points and status: Blim from the hockey stick or Bloss, Bpa, Flim,
  Fpa and Fmsy capped at Fpa, and the stock's Kobe status (`status`).
* The short-term forecast of catch options for the advice year (`forecast`).
* VPA tuning with F shrinkage toward the recent mean, the sum of products
  check against reported landings, and plus groups refolded at any age.
* Survey internal consistency (`consistency`) and Pennington's delta
  estimator for zero heavy strata (`survey --delta`).
* Growth compared between groups by Kimura's likelihood ratio tests
  (`growth --by`), and length-weight relationships by analysis of covariance
  (`lw --by`).
* Ageing error matrices and the correction of age compositions for
  misreading; precision by age and Chang's D.
* The Powell-Wetherall plot in `lbi`, yield per recruit isopleths
  (`ypr --isopleth`), Petersen study planning (`mark --plan`), production
  model status and projections, and autocorrelated recruitment in
  projections and simulations.
* `check` looks over a stock file; every input error names its file and line.
* JSON from growth, ypr, msy, vpa, status, forecast, production, cpue and
  survey; CSV from vpa, ypr, cpue, lengths, alk and survey.
* The library installs as a CMake package.

## 0.1.0

* Growth, length-weight, maturity and selectivity fits; age-length keys and
  length frequencies; otolith precision and back-calculation.
* Natural mortality estimators, catch curves and length based indicators.
* Per recruit, stock-recruitment and equilibrium yield.
* Virtual population analysis tuned to indices, with retrospectives;
  surplus production models; CPUE standardisation and stratified surveys.
* Mark-recapture and depletion estimates, harvest control rule projections and
  an operating model simulator.
