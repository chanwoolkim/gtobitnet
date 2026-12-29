# Penalized Tobit Regression with One- or Two-Sided Censoring

The `gtobitnet` package provides methods for fitting penalized Tobit models. The response may be censored from the left only (the standard Tobit model) or from both sides (`left` and `right` arguments). It extends the `tobitnet` package of Jacobson and Zou to two-sided censoring:

- `gtobitnet` fits the Tobit model with a weighted elastic net penalty using generalized coordinate descent
- `gtobitscad` fits the Tobit model with a SCAD penalty using a local linear approximation algorithm 

See Jacobson and Zou (2023) for details.

## References

Jacobson, T. and Zou, H. (2023), "High-Dimensional Censored Regression via the Penalized Tobit Likelihood," *Journal of Business and Economic Statistics,* DOI:10.1080/07350015.2023.2182309
