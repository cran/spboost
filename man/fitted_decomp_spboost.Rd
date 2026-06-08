% Generated manually
\name{fitted_decomp_spboost}
\alias{fitted_decomp_spboost}
\title{fitted_decomp_spboost
Decompose fitted values of a spboost model by variable.}
\usage{
fitted_decomp_spboost(
  model, newdata = NULL, include_offset = TRUE, include_total = TRUE,
  aggregate = TRUE, include_wy_resu = FALSE
)
}
\arguments{
\item{model}{an object returned by \code{spbgam} (\code{mboost}, \code{gam}/\code{glm}/\code{lm} or \code{xgboost} based classes).}

\item{newdata}{optional data.frame for out-of-sample decomposition. If \code{NULL}, in-sample fitted decomposition is returned.}

\item{include_offset}{logical, include the intercept in output (\code{Intercept} column).}

\item{include_total}{logical, include the summed fitted value (\code{Intercept + sum(contributions)}).}

\item{aggregate}{logical, if several base learners have the same name, aggregate them by summing their contributions.}

\item{include_wy_resu}{logical, include \code{Wy} and \code{resU} contribution columns when present.}
}
\value{
A data.frame with one column per variable contribution, and optional \code{Intercept} and \code{fitted}.
}
\description{
Names are simplified to variable-level labels when possible (e.g. \code{bbs(X1, ...)} or \code{s(X1)} become \code{X1}).
Contributions are returned on the linear predictor scale of the fitted model.
When \code{newdata = NULL}, the \code{fitted} column uses \code{model$fitted} when available.
}
\examples{
sim <- dgp(
  n = 500, rho = 0.3, betas = c(0, 0.5, 1, -1), sigma2 = 1,
  model = "SAR", nonlin = TRUE, myseed = 7
)
fit <- spbgam(
  Y ~ X1 + X2 + X3, data = sim$data, W = sim$W,
  DGP = "SAR", method = "BSPA_SAR_CFE",
  control = list(control_gamboost = mboost::boost_control(mstop = 5, nu = 0.2))
)
fit$rho
summary(fit)
head(fitted_decomp_spboost(fit))
}
