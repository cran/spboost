\name{SNR_SAR}
\alias{SNR_SAR}
\title{SNR_SAR}
\usage{
SNR_SAR(xb, W, rho, sigma_carre,
        method = c("hutch", "exact"),
        m = 64L, seed = NULL,
        tau_B = NULL)
}
\arguments{
\item{xb}{deterministic linear predictor (signal part before spatial filtering).}

\item{W}{row-standardized spatial weights matrix.}

\item{rho}{spatial autoregressive parameter.}

\item{sigma_carre}{noise variance.}

\item{method}{method used to compute \code{tau_B}: \code{"exact"} or \code{"hutch"}.}

\item{m}{number of Rademacher vectors for Hutchinson estimator.}

\item{seed}{optional random seed used only when \code{method="hutch"}.}

\item{tau_B}{optional precomputed \code{tr(B^T B)} with \code{B=(I-rho W)^{-1}}.}
}
\value{
A scalar SNR value in \code{[0,1]}.
}
\description{
Compute the theoretical signal-to-noise ratio for a SAR model.
}
\examples{
W <- Matrix::Matrix(c(0, 1, 1, 0), nrow = 2, sparse = TRUE)
SNR_SAR(xb = c(1, -1), W = W, rho = 0.2, sigma_carre = 1)
}
