#' GAM_SAR_CFE
#' GAM_SAR_CFE allows the estimation of additive non linear SAR models using generalized additive models for the non linear part while the spatial parameter is estimated with the determinant-free Closed-Form Estimator of Smirnov (2020, doi:10.1111/gean.12268). This function makes it possible to estimate an additive non linear SAR model while automatically selecting the explanatory variables.
#' @usage GAM_SAR_CFE(formula,data,W,doMC=FALSE,ncores=3,
#' engine=c('auto','gam','bam'),bam_threshold=12000L,bam_discrete=TRUE,bam_nthreads=NULL,
#' fallback=c('auto','none'),rho_bounds=c(-0.99,0.99),tol=1e-10)
#' @param formula a gambboost formula (see mboost help)
#' @param data a dataframe.
#' @param W a row-standardized spatial weight matrix for Spatial Aurocorrelation.
#' @param doMC deprecated, ignored. CFE pre-fits are now sequential.
#' @param ncores maximum number of threads used by \code{bam} defaults; capped at 3.
#' @param engine fitting backend for the non-spatial regressions:
#' \code{"gam"}, \code{"bam"} or \code{"auto"}.
#' @param bam_threshold threshold on sample size used when \code{engine="auto"}.
#' @param bam_discrete logical passed to \code{mgcv::bam(discrete=...)}.
#' @param bam_nthreads number of threads used by \code{bam}; platform-aware defaults apply.
#' @param fallback fallback strategy when exact CFE root is not real or unstable.
#' \code{"auto"} uses ratio/IV approximations, \code{"none"} returns an error object.
#' @param rho_bounds lower and upper bounds used to clip the estimated spatial parameter.
#' @param tol numerical tolerance used for near-singular denominators/discriminant.
#' @details the determinant of (I -rho W) is computed using code
#' from Matrix packages with a sparse matrix decomposition approach
#' (option 'LU' of function lagsarlm from spatialreg).
#' @return An object of class mboost with print, AIC, plot and predict methods being available,
#'  augmented with rho value and RMSE.
#' @examples
#' sim <- dgp(
#'   n = 500, rho = 0.3, betas = c(0, 0.5, 1, -1), sigma2 = 1,
#'   model = "SAR", nonlin = TRUE, myseed = 4
#' )
#' fit <- GAM_SAR_CFE(Y ~ X1 + X2 + X3, data = sim$data, W = sim$W)
#' fit$rho
#' summary(fit)
GAM_SAR_CFE<-function(formula,data,W,doMC=FALSE,ncores=3,engine=c('auto','gam','bam'),bam_threshold=12000L,bam_discrete=TRUE,bam_nthreads=NULL,fallback=c('auto','none'),rho_bounds=c(-0.99,0.99),tol=1e-10){
  fallback <- match.arg(fallback)
  engine <- match.arg(engine)
  if (isTRUE(doMC)) {
    warning("doMC is deprecated and ignored in GAM_SAR_CFE(); CFE pre-fits are sequential.")
  }
  ptm1<-proc.time()
  Y=get_all_vars(formula, data)[,1]
  data$Y=Y
  n=length(Y)
  bam_threshold <- as.integer(bam_threshold[[1]])
  if (!is.finite(bam_threshold) || bam_threshold < 1L) bam_threshold <- 12000L
  use_bam <- switch(engine, auto = n >= bam_threshold, gam = FALSE, bam = TRUE)

  bam_threads <- spb_bam_threads(bam_nthreads = bam_nthreads, ncores = ncores, max_threads = 3L)

  fit_backend <- function(ff, data, nthreads) {
    if (use_bam) {
      mgcv::bam(ff, data = data, discrete = isTRUE(bam_discrete), nthreads = nthreads)
    } else {
      mgcv::gam(ff, data = data)
    }
  }

  data$WY=as.numeric(W%*%Y)
  data$W2Y=as.numeric(W%*%data$WY)
  f0=formula
  f0<-update.formula(f0,'Y~.')
  f1<-update.formula(f0,'WY~.')
  f2<-update.formula(f0,'W2Y~.')
  m0 <- fit_backend(f0, data = data, nthreads = bam_threads)
  m1 <- fit_backend(f1, data = data, nthreads = bam_threads)
  m2 <- fit_backend(f2, data = data, nthreads = bam_threads)
  e0=residuals(m0)
  e1=residuals(m1)
  e2=residuals(m2)
  a=as.numeric(t(e1) %*% e2)
  b=as.numeric(t(e0)%*% e2+t(e1) %*% e1)
  c=as.numeric(t(e0)%*% e1)
  D=b^2-4*a*c

  rho <- NA_real_
  rho_method <- NA_character_
  if (D < 0 && abs(D) <= tol) D <- 0
  if (abs(a) > tol && D >= 0) {
    rho <- as.numeric((b - sqrt(D))/(2*a))
    rho_method <- "cfe_exact"
  } else if (fallback == "auto") {
    den_r <- b
    if (abs(den_r) > tol) {
      rho <- as.numeric(c / den_r)
      rho_method <- "cfe_ratio_R"
    } else {
      den_iv <- as.numeric(t(e1) %*% e1)
      if (abs(den_iv) > tol) {
        rho <- as.numeric(c / den_iv)
        rho_method <- "cfe_iv"
      }
    }
  }

  if (is.na(rho) || !is.finite(rho)) {
    model <- paste0("CFE failed: no admissible SAR rho (D=", signif(D, 6), ", a=", signif(a, 6), ").")
    class(model) <- "error"
    return(model)
  }

  rho <- max(min(rho, rho_bounds[2]), rho_bounds[1])
  data$YS=as.numeric(Y-rho*data$WY)
  f3<-update.formula(f0,'YS~.')
  model=fit_backend(f3, data = data, nthreads = bam_threads)
  model$call[['formula']]=deparse(formula)
  #e=residuals(model)
  den_var <- (b-2*rho*a)
  if (abs(den_var) > tol) {
    model$var_rho=(t(e0-rho*e1) %*% (e0-rho*e1)/n)/den_var
  } else {
    model$var_rho=NA_real_
  }
  #model$var_rho=((t(e) %*% e)/n)/(b-2*a*rho)
  duree<-(proc.time()-ptm1)[3]
  model$residuals=residuals(model)
  model$rmse=sqrt(mean(model$residuals^2))
  model$fittedYS=fitted(model)
  model$fitted=Y-model$residuals
  model$rho=rho
  model$rho_method=rho_method
  model$engine=if (use_bam) "bam" else "gam"
  model$bam_nthreads=if (use_bam) bam_threads else NA_integer_
  model$ncores_cfe=1L
  model$D=D
  model$elapsed=duree
  model$formula=formula
  model$Y=Y
  class(model)<-c('spboost','GAM_SAR_CFE',class(model))
  return(model)
}
