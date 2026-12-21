# Functions for the spatially replicated Carabidae occupancy pilot.
# A site with no observation in any trap is not manufactured from capture records.
# y: sites x individual units, NA = unavailable; 0 = focal taxon not recorded
# in a represented trap; 1 = recorded. See README for conditional interpretation.
build_history <- function(sites, units, detections, sp_name) {
  y <- matrix(NA_real_, nrow(sites), 10L)
  u <- units[site %in% sites$site]
  if(nrow(u)) y[cbind(match(u$site,sites$site),u$unit)] <- 0
  z <- detections[detections$taxon==sp_name & detections$site %in% sites$site]
  if(nrow(z)) y[cbind(match(z$site,sites$site),z$unit)] <- 1
  y
}
# Random-effects meta-regression on species-level logit detection estimates.
# Standard Gaussian restricted likelihood with known heterogeneous sampling
# variances plus estimated between-species variance. Conservative modified
# Knapp-Hartung t interval (never narrower than conventional t interval).
meta_reml <- function(y,se,x) {
  ok <- is.finite(y)&is.finite(se)&se>0&is.finite(x)
  y <- y[ok]; se <- se[ok]; x <- x[ok]
  X <- cbind(1,x); n <- length(y); df <- n-ncol(X)
  if(df<3L || length(unique(x))<3L) return(NULL)
  calc <- function(tau2) {
    w <- 1/(se^2+tau2)
    A <- crossprod(X,X*w)
    V <- solve(A); b <- drop(V%*%crossprod(X,w*y))
    Q <- sum(w*(y-drop(X%*%b))^2)
    list(obj=sum(log(se^2+tau2))+as.numeric(determinant(A,logarithm=TRUE)$modulus)+Q,
         b=b,V=V,Q=Q)
  }
  lim <- max(10,100*var(y))
  opt <- optimize(function(t)calc(t)$obj,c(0,lim))
  tau2 <- if(calc(0)$obj<=opt$objective)0 else opt$minimum
  a <- calc(tau2)
  a$V <- a$V*max(1,a$Q/df); a$tau2 <- tau2; a$n <- n; a$df <- df
  a
}
cumulative_p <- function(p,k) -expm1(k*log1p(-p))
