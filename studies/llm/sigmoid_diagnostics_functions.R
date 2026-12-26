## Functions for sigmoid_diagnostics.R, separate so test_sigmoid_diagnostics.R can check
## them. x is log10 training experience, y is surprisal in nats, kappa = 0.434/sc.

curve4 <- function(x, up, lo, mid, sc) lo + (up - lo) / (1 + exp((x - mid) / sc))

## The paper's fit (four_pl_sc in paper/build_cache_short.R), returning every parameter.
## Give `up` to fix the upper asymptote instead of estimating it.
fit4 <- function(x, y, up = NULL) tryCatch(suppressWarnings({
  ctl <- nls.control(maxiter = 200, warnOnly = TRUE)
  st <- list(up = max(y), lo = min(y), mid = mean(x), sc = 0.5)
  lb <- c(up = min(y)-5, lo = min(y)-5, mid = min(x)-3, sc = 1e-3)
  ub <- c(up = max(y)+5, lo = max(y)+5, mid = max(x)+3, sc = 50)
  z <- if (is.null(up))
    coef(nls(y ~ curve4(x, up, lo, mid, sc), start = st, lower = lb, upper = ub, algorithm = "port", control = ctl))
  else
    c(up = up, coef(nls(y ~ curve4(x, up, lo, mid, sc), start = st[-1], lower = lb[-1], upper = ub[-1],
                        algorithm = "port", control = ctl)))
  data.frame(up = z[["up"]], lo = z[["lo"]], mid = z[["mid"]], sc = z[["sc"]])
}), error = function(e) data.frame(up = NA_real_, lo = NA_real_, mid = NA_real_, sc = NA_real_))

## The retention filter the paper applies before plotting a slope.
kept <- function(p) is.finite(p$sc) & p$sc > 0.01 & p$sc < 10 & (p$up - p$lo) > 1

## Residual sum of squares of y = c + A * D^-b: b by one-dimensional search, c and A by OLS.
power_sse <- function(x, y) optimize(function(b) sum(.lm.fit(cbind(1, exp(-b * x * log(10))), y)$residuals^2),
                                     c(.01, 3))$objective
## k counts the curve's parameters; the residual variance adds one.
aicc <- function(sse, n, k) { k <- k + 1; n * log(sse / n) + 2 * k + 2 * k * (k + 1) / (n - k - 1) }

## One row of diagnostics for a curve and its fitted parameters p.
diagnose <- function(x, y, p) {
  n <- length(x); sse <- sum((y - curve4(x, p$up, p$lo, p$mid, p$sc))^2)
  seen <- curve4(range(x), p$up, p$lo, p$mid, p$sc)
  data.frame(n = n, r2 = 1 - sse / sum((y - mean(y))^2), rmse = sqrt(sse / n),
             seen = (seen[1] - seen[2]) / (p$up - p$lo),     # share of the fitted drop inside the data
             mid_in = p$mid >= min(x) & p$mid <= max(x),
             up_over = p$up - max(y),                        # nats extrapolated above the data
             d_aicc = aicc(power_sse(x, y), n, 3) - aicc(sse, n, 4))   # > 0 favours the logistic
}
