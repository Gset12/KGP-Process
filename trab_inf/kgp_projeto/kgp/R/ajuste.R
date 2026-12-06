## =============================================================================
## Estimação por máxima verossimilhança (Seção 3.3) e seleção de K (Seção 3.6)
##
## Vetor de trabalho: par = (nu_1, ..., nu_K, log(phi), log(alpha))
## =============================================================================

.kgp_unpack <- function(par, K) {
  list(nu = par[seq_len(K)], phi = exp(par[K + 1L]), alpha = exp(par[K + 2L]))
}

## Log-verossimilhança (equação 5)
.kgp_loglik <- function(par, X, B, t, theta, cor) {
  K <- ncol(B)
  p <- .kgp_unpack(par, K)
  qt <- stats::plogis(as.vector(B %*% p$nu))
  R <- kgp_cor_matrix(t, t, p$alpha, cor)
  ll <- tryCatch(sum(.kgp_ll_terms(X, qt, p$phi, theta, R)),
                 error = function(e) -Inf)
  if (!is.finite(ll)) ll <- -1e10
  ll
}

## Valores iniciais: quantis empíricos (nu), verossimilhança marginal (phi)
## e busca em grade da verossimilhança completa (alpha)
.kgp_start <- function(X, t, B, theta, cor) {
  n <- nrow(X); d <- ncol(X)
  qemp <- apply(X, 2, stats::quantile, probs = theta, names = FALSE)
  qemp <- pmin(pmax(qemp, 1e-4), 1 - 1e-4)
  nu0 <- stats::lm.fit(B, stats::qlogis(qemp))$coefficients
  nu0[is.na(nu0)] <- 0
  q0 <- stats::plogis(as.vector(B %*% nu0))
  qv <- rep(q0, each = n)
  f_phi <- function(lphi) sum(dkumq(as.vector(X), qv, exp(lphi), theta, log = TRUE))
  lphi0 <- stats::optimize(f_phi, c(log(1e-3), log(100)), maximum = TRUE)$maximum
  escala <- diff(range(t))
  grade <- log(escala * exp(seq(log(0.01), log(10), length.out = 40)))
  ll_grade <- vapply(grade, function(la)
    .kgp_loglik(c(nu0, lphi0, la), X, B, t, theta, cor), 0)
  la0 <- grade[which.max(ll_grade)]
  c(nu0, lphi0, la0)
}

#' Ajusta o processo Kumaraswamy-Gaussiano por máxima verossimilhança
#'
#' logit{q_theta(t)} = sum_l nu_l psi_l(t) (B-splines); phi e alpha constantes.
#'
#' @param X matriz n x d: linhas = indivíduos, colunas = instantes `t`;
#'   valores em (0, 1), sem NA.
#' @param t vetor com os d instantes de avaliação.
#' @param theta nível do quantil modelado (fixo; padrão 0,5).
#' @param K número de funções B-spline.
#' @param degree grau da B-spline (padrão 3).
#' @param cor família de correlação (ver [kgp_cor()]).
#' @param knots nós interiores (opcional).
#' @param start valores iniciais para (nu, log phi, log alpha) (opcional).
#' @param hessian calcular a hessiana / matriz de covariância?
#' @param control lista de controle passada a [stats::optim()].
#' @return objeto de classe `"kgp"`.
#' @examples
#' set.seed(1)
#' t <- seq(0, 1, length.out = 10)
#' q <- function(t) plogis(0.5 * sin(2 * pi * t) + 0.5 * cos(2 * pi * t))
#' X <- rkgp(100, t, q, phi = 2, theta = 0.5, alpha = 0.3)
#' fit <- kgp_fit(X, t, theta = 0.5, K = 5)
#' summary(fit)
#' @export
kgp_fit <- function(X, t, theta = 0.5, K = 5, degree = 3, cor = "exponencial",
                    knots = NULL, start = NULL, hessian = TRUE, control = list()) {
  X <- as.matrix(X)
  attr(X, "Z") <- NULL; attr(X, "t") <- NULL
  if (ncol(X) != length(t)) stop("ncol(X) deve ser igual a length(t).")
  if (anyNA(X)) stop("X não pode conter NA.")
  if (any(X <= 0 | X >= 1)) stop("Todos os valores de X devem estar em (0, 1).")
  if (length(t) < 2L) stop("São necessários pelo menos 2 instantes.")
  if (K > length(t)) stop("K não pode exceder o número de instantes d.")
  if (!is.function(cor))
    cor <- match.arg(cor, c("exponencial", "gaussiana", "matern32", "matern52"))
  o <- order(t); t <- t[o]; X <- X[, o, drop = FALSE]

  spec <- kgp_basis_spec(t, K, degree, knots)
  B <- kgp_basis_eval(spec, t)
  if (is.null(start)) start <- .kgp_start(X, t, B, theta, cor)
  nomes <- c(paste0("nu", seq_len(K)), "log_phi", "log_alpha")
  names(start) <- nomes

  fn <- function(par) -.kgp_loglik(par, X, B, t, theta, cor)
  ctrl <- utils::modifyList(list(maxit = 1000, reltol = 1e-10), control)
  opt <- stats::optim(start, fn, method = "BFGS", control = ctrl)
  if (opt$convergence != 0L) {
    opt <- stats::optim(opt$par, fn, method = "Nelder-Mead",
                        control = utils::modifyList(ctrl, list(maxit = 5000)))
    opt <- stats::optim(opt$par, fn, method = "BFGS", control = ctrl)
  }
  par <- opt$par; names(par) <- nomes

  V <- matrix(NA_real_, K + 2L, K + 2L, dimnames = list(nomes, nomes))
  if (hessian) {
    H <- stats::optimHess(par, fn)
    Vi <- tryCatch(solve(H), error = function(e) NULL)
    if (is.null(Vi) || any(diag(Vi) <= 0)) {
      warning("Hessiana não invertível / não positiva definida.")
    } else {
      V[] <- (Vi + t(Vi)) / 2
    }
  }

  n <- nrow(X); ll <- -opt$value; npar <- K + 2L
  pp <- .kgp_unpack(par, K)
  structure(list(
    par = par, vcov = V, loglik = ll,
    nu = pp$nu, phi = pp$phi, alpha = pp$alpha,
    AIC = -2 * ll + 2 * npar, BIC = -2 * ll + log(n) * npar,
    n = n, d = ncol(X), t = t, X = X, theta = theta, K = K, cor = cor,
    basis = spec, convergence = opt$convergence, counts = opt$counts,
    call = match.call()),
    class = "kgp")
}

#' @export
coef.kgp <- function(object, ...) {
  c(object$nu, phi = object$phi, alpha = object$alpha)
}

#' Matriz de covariância assintótica (escala de trabalho: nu, log phi, log alpha)
#' @export
vcov.kgp <- function(object, ...) object$vcov

#' @export
logLik.kgp <- function(object, ...) {
  structure(object$loglik, df = object$K + 2L, nobs = object$n, class = "logLik")
}

#' @export
nobs.kgp <- function(object, ...) object$n

#' @export
print.kgp <- function(x, ...) {
  cat("Processo Kumaraswamy-Gaussiano (theta =", x$theta, ")\n")
  cat("n =", x$n, "| d =", x$d, "| K =", x$K, "| correlação:",
      if (is.function(x$cor)) "função do usuário" else x$cor, "\n")
  cat(sprintf("phi = %.4f | alpha = %.4f\n", x$phi, x$alpha))
  cat(sprintf("logLik = %.3f | AIC = %.3f | BIC = %.3f\n", x$loglik, x$AIC, x$BIC))
  invisible(x)
}

#' Resumo do ajuste
#'
#' Coeficientes nu na escala original; phi e alpha com IC obtido na escala
#' log (garante positividade) e transformado de volta.
#' @export
summary.kgp <- function(object, level = 0.95, ...) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  se <- sqrt(diag(object$vcov))
  est <- object$par
  K <- object$K
  tab <- data.frame(
    estimativa = c(est[seq_len(K)], exp(est[K + 1:2])),
    ep = c(se[seq_len(K)], exp(est[K + 1:2]) * se[K + 1:2]),
    inf = c(est[seq_len(K)] - z * se[seq_len(K)], exp(est[K + 1:2] - z * se[K + 1:2])),
    sup = c(est[seq_len(K)] + z * se[seq_len(K)], exp(est[K + 1:2] + z * se[K + 1:2])),
    row.names = c(names(est)[seq_len(K)], "phi", "alpha"))
  names(tab)[3:4] <- paste0(c("IC_inf_", "IC_sup_"), 100 * level, "%")
  out <- list(fit = object, coef = tab,
              wald = if (K > 1L) kgp_wald_stationarity(object) else NULL)
  class(out) <- "summary.kgp"
  out
}

#' @export
print.summary.kgp <- function(x, digits = 4, ...) {
  print(x$fit)
  cat("\nCoeficientes:\n")
  print(round(x$coef, digits))
  if (!is.null(x$wald)) {
    cat(sprintf("\nTeste de Wald (H0: q(t) constante): W = %.3f, gl = %d, p = %.4g\n",
                x$wald$statistic, as.integer(x$wald$parameter), x$wald$p.value))
  }
  invisible(x)
}

#' Seleciona o número de funções B-spline K por BIC (ou AIC)
#'
#' @inheritParams kgp_fit
#' @param K_grid valores de K a comparar.
#' @param criterion `"BIC"` (padrão) ou `"AIC"`.
#' @param ... argumentos extras para [kgp_fit()].
#' @return lista com a tabela de critérios e o melhor ajuste.
#' @export
kgp_select_K <- function(X, t, theta = 0.5, K_grid = 1:8, criterion = c("BIC", "AIC"),
                         cor = "exponencial", ...) {
  criterion <- match.arg(criterion)
  K_grid <- K_grid[K_grid <= length(t)]
  fits <- lapply(K_grid, function(k) {
    tryCatch(kgp_fit(X, t, theta = theta, K = k, cor = cor, hessian = FALSE, ...),
             error = function(e) NULL)
  })
  tab <- data.frame(
    K = K_grid,
    logLik = vapply(fits, function(f) if (is.null(f)) NA_real_ else f$loglik, 0),
    AIC = vapply(fits, function(f) if (is.null(f)) NA_real_ else f$AIC, 0),
    BIC = vapply(fits, function(f) if (is.null(f)) NA_real_ else f$BIC, 0))
  best <- which.min(tab[[criterion]])
  melhor <- kgp_fit(X, t, theta = theta, K = tab$K[best], cor = cor,
                    start = fits[[best]]$par, ...)
  list(tabela = tab, K = tab$K[best], fit = melhor)
}
