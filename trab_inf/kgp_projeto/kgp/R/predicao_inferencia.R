## =============================================================================
## Predição / suavização (Seção 3.4) e inferência assintótica (Seção 3.5)
## =============================================================================

#' Quantil condicional tau de X(t0) dado a trajetória observada (parâmetros conhecidos)
#'
#' X*_tau(t0) = {1 - [1 - Phi(m + sqrt(V) z_tau)]^{1/b(t0)}}^{1/a(t0)},
#' com m = R(t0,t) R(t,t)^{-1} z e V = 1 - R(t0,t) R(t,t)^{-1} R(t,t0).
#' Com tau = theta coincide com a equação (6) do texto.
#'
#' @param x matriz m x d (ou vetor de tamanho d) de trajetórias observadas em `t`.
#' @param t instantes observados.
#' @param t0 instantes de predição (t0 entre t1 e td: suavização; t0 > td: previsão).
#' @param q_t,q_t0 quantis q_theta nos instantes `t` e `t0`.
#' @param phi,theta,alpha,cor parâmetros do modelo.
#' @param tau nível do quantil preditivo (função de perda linear assimétrica).
#' @return matriz m x length(t0).
#' @export
kgp_cond_quantile <- function(x, t, t0, q_t, q_t0, phi, theta, alpha,
                              cor = "exponencial", tau = theta) {
  x <- matrix(x, ncol = length(t))
  m <- nrow(x); d <- length(t); n0 <- length(t0)
  ab <- kum_ab(q_t, phi, theta)
  ab0 <- kum_ab(q_t0, phi, theta)
  Z <- .kum_to_z(x, matrix(ab$a, m, d, byrow = TRUE), ab$b)
  R <- kgp_cor_matrix(t, t, alpha, cor)
  R0 <- kgp_cor_matrix(t0, t, alpha, cor)          # n0 x d
  W <- solve(R, t(R0))                             # d x n0
  M <- Z %*% W                                     # médias condicionais (m x n0)
  V <- pmax(1 - colSums(t(R0) * W), 0)             # variâncias condicionais
  Wq <- M + matrix(sqrt(V) * stats::qnorm(tau), m, n0, byrow = TRUE)
  .z_to_kum(Wq, matrix(ab0$a, m, n0, byrow = TRUE), ab0$b)
}

## Preditor plug-in como função do vetor de trabalho (para o método delta)
.kgp_pred_fun <- function(par, object, x, t0, tau) {
  K <- object$K
  p <- .kgp_unpack(par, K)
  q_t <- stats::plogis(as.vector(kgp_basis_eval(object$basis, object$t) %*% p$nu))
  q_t0 <- stats::plogis(as.vector(kgp_basis_eval(object$basis, t0) %*% p$nu))
  kgp_cond_quantile(x, object$t, t0, q_t, q_t0, p$phi, object$theta, p$alpha,
                    object$cor, tau)
}

## Jacobiano numérico (diferenças centrais) de uma função vetorial
.num_jacobian <- function(f, par, rel = 1e-5) {
  f0 <- as.vector(f(par))
  J <- matrix(NA_real_, length(f0), length(par))
  for (k in seq_along(par)) {
    h <- rel * max(1, abs(par[k]))
    e <- replace(numeric(length(par)), k, h)
    J[, k] <- (as.vector(f(par + e)) - as.vector(f(par - e))) / (2 * h)
  }
  J
}

#' Predição e suavização para o processo Kumaraswamy-Gaussiano
#'
#' Calcula o preditor plug-in do quantil condicional tau de X(t0) para cada
#' trajetória de `newdata` e o intervalo de confiança assintótico obtido pelo
#' método delta na escala logito (Seção 3.5), que respeita o suporte (0, 1).
#'
#' @param object ajuste de [kgp_fit()].
#' @param newdata matriz m x d com trajetórias observadas nos mesmos instantes
#'   do ajuste (padrão: os próprios dados).
#' @param t0 vetor de instantes de predição.
#' @param tau nível(is) do quantil preditivo (padrão: theta do ajuste).
#' @param level nível de confiança.
#' @param se.fit calcular erros-padrão e ICs?
#' @return data.frame com colunas `curva`, `t0`, `tau`, `fit`, `ep_logit`,
#'   `inf`, `sup`.
#' @export
predict.kgp <- function(object, newdata = object$X, t0, tau = object$theta,
                        level = 0.95, se.fit = TRUE, ...) {
  x <- matrix(newdata, ncol = object$d)
  if (any(x <= 0 | x >= 1)) stop("newdata deve estar em (0, 1).")
  z <- stats::qnorm(1 - (1 - level) / 2)
  Vpar <- object$vcov
  out <- lapply(tau, function(tt) {
    f <- function(par) .kgp_pred_fun(par, object, x, t0, tt)
    est <- f(object$par)
    res <- data.frame(curva = rep(seq_len(nrow(x)), times = length(t0)),
                      t0 = rep(t0, each = nrow(x)), tau = tt,
                      fit = as.vector(est))
    if (se.fit) {
      J <- .num_jacobian(f, object$par)
      var_g <- rowSums((J %*% Vpar) * J)
      xf <- res$fit
      se_eta <- sqrt(pmax(var_g, 0)) / (xf * (1 - xf))
      eta <- stats::qlogis(xf)
      res$ep_logit <- se_eta
      res$inf <- stats::plogis(eta - z * se_eta)
      res$sup <- stats::plogis(eta + z * se_eta)
    }
    res
  })
  do.call(rbind, out)
}

#' Quantil estimado q_theta(t) com intervalos de confiança
#'
#' Bandas na escala logito, eta(t) = Psi(t) nu, com covariância
#' Psi K_nunu Psi'. Com `simultaneous = TRUE` usa a correção de Bonferroni
#' z_{1 - alpha/(2m)} para m instantes (Seção 3.5).
#'
#' @param object ajuste de [kgp_fit()].
#' @param newt instantes de avaliação (padrão: instantes observados).
#' @param level nível de confiança.
#' @param simultaneous bandas simultâneas (Bonferroni) ou pontuais.
#' @export
kgp_quantile <- function(object, newt = object$t, level = 0.95, simultaneous = TRUE) {
  K <- object$K
  Psi <- kgp_basis_eval(object$basis, newt)
  eta <- as.vector(Psi %*% object$nu)
  Knn <- object$vcov[seq_len(K), seq_len(K), drop = FALSE]
  se <- sqrt(pmax(rowSums((Psi %*% Knn) * Psi), 0))
  m <- length(newt)
  alpha <- 1 - level
  z <- if (simultaneous) stats::qnorm(1 - alpha / (2 * m)) else stats::qnorm(1 - alpha / 2)
  data.frame(t = newt, q = stats::plogis(eta), eta = eta, ep_eta = se,
             inf = stats::plogis(eta - z * se), sup = stats::plogis(eta + z * se))
}

#' Teste de Wald para estacionariedade marginal (H0: A nu = 0)
#'
#' Por padrão, A é a matriz de diferenças (nu_{l+1} - nu_l), de modo que H0
#' equivale a q_theta(t) constante (a base B-spline é partição da unidade).
#'
#' @param object ajuste de [kgp_fit()].
#' @param A matriz de restrições r x K (opcional).
#' @return objeto `htest`.
#' @export
kgp_wald_stationarity <- function(object, A = NULL) {
  K <- object$K
  if (K < 2L) stop("Com K = 1 o quantil já é constante.")
  if (is.null(A)) A <- diff(diag(K))
  A <- matrix(A, ncol = K)
  Knn <- object$vcov[seq_len(K), seq_len(K), drop = FALSE]
  Anu <- A %*% object$nu
  W <- as.numeric(t(Anu) %*% solve(A %*% Knn %*% t(A), Anu))
  r <- qr(A)$rank
  structure(list(statistic = c(W = W), parameter = c(gl = r),
                 p.value = stats::pchisq(W, r, lower.tail = FALSE),
                 method = "Teste de Wald para estacionariedade marginal (H0: q(t) constante)",
                 data.name = deparse(substitute(object))),
            class = "htest")
}
