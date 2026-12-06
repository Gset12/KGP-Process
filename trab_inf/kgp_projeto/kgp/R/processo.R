## =============================================================================
## Processo Kumaraswamy-Gaussiano (Seção 3.1-3.2)
## =============================================================================

## Avalia um argumento que pode ser função de t, escalar ou vetor
.eval_t <- function(f, t) {
  if (is.function(f)) as.vector(f(t)) else rep_len(f, length(t))
}

#' Gera trajetórias de um processo Kumaraswamy-Gaussiano
#'
#' X(t) = {1 - [1 - Phi(Z(t))]^{1/b(t)}}^{1/a(t)}, com Z(t) processo
#' gaussiano de média zero e correlação R(.,.; alpha).
#'
#' @param n número de trajetórias (indivíduos).
#' @param t vetor com os d instantes de avaliação.
#' @param q função de t (ou escalar / vetor de tamanho d) com o quantil q_theta(t).
#' @param phi função de t, escalar ou vetor com phi(t) > 0.
#' @param theta nível do quantil da reparametrização.
#' @param alpha parâmetro da correlação.
#' @param cor família de correlação (ver [kgp_cor()]).
#' @return matriz n x d (linhas = trajetórias); o atributo `"Z"` guarda o
#'   processo gaussiano latente e `"t"` os instantes.
#' @examples
#' t <- seq(0, 4, length.out = 50)
#' q <- function(t) plogis(0.5 * sin(2 * pi * t) + 0.5 * cos(2 * pi * t))
#' X <- rkgp(3, t, q, phi = 2, theta = 0.5, alpha = 0.3)
#' matplot(t, t(X), type = "l")
#' @export
rkgp <- function(n, t, q, phi, theta = 0.5, alpha, cor = "exponencial") {
  d <- length(t)
  qt <- .eval_t(q, t)
  pt <- .eval_t(phi, t)
  R <- kgp_cor_matrix(t, t, alpha, cor)
  U <- .mat_sqrt(R)
  Z <- matrix(stats::rnorm(n * d), n, d) %*% U
  ab <- kum_ab(qt, pt, theta)
  A <- matrix(ab$a, n, d, byrow = TRUE)
  Bm <- matrix(ab$b, n, d, byrow = TRUE)
  X <- .z_to_kum(Z, A, Bm)
  attr(X, "Z") <- Z
  attr(X, "t") <- t
  X
}

#' Densidade conjunta (dimensão finita) do processo — cópula gaussiana
#'
#' f(x) = |R|^{-1/2} exp{-z'(R^{-1} - I)z / 2} prod_j f_{X(t_j)}(x_j)
#'
#' @param x matriz m x d (ou vetor de tamanho d) de trajetórias observadas em t.
#' @param t instantes.
#' @param q,phi quantil e phi (funções de t, escalares ou vetores).
#' @inheritParams rkgp
#' @param log devolve log-densidade?
#' @return vetor com a (log-)densidade de cada trajetória.
#' @export
dkgp <- function(x, t, q, phi, theta = 0.5, alpha, cor = "exponencial",
                 log = FALSE) {
  x <- matrix(x, ncol = length(t))
  qt <- .eval_t(q, t); pt <- .eval_t(phi, t)
  out <- .kgp_ll_terms(x, qt, pt, theta, kgp_cor_matrix(t, t, alpha, cor))
  if (log) out else exp(out)
}

## Log-densidade de cada linha de X (núcleo da verossimilhança, eq. 5)
.kgp_ll_terms <- function(X, qt, pt, theta, R) {
  n <- nrow(X); d <- ncol(X)
  ab <- kum_ab(qt, pt, theta)
  A <- matrix(ab$a, n, d, byrow = TRUE)
  Bm <- matrix(ab$b, n, d, byrow = TRUE)
  Xa <- X^A
  logf <- log(A) + log(Bm) + (A - 1) * log(X) + (Bm - 1) * log1p(-Xa)
  Z <- stats::qnorm(Bm * log1p(-Xa), lower.tail = FALSE, log.p = TRUE)
  U <- chol(R)
  E <- t(backsolve(U, t(Z), transpose = TRUE))   # E = Z U^{-1}: inovações
  -sum(log(diag(U))) - 0.5 * (rowSums(E^2) - rowSums(Z^2)) + rowSums(logf)
}
