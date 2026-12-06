## =============================================================================
## Distribuição Kumaraswamy reparametrizada pelo quantil (Seção 2.1)
##
##   X ~ K(q_theta, phi, theta)
##   a = -phi / log(q_theta)
##   b = log(1 - theta) / log(1 - exp(-phi))
##
## Todas as contas são feitas em escala log para estabilidade numérica.
## =============================================================================

#' Parâmetros (a, b) da Kumaraswamy a partir de (q, phi, theta)
#'
#' @param q quantil theta-ésimo, em (0, 1).
#' @param phi parâmetro de forma/precisão, phi > 0.
#' @param theta nível do quantil usado na reparametrização, em (0, 1).
#' @return lista com `a` e `b`.
#' @export
kum_ab <- function(q, phi, theta = 0.5) {
  a <- -phi / log(q)
  b <- log1p(-theta) / log(-expm1(-phi))
  list(a = a, b = b)
}

#' Recupera (q, phi) a partir dos parâmetros originais (a, b)
#' @export
kum_qphi <- function(a, b, theta = 0.5) {
  phi <- -log1p(-(1 - theta)^(1 / b))
  q <- (1 - (1 - theta)^(1 / b))^(1 / a)
  list(q = q, phi = phi)
}

## Recicla argumentos para um comprimento comum
.recycle <- function(...) {
  args <- list(...)
  n <- max(vapply(args, length, 1L))
  lapply(args, rep_len, length.out = n)
}

#' Densidade, distribuição, quantil e geração da Kumaraswamy reparametrizada
#'
#' @param x,p vetores de valores / probabilidades.
#' @param q quantil theta-ésimo da distribuição (0 < q < 1).
#' @param phi parâmetro phi > 0.
#' @param theta nível do quantil fixado (padrão 0,5 = mediana).
#' @param log,log.p,lower.tail como nas funções padrão do R.
#' @name kumq
#' @examples
#' x <- rkumq(1000, q = 0.3, phi = 2, theta = 0.5)
#' median(x)               # aproximadamente 0.3
#' pkumq(0.3, 0.3, 2, 0.5) # exatamente 0.5
NULL

#' @rdname kumq
#' @export
dkumq <- function(x, q, phi, theta = 0.5, log = FALSE) {
  r <- .recycle(x, q, phi)
  x <- r[[1]]; q <- r[[2]]; phi <- r[[3]]
  ab <- kum_ab(q, phi, theta)
  a <- ab$a; b <- ab$b
  out <- rep(-Inf, length(x))
  ok <- !is.na(x) & x > 0 & x < 1
  xo <- x[ok]; ao <- a[ok]; bo <- b[ok]
  out[ok] <- log(ao) + log(bo) + (ao - 1) * log(xo) + (bo - 1) * log1p(-xo^ao)
  out[is.na(x)] <- NA
  if (log) out else exp(out)
}

#' @rdname kumq
#' @export
pkumq <- function(x, q, phi, theta = 0.5, lower.tail = TRUE, log.p = FALSE) {
  r <- .recycle(x, q, phi)
  x <- r[[1]]; q <- r[[2]]; phi <- r[[3]]
  ab <- kum_ab(q, phi, theta)
  xc <- pmin(pmax(x, 0), 1)
  logS <- ab$b * log1p(-xc^ab$a)          # log P(X > x)
  if (lower.tail) {
    out <- if (log.p) log(-expm1(logS)) else -expm1(logS)
  } else {
    out <- if (log.p) logS else exp(logS)
  }
  out
}

#' @rdname kumq
#' @export
qkumq <- function(p, q, phi, theta = 0.5, lower.tail = TRUE, log.p = FALSE) {
  r <- .recycle(p, q, phi)
  p <- r[[1]]; q <- r[[2]]; phi <- r[[3]]
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  ab <- kum_ab(q, phi, theta)
  ## x = [1 - (1 - p)^(1/b)]^(1/a)
  s <- log1p(-p) / ab$b
  exp(log(-expm1(s)) / ab$a)
}

#' @rdname kumq
#' @param n número de observações.
#' @export
rkumq <- function(n, q, phi, theta = 0.5) {
  qkumq(stats::runif(n), q, phi, theta)
}

## -----------------------------------------------------------------------------
## Funções internas usadas pelo processo
## -----------------------------------------------------------------------------

## z = Phi^{-1}(F_X(x)), calculado via log da sobrevivência: log S = b log(1 - x^a)
.kum_to_z <- function(x, a, b) {
  stats::qnorm(b * log1p(-x^a), lower.tail = FALSE, log.p = TRUE)
}

## x = Q_X(Phi(z)) — transformação do processo (equação 3)
.z_to_kum <- function(z, a, b) {
  logS <- stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
  exp(log(-expm1(logS / b)) / a)
}
