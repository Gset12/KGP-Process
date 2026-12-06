## =============================================================================
## Funções de correlação R(s, t; alpha) e base B-spline para logit{q(t)}
## =============================================================================

#' Funções de correlação estacionárias
#'
#' Todas dependem de h = |s - t| e de um parâmetro de alcance alpha > 0.
#'
#' * `"exponencial"`: exp(-h/alpha)
#' * `"gaussiana"`:   exp(-(h/alpha)^2)
#' * `"matern32"`:    (1 + sqrt(3) h/alpha) exp(-sqrt(3) h/alpha)
#' * `"matern52"`:    (1 + sqrt(5) h/alpha + 5 h^2/(3 alpha^2)) exp(-sqrt(5) h/alpha)
#'
#' Também aceita uma função do usuário `function(h, alpha)` que devolva
#' correlações (com valor 1 em h = 0).
#'
#' @param h distâncias (vetor ou matriz).
#' @param alpha parâmetro de alcance.
#' @param type nome da família ou função.
#' @export
kgp_cor <- function(h, alpha, type = "exponencial") {
  if (is.function(type)) return(type(abs(h), alpha))
  type <- match.arg(type, c("exponencial", "gaussiana", "matern32", "matern52"))
  u <- abs(h) / alpha
  switch(type,
         exponencial = exp(-u),
         gaussiana   = exp(-u^2),
         matern32    = (1 + sqrt(3) * u) * exp(-sqrt(3) * u),
         matern52    = (1 + sqrt(5) * u + 5 * u^2 / 3) * exp(-sqrt(5) * u))
}

#' Matriz de correlação R(t1, t2; alpha)
#' @param t1,t2 vetores de instantes.
#' @inheritParams kgp_cor
#' @export
kgp_cor_matrix <- function(t1, t2 = t1, alpha, type = "exponencial") {
  H <- outer(t1, t2, "-")
  R <- kgp_cor(H, alpha, type)
  dim(R) <- dim(H)
  R
}

## Raiz de matriz de correlação (Cholesky; se falhar, autodecomposição)
.mat_sqrt <- function(R) {
  U <- tryCatch(chol(R), error = function(e) NULL)
  if (is.null(U)) {
    e <- eigen(R, symmetric = TRUE)
    U <- t(e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(R)))
  }
  U  # t(U) %*% U = R
}

## -----------------------------------------------------------------------------
## Base B-spline (equação 4)
## -----------------------------------------------------------------------------

#' Especificação da base B-spline para eta_q(t) = logit{q(t)}
#'
#' Base com K funções, grau `min(degree, K - 1)` e nós interiores nos
#' quantis dos instantes observados. A base inclui o intercepto (partição da
#' unidade), de modo que q(t) constante equivale a nu_1 = ... = nu_K.
#' Fora do intervalo observado a base é estendida linearmente (útil para
#' predição em t0 > t_d).
#'
#' @param t instantes observados.
#' @param K número de funções da base (K >= 1).
#' @param degree grau máximo dos polinômios (padrão 3, cúbica).
#' @param knots nós interiores (opcional).
#' @export
kgp_basis_spec <- function(t, K, degree = 3, knots = NULL) {
  K <- as.integer(K)
  if (K < 1L) stop("K deve ser >= 1.")
  rng <- range(t)
  if (K == 1L) {
    return(structure(list(K = 1L, degree = 0L, boundary = rng,
                          interior = numeric(0)), class = "kgp_basis"))
  }
  degree <- as.integer(min(degree, K - 1L))
  nint <- K - degree - 1L
  if (is.null(knots)) {
    interior <- if (nint > 0L) {
      unname(stats::quantile(unique(t), probs = seq_len(nint) / (nint + 1L)))
    } else numeric(0)
  } else {
    interior <- sort(knots)
    if (length(interior) != nint)
      stop(sprintf("Com K = %d e grau %d são necessários %d nós interiores.",
                   K, degree, nint))
  }
  structure(list(K = K, degree = degree, boundary = rng, interior = interior),
            class = "kgp_basis")
}

#' Avalia a base B-spline em x
#' @param spec objeto de `kgp_basis_spec()`.
#' @param x pontos de avaliação.
#' @return matriz length(x) x K.
#' @export
kgp_basis_eval <- function(spec, x) {
  K <- spec$K
  if (K == 1L) return(matrix(1, length(x), 1L))
  ord <- spec$degree + 1L
  a <- spec$boundary[1]; b <- spec$boundary[2]
  kn <- c(rep(a, ord), spec$interior, rep(b, ord))
  B <- matrix(0, length(x), K)
  inside <- x >= a & x <= b
  if (any(inside)) B[inside, ] <- splines::splineDesign(kn, x[inside], ord = ord)
  for (lado in c("esq", "dir")) {
    idx <- if (lado == "esq") x < a else x > b
    if (any(idx)) {
      x0 <- if (lado == "esq") a else b
      B0 <- as.vector(splines::splineDesign(kn, x0, ord = ord))
      D0 <- as.vector(splines::splineDesign(kn, x0, ord = ord, derivs = 1L))
      B[idx, ] <- matrix(B0, sum(idx), K, byrow = TRUE) + outer(x[idx] - x0, D0)
    }
  }
  B
}
