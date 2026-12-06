
## =============================================================================
## Qualidade do ajuste (Seção 3.6): resíduos via transformação de Rosenblatt
## =============================================================================

#' Resíduos quantílicos via transformação de Rosenblatt
#'
#' V_ij = F(X_i(t_j) | X_i(t_1), ..., X_i(t_{j-1})) e R_ij = Phi^{-1}(V_ij).
#' Na cópula gaussiana, R_i = U'^{-1} z_i, em que R(t,t) = U'U (Cholesky),
#' isto é, as inovações padronizadas. Como a resposta é contínua, não há
#' necessidade de aleatorização. Sob o modelo correto, R_ij ~ N(0,1) iid e
#' D_i = sum_j R_ij^2 ~ qui-quadrado(d).
#'
#' @param object ajuste de [kgp_fit()].
#' @param newdata trajetórias (padrão: dados do ajuste).
#' @return lista de classe `"kgp_resid"` com `R`, `V`, `D` e `p_D`.
#' @export
residuals.kgp <- function(object, newdata = object$X, ...) {
  x <- matrix(newdata, ncol = object$d)
  m <- nrow(x)
  d <- object$d
  
  q_t <- stats::plogis(
    as.vector(kgp_basis_eval(object$basis, object$t) %*% object$nu)
  )
  
  ab <- kum_ab(q_t, object$phi, object$theta)
  
  Z <- .kum_to_z(
    x,
    matrix(ab$a, m, d, byrow = TRUE),
    ab$b
  )
  
  U <- chol(
    kgp_cor_matrix(object$t, object$t, object$alpha, object$cor)
  )
  
  Rres <- t(backsolve(U, t(Z), transpose = TRUE))
  
  D <- rowSums(Rres^2)
  
  structure(
    list(
      R = Rres,
      V = stats::pnorm(Rres),
      D = D,
      p_D = stats::pchisq(D, d, lower.tail = FALSE),
      d = d,
      t = object$t
    ),
    class = "kgp_resid"
  )
}


#' Gráficos de diagnóstico
#'
#' (1) QQ-normal dos resíduos R_ij;
#' (2) QQ de D_i contra qui-quadrado(d);
#' (3) resíduos por instante.
#'
#' @param x objeto de [residuals.kgp()].
#' @export
plot.kgp_resid <- function(x, ...) {
  
  op <- graphics::par(
    mfrow = c(1, 3),
    mar = c(4, 4, 2.5, 1)
  )
  
  on.exit(graphics::par(op))
  
  # (1) QQ-normal dos resíduos
  r <- as.vector(x$R)
  
  stats::qqnorm(
    r,
    main = "QQ-normal dos resíduos",
    pch = 20,
    col = grDevices::adjustcolor("black", 0.4)
  )
  
  stats::qqline(r, col = 2)
  
  # (2) Distâncias D_i
  n <- length(x$D)
  pp <- stats::ppoints(n)
  
  plot(
    stats::qchisq(pp, x$d),
    sort(x$D),
    pch = 20,
    xlab = bquote(chi[.(x$d)]^2 ~ "teóricos"),
    ylab = expression(D[i]),
    main = "Distâncias D_i"
  )
  
  graphics::abline(0, 1, col = 2)
  
  # (3) Resíduos por instante
  graphics::boxplot(
    x$R,
    names = signif(x$t, 3),
    xlab = "t",
    ylab = "Resíduo",
    main = "Resíduos por instante"
  )
  
  graphics::abline(h = 0, col = 2, lty = 2)
  
  invisible(x)
}


#' Gráfico das trajetórias com o quantil estimado e banda simultânea
#'
#' @param x ajuste de [kgp_fit()].
#' @param level nível da banda.
#' @param ngrid número de pontos para a curva suave.
#' @export
plot.kgp <- function(x, level = 0.95, ngrid = 200, ...) {
  
  tg <- seq(min(x$t), max(x$t), length.out = ngrid)
  
  qg <- kgp_quantile(
    x, tg,
    level = level,
    simultaneous = FALSE
  )
  
  qs <- kgp_quantile(
    x, x$t,
    level = level,
    simultaneous = TRUE
  )
  
  graphics::matplot(
    x$t,
    t(x$X),
    type = "l",
    lty = 1,
    col = grDevices::adjustcolor("grey40", 0.3),
    xlab = "t",
    ylab = "X(t)",
    ylim = c(0, 1),
    main = bquote("Quantil" ~ q[.(x$theta)](t) ~ "estimado"),
    ...
  )
  
  graphics::lines(tg, qg$q, col = 2, lwd = 2)
  
  graphics::arrows(
    qs$t, qs$inf,
    qs$t, qs$sup,
    angle = 90,
    code = 3,
    length = 0.03,
    col = 4
  )
  
  graphics::legend(
    "topright",
    c("q estimado", "IC simultâneo (Bonferroni)"),
    col = c(2, 4),
    lwd = c(2, 1),
    bty = "n"
  )
  
  invisible(x)
}

