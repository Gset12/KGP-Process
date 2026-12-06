## =============================================================================
## Estudo de simulação — Processo Kumaraswamy-Gaussiano parametrizado pelo quantil
##
## Desenho fatorial 3 x 3 x 3:
##   * tamanho amostral        n  em {50, 100, 250}
##   * instantes de avaliação  d  em {5, 10, 20}   (t equiespaçado em [0, 1])
##   * correlação              C1 = exponencial (Matérn 1/2, alpha = 0.30)
##                             C2 = Matérn 3/2  (alpha = 0.20)
##                             C3 = Matérn 5/2  (alpha = 0.20)
##     (suavidade crescente do processo latente). A correlação gaussiana
##     também está no pacote, mas com t em [0, 1] ela fica quase singular em
##     d = 20 ou quase independente em d = 5, e alpha deixa de ser identificável.
##
## Modelo verdadeiro: theta = 0.5 (mediana), phi = 2,
##   logit q(t) = Psi(t) nu0, com Psi a base B-spline cúbica (K = 5, nó em 0.5)
##   e nu0 o ajuste por mínimos quadrados de 0.5 sin(2 pi t) + 0.5 cos(2 pi t)
##   (a função eta_3 da Figura 1). Assim o modelo ajustado é corretamente
##   especificado e nu tem valor verdadeiro bem definido.
##
## Em cada réplica são avaliados:
##   1. estimadores de nu, phi e alpha (viés, DP, EP médio, REQM, cobertura 95%);
##   2. q(t_j): EQM e cobertura das bandas simultâneas (Bonferroni) e pontuais;
##   3. teste de Wald de estacionariedade (poder; tamanho em estudo à parte);
##   4. predição de uma nova trajetória: quantil condicional tau em
##      t0 = t1 + h/2 (suavização) e t0 = 1 + h (previsão), tau em {0.1, 0.5, 0.9},
##      com viés, REQM e cobertura do IC delta na escala logito.
##
## Uso:  Rscript simulacao.R      (a partir da pasta 'simulacao/')
## Resultados brutos vão para 'resultados/' (uma .rds por cenário; cenários já
## concluídos são pulados, então dá para interromper e retomar).
## =============================================================================

## ---- 0. Carregar o pacote ------------------------------------------------------
## Se o pacote não estiver instalado, os arquivos de kgp/R são carregados com
## source(). Ajuste DIR_PKG se rodar de outra pasta (padrão: ../kgp/R).
DIR_PKG <- file.path("..", "kgp", "R")
if (requireNamespace("kgp", quietly = TRUE)) {
  library(kgp)
} else {
  arqs_pkg <- list.files(DIR_PKG, pattern = "\\.R$", full.names = TRUE)
  if (!length(arqs_pkg))
    stop("Arquivos do pacote não encontrados em '", normalizePath(DIR_PKG, mustWork = FALSE),
         "'.\nDiretório atual: ", getwd(),
         "\nUse setwd() para a pasta 'simulacao/', ajuste DIR_PKG ou instale o pacote kgp.")
  for (f in arqs_pkg) source(f, encoding = "UTF-8")
}
if (!exists("kgp_basis_spec")) stop("O pacote kgp não foi carregado corretamente.")
library(parallel)

## ---- 1. Configuração ------------------------------------------------------------
cfg <- list(
  n_grid   = c(50, 100, 250),
  d_grid   = c(5, 10, 20),
  cor_grid = list(
    C1 = list(type = "exponencial", alpha = 0.30),
    C2 = list(type = "matern32",    alpha = 0.20),
    C3 = list(type = "matern52",    alpha = 0.20)),
  theta   = 0.5,
  phi     = 2,
  K       = 5,
  tau     = c(0.1, 0.5, 0.9),
  level   = 0.95,
  nrep    = 1000,                                  # réplicas por cenário
  ncores  = max(1L, parallel::detectCores() - 1L),
  seed    = 2026,
  dir_out = "resultados",
  estudo_tamanho = TRUE    # também roda o cenário estacionário (tamanho do Wald)
)
dir.create(cfg$dir_out, showWarnings = FALSE)

## ---- 2. Quantil verdadeiro -----------------------------------------------------------
t_fino    <- seq(0, 1, length.out = 501)
spec_true <- kgp_basis_spec(t_fino, K = cfg$K)          # nó interior em 0.5
nu0 <- stats::lm.fit(kgp_basis_eval(spec_true, t_fino),
                     0.5 * sin(2 * pi * t_fino) + 0.5 * cos(2 * pi * t_fino))$coefficients
nu0 <- unname(nu0)
q_nao_estac <- function(t) plogis(as.vector(kgp_basis_eval(spec_true, t) %*% nu0))
## cenário estacionário (H0 verdadeira): q constante = 0.6
nu0_estac <- rep(qlogis(0.6), cfg$K)
q_estac <- function(t) rep(0.6, length(t))

## ---- 3. Uma réplica ---------------------------------------------------------------
uma_replica <- function(r, n, d, cor_type, alpha, q_fun, nu_true) {
  t  <- seq(0, 1, length.out = d)
  h  <- t[2] - t[1]
  t0 <- c(suavizacao = t[1] + h / 2, previsao = 1 + h)
  K  <- cfg$K
  z  <- qnorm(1 - (1 - cfg$level) / 2)

  X <- rkgp(n, t, q_fun, phi = cfg$phi, theta = cfg$theta, alpha = alpha, cor = cor_type)
  fit <- tryCatch(
    suppressWarnings(kgp_fit(X, t, theta = cfg$theta, K = K, cor = cor_type)),
    error = function(e) NULL)
  if (is.null(fit) || anyNA(fit$vcov)) return(list(falhou = TRUE))

  ## (1) parâmetros, escala de trabalho (nu, log phi, log alpha)
  verdade <- c(nu_true, log(cfg$phi), log(alpha))
  se  <- sqrt(diag(fit$vcov))
  cob <- abs(fit$par - verdade) <= z * se

  ## (2) quantil q(t_j)
  q_true <- q_fun(t)
  bs <- kgp_quantile(fit, t, level = cfg$level, simultaneous = TRUE)
  bp <- kgp_quantile(fit, t, level = cfg$level, simultaneous = FALSE)
  dentro_s <- bs$inf <= q_true & q_true <= bs$sup
  dentro_p <- bp$inf <= q_true & q_true <= bp$sup

  ## (3) Wald
  w <- kgp_wald_stationarity(fit)

  ## (4) predição de uma nova trajetória (não usada no ajuste)
  xn <- rkgp(1, t, q_fun, phi = cfg$phi, theta = cfg$theta, alpha = alpha, cor = cor_type)
  pr <- predict(fit, newdata = xn, t0 = t0, tau = cfg$tau, level = cfg$level)
  verdade_pred <- unlist(lapply(cfg$tau, function(tt)
    kgp_cond_quantile(xn, t, t0, q_true, q_fun(t0), cfg$phi, cfg$theta, alpha,
                      cor_type, tau = tt)))
  pr$verdade <- verdade_pred
  pr$cobre   <- pr$inf <= verdade_pred & verdade_pred <= pr$sup
  pr$tipo    <- names(t0)[match(pr$t0, t0)]

  list(falhou = FALSE,
       est = fit$par, se = se, cob = cob,
       q_eqm = mean((bs$q - q_true)^2),
       q_cob_simult = all(dentro_s), q_cob_pontual = mean(dentro_p),
       q_amp_simult = mean(bs$sup - bs$inf),
       wald_p = w$p.value,
       pred = pr[, c("tipo", "tau", "fit", "verdade", "cobre", "inf", "sup")],
       conv = fit$convergence)
}

## ---- 4. Executar em paralelo ----------------------------------------------------------
rodar_lista <- function(nrep, FUN, ncores) {
  if (.Platform$OS.type == "unix" && ncores > 1L) {
    mclapply(seq_len(nrep), FUN, mc.cores = ncores, mc.set.seed = TRUE)
  } else if (ncores > 1L) {
    cl <- makeCluster(ncores)
    on.exit(stopCluster(cl))
    clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1))
    clusterExport(cl, ls(globalenv()), envir = globalenv())
    clusterEvalQ(cl, {
      if (requireNamespace("kgp", quietly = TRUE)) library(kgp) else
        for (f in list.files(DIR_PKG, "\\.R$", full.names = TRUE)) source(f, encoding = "UTF-8")
    })
    parLapply(cl, seq_len(nrep), FUN)
  } else {
    lapply(seq_len(nrep), FUN)
  }
}

cenarios <- expand.grid(n = cfg$n_grid, d = cfg$d_grid, cor = names(cfg$cor_grid),
                        stringsAsFactors = FALSE)
cenarios$estudo <- "nao_estacionario"
if (cfg$estudo_tamanho) {
  ce <- cenarios; ce$estudo <- "estacionario"
  cenarios <- rbind(cenarios, ce)
}
cenarios$id <- sprintf("%s_n%d_d%d_%s", cenarios$estudo, cenarios$n, cenarios$d, cenarios$cor)

RNGkind("L'Ecuyer-CMRG")
for (s in seq_len(nrow(cenarios))) {
  sc <- cenarios[s, ]
  arq <- file.path(cfg$dir_out, paste0(sc$id, ".rds"))
  if (file.exists(arq)) { message("Pulando ", sc$id, " (já existe)"); next }
  cc <- cfg$cor_grid[[sc$cor]]
  estac <- sc$estudo == "estacionario"
  qf  <- if (estac) q_estac else q_nao_estac
  nut <- if (estac) nu0_estac else nu0
  set.seed(cfg$seed + s)
  if (.Platform$OS.type == "unix") parallel::mc.reset.stream()
  t_ini <- Sys.time()
  res <- rodar_lista(cfg$nrep, function(r)
    tryCatch(uma_replica(r, sc$n, sc$d, cc$type, cc$alpha, qf, nut),
             error = function(e) list(falhou = TRUE, erro = conditionMessage(e))),
    cfg$ncores)
  dur <- as.numeric(difftime(Sys.time(), t_ini, units = "mins"))
  saveRDS(list(cenario = sc, cfg = cfg, alpha = cc$alpha, nu_true = nut,
               res = res, minutos = dur), arq)
  message(sprintf("[%2d/%d] %-40s %.1f min", s, nrow(cenarios), sc$id, dur))
}
message("Simulação concluída. Rode 'resumo.R' para as tabelas e gráficos.")



