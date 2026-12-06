## =============================================================================
## Resumo do estudo de simulação: tabelas (CSV + Markdown) e gráficos (PNG)
## Uso: Rscript resumo.R (após simulacao.R, a partir da pasta 'simulacao/')
## =============================================================================

dir_res <- "resultados"
dir_out <- "saidas"
dir.create(dir_out, showWarnings = FALSE)

## Remove figuras antigas de execuções anteriores
unlink(list.files(dir_out, pattern = "\\.png$", full.names = TRUE))

arqs <- list.files(dir_res, pattern = "\\.rds$", full.names = TRUE)
if (!length(arqs)) stop("Nenhum resultado encontrado em ", dir_res)
sims <- lapply(arqs, readRDS)

ordem_cor <- c(C1 = "Exponencial", C2 = "Matérn 3/2", C3 = "Matérn 5/2")

## ---- utilitários -----------------------------------------------------------------

resumo_param <- function(est, se, cob, verdade, natural = FALSE) {
  if (natural) {
    se <- exp(est) * se
    est <- exp(est)
    verdade <- exp(verdade)
  }
  c(
    media = mean(est),
    vies = mean(est) - verdade,
    vies_rel = (mean(est) - verdade) / verdade,
    dp = sd(est),
    ep_medio = mean(se),
    reqm = sqrt(mean((est - verdade)^2)),
    cobertura = mean(cob)
  )
}

to_md <- function(df, digits = 4) {
  df[] <- lapply(df, function(x)
    if (is.numeric(x)) formatC(x, digits = digits, format = "f") else x
  )
  cab <- paste("|", paste(names(df), collapse = " | "), "|")
  sep <- paste("|", paste(rep("---", ncol(df)), collapse = " | "), "|")
  linhas <- apply(df, 1, function(r)
    paste("|", paste(r, collapse = " | "), "|"))
  paste(c(cab, sep, linhas), collapse = "\n")
}

## ---- processamento por cenário ---------------------------------------------------------

tab_par <- list()
tab_nu <- list()
tab_q <- list()
tab_w <- list()
tab_pred <- list()

dados_box <- list()
dados_metricas <- list()
dados_pred_metricas <- list()

for (s in sims) {
  
  sc <- s$cenario
  
  ok <- Filter(function(r) is.list(r) && isFALSE(r$falhou), s$res)
  nfal <- length(s$res) - length(ok)
  
  chave <- data.frame(
    estudo = sc$estudo,
    n = sc$n,
    d = sc$d,
    correlacao = ordem_cor[sc$cor],
    falhas = nfal
  )
  
  if (!length(ok)) next
  
  K <- length(s$nu_true)
  
  EST <- do.call(rbind, lapply(ok, `[[`, "est"))
  SE <- do.call(rbind, lapply(ok, `[[`, "se"))
  COB <- do.call(rbind, lapply(ok, `[[`, "cob"))
  
  verdade <- c(s$nu_true, log(s$cfg$phi), log(s$alpha))
  
  ## Wald (poder no não estacionário, tamanho no estacionário)
  pw <- vapply(ok, `[[`, 0, "wald_p")
  
  tab_w[[length(tab_w) + 1]] <- cbind(
    chave,
    rejeicao_5pct = mean(pw < 0.05),
    rejeicao_10pct = mean(pw < 0.10)
  )
  
  if (sc$estudo != "nao_estacionario") next
  
  ## Resultados individuais das réplicas para phi e alpha
  dados_metricas[[length(dados_metricas) + 1]] <- rbind(
    
    data.frame(
      parametro = "phi",
      n = sc$n,
      d = sc$d,
      correlacao = ordem_cor[sc$cor],
      vies = exp(EST[, K + 1]) - s$cfg$phi,
      vies_rel = (exp(EST[, K + 1]) - s$cfg$phi) / s$cfg$phi,
      erro2 = (exp(EST[, K + 1]) - s$cfg$phi)^2,
      cobre = as.numeric(COB[, K + 1])
    ),
    
    data.frame(
      parametro = "alpha",
      n = sc$n,
      d = sc$d,
      correlacao = ordem_cor[sc$cor],
      vies = exp(EST[, K + 2]) - s$alpha,
      vies_rel = (exp(EST[, K + 2]) - s$alpha) / s$alpha,
      erro2 = (exp(EST[, K + 2]) - s$alpha)^2,
      cobre = as.numeric(COB[, K + 2])
    )
  )
  
  ## Estimadores de phi e alpha
  rp <- resumo_param(
    EST[, K + 1], SE[, K + 1], COB[, K + 1],
    verdade[K + 1], TRUE
  )
  
  ra <- resumo_param(
    EST[, K + 2], SE[, K + 2], COB[, K + 2],
    verdade[K + 2], TRUE
  )
  
  tab_par[[length(tab_par) + 1]] <- rbind(
    cbind(chave, parametro = "phi", t(rp)),
    cbind(chave, parametro = "alpha", t(ra))
  )
  
  ## Coeficientes nu
  rn <- sapply(seq_len(K), function(l)
    resumo_param(EST[, l], SE[, l], COB[, l], verdade[l])
  )
  
  tab_nu[[length(tab_nu) + 1]] <- cbind(
    chave,
    vies_abs_medio = mean(abs(rn["vies", ])),
    reqm_medio = mean(rn["reqm", ]),
    razao_ep_dp = mean(rn["ep_medio", ] / rn["dp", ]),
    cobertura_media = mean(rn["cobertura", ])
  )
  
  ## Quantil q(t)
  tab_q[[length(tab_q) + 1]] <- cbind(
    chave,
    eqm_q = mean(vapply(ok, `[[`, 0, "q_eqm")),
    cob_simultanea = mean(vapply(ok, `[[`, TRUE, "q_cob_simult")),
    cob_pontual = mean(vapply(ok, `[[`, 0, "q_cob_pontual")),
    amplitude_simult = mean(vapply(ok, `[[`, 0, "q_amp_simult"))
  )
  
  ## Predição
  P <- do.call(rbind, lapply(ok, `[[`, "pred"))
  
  P$erro <- P$fit - P$verdade
  P$erro2 <- P$erro^2
  P$cobre <- as.numeric(P$cobre)
  P$amp <- P$sup - P$inf
  
  ag <- aggregate(
    cbind(erro, erro2, cobre, amp) ~ tipo + tau,
    data = P,
    FUN = mean
  )
  
  tab_pred[[length(tab_pred) + 1]] <- cbind(
    chave[rep(1, nrow(ag)), ],
    tipo = ag$tipo,
    tau = ag$tau,
    vies = ag$erro,
    reqm = sqrt(ag$erro2),
    cobertura = ag$cobre,
    amplitude = ag$amp
  )
  
  ## Resultados individuais das réplicas para predição
  pred_rep <- do.call(rbind, lapply(seq_along(ok), function(i) {
    
    Pr <- ok[[i]]$pred
    
    Pr$erro <- Pr$fit - Pr$verdade
    Pr$erro2 <- Pr$erro^2
    
    ag_rep <- aggregate(
      cbind(erro, erro2) ~ tipo + tau,
      data = Pr,
      FUN = mean
    )
    
    data.frame(
      replica = i,
      tipo = ag_rep$tipo,
      tau = ag_rep$tau,
      vies = ag_rep$erro,
      erro2 = ag_rep$erro2
    )
  }))
  
  dados_pred_metricas[[length(dados_pred_metricas) + 1]] <-
    cbind(
      n = sc$n,
      d = sc$d,
      correlacao = ordem_cor[sc$cor],
      pred_rep
    )
  
  ## Dados para boxplots originais
  dados_box[[length(dados_box) + 1]] <- data.frame(
    n = sc$n,
    d = sc$d,
    correlacao = ordem_cor[sc$cor],
    phi = exp(EST[, K + 1]) / s$cfg$phi,
    alpha = exp(EST[, K + 2]) / s$alpha
  )
}

## ---- organização das tabelas ---------------------------------------------------------

ordenar <- function(df) {
  df$correlacao <- factor(df$correlacao, levels = ordem_cor)
  df <- df[order(df$correlacao, df$d, df$n), ]
  df$correlacao <- as.character(df$correlacao)
  rownames(df) <- NULL
  df
}

tab_par <- ordenar(do.call(rbind, tab_par))
tab_par <- tab_par[order(tab_par$parametro != "phi"), ]

tab_nu <- ordenar(do.call(rbind, tab_nu))
tab_q <- ordenar(do.call(rbind, tab_q))

tab_w <- do.call(rbind, tab_w)
tab_w <- rbind(
  ordenar(tab_w[tab_w$estudo == "nao_estacionario", ]),
  ordenar(tab_w[tab_w$estudo == "estacionario", ])
)

tab_pred <- ordenar(do.call(rbind, tab_pred))
tab_pred <- tab_pred[order(tab_pred$tipo, tab_pred$tau), ]

## ---- exportação das tabelas ---------------------------------------------------------

write.csv(tab_par, file.path(dir_out, "tab_phi_alpha.csv"), row.names = FALSE)
write.csv(tab_nu, file.path(dir_out, "tab_nu.csv"), row.names = FALSE)
write.csv(tab_q, file.path(dir_out, "tab_quantil.csv"), row.names = FALSE)
write.csv(tab_w, file.path(dir_out, "tab_wald.csv"), row.names = FALSE)
write.csv(tab_pred, file.path(dir_out, "tab_predicao.csv"), row.names = FALSE)

md <- c(
  "# Resultados do estudo de simulação\n",
  "## Estimadores de phi e alpha\n", to_md(tab_par[, -1]), "",
  "## Coeficientes nu (médias sobre l = 1, ..., K)\n", to_md(tab_nu[, -1]), "",
  "## Quantil q(t): EQM e cobertura das bandas\n", to_md(tab_q[, -1]), "",
  "## Teste de Wald (poder: não estacionário; tamanho: estacionário)\n",
  to_md(tab_w), "",
  "## Predição de nova trajetória\n", to_md(tab_pred[, -1]), ""
)

writeLines(md, file.path(dir_out, "resultados.md"))

## ---- gráficos originais -------------------------------------------------------------

B <- do.call(rbind, dados_box)

for (p in c("phi", "alpha")) {
  
  png(
    file.path(dir_out, paste0("box_", p, ".png")),
    width = 1500, height = 550, res = 130
  )
  
  op <- par(mfrow = c(1, 3), mar = c(5, 4, 3, 1))
  
  for (cc in ordem_cor) {
    
    Bc <- B[B$correlacao == cc, ]
    
    boxplot(
      Bc[[p]] ~ Bc$n + Bc$d,
      las = 2,
      outline = FALSE,
      col = rep(c("#d9e6f2", "#9ec5e8", "#4f8fc9"), 3),
      xlab = "",
      ylab = substitute(hat(x) / x, list(x = as.name(p))),
      main = cc
    )
    
    abline(h = 1, col = 2, lty = 2)
    mtext("n.d", side = 1, line = 3.8, cex = 0.7)
  }
  
  par(op)
  dev.off()
}

## ---- gráfico original de cobertura da predição ---------------------------------------

png(
  file.path(dir_out, "cobertura_predicao.png"),
  width = 1500, height = 550, res = 130
)

op <- par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))

for (cc in ordem_cor) {
  
  P <- tab_pred[tab_pred$correlacao == cc & tab_pred$tau == 0.5, ]
  
  plot(
    NA,
    xlim = range(P$n),
    ylim = c(0.90, 1),
    log = "x",
    xlab = "n",
    ylab = "Cobertura (tau = 0.5)",
    main = cc
  )
  
  abline(h = 0.95, lty = 2, col = "grey40")
  
  cores <- c(
    `5` = "#d1495b",
    `10` = "#edae49",
    `20` = "#00798c"
  )
  
  for (dd in unique(P$d)) {
    for (tp in unique(P$tipo)) {
      
      Pi <- P[P$d == dd & P$tipo == tp, ]
      
      lines(
        Pi$n, Pi$cobertura,
        type = "b",
        pch = ifelse(tp == "previsao", 17, 16),
        lty = ifelse(tp == "previsao", 2, 1),
        col = cores[as.character(dd)]
      )
    }
  }
  
  legend(
    "bottomright",
    c(paste("d =", names(cores)), "suavização", "previsão"),
    col = c(cores, "black", "black"),
    lty = c(1, 1, 1, 1, 2),
    pch = c(NA, NA, NA, 16, 17),
    bty = "n",
    cex = 0.8
  )
}

par(op)
dev.off()

## ---- gráficos de desempenho dos estimadores -----------------------------------------

BM <- do.call(rbind, dados_metricas)

cores_d <- c(
  `5` = "#d9e6f2",
  `10` = "#9ec5e8",
  `20` = "#4f8fc9"
)

for (p in c("phi", "alpha")) {
  
  D <- BM[BM$parametro == p, ]
  D <- D[order(D$d, D$n), ]
  
  ## Viés e viés relativo (2 x 3)
  png(
    file.path(dir_out, paste0("vies_vies_rel_", p, ".png")),
    width = 1500, height = 950, res = 130
  )
  
  op <- par(mfrow = c(2, 3), mar = c(6, 4, 3, 1))
  
  for (met in c("vies", "vies_rel")) {
    
    for (cc in ordem_cor) {
      
      Dc <- D[D$correlacao == cc, ]
      
      cenarios <- sort(unique(paste(Dc$n, Dc$d, sep = ".")))
      
      grupos <- lapply(cenarios, function(cen) {
        partes <- strsplit(cen, "\\.")[[1]]
        Dc[[met]][Dc$n == as.numeric(partes[1]) &
                    Dc$d == as.numeric(partes[2])]
      })
      
      cores_cc <- cores_d[
        sub(".*\\.", "", cenarios)
      ]
      
      boxplot(
        grupos,
        names = cenarios,
        las = 2,
        outline = FALSE,
        col = cores_cc,
        xlab = "n.d",
        ylab = met,
        main = cc
      )
      
      abline(h = 0, col = 2, lty = 2)
    }
  }
  
  par(op)
  dev.off()
  
  ## REQM (1 x 3)
  png(
    file.path(dir_out, paste0("reqm_", p, ".png")),
    width = 1500, height = 550, res = 130
  )
  
  op <- par(mfrow = c(1, 3), mar = c(6, 4, 3, 1))
  
  for (cc in ordem_cor) {
    
    Dc <- D[D$correlacao == cc, ]
    
    A <- aggregate(
      erro2 ~ n + d,
      data = Dc,
      FUN = mean
    )
    
    A <- A[order(A$d, A$n), ]
    A$reqm <- sqrt(A$erro2)
    
    plot(
      seq_len(nrow(A)), A$reqm,
      type = "b",
      pch = 16,
      col = "#4f8fc9",
      xaxt = "n",
      xlab = "n.d",
      ylab = "REQM",
      main = cc
    )
    
    axis(
      1,
      at = seq_len(nrow(A)),
      labels = paste(A$n, A$d, sep = "."),
      las = 2
    )
  }
  
  par(op)
  dev.off()
  
  ## Cobertura (1 x 3)
  png(
    file.path(dir_out, paste0("cobertura_", p, ".png")),
    width = 1500, height = 550, res = 130
  )
  
  op <- par(mfrow = c(1, 3), mar = c(6, 4, 3, 1))
  
  for (cc in ordem_cor) {
    
    Dc <- D[D$correlacao == cc, ]
    
    A <- aggregate(
      cobre ~ n + d,
      data = Dc,
      FUN = mean
    )
    
    A <- A[order(A$d, A$n), ]
    
    plot(
      seq_len(nrow(A)), A$cobre,
      type = "b",
      pch = 16,
      col = "#4f8fc9",
      xaxt = "n",
      ylim = c(.9, 1),
      xlab = "n.d",
      ylab = "Cobertura",
      main = cc
    )
    
    axis(
      1,
      at = seq_len(nrow(A)),
      labels = paste(A$n, A$d, sep = "."),
      las = 2
    )
    
    abline(h = 0.95, col = "grey40", lty = 2)
  }
  
  par(op)
  dev.off()
}

## ---- gráficos de desempenho da predição ---------------------------------------------

DP <- do.call(rbind, dados_pred_metricas)

DP$tipo <- as.character(DP$tipo)
DP$reqm <- sqrt(DP$erro2)   # REQM de cada réplica

taus <- sort(unique(DP$tau))

## Valores de tau para os gráficos (somente 3 figuras de cada métrica)
taus_graf <- c(0.1, 0.5, 0.9)
taus <- taus[sapply(taus, function(x) any(abs(x - taus_graf) < 1e-8))]

## Procedimentos (suavização à esquerda, predição à direita) e cores
tipos <- intersect(c("suavizacao", "previsao"), unique(DP$tipo))

cores_tipo <- c(
  suavizacao = "#9ec5e8",
  previsao = "#f4a582"
)

rotulos_tipo <- c(
  suavizacao = "Suavização",
  previsao = "Predição"
)

## Para cada tau: vies_predicao_tau_x.png e reqm_predicao_tau_x.png (1 x 3)
for (tt in taus) {
  
  D <- DP[abs(DP$tau - tt) < 1e-8, ]
  
  for (metrica in c("vies", "reqm")) {
    
    png(
      file.path(
        dir_out,
        paste0(metrica, "_predicao_tau_", tt, ".png")
      ),
      width = 1500,
      height = 650,
      res = 130
    )
    
    op <- par(
      mfrow = c(1, 3),
      mar = c(6, 4, 3, 1),
      oma = c(3, 0, 0, 0)
    )
    
    for (cc in ordem_cor) {
      
      Dc <- D[D$correlacao == cc, ]
      
      ## Cenários n.d, ordenados por d e depois por n
      cen <- unique(Dc[, c("n", "d")])
      cen <- cen[order(cen$d, cen$n), ]
      
      ## Um par de caixas (suavização, predição) por cenário
      grupos <- list()
      pos <- numeric(0)
      cols <- character(0)
      
      for (k in seq_len(nrow(cen))) {
        for (j in seq_along(tipos)) {
          
          grupos[[length(grupos) + 1]] <- Dc[[metrica]][
            Dc$n == cen$n[k] & Dc$d == cen$d[k] & Dc$tipo == tipos[j]
          ]
          
          pos <- c(pos, (length(tipos) + 1) * (k - 1) + j)
          cols <- c(cols, cores_tipo[tipos[j]])
        }
      }
      
      boxplot(
        grupos,
        at = pos,
        col = cols,
        outline = FALSE,
        xaxt = "n",
        xlim = c(0.5, max(pos) + 0.5),
        xlab = "",
        ylab = if (metrica == "vies") "Viés" else "REQM",
        main = cc
      )
      
      axis(
        1,
        at = (length(tipos) + 1) * (seq_len(nrow(cen)) - 1) +
          (length(tipos) + 1) / 2,
        labels = paste(cen$n, cen$d, sep = "."),
        las = 2
      )
      
      mtext("n.d", side = 1, line = 4.5, cex = 0.7)
      
      if (metrica == "vies") {
        abline(h = 0, col = 2, lty = 2)
      }
    }
    
    ## Legenda geral (na margem inferior da figura)
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0),
        mar = c(0, 0, 0, 0), new = TRUE)
    plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n",
         xlab = "", ylab = "")
    
    legend(
      "bottom",
      legend = rotulos_tipo[tipos],
      fill = cores_tipo[tipos],
      horiz = TRUE,
      bty = "n",
      cex = 0.9
    )
    
    par(op)
    dev.off()
  }
}

message(
  "Tabelas e gráficos salvos em '",
  dir_out,
  "/'."
)