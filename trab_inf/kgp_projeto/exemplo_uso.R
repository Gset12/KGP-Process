## =============================================================================
## Exemplo de uso do pacote kgp — do início ao fim
## =============================================================================
## Instalação (a partir da pasta que contém 'kgp/'):
##   install.packages("kgp", repos = NULL, type = "source")
## ou, sem instalar:
##   for (f in list.files("kgp/R", full.names = TRUE)) source(f)
library(kgp)

set.seed(123)

## 1. Distribuição Kumaraswamy reparametrizada pelo quantil -------------------
x <- rkumq(5000, q = 0.3, phi = 2, theta = 0.5)
median(x)                       # ~ 0.3 (q é a mediana quando theta = 0.5)
pkumq(0.3, q = 0.3, phi = 2)    # = 0.5 exatamente
curve(dkumq(x, q = 0.3, phi = 2), 0, 1, ylab = "densidade")

## 2. Simulação de trajetórias ----------------------------------------------------
t_teste <- seq(0, 1, length.out = 15)
q_true_teste <- function(t) plogis(0.5 * sin(2 * pi * t) + 0.5 * cos(2 * pi * t))
X_teste <- rkgp(n = 50, t = t_teste, q = q_true_teste, phi = 2, theta = 0.5,
          alpha = 0.25, cor = "matern32")
matplot(t_teste, t(X_teste), type = "l", lty = 1, col = adjustcolor(1, 0.3), ylab = "X(t)")

## 3. Seleção de K por BIC e ajuste --------------------------------------------------
sel <- kgp_select_K(X_teste, t_teste, theta = 0.5, K_grid = 2:8, cor = "matern32")
sel$tabela
fit <- sel$fit
summary(fit)          # nu, phi, alpha com EP e IC; teste de Wald embutido
plot(fit)             # trajetórias + q(t) estimado + IC simultâneo (Bonferroni)
lines(t_teste, q_true_teste(t_teste), lty = 2)

## Comparar famílias de correlação por BIC
sapply(c("exponencial", "matern32", "matern52", "gaussiana"), function(cc)
  BIC(kgp_fit(X_teste, t_teste, K = sel$K, cor = cc, hessian = FALSE)))

## 4. Quantil q(t) com bandas ---------------------------------------------------------
kgp_quantile(fit, simultaneous = TRUE)          # nos instantes observados
kgp_quantile(fit, newt = seq(0, 1, 0.01), simultaneous = FALSE)

## 5. Teste de estacionariedade marginal (H0: q(t) constante) --------------------------
kgp_wald_stationarity(fit)

## 6. Suavização (t0 dentro de (t1, td)) e previsão (t0 > td) --------------------------
novas <- rkgp(3, t_teste, q_true_teste, phi = 2, theta = 0.5, alpha = 0.25, cor = "matern32")
t0 <- c(0.03, 0.51, 1.05, 1.10)
predict(fit, newdata = novas, t0 = t0, tau = c(0.1, 0.5, 0.9))

## Curva suavizada com faixa preditiva 10%-90% para a 1ª trajetória
tg <- seq(0, 1.1, length.out = 300)
p <- predict(fit, newdata = novas[1, , drop = FALSE], t0 = tg, tau = c(0.1, 0.5, 0.9),
             se.fit = FALSE)
plot(t_teste, novas[1, ], pch = 19, xlim = c(0, 1.1), ylim = c(0, 1), xlab = "t", ylab = "X(t)")
for (tt in c(0.1, 0.5, 0.9)) with(p[p$tau == tt, ], lines(t0, fit, lty = ifelse(tt == 0.5, 1, 2)))

## 7. Diagnóstico: resíduos de Rosenblatt ----------------------------------------------
res <- residuals(fit)
plot(res)                         # QQ-normal, D_i vs qui-quadrado, cópula empírica
