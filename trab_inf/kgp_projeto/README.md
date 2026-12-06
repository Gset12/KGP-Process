# kgp: processo Kumaraswamy-Gaussiano parametrizado pelo quantil

Implementação em R dos métodos de *A Quantile-Parametrized Kumaraswamy–Gaussian Process for Functional Data* e o estudo de simulação.

## Estrutura

```
kgp/                      pacote R (instalável)
  R/kumaraswamy.R         dkumq, pkumq, qkumq, rkumq, kum_ab, kum_qphi        (Seção 2.1)
  R/correlacao_base.R     kgp_cor, kgp_cor_matrix, kgp_basis_spec/eval          (eq. 4)
  R/processo.R            rkgp (simulação), dkgp (densidade conjunta)           (Seções 3.1–3.2)
  R/ajuste.R              kgp_fit (MV), kgp_select_K (BIC), summary/coef/vcov…  (Seções 3.3, 3.6)
  R/predicao_inferencia.R predict (suavização/previsão + IC delta),
                          kgp_quantile (bandas simultâneas), kgp_wald_stationarity (Seções 3.4–3.5)
  R/residuos_graficos.R   residuals (Rosenblatt), plot de diagnóstico e do ajuste (Seção 3.6)
exemplo_uso.R             passo a passo com todas as funções
simulacao/simulacao.R     estudo de simulação 3 × 3 × 3 (paralelo, retomável)
simulacao/resumo.R        tabelas (CSV + Markdown) e gráficos (PNG)
```

## Instalação

```r
install.packages("kgp", repos = NULL, type = "source")   # na pasta que contém kgp/
library(kgp)
```

Só usa pacotes base (`stats`, `splines`, `graphics`, `grDevices`, `utils`; `parallel` na simulação).

## Uso rápido

```r
t   <- seq(0, 1, length.out = 15)
X   <- rkgp(100, t, q = function(t) plogis(sin(2*pi*t)), phi = 2, theta = 0.5,
            alpha = 0.25, cor = "matern32")
fit <- kgp_fit(X, t, theta = 0.5, K = 5, cor = "matern32")
summary(fit)                                  # inclui teste de Wald
kgp_quantile(fit)                             # q(t) com banda simultânea (Bonferroni)
predict(fit, newdata = X[1:2, ], t0 = c(0.02, 1.05), tau = c(0.1, 0.5, 0.9))
plot(residuals(fit))                          # diagnóstico
```

## Decisões de implementação

* **Parâmetros de trabalho:** `(nu, log phi, log alpha)`. A otimização é irrestrita (BFGS, com Nelder-Mead de reserva) e `vcov(fit)` é a inversa da hessiana observada nessa escala. Os ICs de phi e alpha são calculados na escala log e transformados de volta.
* **Base B-spline:** cúbica, com intercepto (partição da unidade) e nós interiores nos quantis dos instantes. Com isso, H0 "q(t) constante" equivale a `nu_1 = … = nu_K`, que é a matriz `A` padrão do teste de Wald (diferenças sucessivas, r = K − 1). Para t0 fora de [t1, td], a base é estendida linearmente, o que permite previsão em t0 > td.
* **Valores iniciais:** nu vem dos quantis empíricos por instante; phi, da verossimilhança marginal; alpha, de uma busca em grade na verossimilhança completa.
* **Preditor:** `predict(..., tau)` implementa X*_tau(t0) = Q_{t0}(Phi(m + sqrt(V) z_tau)). Com `tau = theta`, coincide com a eq. (6). O IC usa o método delta (gradiente numérico) na escala logito.
* **Resíduos:** na cópula gaussiana, a transformação de Rosenblatt resulta nas inovações padronizadas `R_i = U'^{-1} z_i` (com R = U'U). Como a resposta é contínua, não é preciso aleatorizar. `D_i = Σ R_ij²` segue χ²_d.
* **Correlações:** `"exponencial"`, `"gaussiana"`, `"matern32"`, `"matern52"`, ou uma função `function(h, alpha)` do usuário.
* A notação √n e I(ϑ)⁻¹ do texto é equivalente a usar diretamente a inversa da informação observada total, que é o que o código faz.

## Estudo de simulação

* n ∈ {50, 100, 250}; d ∈ {5, 10, 20} instantes equiespaçados em [0, 1]; correlações exponencial (α = 0,30), Matérn 3/2 (α = 0,20) e Matérn 5/2 (α = 0,20).
* Verdade: θ = 0,5, φ = 2, logit q(t) = projeção B-spline (K = 5) de 0,5 sen(2πt) + 0,5 cos(2πt), a função η₃ da Figura 1.
* Métricas: viés, DP, EP médio, REQM e cobertura de ν, φ e α; EQM de q(t_j) e cobertura das bandas simultâneas e pontuais; poder do Wald, e tamanho num cenário estacionário à parte (q = 0,6); viés, REQM e cobertura do IC do quantil condicional (τ = 0,1, 0,5, 0,9) em suavização (t1 + h/2) e previsão (1 + h) de uma trajetória nova.

```bash
cd simulacao
Rscript simulacao.R   # 1000 réplicas × 54 cenários (27 + 27 estacionários); ajuste cfg$nrep / cfg$ncores
Rscript resumo.R      # saidas/*.csv, saidas/resultados.md, saidas/*.png
```

**Por que não usei a correlação gaussiana no desenho:** com t em [0, 1], ela fica quase singular em d = 20 (número de condição de ~10⁷ a 10¹¹) e quase independente em d = 5, e α deixa de ser identificável (em testes, até 16% dos ajustes ficaram com hessiana singular). As famílias Matérn não têm esse problema.
