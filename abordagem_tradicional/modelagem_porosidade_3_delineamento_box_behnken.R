##### ==========================================================
##### 0) Pacotes (carregar/instalar)
##### ==========================================================
use_or_install <- function(pkgs) {
  miss <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(miss)) install.packages(miss, quiet = TRUE)
  invisible(lapply(pkgs, library, character.only = TRUE))
}
use_or_install(c("rsm","ggplot2","dplyr","patchwork","viridis","plotly","broom"))
theme_set(theme_minimal(base_size = 12))

##### ==========================================================
##### (A) Exibir no navegador e garantir TEMP de sessão
##### ==========================================================
# Abrir widgets no navegador padrão (não usar Viewer do RStudio)
options(viewer = NULL)

# TEMP de sessão apenas para renderização do htmlwidget (não é "salvar" resultado)
safe_tmp <- file.path("C:/", "tmp_r_sessao")
if (!dir.exists(safe_tmp)) dir.create(safe_tmp, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(TMP = safe_tmp, TEMP = safe_tmp, TMPDIR = safe_tmp)

##### ==========================================================
##### 1) Dados (BBD, 25 combinações)
##### ==========================================================
dados <- data.frame(
  Concentracao = c(0.08,0.08,0.08,0.08,0.08,0.08,
                   0.10,0.10,0.10,0.10,0.10,0.10,
                   0.10,0.10,0.10,0.10,0.10,0.10,
                   0.12,0.12,0.12,0.12,0.12,0.12,0.10),
  Fluxo = c(0.2,0.5,0.5,0.5,0.5,0.8,
            0.2,0.2,0.2,0.2,0.5,0.5,
            0.5,0.5,0.8,0.8,0.8,0.8,
            0.2,0.5,0.5,0.5,0.5,0.8,0.5),
  Distancia = c(17.5,15.0,17.5,17.5,20.0,17.5,
                15.0,17.5,17.5,20.0,15.0,15.0,
                20.0,20.0,15.0,17.5,17.5,20.0,
                17.5,15.0,17.5,17.5,20.0,17.5,17.5),
  Voltagem = c(20,20,15,25,20,20,
               20,15,25,20,15,25,
               15,25,20,15,25,20,
               20,20,15,25,20,20,20),
  Porosidade = c(
    53.072,65.260,57.185,59.036,61.253,74.391,62.629,55.179,53.134,54.570,
    47.582,60.741,68.523,51.838,63.474,54.943,60.600,48.841,42.844,39.380,
    42.788,53.379,44.938,48.351,59.342
  )
)
stopifnot(nrow(dados) == 25, all(complete.cases(dados)))

##### ==========================================================
##### 2) Codificação centrada e escalada
##### ==========================================================
dados_cod <- rsm::coded.data(
  dados,
  C_cod ~ (Concentracao - 0.10)/0.02,   # 0.08, 0.10, 0.12
  F_cod ~ (Fluxo        - 0.50)/0.30,   # 0.2, 0.5, 0.8
  D_cod ~ (Distancia    - 17.5)/2.5,    # 15, 17.5, 20
  V_cod ~ (Voltagem     - 20)/5         # 15, 20, 25
)

##### ==========================================================
##### 3) Modelo completo (2ª ordem) em termos codificados
##### ==========================================================
mod_full <- rsm(Porosidade ~ SO(C_cod, F_cod, D_cod, V_cod), data = dados_cod)
cat("\n=== SUMMARY (mod_full) ===\n"); print(summary(mod_full))
cat("\n=== ANOVA (mod_full) ===\n");  print(anova(mod_full))

##### ==========================================================
##### 4) Seleção hierárquica automática (p<0,05) preservando hierarquia
##### ==========================================================
tab <- as.data.frame(coef(summary(mod_full))); tab$term <- rownames(tab)
tab_sig <- subset(tab, term != "(Intercept)" & `Pr(>|t|)` < 0.05)

lin_vars  <- character(0)
int_list  <- list()
quad_vars <- character(0)

for(nm in tab_sig$term){
  if (grepl(":", nm, fixed = TRUE)) {
    pr <- strsplit(nm, ":", fixed = TRUE)[[1]]
    int_list <- append(int_list, list(pr))
    lin_vars <- unique(c(lin_vars, pr))
  } else if (grepl("\\^2", nm)) {
    var <- sub("^I\\((.*)\\^2\\)$", "\\1", nm)
    var <- sub("\\^2$", "", var)
    quad_vars <- unique(c(quad_vars, var))
    lin_vars  <- unique(c(lin_vars, var))
  } else {
    lin_vars <- unique(c(lin_vars, nm))
  }
}

FO_part  <- if (length(lin_vars) > 0) paste0("FO(", paste(lin_vars, collapse = ", "), ")") else ""
INT_part <- if (length(int_list) > 0) {
  paste(vapply(int_list, function(p) paste0(p[1], ":", p[2]), character(1L)), collapse = " + ")
} else ""
PQ_part  <- if (length(quad_vars) > 0) paste0("PQ(", paste(quad_vars, collapse = ", "), ")") else ""

parts   <- c(FO_part, INT_part, PQ_part); parts <- parts[nchar(parts) > 0]
rhs_red <- if (length(parts) > 0) paste(parts, collapse = " + ") else "FO(C_cod,F_cod,D_cod,V_cod)"
form_red_rsm <- as.formula(paste("Porosidade ~", rhs_red))

mod_red <- rsm(form_red_rsm, data = dados_cod)
cat("\n=== SUMMARY (mod_red, rsm) ===\n"); print(summary(mod_red))
cat("\n=== ANOVA (mod_red, rsm) ===\n");  print(anova(mod_red))

##### ==========================================================
##### 5) Métricas de ajuste e escolha do melhor (BIC; desempate AIC, R2aj)
##### ==========================================================
metricas <- function(obj, yobs){
  pr  <- as.numeric(predict(obj))
  res <- yobs - pr
  mse  <- mean(res^2)
  rmse <- sqrt(mse)
  mape <- mean(abs(res / ifelse(yobs == 0, NA, yobs)), na.rm = TRUE) * 100
  data.frame(MSE=mse, RMSE=rmse, MAPE=mape,
             R2aj = summary(obj)$adj.r.squared,
             AIC = AIC(obj), BIC = BIC(obj), row.names = NULL)
}
yobs <- dados_cod$Porosidade
met_full <- metricas(mod_full, yobs)
met_red  <- metricas(mod_red,  yobs)

comp <- rbind(
  cbind(Modelo="Completo_RSM", met_full),
  cbind(Modelo="Reduzido_RSM", met_red)
)
cat("\n=== COMPARAÇÃO DE MÉTRICAS ===\n"); print(comp)

idx_best <- with(comp, order(BIC, AIC, -R2aj))[1]
modelo_escolhido <- comp$Modelo[idx_best]
cat("\n>>> Melhor modelo (critério: BIC): ", modelo_escolhido, "\n", sep="")
best_rsm <- if (modelo_escolhido == "Completo_RSM") mod_full else mod_red

##### ==========================================================
##### 6) Diagnósticos de resíduos (melhor modelo)
##### ==========================================================
pred_best  <- as.numeric(fitted(best_rsm))
resid_best <- as.numeric(residuals(best_rsm))
aux <- data.frame(pred = pred_best, resid = resid_best, obs = yobs)

g_res1 <- ggplot(aux, aes(x = pred, y = resid)) +
  geom_point() + geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title="Resíduos vs Ajustado", x="Ajustado (ŷ)", y="Resíduo")
g_res2 <- ggplot(aux, aes(sample = resid)) +
  stat_qq() + stat_qq_line() +
  labs(title="QQ-Plot dos Resíduos")
g_res3 <- ggplot(aux, aes(x = resid)) +
  geom_histogram(bins = 15, color="black") +
  labs(title="Histograma dos Resíduos", x="Resíduo", y="Frequência")
g_res4 <- ggplot(aux, aes(x = pred, y = obs)) +
  geom_point() + geom_abline(slope=1, intercept=0, linetype="dashed") +
  labs(title="Observado vs Ajustado", x="Ajustado (ŷ)", y="Observado (y)")
print((g_res1 + g_res2) / (g_res3 + g_res4))

##### ==========================================================
##### 7) Predições (escala real) com intervalos de predição
##### ==========================================================
novos <- data.frame(
  Concentracao = c(0.08, 0.10, 0.12),
  Fluxo        = c(0.5, 0.5, 0.5),
  Distancia    = rep(20, 3),
  Voltagem     = c(15, 20, 25)
)
novos_cod <- transform(
  novos,
  C_cod = (Concentracao - 0.10)/0.02,
  F_cod = (Fluxo        - 0.50)/0.30,
  D_cod = (Distancia    - 17.5)/2.5,
  V_cod = (Voltagem     - 20)/5
)
pi_best <- as.data.frame(predict(best_rsm, newdata = novos_cod, interval = "prediction"))
novos_out <- cbind(novos, pi_best)
cat("\n=== Predições (melhor modelo) ===\n"); print(novos_out)

##### ==========================================================
##### 8) Mapas de contorno 2D (TODOS os pares) — melhor modelo
##### ==========================================================
contorno_2D <- function(mod_rsm, xname, yname, fix_vals, titulo = "", nx = 120, ny = 120){
  ranges <- list(Concentracao=c(0.08,0.12), Fluxo=c(0.2,0.8), Distancia=c(15,20), Voltagem=c(15,25))
  seqx <- seq(ranges[[xname]][1], ranges[[xname]][2], length.out = nx)
  seqy <- seq(ranges[[yname]][1], ranges[[yname]][2], length.out = ny)
  grid <- expand.grid(x = seqx, y = seqy); names(grid) <- c(xname, yname)
  for (nm in c("Concentracao","Fluxo","Distancia","Voltagem")) if (!nm %in% c(xname,yname)) grid[[nm]] <- fix_vals[[nm]]
  
  grid$C_cod <- (grid$Concentracao - 0.10)/0.02
  grid$F_cod <- (grid$Fluxo        - 0.50)/0.30
  grid$D_cod <- (grid$Distancia    - 17.5)/2.5
  grid$V_cod <- (grid$Voltagem     - 20)/5
  
  grid$pred <- as.numeric(predict(mod_rsm, newdata = grid))
  
  p1 <- ggplot(grid, aes_string(x = xname, y = yname)) +
    geom_tile(aes(fill = pred)) +
    geom_contour(aes(z = pred), color = "black", alpha = 0.5) +
    scale_fill_viridis_c() +
    labs(title = titulo, fill = "Porosidade (%)")
  p2 <- ggplot(grid, aes_string(x = xname, y = yname, z = "pred")) +
    geom_contour_filled(bins = 20) +
    scale_fill_viridis_d() +
    labs(title = paste0(titulo, " (faixas)"), fill = "Porosidade (%)")
  p1 + p2
}

centros_reais <- list(Concentracao = 0.10, Fluxo = 0.50, Distancia = 17.5, Voltagem = 20)
pares <- combn(c("Concentracao","Fluxo","Distancia","Voltagem"), 2, simplify = FALSE)

plots_2D <- lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais[setdiff(names(centros_reais), c(x,y))]
  contorno_2D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste(x, "×", y))
})
print(patchwork::wrap_plots(plots_2D, ncol = 3))

##### ==========================================================
##### 9) Superfícies 3D (TODOS os pares) — melhor modelo
##### ==========================================================
superficie_3D <- function(mod_rsm, xname, yname, fix_vals, titulo = "", nx = 60, ny = 60){
  ranges <- list(Concentracao=c(0.08,0.12), Fluxo=c(0.2,0.8), Distancia=c(15,20), Voltagem=c(15,25))
  seqx <- seq(ranges[[xname]][1], ranges[[xname]][2], length.out = nx)
  seqy <- seq(ranges[[yname]][1], ranges[[yname]][2], length.out = ny)
  grid <- expand.grid(x = seqx, y = seqy); names(grid) <- c(xname, yname)
  for (nm in c("Concentracao","Fluxo","Distancia","Voltagem")) if (!nm %in% c(xname,yname)) grid[[nm]] <- fix_vals[[nm]]
  
  grid$C_cod <- (grid$Concentracao - 0.10)/0.02
  grid$F_cod <- (grid$Fluxo        - 0.50)/0.30
  grid$D_cod <- (grid$Distancia    - 17.5)/2.5
  grid$V_cod <- (grid$Voltagem     - 20)/5
  
  grid$pred <- as.numeric(predict(mod_rsm, newdata = grid))
  z <- matrix(grid$pred, nrow = nx, ncol = ny, byrow = TRUE)
  
  plotly::plot_ly(x = seqx, y = seqy, z = z) |>
    plotly::add_surface(contours = list(z = list(show = TRUE, usecolormap = TRUE, project = list(z = TRUE)))) |>
    plotly::layout(title = titulo,
                   scene = list(xaxis = list(title = xname),
                                yaxis = list(title = yname),
                                zaxis = list(title = "Porosidade (%)")))
}

# Apenas visualizar no navegador (sem salvar explicitamente)
invisible(lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais[setdiff(names(centros_reais), c(x,y))]
  p <- superficie_3D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste("3D:", x, "×", y))
  print(p)  # com options(viewer=NULL), abre no navegador padrão
}))

##### ==========================================================
##### 10) Análise canônica (fallback para modelo com curvatura)
##### ==========================================================
# 10.1) Escolher um modelo com termo quadrático para canônica
#       - preferir o reduzido, se tiver PQ(...); senão, usar mod_full
tem_quadratico <- function(obj){
  any(grepl("^I\\(.*\\^2\\)$", names(coef(obj)))) || inherits(try(rsm::canonical(obj), silent=TRUE), "canonical.rsm")
}

modelo_can <- if (tem_quadratico(best_rsm)) {
  best_rsm
} else if (tem_quadratico(mod_red)) {
  mod_red
} else {
  mod_full
}

# 10.2) Rodar a análise canônica no 'modelo_can'
can <- rsm::canonical(modelo_can)
cat("\n=== ANÁLISE CANÔNICA ===\n"); print(can)

# Ponto estacionário (codificado) e autovalores
x0_cod <- as.numeric(can$xs); names(x0_cod) <- rownames(can$xs)
eig    <- can$eigen$values
tipo_ponto <- if (all(eig < 0)) {
  "máximo (local)"
} else if (all(eig > 0)) {
  "mínimo (local)"
} else {
  "ponto de sela"
}
cat("\n>>> Classificação (canônica): ", tipo_ponto, "\n", sep="")

# Conversões codificado <-> real
to_real <- function(C_cod, F_cod, D_cod, V_cod){
  data.frame(
    Concentracao = 0.10 + 0.02*C_cod,
    Fluxo        = 0.50 + 0.30*F_cod,
    Distancia    = 17.5 + 2.5*D_cod,
    Voltagem     = 20   + 5*V_cod
  )
}
to_coded <- function(Concentracao, Fluxo, Distancia, Voltagem){
  data.frame(
    C_cod = (Concentracao - 0.10)/0.02,
    F_cod = (Fluxo        - 0.50)/0.30,
    D_cod = (Distancia    - 17.5)/2.5,
    V_cod = (Voltagem     - 20)/5
  )
}

x0_real <- do.call(to_real, as.list(x0_cod))

# Predição no ponto estacionário usando o próprio modelo da canônica (modelo_can)
y0_hat  <- as.numeric(predict(modelo_can, newdata = cbind(
  x0_real,
  to_coded(x0_real$Concentracao, x0_real$Fluxo, x0_real$Distancia, x0_real$Voltagem)
)))
cat("\n>>> Ponto estacionário (codificado):\n"); print(x0_cod)
cat("\n>>> Ponto estacionário (real):\n"); print(x0_real)
cat(sprintf("\n>>> ŷ no ponto estacionário (modelo da canônica): %.3f %%\n", y0_hat))


##### ==========================================================
##### 11) Ótimos restritos no domínio experimental (usando best_rsm)
#####     (máximo e mínimo dentro de [0.08–0.12]×[0.2–0.8]×[15–20]×[15–25])
##### ==========================================================
pred_fun <- function(par, sign = +1){
  df <- data.frame(
    Concentracao = par[1],
    Fluxo        = par[2],
    Distancia    = par[3],
    Voltagem     = par[4]
  )
  df_cod <- to_coded(df$Concentracao, df$Fluxo, df$Distancia, df$Voltagem)
  -sign * as.numeric(predict(best_rsm, newdata = cbind(df, df_cod)))
}

low  <- c(0.08, 0.2, 15.0, 15.0)
high <- c(0.12, 0.8, 20.0, 25.0)
xini <- c(0.10, 0.50, 17.5, 20.0)

# Máximo restrito (minimizando -ŷ)
opt_max <- optim(xini, pred_fun, method = "L-BFGS-B", lower = low, upper = high, sign = +1)
x_max   <- opt_max$par; y_max <- -opt_max$value

# Mínimo restrito (minimizando +ŷ)
opt_min <- optim(xini, pred_fun, method = "L-BFGS-B", lower = low, upper = high, sign = -1)
x_min   <- opt_min$par; y_min <-  opt_min$value

cat("\n=== ÓTIMOS RESTRITOS (best_rsm) ===\n")
cat(sprintf("Máximo previsto: %.3f %% em (C=%.3f; F=%.3f mL/h; D=%.1f cm; V=%.0f kV)\n",
            y_max, x_max[1], x_max[2], x_max[3], x_max[4]))
cat(sprintf("Mínimo previsto: %.3f %% em (C=%.3f; F=%.3f mL/h; D=%.1f cm; V=%.0f kV)\n",
            y_min, x_min[1], x_min[2], x_min[3], x_min[4]))


##### ==========================================================
##### 10) Canônica APENAS se houver curvatura; caso contrário, reportar ausência
##### ==========================================================
tem_quadratico <- function(obj){
  any(grepl("^I\\(.*\\^2\\)$", names(coef(obj))))
}

# Escolha do modelo com curvatura para a canônica (prioridade: mod_red se tiver PQ; senão mod_full)
modelo_can <- if (tem_quadratico(mod_red)) {
  mod_red
} else if (tem_quadratico(mod_full)) {
  mod_full
} else {
  NULL
}

if (!is.null(modelo_can)) {
  can <- rsm::canonical(modelo_can)
  cat("\n=== ANÁLISE CANÔNICA ===\n"); print(can)
  
  x0_cod <- as.numeric(can$xs); names(x0_cod) <- rownames(can$xs)
  eig    <- can$eigen$values
  tipo_ponto <- if (all(eig < 0)) {
    "máximo (local)"
  } else if (all(eig > 0)) {
    "mínimo (local)"
  } else {
    "ponto de sela"
  }
  cat("\n>>> Autovalores da forma quadrática:\n"); print(eig)
  cat(">>> Classificação (canônica): ", tipo_ponto, "\n", sep="")
  
  to_real <- function(C_cod, F_cod, D_cod, V_cod){
    data.frame(
      Concentracao = 0.10 + 0.02*C_cod,
      Fluxo        = 0.50 + 0.30*F_cod,
      Distancia    = 17.5 + 2.5*D_cod,
      Voltagem     = 20   + 5*V_cod
    )
  }
  to_coded <- function(Concentracao, Fluxo, Distancia, Voltagem){
    data.frame(
      C_cod = (Concentracao - 0.10)/0.02,
      F_cod = (Fluxo        - 0.50)/0.30,
      D_cod = (Distancia    - 17.5)/2.5,
      V_cod = (Voltagem     - 20)/5
    )
  }
  
  x0_real <- do.call(to_real, as.list(x0_cod))
  y0_hat  <- as.numeric(predict(modelo_can, newdata = cbind(
    x0_real,
    to_coded(x0_real$Concentracao, x0_real$Fluxo, x0_real$Distancia, x0_real$Voltagem)
  )))
  cat("\n>>> Ponto estacionário (codificado):\n"); print(x0_cod)
  cat(">>> Ponto estacionário (real):\n"); print(x0_real)
  cat(sprintf(">>> ŷ no ponto estacionário: %.3f %%\n", y0_hat))
} else {
  cat("\n=== ANÁLISE CANÔNICA ===\n")
  cat("Modelo final sem termos quadráticos: não há curvatura; canônica não aplicável.\n")
}

##### ==========================================================
##### 11) Ótimos restritos no domínio experimental (SEMPRE)
#####     - multistart: centro + 16 vértices
#####     - intervalos de predição nos pontos ótimos
##### ==========================================================
to_coded <- function(Concentracao, Fluxo, Distancia, Voltagem){
  data.frame(
    C_cod = (Concentracao - 0.10)/0.02,
    F_cod = (Fluxo        - 0.50)/0.30,
    D_cod = (Distancia    - 17.5)/2.5,
    V_cod = (Voltagem     - 20)/5
  )
}

pred_fun <- function(par, sign = +1){
  df <- data.frame(
    Concentracao = par[1],
    Fluxo        = par[2],
    Distancia    = par[3],
    Voltagem     = par[4]
  )
  df_cod <- to_coded(df$Concentracao, df$Fluxo, df$Distancia, df$Voltagem)
  -sign * as.numeric(predict(best_rsm, newdata = cbind(df, df_cod)))
}

low  <- c(0.08, 0.2, 15.0, 15.0)
high <- c(0.12, 0.8, 20.0, 25.0)
cent <- c(0.10, 0.50, 17.5, 20.0)

# 16 vértices do hipercubo (2^4) + centro
grid_bounds <- expand.grid(
  Concentracao = low[1:1] %>% {c(.[1], high[1])},
  Fluxo        = low[2:2] %>% {c(.[1], high[2])},
  Distancia    = low[3:3] %>% {c(.[1], high[3])},
  Voltagem     = low[4:4] %>% {c(.[1], high[4])}
)
inits <- rbind(cent, as.matrix(grid_bounds))

# Otimização com multistart
optimize_with_sign <- function(sign){
  # sign = +1 (máximo): objetivo = -ŷ  → valor de resposta no ótimo = -res$value
  # sign = -1 (mínimo): objetivo = +ŷ  → valor de resposta no ótimo =  res$value
  best_val <- if (sign == +1) -Inf else +Inf
  best_par <- NULL
  for (k in seq_len(nrow(inits))) {
    res <- optim(inits[k,], pred_fun, method = "L-BFGS-B",
                 lower = low, upper = high, sign = sign)
    val <- if (sign == +1) -res$value else res$value  # <-- correção de sinal
    if ((sign == +1 && val > best_val) || (sign == -1 && val < best_val)) {
      best_val <- val; best_par <- res$par
    }
  }
  list(par = best_par, y = best_val)
}

# Chamadas permanecem iguais:
res_max <- optimize_with_sign(+1)
res_min <- optimize_with_sign(-1)
x_max <- res_max$par; y_max <- res_max$y
x_min <- res_min$par; y_min <- res_min$y


res_max <- optimize_with_sign(+1)
res_min <- optimize_with_sign(-1)

x_max <- res_max$par; y_max <- res_max$y
x_min <- res_min$par; y_min <- res_min$y

cat("\n=== ÓTIMOS RESTRITOS (best_rsm) ===\n")
cat(sprintf("Máximo previsto: %.3f %% em (C=%.3f; F=%.3f mL/h; D=%.1f cm; V=%.0f kV)\n",
            y_max, x_max[1], x_max[2], x_max[3], x_max[4]))
cat(sprintf("Mínimo previsto: %.3f %% em (C=%.3f; F=%.3f mL/h; D=%.1f cm; V=%.0f kV)\n",
            y_min, x_min[1], x_min[2], x_min[3], x_min[4]))

# Intervalos de predição nos ótimos
pred_ci <- function(vec){
  df  <- data.frame(Concentracao=vec[1], Fluxo=vec[2], Distancia=vec[3], Voltagem=vec[4])
  dfc <- to_coded(df$Concentracao, df$Fluxo, df$Distancia, df$Voltagem)
  as.data.frame(predict(best_rsm, newdata = cbind(df, dfc), interval = "prediction"))
}
ci_max <- pred_ci(x_max)
ci_min <- pred_ci(x_min)

cat("\n--- Intervalos de predição (95%) ---\n")
cat(sprintf("Máximo: ŷ=%.3f  [LPI=%.3f; UPI=%.3f]\n",
            ci_max$fit, ci_max$lwr, ci_max$upr))
cat(sprintf("Mínimo: ŷ=%.3f  [LPI=%.3f; UPI=%.3f]\n",
            ci_min$fit, ci_min$lwr, ci_min$upr))


