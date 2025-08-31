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
##### 1) Dados e DOE fatorial 3^4 
##### ==========================================================
DOE <- expand.grid(
  C = c(8, 10, 12),
  F = c(0.2, 0.5, 0.8),
  D = c(15, 17.5, 20),
  V = c(15, 20, 25)
)
DOE <- DOE[order(DOE$C, DOE$F, DOE$D, DOE$V), ]

DOE$porosidade <- c(
  51.048, 66.149, 55.179, 55.384, 53.072, 66.141, 54.411, 71.658, 57.947, 61.499,
  65.260, 41.557, 57.185, 77.698, 59.036, 50.810, 61.253, 58.529, 55.004, 82.801,
  79.073, 45.143, 74.391, 74.182, 84.529, 71.083, 76.705, 50.985, 62.629, 66.233,
  55.179, 55.388, 53.134, 66.141, 54.570, 71.729, 47.582, 56.988, 60.741, 47.550,
  59.342, 46.500, 68.523, 46.540, 51.838, 62.630, 63.474, 82.447, 54.943, 55.401,
  60.600, 50.379, 48.841, 49.604, 43.658, 58.163, 43.430, 59.393, 42.844, 47.299,
  38.202, 70.691, 55.689, 52.059, 39.380, 50.517, 42.788, 44.003, 53.379, 57.488,
  44.938, 43.396, 42.333, 55.269, 46.747, 41.760, 48.351, 31.475, 44.092, 60.429,
  38.892
)
stopifnot(nrow(DOE) == 81, all(complete.cases(DOE)))

##### ==========================================================
##### 2) Codificação centrada e escalada
##### ==========================================================
DOE_cod <- rsm::coded.data(
  DOE,
  C_cod ~ (C - 10)/2,
  F_cod ~ (F - 0.5)/0.3,
  D_cod ~ (D - 17.5)/2.5,
  V_cod ~ (V - 20)/5
)

##### ==========================================================
##### 3) Modelo completo (2ª ordem) em termos codificados
##### ==========================================================
modelo_full <- rsm(porosidade ~ SO(C_cod, F_cod, D_cod, V_cod), data = DOE_cod)
cat("\n=== SUMMARY (modelo_full) ===\n"); print(summary(modelo_full))
cat("\n=== ANOVA (modelo_full) ===\n");  print(anova(modelo_full))

##### ==========================================================
##### 4) Seleção hierárquica automática (p<0,05) preservando hierarquia
##### ==========================================================
tab <- as.data.frame(coef(summary(modelo_full)))
tab$term <- rownames(tab)
tab_sig <- subset(tab, term != "(Intercept)" & `Pr(>|t|)` < 0.05)

lin_vars  <- character(0)   # ex.: "C_cod","F_cod"
int_list  <- list()         # ex.: c("C_cod","D_cod") para C_cod:D_cod
quad_vars <- character(0)   # ex.: "F_cod"

for(nm in tab_sig$term){
  if (grepl(":", nm, fixed = TRUE)) {
    pr <- strsplit(nm, ":", fixed = TRUE)[[1]]
    int_list <- append(int_list, list(pr))
    lin_vars <- unique(c(lin_vars, pr))              # garante principais
  } else if (grepl("\\^2", nm)) {
    var <- sub("^I\\((.*)\\^2\\)$", "\\1", nm)       # caso "I(X^2)"
    var <- sub("\\^2$", "", var)                     # caso "X^2"
    quad_vars <- unique(c(quad_vars, var))
    lin_vars  <- unique(c(lin_vars, var))            # garante linear
  } else {
    lin_vars <- unique(c(lin_vars, nm))
  }
}


FO_part  <- if (length(lin_vars) > 0) paste0("FO(", paste(lin_vars, collapse = ", "), ")") else ""
INT_part <- if (length(int_list) > 0) {
  paste(vapply(int_list, function(p) paste0(p[1], ":", p[2]), character(1L)), collapse = " + ")
} else ""
PQ_part  <- if (length(quad_vars) > 0) paste0("PQ(", paste(quad_vars, collapse = ", "), ")") else ""

parts <- c(FO_part, INT_part, PQ_part)
parts <- parts[nchar(parts) > 0]
rhs_red <- if (length(parts) > 0) paste(parts, collapse = " + ") else "FO(C_cod,F_cod,D_cod,V_cod)"  # fallback mínimo

form_red_rsm <- as.formula(paste("porosidade ~", rhs_red))

modelo_red <- rsm(form_red_rsm, data = DOE_cod)
cat("\n=== SUMMARY (modelo_red, rsm) ===\n"); print(summary(modelo_red))
cat("\n=== ANOVA (modelo_red, rsm) ===\n");  print(anova(modelo_red))

##### ==========================================================
##### 5) Métricas de ajuste e escolha do melhor 
##### ==========================================================
metricas <- function(obj, yobs){
  pr <- as.numeric(predict(obj))
  res <- yobs - pr
  mse  <- mean(res^2)
  rmse <- sqrt(mse)
  mape <- mean(abs(res / ifelse(yobs == 0, NA, yobs)), na.rm = TRUE) * 100
  data.frame(MSE=mse, RMSE=rmse, MAPE=mape,
             R2aj = summary(obj)$adj.r.squared,
             AIC = AIC(obj), BIC = BIC(obj), row.names = NULL)
}

# Observação: ajuste 'DOE_cod$Dm' para o nome correto da sua coluna-resposta, se necessário.
yobs <- DOE_cod$porosidade

met_full <- metricas(modelo_full, yobs)
met_red  <- metricas(modelo_red,  yobs)

comp <- rbind(
  cbind(Modelo="Completo_RSM", met_full),
  cbind(Modelo="Reduzido_RSM", met_red)
)
cat("\n=== COMPARAÇÃO DE MÉTRICAS ===\n"); print(comp)

## >>> Forçar a escolha do modelo COMPLETO independentemente das métricas
modelo_escolhido <- "Completo_RSM"
cat("\n>>> Melhor modelo (definição do estudo): ", modelo_escolhido, "\n", sep="")
best_rsm <- modelo_full

##### ==========================================================
##### 7) Diagnósticos de resíduos (melhor modelo)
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
##### 8) Predições (escala real) com intervalos de predição
##### ==========================================================
novos <- data.frame(
  C = c(9, 10, 11),
  F = c(0.3, 0.5, 0.7),
  D = rep(17.5, 3),
  V = c(18, 20, 22)
)
novos_cod <- transform(
  novos,
  C_cod = (C - 10)/2,
  F_cod = (F - 0.5)/0.3,
  D_cod = (D - 17.5)/2.5,
  V_cod = (V - 20)/5
)
pi_best <- as.data.frame(predict(best_rsm, newdata = novos_cod, interval = "prediction"))
novos_out <- cbind(novos, pi_best)
cat("\n=== Predições (melhor modelo) ===\n"); print(novos_out)

##### ==========================================================
##### 9) Mapas de contorno 2D (TODOS os pares) — melhor modelo
##### ==========================================================
contorno_2D <- function(mod_rsm, xname, yname, fix_vals, titulo = "", nx = 120, ny = 120){
  ranges <- list(C=c(8,12), F=c(0.2,0.8), D=c(15,20), V=c(15,25))
  seqx <- seq(ranges[[xname]][1], ranges[[xname]][2], length.out = nx)
  seqy <- seq(ranges[[yname]][1], ranges[[yname]][2], length.out = ny)
  grid <- expand.grid(x = seqx, y = seqy); names(grid) <- c(xname, yname)
  for (nm in c("C","F","D","V")) if (!nm %in% c(xname,yname)) grid[[nm]] <- fix_vals[[nm]]

  grid$C_cod <- (grid$C - 10)/2
  grid$F_cod <- (grid$F - 0.5)/0.3
  grid$D_cod <- (grid$D - 17.5)/2.5
  grid$V_cod <- (grid$V - 20)/5

  grid$pred <- as.numeric(predict(mod_rsm, newdata = grid))

  p1 <- ggplot(grid, aes_string(x = xname, y = yname)) +
    geom_tile(aes(fill = pred)) +
    geom_contour(aes(z = pred), color = "black", alpha = 0.5) +
    scale_fill_viridis_c() +
    labs(title = titulo, fill = "Diâmetro (µm)")

  p2 <- ggplot(grid, aes_string(x = xname, y = yname, z = "pred")) +
    geom_contour_filled(bins = 20) +
    scale_fill_viridis_d() +
    labs(title = paste0(titulo, " (faixas)"), fill = "Diâmetro (µm)")

  p1 + p2
}

# PARES e valores centrais fixos
centros_reais <- list(C = 10, F = 0.5, D = 17.5, V = 20)
pares <- combn(c("C","F","D","V"), 2, simplify = FALSE)

# Gera todas as 6 figuras
plots_2D <- lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais
  # remove os dois que serão eixos; sobram os fixos
  fix_vals <- fix_vals[setdiff(names(centros_reais), c(x,y))]
  contorno_2D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste(x, "×", y))
})

# Plota em grade 2 x 3
print(wrap_plots(plots_2D, ncol = 3))

##### ==========================================================
##### 10) Superfícies 3D (TODOS os pares) — melhor modelo
##### ==========================================================
superficie_3D <- function(mod_rsm, xname, yname, fix_vals, titulo = "", nx = 60, ny = 60){
  ranges <- list(C=c(8,12), F=c(0.2,0.8), D=c(15,20), V=c(15,25))
  seqx <- seq(ranges[[xname]][1], ranges[[xname]][2], length.out = nx)
  seqy <- seq(ranges[[yname]][1], ranges[[yname]][2], length.out = ny)
  grid <- expand.grid(x = seqx, y = seqy); names(grid) <- c(xname, yname)
  for (nm in c("C","F","D","V")) if (!nm %in% c(xname,yname)) grid[[nm]] <- fix_vals[[nm]]

  grid$C_cod <- (grid$C - 10)/2
  grid$F_cod <- (grid$F - 0.5)/0.3
  grid$D_cod <- (grid$D - 17.5)/2.5
  grid$V_cod <- (grid$V - 20)/5

  grid$pred <- as.numeric(predict(mod_rsm, newdata = grid))
  z <- matrix(grid$pred, nrow = nx, ncol = ny, byrow = TRUE)

  plot_ly(x = seqx, y = seqy, z = z) %>%
    add_surface(contours = list(z = list(show = TRUE, usecolormap = TRUE, project = list(z = TRUE)))) %>%
    layout(title = titulo,
           scene = list(xaxis = list(title = xname),
                        yaxis = list(title = yname),
                        zaxis = list(title = "Diâmetro (µm)")))
}

# Gera e imprime as 6 superfícies 3D 
invisible(lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais[setdiff(names(centros_reais), c(x,y))]
  print(superficie_3D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste("3D:", x, "×", y)))
}))

##### ==========================================================
##### 11) Análise canônica (melhor modelo)
##### ==========================================================
cat("\n=== Análise canônica (melhor modelo) ===\n")
print(summary(best_rsm)$canonical)

