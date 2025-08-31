
##### ==========================================================
##### 2) Codificação centrada e escalada )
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
mod_full <- rsm(Diametro ~ SO(C_cod, F_cod, D_cod, V_cod), data = dados_cod)
cat("\n=== SUMMARY (mod_full) ===\n"); print(summary(mod_full))
cat("\n=== ANOVA (mod_full) ===\n");  print(anova(mod_full))

##### ==========================================================
##### 4) Seleção hierárquica automática (p<0,05) preservando hierarquia
##### ==========================================================
tab <- as.data.frame(coef(summary(mod_full))); tab$term <- rownames(tab)
tab_sig <- subset(tab, term != "(Intercept)" & `Pr(>|t|)` < 0.05)

lin_vars  <- character(0)   # ex.: "C_cod","F_cod"
int_list  <- list()         # ex.: c("C_cod","D_cod")
quad_vars <- character(0)   # ex.: "F_cod"

for(nm in tab_sig$term){
  if (grepl(":", nm, fixed = TRUE)) {
    pr <- strsplit(nm, ":", fixed = TRUE)[[1]]
    int_list <- append(int_list, list(pr))
    lin_vars <- unique(c(lin_vars, pr))            # garante principais
  } else if (grepl("\\^2", nm)) {
    var <- sub("^I\\((.*)\\^2\\)$", "\\1", nm)     # caso "I(X^2)"
    var <- sub("\\^2$", "", var)                   # caso "X^2"
    quad_vars <- unique(c(quad_vars, var))
    lin_vars  <- unique(c(lin_vars, var))          # garante linear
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
rhs_red <- if (length(parts) > 0) paste(parts, collapse = " + ") else "FO(C_cod,F_cod,D_cod,V_cod)"  # fallback
form_red_rsm <- as.formula(paste("Diametro ~", rhs_red))

mod_red <- rsm(form_red_rsm, data = dados_cod)
cat("\n=== SUMMARY (mod_red, rsm) ===\n"); print(summary(mod_red))
cat("\n=== ANOVA (mod_red, rsm) ===\n");  print(anova(mod_red))

##### ==========================================================
##### 5) Métricas de ajuste e escolha do melhor (BIC; desempate AIC, R2aj)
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
yobs <- dados_cod$Diametro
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
  Concentracao = c(0.09, 0.10, 0.11),
  Fluxo        = c(0.3, 0.5, 0.7),
  Distancia    = rep(17.5, 3),
  Voltagem     = c(18, 20, 22)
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
    labs(title = titulo, fill = "Diâmetro (µm)")
  p2 <- ggplot(grid, aes_string(x = xname, y = yname, z = "pred")) +
    geom_contour_filled(bins = 20) +
    scale_fill_viridis_d() +
    labs(title = paste0(titulo, " (faixas)"), fill = "Diâmetro (µm)")
  p1 + p2
}

centros_reais <- list(Concentracao = 0.10, Fluxo = 0.50, Distancia = 17.5, Voltagem = 20)
pares <- combn(c("Concentracao","Fluxo","Distancia","Voltagem"), 2, simplify = FALSE)

plots_2D <- lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais[setdiff(names(centros_reais), c(x,y))]
  contorno_2D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste(x, "×", y))
})
print(wrap_plots(plots_2D, ncol = 3))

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

  plot_ly(x = seqx, y = seqy, z = z) %>%
    add_surface(contours = list(z = list(show = TRUE, usecolormap = TRUE, project = list(z = TRUE)))) %>%
    layout(title = titulo,
           scene = list(xaxis = list(title = xname),
                        yaxis = list(title = yname),
                        zaxis = list(title = "Diâmetro (µm)")))
}

invisible(lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais[setdiff(names(centros_reais), c(x,y))]
  print(superficie_3D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste("3D:", x, "×", y)))
}))

##### ==========================================================
##### 10) Análise canônica e equações
##### ==========================================================
cat("\n=== Análise canônica (melhor modelo) ===\n")
print(summary(best_rsm)$canonical)

eq_print <- function(obj){
  cf <- coef(obj); termos <- names(cf)
  out <- sprintf("ŷ = %.6f", cf[1])
  if(length(cf)>1){
    for(i in 2:length(cf)){
      s <- ifelse(cf[i]>=0, " + ", " - ")
      out <- paste0(out, s, sprintf("%.6f", abs(cf[i])), "·", termos[i])
    }
  }
  out
}

